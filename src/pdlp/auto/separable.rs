//! Independent resource constraints with a linear or diagonal quadratic cost.

use super::{Point, Problem};

pub(super) fn diagonal(p: &Problem) -> bool {
    p.quadratic().is_none_or(|q| {
        q.nnz() <= q.nrows() && (0..q.nrows()).all(|i| q.row(i).0.iter().all(|&j| j as usize == i))
    })
}

pub(super) fn candidate(p: &Problem) -> bool {
    if p.constraints().nnz() > p.num_vars() || !diagonal(p) {
        return false;
    }

    let mut seen = vec![false; p.num_vars()];
    p.constraints()
        .col_idx()
        .iter()
        .all(|&j| !std::mem::replace(&mut seen[j as usize], true))
}

fn curvature(p: &Problem, j: usize) -> f64 {
    p.quadratic()
        .and_then(|q| q.row(j).1.first())
        .map_or(0., |h| h * p.sense().sign())
}

// A linear column with no minimizing endpoint may still be bounded by a row.
pub(super) fn box_minimum(p: &Problem) -> Result<Point, usize> {
    let bounds = p.var_bounds();
    let mut point = Point::zero(p);

    for (j, x) in point.x.iter_mut().enumerate() {
        let (lo, hi) = (bounds.lower()[j], bounds.upper()[j]);
        let cost = p.sense().sign() * p.objective()[j];
        let h = curvature(p, j);
        *x = if h > 0. {
            (-cost / h).clamp(lo, hi)
        } else if cost == 0. {
            0_f64.clamp(lo, hi)
        } else if cost > 0. {
            lo
        } else {
            hi
        };

        if !x.is_finite() {
            return Err(j);
        }
    }
    Ok(point)
}

// Moving the price in the direction of the violated side increases the
// signed load. Linear columns jump at one price. Quadratic columns move
// with slope a²/h between the prices at their two endpoints.
enum Change {
    Jump {
        column: usize,
        weight: f64,
        end: f64,
    },
    Slope(f64),
}

struct Price {
    value: f64,
    pivot: Option<(usize, f64)>,
}

fn price(events: &mut [(f64, Change)], x: &mut [f64], mut remaining: f64) -> Option<Price> {
    events.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let (mut previous, mut slope) = (0., 0.);

    for (at, change) in events {
        let gain = (*at - previous) * slope;

        if slope > 0. && gain >= remaining {
            return Some(Price {
                value: previous + remaining / slope,
                pivot: None,
            });
        }
        remaining -= gain;
        previous = *at;

        match *change {
            Change::Slope(delta) => slope += delta,
            Change::Jump {
                column,
                weight,
                end,
            } => {
                let capacity = weight * (end - x[column]);

                if capacity >= remaining {
                    return Some(Price {
                        value: *at,
                        pivot: Some((column, weight)),
                    });
                }

                x[column] = end;
                remaining -= capacity;
            }
        }
    }

    (slope > 0.).then(|| Price {
        value: previous + remaining / slope,
        pivot: None,
    })
}

pub(super) fn solve(p: &Problem, expired: impl Fn() -> bool) -> Option<Point> {
    if expired() || !candidate(p) {
        return None;
    }

    let mut point = box_minimum(p).ok()?;
    let rows = p.row_bounds();
    let bounds = p.var_bounds();
    let mut events = Vec::new();

    for (i, y) in point.y.iter_mut().enumerate() {
        if expired() {
            return None;
        }

        let load = p.constraints().compensated_row_dot(i, &point.x);
        let target = load.clamp(rows.lower()[i], rows.upper()[i]);
        let delta = target - load;

        if delta == 0. {
            continue;
        }

        events.clear();

        let direction = delta.signum();
        let (columns, values) = p.constraints().row(i);

        for (&j, &a) in columns.iter().zip(values) {
            let j = j as usize;
            let weight = direction * a;
            let end = if weight > 0. {
                bounds.upper()[j]
            } else {
                bounds.lower()[j]
            };

            if a == 0. || point.x[j] == end {
                continue;
            }

            let cost = p.sense().sign() * p.objective()[j];
            let h = curvature(p, j);

            if h == 0. {
                events.push((
                    cost / weight,
                    Change::Jump {
                        column: j,
                        weight,
                        end,
                    },
                ));
            } else {
                let slope = weight * weight / h;
                let start = h.mul_add(point.x[j], cost) / weight;
                events.push((start.max(0.), Change::Slope(slope)));

                if end.is_finite() {
                    events.push((h.mul_add(end, cost) / weight, Change::Slope(-slope)));
                }
            }
        }

        let price = price(&mut events, &mut point.x, delta.abs())?;
        *y = direction * price.value;

        if !y.is_finite() {
            return None;
        }

        if p.quadratic().is_some() {
            for (&j, &a) in columns.iter().zip(values) {
                let j = j as usize;
                let h = curvature(p, j);

                if h > 0. {
                    let cost = p.sense().sign() * p.objective()[j];
                    point.x[j] =
                        (a.mul_add(*y, -cost) / h).clamp(bounds.lower()[j], bounds.upper()[j]);
                }
            }
        }
        if let Some((j, weight)) = price.pivot {
            // Recover from the active side. Subtracting a move from a
            // large endpoint can erase the entire remaining coordinate.
            point.x[j] = 0.;
            let rest = crate::pdlp::certificate::activity_minus(p, i, &point.x, target);
            point.x[j] = -rest / (direction * weight);

            if !point.x[j].is_finite()
                || point.x[j] < bounds.lower()[j]
                || point.x[j] > bounds.upper()[j]
            {
                return None;
            }
        }
    }

    (!expired()).then_some(point)
}
