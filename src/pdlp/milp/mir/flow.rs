//! Single-node flow covers. An active switch z permits a nonnegative
//! flow f up to u*z. Negative capacity terms are relaxed at their bounds.

use super::super::rounding::{product, quotient, sum};
use super::{Cut, Problem};

#[derive(Clone, Copy)]
struct Link {
    switch: u32,
    complemented: bool,
    limit: f64,
}

impl Link {
    fn on(self, x: &[f64]) -> f64 {
        let value = x[self.switch as usize];

        if self.complemented { 1. - value } else { value }
    }
}

struct Flow {
    column: u32,
    coefficient: f64,
    link: Link,
    capacity: f64,
    value: f64,
}

fn links(p: &Problem, integer: &[bool], rows: usize) -> Vec<Option<Link>> {
    let mut links: Vec<Option<Link>> = vec![None; p.num_vars()];
    let vars = p.var_bounds();

    for i in 0..rows {
        let (&[j, k], &[a, b]) = p.constraints().row(i) else {
            continue;
        };
        let (flow, switch, weight, trigger) = if integer[k as usize] {
            (j as usize, k, a, b)
        } else {
            (k as usize, j, b, a)
        };

        let z = switch as usize;

        if integer[flow]
            || !integer[z]
            || vars.lower()[flow] < 0.
            || vars.lower()[z] != 0.
            || vars.upper()[z] != 1.
        {
            continue;
        }

        for (sign, side) in [
            (1., p.row_bounds().upper()[i]),
            (-1., -p.row_bounds().lower()[i]),
        ] {
            let (a, b) = (sign * weight, sign * trigger);

            // a*f <= |b| z or a*f <= b (1-z).
            if a <= 0. || !((b < 0. && side == 0.) || (b > 0. && side == b)) {
                continue;
            }
            let limit = quotient(b.abs(), a).1.min(vars.upper()[flow]);

            if limit > 0. && limit.is_finite() && links[flow].is_none_or(|old| old.limit > limit) {
                links[flow] = Some(Link {
                    switch,
                    complemented: b > 0.,
                    limit,
                });
            }
        }
    }

    links
}

pub(super) fn candidates(
    p: &Problem,
    integer: &[bool],
    x: &[f64],
    rows: usize,
    stop: &dyn Fn() -> bool,
) -> Vec<Cut> {
    let mut cuts = Vec::new();

    if integer.iter().all(|&v| v) {
        return cuts;
    }

    let links = links(p, integer, rows);

    if !links.iter().flatten().any(|link| {
        let z = link.on(x);
        z > 1e-6 && z < 1. - 1e-6
    }) {
        return cuts;
    }

    let vars = p.var_bounds();
    let mut flows = Vec::new();

    for i in 0..rows {
        if i % 32 == 0 && stop() {
            break;
        }
        let (cols, a) = p.constraints().row(i);

        if !(2..=128).contains(&cols.len()) {
            continue;
        }
        for (sign, mut rhs) in [
            (1., p.row_bounds().upper()[i]),
            (-1., -p.row_bounds().lower()[i]),
        ] {
            if !rhs.is_finite() {
                continue;
            }

            flows.clear();

            for (&column, &v) in cols.iter().zip(a) {
                let j = column as usize;
                let coefficient = v * sign;

                if coefficient > 0.
                    && x[j] > 0.
                    && let Some(link) = links[j]
                {
                    let capacity = product(coefficient, link.limit).1;

                    if capacity.is_finite() && capacity > 0. {
                        flows.push(Flow {
                            column,
                            coefficient,
                            link,
                            capacity,
                            value: coefficient * x[j],
                        });
                        continue;
                    }
                }
                let end = if coefficient < 0. {
                    vars.upper()[j]
                } else {
                    vars.lower()[j]
                };
                rhs = sum(rhs, -product(coefficient, end).0).1;
            }
            if flows.len() >= 2
                && rhs.is_finite()
                && rhs > 0.
                && let Some(cut) = separate(&mut flows, rhs, x)
            {
                cuts.push(cut);

                if cuts.len() == super::ROUND || stop() {
                    return cuts;
                }
            }
        }
    }
    cuts
}

fn separate(flows: &mut [Flow], rhs: f64, x: &[f64]) -> Option<Cut> {
    // Prefer full links. Dropping the unused nonnegative flows can
    // only relax the capacity row.
    flows.sort_unstable_by(|a, b| (b.value / b.capacity).total_cmp(&(a.value / a.capacity)));
    let mut total = 0.;
    let mut activity = 0.;
    let mut best = None;
    let mut violation = 1e-6 * rhs.max(1.);

    for (i, flow) in flows.iter().enumerate() {
        total = sum(total, flow.capacity).1;
        activity += flow.value;
        let excess = sum(total, -rhs).1;

        if !excess.is_finite() || excess <= 0. {
            continue;
        }

        let gain: f64 = flows[..=i]
            .iter()
            .map(|f| (f.capacity - excess).max(0.) * (1. - f.link.on(x)))
            .sum();

        if gain > 0. && activity + gain - rhs > violation {
            violation = activity + gain - rhs;
            best = Some((i, excess));
        }
    }

    // If any switch with u > excess is off, its missing flow covers
    // the excess. The others can refund at most their missing capacity.
    // Otherwise the original capacity row already gives the inequality.
    let (last, excess) = best?;
    let mut terms = Vec::new();
    let mut bound = rhs;

    for f in &flows[..=last] {
        terms.push((f.column, f.coefficient));
        let refund = sum(f.capacity, -excess).0;

        if refund > 0. {
            if f.link.complemented {
                terms.push((f.link.switch, refund));
            } else {
                bound = sum(bound, -refund).1;
                terms.push((f.link.switch, -refund));
            }
        }
    }

    terms.sort_unstable_by_key(|&(j, _)| j);
    let mut js = Vec::new();
    let mut vs = Vec::new();

    for (j, a) in terms {
        if js.last() == Some(&j) {
            // Switches are nonnegative. Round a shared coefficient down.
            let v = vs.last_mut()?;
            *v = sum(*v, a).0;
        } else {
            js.push(j);
            vs.push(a);
        }
    }

    let value: f64 = js.iter().zip(&vs).map(|(&j, &v)| x[j as usize] * v).sum();

    (bound.is_finite() && value.is_finite() && value > bound + 1e-6 * rhs.max(1.))
        .then_some(((js, vs), bound))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Settings, Solver, Status};

    #[test]
    fn a_complemented_switch_closes_the_capacity_gap() {
        // x <= 6z, y <= 6(1-w), x+y <= 10. Either a switch is
        // off and revenue is at most six, or both on cost one.
        let p = Problem::maximize(
            vec![1., 1., -1., 1.],
            Csr::from_triplets(
                3,
                4,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (1, 0, -2.),
                    (1, 2, 12.),
                    (2, 1, 1.),
                    (2, 3, 6.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, 0., f64::NEG_INFINITY],
                vec![10., f64::INFINITY, 6.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 4], vec![10., 10., 1., 1.]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let lp = solver.solve();
        assert!((lp.objective - 28. / 3.).abs() < 1e-10);
        let cuts = candidates(&p, &[false, false, true, true], &lp.x, 3, &|| false);
        assert_eq!(cuts, vec![((vec![0, 1, 2, 3], vec![1., 1., -4., 4.]), 6.)]);
        let mut next = super::super::super::partition::append_many(&solver, cuts).unwrap();
        let tight = next.solve();
        assert_eq!(tight.status, Status::Optimal);
        assert!((tight.objective - 9.).abs() < 1e-10);
    }

    #[test]
    fn every_switch_pattern_preserves_the_full_continuous_capacity_interval() {
        // Four nonnegative weighted flows. The first two share a switch.
        // The maximum selected total for each pattern is min(b,sum of
        // enabled capacities), so all continuous choices are covered.
        let mut separated = 0;

        for seed in 1..=120 {
            let capacities: Vec<_> = (0..4)
                .map(|j| f64::from(2 + (seed * (j + 1) * 17 + j * 31) % 23))
                .collect();
            let total: f64 = capacities.iter().sum();
            let rhs = total - f64::from(seed % 4 + 1) * 0.25;
            let mut x = vec![1.; 7];
            let mut flows = Vec::new();

            for (k, &capacity) in capacities.iter().enumerate() {
                let switch = 4 + k.saturating_sub(1);
                let complemented = k == 3;

                if complemented {
                    x[switch] = (total - rhs) / capacity;
                }
                let link = Link {
                    switch: switch as u32,
                    complemented,
                    limit: capacity,
                };
                let value = capacity * link.on(&x);
                let coefficient = f64::from(k as u32 + 1);
                x[k] = value / coefficient;
                flows.push(Flow {
                    column: k as u32,
                    coefficient,
                    link,
                    capacity,
                    value,
                });
            }
            let Some(((cols, values), bound)) = separate(&mut flows, rhs, &x) else {
                continue;
            };

            separated += 1;
            assert!(cols.is_sorted() && cols.windows(2).all(|p| p[0] != p[1]));

            for mask in 0..8 {
                for j in 0..3 {
                    x[4 + j] = f64::from(mask >> j & 1);
                }

                let enabled: f64 = flows
                    .iter()
                    .filter(|f| cols.contains(&f.column))
                    .map(|f| f.capacity * f.link.on(&x))
                    .sum();

                let switches: f64 = cols
                    .iter()
                    .zip(&values)
                    .filter(|&(&j, _)| j >= 4)
                    .map(|(&j, v)| x[j as usize] * v)
                    .sum();
                assert!(enabled.min(rhs) + switches <= bound);
            }
        }
        assert_eq!(separated, 120);
    }
}
