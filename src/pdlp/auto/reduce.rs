//! Eliminate a variable when its equality and the other variable bounds
//! already imply its entire box. Keep both sides of each pivot for postsolve.

use super::{Point, Problem};
use crate::{Bounds, Csr};
use std::collections::BTreeMap;

type Sparse = BTreeMap<usize, f64>;

struct Pivot {
    row: usize,
    col: usize,
    value: f64,
    rhs: f64,
    cost: f64,
    terms: Sparse,
    prices: Sparse,
}

pub(super) struct Reduction {
    pub problem: Problem,
    rows: Vec<usize>,
    cols: Vec<usize>,
    pivots: Vec<Pivot>,
}

fn gather(indices: &[usize], values: &[f64]) -> Vec<f64> {
    indices.iter().map(|&i| values[i]).collect()
}

fn implied(row: &Sparse, j: usize, rhs: f64, bounds: &Bounds) -> bool {
    let (mut lo, mut hi) = (rhs, rhs);

    for (&k, &a) in row {
        if k != j {
            let l = a * bounds.lower()[k];
            let u = a * bounds.upper()[k];
            lo -= l.max(u);
            hi -= l.min(u);
        }
    }
    let (x, y) = (lo / row[&j], hi / row[&j]);
    !x.is_nan() && !y.is_nan() && x.min(y) >= bounds.lower()[j] && x.max(y) <= bounds.upper()[j]
}

impl Reduction {
    pub fn new(p: &Problem, expired: impl Fn() -> bool) -> Option<Self> {
        if p.row_bounds().lower() != p.row_bounds().upper() || expired() {
            return None;
        }
        let a = p.constraints();
        let (m, n) = (a.nrows(), a.ncols());
        let mut rows = vec![Sparse::new(); m];

        let mut cols = vec![Sparse::new(); n];

        for (i, row) in rows.iter_mut().enumerate() {
            let (indices, values) = a.row(i);

            for (&j, &v) in indices.iter().zip(values) {
                if v != 0. {
                    row.insert(j as usize, v);
                    cols[j as usize].insert(i, v);
                }
            }
        }

        let mut rhs = p.row_bounds().lower().to_vec();
        let sign = p.sense().sign();
        let mut cost: Vec<_> = p.objective().iter().map(|v| v * sign).collect();
        let mut offset = p.offset() * sign;
        let mut pivots = Vec::new();
        let mut order: Vec<_> = (0..m).collect();
        order.sort_by_key(|&i| rows[i].len());

        for _ in 0..3 {
            let before = pivots.len();

            for &i in &order {
                if expired() {
                    return None;
                }

                let row = &rows[i];
                let width = row.len();

                if !(1..=128).contains(&width) {
                    continue;
                }

                let largest = row.values().map(|a| a.abs()).fold(0., f64::max);
                // At worst the pivot creates (width-1)(height-1) entries
                // while removing width+height-1. Permit no net fill.
                let Some(j) = row
                    .keys()
                    .copied()
                    .filter(|&j| {
                        let height = cols[j].len();
                        // Substitute a singleton supply into its balance
                        // equation. Leave forced assignment edges in place.
                        (width > 1
                            || (height == 2 && cols[j].keys().any(|&r| r != i && rhs[r] == 0.)))
                            && height <= 32
                            && width.saturating_sub(2) * height.saturating_sub(2) <= 2
                            && row[&j].abs() >= 1e-4 * largest
                            && implied(row, j, rhs[i], p.var_bounds())
                    })
                    .min_by_key(|&j| cols[j].len())
                else {
                    continue;
                };

                let mut terms = std::mem::take(&mut rows[i]);
                let mut prices = std::mem::take(&mut cols[j]);
                let value = terms.remove(&j)?;
                prices.remove(&i);

                for (&k, &v) in &terms {
                    cols[k].remove(&i);
                    cost[k] -= v * (cost[j] / value);
                }
                offset += rhs[i] * (cost[j] / value);

                for (&r, &entry) in &prices {
                    rows[r].remove(&j);

                    let factor = entry / value;
                    rhs[r] -= factor * rhs[i];

                    for (&k, &v) in &terms {
                        let new = rows[r].get(&k).copied().unwrap_or_default() - factor * v;

                        if new == 0. {
                            rows[r].remove(&k);
                            cols[k].remove(&r);
                        } else {
                            rows[r].insert(k, new);
                            cols[k].insert(r, new);
                        }
                    }
                }
                pivots.push(Pivot {
                    row: i,
                    col: j,
                    value,
                    rhs: rhs[i],
                    cost: cost[j],
                    terms,
                    prices,
                });
            }

            if pivots.len() == before {
                break;
            }
        }

        // Only rebuild the matrix for a material reduction in order.
        if pivots.is_empty() || pivots.len() * 10 < m || expired() {
            return None;
        }
        let mut keep_row = vec![true; m];

        let mut keep_col = vec![true; n];

        for pivot in &pivots {
            keep_row[pivot.row] = false;
            keep_col[pivot.col] = false;
        }

        let live_rows: Vec<_> = (0..m).filter(|&i| keep_row[i]).collect();
        let live_cols: Vec<_> = (0..n).filter(|&j| keep_col[j]).collect();

        let mut index = vec![0; n];

        for (k, &j) in live_cols.iter().enumerate() {
            index[j] = k;
        }

        let mut entries = Vec::new();

        for (r, &i) in live_rows.iter().enumerate() {
            entries.extend(rows[i].iter().map(|(&j, &v)| (r, index[j], v)));
        }

        let vars = p.var_bounds();
        let problem = Problem::minimize(
            gather(&live_cols, &cost),
            Csr::from_triplets(live_rows.len(), live_cols.len(), entries).ok()?,
            Bounds::equal_to(gather(&live_rows, &rhs)).ok()?,
            Bounds::new(
                gather(&live_cols, vars.lower()),
                gather(&live_cols, vars.upper()),
            )
            .ok()?,
        )
        .ok()?
        .with_offset(offset)
        .ok()?;
        Some(Self {
            problem,
            rows: live_rows,
            cols: live_cols,
            pivots,
        })
    }

    pub fn project(&self, point: &Point) -> Point {
        Point {
            x: gather(&self.cols, &point.x),
            y: gather(&self.rows, &point.y),
        }
    }

    pub fn recover(&self, point: Point) -> Point {
        let mut x = vec![0.; self.cols.len() + self.pivots.len()];

        let mut y = vec![0.; self.rows.len() + self.pivots.len()];

        for (&j, v) in self.cols.iter().zip(point.x) {
            x[j] = v;
        }
        for (&i, v) in self.rows.iter().zip(point.y) {
            y[i] = v;
        }

        for p in self.pivots.iter().rev() {
            // Solve the eliminated equation and enforce zero reduced cost.
            x[p.col] = p.terms.iter().fold(p.rhs, |b, (&k, &a)| b - a * x[k]) / p.value;
            y[p.row] = p.prices.iter().fold(p.cost, |c, (&r, &a)| c - a * y[r]) / p.value;
        }

        Point { x, y }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn undo_chained_pivots_in_reverse_for_both_sides() {
        // x = z + 1, y = 2x + 1, y + w = 8. The last equation
        // still restricts z, w after substitution.
        let lp = Problem::maximize(
            vec![1., 2., 0., 0.],
            Csr::from_triplets(
                3,
                4,
                [
                    (0, 0, -1.),
                    (0, 2, 1.),
                    (1, 0, -2.),
                    (1, 1, 1.),
                    (2, 1, 1.),
                    (2, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![-1., 1., 8.]).unwrap(),
            Bounds::nonnegative(4),
        )
        .unwrap()
        .with_offset(3.)
        .unwrap();
        let reduced = Reduction::new(&lp, || false).unwrap();
        assert_eq!(reduced.rows, [2]);
        assert_eq!(reduced.cols, [2, 3]);
        assert_eq!(reduced.problem.objective(), [-5., 0.]);
        assert_eq!(reduced.problem.offset(), -10.);
        let point = reduced.recover(Point {
            x: vec![2.5, 0.],
            y: vec![-2.5],
        });
        assert_eq!(point.x, [3.5, 8., 2.5, 0.]);
        assert_eq!(point.y, [0., 0.5, -2.5]);
        assert_eq!(lp.objective_value(&point.x), 22.5);
    }

    #[test]
    fn retain_a_binding_box_and_reject_inequalities() {
        let mut lp = Problem::minimize(
            vec![1., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![3.]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        assert!(Reduction::new(&lp, || false).is_none());
        lp.set_row_bounds(Bounds::at_most(vec![3.]).unwrap())
            .unwrap();
        lp.set_var_bounds(Bounds::free(2)).unwrap();
        assert!(Reduction::new(&lp, || false).is_none());
    }
}
