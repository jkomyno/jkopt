//! Improve or repair a grid schedule with simultaneous shifts. A tight
//! window can block every single event even when a group can move.

use super::Row;
use crate::Bounds;

pub(super) struct Grid<'a, F> {
    pub(super) order: &'a [usize],
    pub(super) cols: &'a [Vec<(usize, i64)>],
    pub(super) price: F,
    pub(super) bounds: &'a Bounds,
}

impl<F: Fn(usize) -> i64> Grid<'_, F> {
    fn width(&self, j: usize) -> i64 {
        (self.bounds.upper()[j] - self.bounds.lower()[j]) as i64
    }

    // Each direction stores the shifts of shared activities and their
    // contributions to the equations, initially [I | Aᵀ]. Subtracting a
    // unit pivot cancels a contribution. The corresponding slack then
    // stays fixed modulo the period. Start with the narrowest windows.
    fn directions(&self, rows: &[Row], stop: &impl Fn() -> bool) -> Vec<Vec<(usize, i64)>> {
        let n = self.order.len();
        let mut basis = vec![vec![0i8; n + rows.len()]; n];
        let mut moves = Vec::new();
        let direction = |d: &[i8]| {
            self.order
                .iter()
                .zip(d)
                .filter_map(|(&j, &v)| (v != 0).then_some((j, i64::from(v))))
                .collect()
        };

        for (k, &j) in self.order.iter().enumerate() {
            basis[k][k] = 1;

            for &(i, a) in &self.cols[j] {
                basis[k][n + i] = a as i8;
            }
            moves.push(direction(&basis[k]));
        }

        let mut rank = (0..n + rows.len()).collect::<Vec<_>>();
        rank.sort_by_key(|&k| {
            if k < n {
                let j = self.order[k];
                (self.width(j), -(self.price)(j).abs())
            } else {
                let row = &rows[k - n];
                (row.width, -row.cost.abs())
            }
        });
        let mut done = 0;

        for col in rank {
            if done == n || stop() || moves.len() >= 1024 {
                break;
            }

            let Some(k) = (done..n)
                .filter(|&j| basis[j][col] != 0)
                .min_by_key(|&j| basis[j].iter().filter(|&&a| a != 0).count())
            else {
                continue;
            };
            basis.swap(done, k);
            let (prefix, rest) = basis.split_at_mut(done);
            let Some((pivot, tail)) = rest.split_first_mut() else {
                break;
            };

            done += 1;

            for d in prefix.iter_mut().chain(tail) {
                let f = d[col] * pivot[col];

                if f == 0 || d.iter().zip(&*pivot).any(|(&a, &b)| (a - f * b).abs() > 1) {
                    continue;
                }

                for (a, &b) in d.iter_mut().zip(&*pivot) {
                    *a -= f * b;
                }
                moves.push(direction(d));
            }
        }

        moves
    }

    pub(super) fn improve(
        &self,
        rows: &mut [Row],
        x: &mut [f64],
        mut budget: usize,
        stop: &impl Fn() -> bool,
    ) -> bool {
        let Some(period) = rows.iter().find(|r| r.count.is_some()).map(|r| r.period) else {
            return false;
        };

        if !(2..=128).contains(&period)
            || !(2..=128).contains(&self.order.len())
            || rows.len() > 512
            || stop()
            || rows.iter().any(|r| r.count.is_some() && r.period != period)
            || self.order.iter().any(|&j| {
                self.width(j) >= period || self.cols[j].iter().any(|&(_, v)| v.abs() != 1)
            })
        {
            return false;
        }
        let directions = self.directions(rows, stop);

        let mut delta = vec![0; rows.len()];
        let mut support = Vec::new();
        let mut proposal = Vec::new();
        let mut best = Vec::new();
        let mut moved = false;

        for _ in 0..32 {
            let mut score = (0, 0);
            let current = rows.iter().map(|r| r.fit(0)).collect::<Vec<_>>();

            for direction in &directions {
                support.clear();

                for &(j, _) in direction {
                    support.extend(self.cols[j].iter().map(|&(i, _)| i));
                }
                let work = direction.len() + support.len();
                support.sort_unstable();
                support.dedup();
                support.sort_unstable_by_key(|&i| rows[i].width);
                let error = support.iter().map(|&i| current[i].0).sum::<i64>();

                'step: for t in 1..period {
                    if stop() {
                        return moved;
                    }

                    let Some(left) = budget.checked_sub(work) else {
                        return moved;
                    };
                    budget = left;
                    let mut cost = 0;

                    proposal.clear();

                    for &(j, v) in direction {
                        let old = (x[j] - self.bounds.lower()[j]) as i64;
                        let new = (old + v * t).rem_euclid(period);

                        if new > self.width(j) {
                            continue 'step;
                        }
                        cost += (new - old) * (self.price)(j);
                        proposal.push((j, new - old));
                    }

                    // Wrapping a shared activity changes the period count.
                    // Price the entire move using the actual count bounds.
                    for &i in &support {
                        delta[i] = 0;
                    }

                    for &(j, d) in &proposal {
                        for &(i, a) in &self.cols[j] {
                            delta[i] += a * d;
                        }
                    }

                    let mut excess = -error;

                    for &i in &support {
                        let (e, _, s) = rows[i].fit(delta[i]);
                        excess += e;

                        if excess > score.0 {
                            continue 'step;
                        }

                        cost += rows[i].cost * (s - current[i].2);
                    }

                    if (excess, cost) < score {
                        score = (excess, cost);
                        best.clone_from(&proposal);
                    }
                }
            }

            if score == (0, 0) {
                break;
            }

            moved = true;

            for &(j, d) in &best {
                x[j] += d as f64;

                for &(i, a) in &self.cols[j] {
                    rows[i].residual -= a * d;
                }
            }
        }

        moved
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repair_a_joint_move_before_reducing_cost() {
        // x and y must agree. The second row also needs x = 2.
        // Moving either alone cannot reduce the total violation.
        let bounds = Bounds::new(vec![0.; 2], vec![4.; 2]).unwrap();
        let grid = Grid {
            order: &[0, 1],
            cols: &[vec![(0, 1), (1, 1)], vec![(0, -1)]],
            price: |_| 1,
            bounds: &bounds,
        };

        let row = |residual, count| Row {
            residual,
            period: 5,
            steps: 1,
            width: 0,
            slack: None,
            count: Some((count, 1)),
            weight: 256,
            cost: 0,
        };
        let mut rows = [row(0, 2), row(2, 3)];
        let mut x = [0.; 2];
        assert!(!grid.improve(&mut rows, &mut x, 0, &|| false));
        assert!(!grid.improve(&mut rows, &mut x, 10_000, &|| true));
        assert!(grid.improve(&mut rows, &mut x, 10_000, &|| false));
        assert_eq!(x, [2., 2.]);
        assert!(rows.iter().all(|row| row.fit(0).0 == 0));
    }
}
