//! Project the private variable in each active equality.
//!
//! With a displacement of k steps in the private column the
//! acceptable shared activities form [lo, hi] - k * jump. Keep the
//! outer hull and, when there are gaps, the periodic windows inside it.
//! Rows with proportional shared parts restrict the same activity.

use super::{BUCKETS, DIM, Goal, Grid, Lift, Row, Search, Window, activity_minus, spacing};

struct Slack {
    jump: f64,
    low: f64,
    high: f64,
}

impl Search {
    pub(super) fn new(lift: &Lift<'_>) -> Self {
        let n = lift.p.num_rows().min(BUCKETS);
        Self {
            rows: Vec::with_capacity(n),
            terms: Vec::with_capacity(lift.p.constraints().nnz().min(512)),
            windows: Vec::with_capacity(n),
            active: [0; DIM],
            left: 0,
            phase: 0,
        }
    }

    // Sort and divide by the first coefficient. Compare all
    // coefficients before treating two activities as identical.
    fn locate(&mut self, start: usize, weight: f64) -> Option<usize> {
        let key = &self.terms[start..];

        if let Some(i) = self
            .rows
            .iter()
            .position(|r| self.terms[r.terms.clone()] == *key)
        {
            self.terms.truncate(start);
            return Some(i);
        }
        let i = self.rows.len();

        if i >= 512 {
            return None;
        }
        for &(j, _) in key {
            self.active[j] |= 1_u128 << (i % BUCKETS);
        }
        self.rows.push(Row {
            terms: start..self.terms.len(),
            windows: self.windows.len()..self.windows.len(),
            low: f64::NEG_INFINITY,
            high: f64::INFINITY,
            weight,
            failures: 0,
        });

        Some(i)
    }

    fn intersect(
        &mut self,
        start: usize,
        grid: &Grid<'_>,
        lo: f64,
        hi: f64,
        slack: Option<Slack>,
    ) -> Option<()> {
        if self.terms.len() == start {
            return Some(());
        }
        if self.terms.len() > 4096 || self.windows.len() > 256 {
            return None;
        }
        let terms = &mut self.terms[start..];
        terms.sort_unstable_by_key(|t| t.0);
        let a = terms.first()?.1;

        if a == 0. || !a.is_finite() {
            return None;
        }
        let (mut l, mut h) = (lo / a, hi / a);

        if a < 0. {
            std::mem::swap(&mut l, &mut h);
        }

        let mut width = 0.;

        for (j, w) in terms {
            *w /= a;

            if !w.is_finite() || *w == 0. {
                return None;
            }
            width += w.abs() * grid.scale / grid.step[*j];
        }

        if !(l <= h && width.is_finite() && width > 0.) {
            return None;
        }
        let i = self.locate(start, 1. / width)?;
        let row = &mut self.rows[i];

        if let Some(s) = &slack {
            let c = s.jump / a;

            if !c.is_normal() || !l.is_finite() || !h.is_finite() {
                return None;
            }
            let period = c.abs();
            let inv = period.recip();

            // Two windows with the same period must intersect
            // after some whole-period displacement.
            if self.windows[row.windows.clone()].iter().any(|b| {
                b.period == period && ((l - b.end) * inv).ceil() > ((h - b.start) * inv).floor()
            }) {
                return None;
            }
            self.windows.insert(
                row.windows.end,
                Window {
                    start: l,
                    end: h,
                    period,
                    inv,
                },
            );
            row.windows.end += 1;
            let x = s.low * c;
            let y = s.high * c;
            l -= x.max(y);
            h -= x.min(y);
        }

        row.low = row.low.max(l);
        row.high = row.high.min(h);

        if slack.is_some() {
            for other in &mut self.rows[i + 1..] {
                other.windows.start += 1;
                other.windows.end += 1;
            }
        }
        Some(())
    }

    pub(super) fn project(&mut self, lift: &Lift<'_>, grid: &Grid<'_>, goal: Goal) -> Option<()> {
        self.rows.clear();
        self.terms.clear();
        self.windows.clear();
        self.active.fill(0);

        let p = lift.p;
        let v = p.var_bounds();
        let b = p.row_bounds();
        let x = grid.center;
        // Allow movements of priced variables together. Only
        // equality of the original prices can accept a point.
        let margin = lift.tol.min(spacing(grid.price) * 0.25);
        let unit = if margin > 0. { margin } else { lift.tol };

        for (k, &j) in lift.shared.iter().enumerate() {
            if p.objective()[j] != 0. {
                self.terms.push((k, p.objective()[j] * grid.step[k] / unit));
            }
        }
        self.intersect(0, grid, -margin / unit, margin / unit, None)?;

        for i in 0..p.num_rows() {
            let (cols, vs) = p.constraints().row(i);
            let mut spread = 0.;

            for (&j, &a) in cols.iter().zip(vs) {
                if usize::from(lift.slot[j as usize]) < grid.step.len() {
                    spread += a.abs() * grid.radius;
                }
            }
            if spread == 0. {
                continue;
            }

            let mut tol = lift.tolerance(i);

            if !lift.free_slack(i, x) {
                tol = match goal {
                    Goal::Polish => lift.margin(i, tol),
                    Goal::Full => tol,
                    Goal::Interior => 0.75 * tol,
                };
            }
            if tol <= 0. || !tol.is_finite() || !spread.is_finite() {
                return None;
            }

            let mut lo = if b.lower()[i].is_finite() {
                -activity_minus(p, i, x, b.lower()[i]) - tol
            } else {
                f64::NEG_INFINITY
            };

            let mut hi = if b.upper()[i].is_finite() {
                -activity_minus(p, i, x, b.upper()[i]) + tol
            } else {
                f64::INFINITY
            };

            if lo <= -spread && hi >= spread {
                continue;
            }

            let mut slack = None;

            if let Some((j, a)) = lift.pivot[i] {
                let u = spacing(x[j]);
                let l = v.lower()[j] - x[j];
                let h = v.upper()[j] - x[j];

                if u * a.abs() <= 2. * tol {
                    // Adjacent windows overlap. Only the extreme
                    // private contributions can restrict the row.
                    // A move can push an interior slack to a bound.
                    // On wide models reserve the same quarter of the
                    // tolerance there as on other active sides.
                    let reserve = if lift.wide && goal != Goal::Full {
                        tol * 0.25
                    } else {
                        0.
                    };
                    lo += reserve - (l * a).max(h * a);
                    hi -= reserve + (l * a).min(h * a);

                    if lo <= -spread && hi >= spread {
                        continue;
                    }
                } else {
                    let size = (((spread + lo.abs() + hi.abs()) / (a.abs() * u)).ceil() + 1.)
                        .min(1048576.);
                    slack = Some(Slack {
                        jump: a * u / tol,
                        low: (l / u).ceil().max(-size),
                        high: (h / u).floor().min(size),
                    });
                }
            }

            let start = self.terms.len();

            for (&j, &a) in cols.iter().zip(vs) {
                let k = usize::from(lift.slot[j as usize]);

                if k < grid.step.len() && a != 0. {
                    self.terms.push((k, a * grid.step[k] / tol));
                }
            }
            self.intersect(start, grid, lo / tol, hi / tol, slack)?;
        }
        (!self.rows.is_empty()).then_some(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::Interval;
    use super::*;
    use crate::{Bounds, Csr, Problem};

    #[test]
    fn intersect_windows_across_negative_and_positive_periods() {
        let w = Window {
            start: -2.,
            end: 1.,
            period: 8.,
            inv: 0.125,
        };

        for a in -40..40 {
            for b in a..40 {
                let mut lo = f64::from(a);
                let mut hi = f64::from(b);
                w.narrow(&mut lo, &mut hi);
                let mut allowed = (a..=b).filter(|k: &i32| (k + 2).rem_euclid(8) <= 3);
                let first = allowed.clone().next();
                assert_eq!(w.contains(f64::from(a)), first == Some(a));

                if let Some(first) = first {
                    assert_eq!(
                        (lo, hi),
                        (f64::from(first), f64::from(allowed.next_back().unwrap()))
                    );
                } else {
                    assert!(lo > hi);
                }
            }
        }
    }

    #[test]
    fn tightening_a_column_revisits_every_row_in_a_shared_bucket() {
        let p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(0, 2, []).unwrap(),
            Bounds::equal_to(vec![]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let lift = Lift::new(&p, &[], 1e-8);
        let mut s = Search::new(&lift);
        let grid = Grid {
            center: &[0.; 2],
            step: &[1.; 2],
            scale: 1.,
            radius: 16.,
            price: 0.,
        };

        // The extra row has the same bucket as the first, but fixes
        // y. Revisiting the first then fixes x.
        for i in 0..=BUCKETS {
            let start = s.terms.len();
            let (lo, hi) = if i == BUCKETS {
                s.terms.push((1, 1.));
                (2., 2.)
            } else {
                s.terms.extend([(1, -((i + 1) as f64)), (0, 1.)]);

                if i == 0 { (3., 3.) } else { (-4096., 4096.) }
            };
            s.intersect(start, &grid, lo, hi, None).unwrap();
        }

        let mut bounds = [Interval { lo: -10, hi: 10 }; 2];
        s.left = 4096;
        assert!(s.propagate(&mut bounds, 1, &|| false));
        assert_eq!(bounds.map(|v| (v.lo, v.hi)), [(5, 5), (2, 2)]);
        s.left = 0;
        assert!(!s.propagate(&mut bounds, 1, &|| false));
    }

    #[test]
    fn eliminate_the_widest_private_contribution_even_if_it_comes_last() {
        for j in 0..3 {
            let terms = (0..3).map(|k| (0, k, if k == j { -3. } else { 1. }));
            let p = Problem::minimize(
                vec![0.; 3],
                Csr::from_triplets(1, 3, terms).unwrap(),
                Bounds::equal_to(vec![0.]).unwrap(),
                Bounds::new(vec![0.; 3], vec![2., 3., 5.]).unwrap(),
            )
            .unwrap();
            let lift = Lift::new(&p, &[], 1e-8);
            assert_eq!(lift.pivot, [Some((j, -3.))]);
            assert_eq!(lift.shared.len(), 2);
            assert!(usize::from(lift.slot[j]) >= DIM);

            for (k, &column) in lift.shared.iter().enumerate() {
                assert_eq!(usize::from(lift.slot[column]), k);
            }
        }
    }

    #[test]
    fn signed_private_steps_project_to_the_enumerated_shared_offsets() {
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(0, 1, []).unwrap(),
            Bounds::equal_to(vec![]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        let lift = Lift::new(&p, &[], 1e-8);
        let grid = Grid {
            center: &[0.],
            step: &[1.],
            scale: 1.,
            radius: 128.,
            price: 0.,
        };

        for a in [-2, 1, 2] {
            for c in [-8, -4, 4, 8] {
                let mut s = Search::new(&lift);
                s.terms.push((0, f64::from(a)));
                s.intersect(
                    0,
                    &grid,
                    -1.,
                    1.,
                    Some(Slack {
                        jump: f64::from(c),
                        low: -3.,
                        high: 7.,
                    }),
                )
                .unwrap();

                for value in -80..=80 {
                    let mut bounds = [Interval {
                        lo: value,
                        hi: value,
                    }];

                    s.left = 10;
                    let exact = (-3..=7).any(|k| (value * a + k * c).abs() <= 1);
                    assert_eq!(s.propagate(&mut bounds, 1, &|| false), exact);
                }
            }
        }
    }
}
