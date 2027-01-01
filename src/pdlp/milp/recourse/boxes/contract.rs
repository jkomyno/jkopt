//! Contract a box using the remaining cost allowance, without
//! choosing a response. Each branch gets a private copy. Keep the
//! enclosing intervals of all branches that could beat the cutoff.

use super::super::prices::ONE;
use super::{Form, Kink, Region, SCALE, Workspace};

impl Form {
    fn limit(&self, domain: &mut Region, bound: i128, upper: bool) -> bool {
        let (lo, hi) = self.raw_range(domain);
        // A tiny tariff fraction can make the allowance larger than
        // any load. Both scaled endpoints fit strictly inside i128.
        let rhs = bound.saturating_mul(i128::from(SCALE));

        if (upper && hi <= rhs) || (!upper && lo >= rhs) {
            return true;
        }
        if (upper && lo > rhs) || (!upper && hi < rhs) {
            return false;
        }
        // Start at the most favorable endpoint of each variable.
        // Each coordinate can consume at most the entire slack.
        let room = if upper { rhs - lo } else { hi - rhs };

        for k in 0..domain.n {
            let d = self.slope[k];

            if d != 0 && room < (domain.hi[k] - domain.lo[k]) as i128 * d.unsigned_abs() as i128 {
                let w = d.unsigned_abs() as i128;
                let step = ((room + w - 1) / w) as i64;

                if (d > 0) == upper {
                    domain.hi[k] = domain.lo[k] + step
                } else {
                    domain.lo[k] = domain.hi[k] - step
                }
            }
        }
        true
    }
}

impl Kink {
    fn clamp(&self, f: &Form, d: &mut Region, limit: i64) -> bool {
        // Each nonnegative component of this tariff must fit.
        // The extra higher faces apply strictly above the threshold.
        let level =
            |v: i64, k: i64| (i128::from(v) * i128::from(ONE) + i128::from(k) - 1) / i128::from(k);

        let p = self.threshold as i128;

        if self.fraction > 0 && !f.limit(d, p - level(limit, self.fraction), false) {
            return false;
        }
        if self.fraction < ONE && !f.limit(d, p + level(limit, ONE - self.fraction), true) {
            return false;
        }
        for &(k, a) in &self.higher {
            if !f.limit(d, p.max(level(limit + a, k)), true) {
                return false;
            }
        }
        true
    }
}

impl Workspace {
    pub(in super::super) fn contract(
        &mut self,
        kinks: &[Kink],
        domain: &mut Region,
        cut: i64,
        sweeps: usize,
    ) -> bool {
        for _ in 0..sweeps {
            let init = *domain;
            let value = self.lower(kinks, &init, cut);

            if value >= cut {
                return false;
            }
            // Allow one component to absorb the remaining cost
            // while every other component stays at its lower bound.
            let left = cut - value;

            if !self
                .linear
                .limit(domain, (self.linear.range(&init).0 + left) as i128, true)
            {
                return false;
            }

            let (mut li, mut ci, mut first) = (0, 0, 0);

            for (k, &end) in self.ends.iter().enumerate() {
                let mut merged: Option<Region> = None;

                'branch: for b in &self.branches[first..end] {
                    let limits = &self.limits[li..b.limits];
                    let charges = &self.charges[ci..b.charges];
                    li = b.limits;
                    ci = b.charges;
                    let mut d = *domain;

                    for f in limits {
                        if !f.limit(&mut d, 0, true) {
                            continue 'branch;
                        }
                    }

                    let mut rem = left + self.minima[k];
                    let fee = b.rate.range(&d).0.max(0);
                    rem -= fee;

                    if rem <= 0 {
                        continue;
                    }
                    for t in charges {
                        rem -= t.cost(kinks, &self.planes, &d);

                        if rem <= 0 {
                            continue 'branch;
                        }
                    }
                    if !b.rate.limit(&mut d, (fee + rem) as i128, true) {
                        continue;
                    }
                    for t in charges {
                        let charge = &kinks[usize::from(t.id)];
                        let cost = rem + t.cost(kinks, &self.planes, &d);

                        if !charge.clamp(&t.line, &mut d, cost) {
                            continue 'branch;
                        }

                        if t.len != 0 {
                            let above = charge.threshold - t.line.range(&d).1;
                            let limit = cost - super::super::prices::mix(above, charge.fraction);

                            for h in t.extra(&self.planes) {
                                if !h.limit(&mut d, i128::from(limit), true) {
                                    continue 'branch;
                                }
                            }
                        }
                    }
                    if let Some(m) = &mut merged {
                        for j in 0..d.n {
                            m.lo[j] = m.lo[j].min(d.lo[j]);
                            m.hi[j] = m.hi[j].max(d.hi[j]);
                        }
                    } else {
                        merged = Some(d);
                    }
                }
                first = end;

                if let Some(m) = merged {
                    *domain = m;
                } else {
                    return false;
                }
            }

            if *domain == init {
                break;
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::super::Branch;
    use super::*;

    fn line(base: i64, x: i64, y: i64) -> Form {
        let mut f = Form {
            base,
            ..Form::default()
        };
        f.slope[..2].copy_from_slice(&[x, y]);
        f
    }

    fn square() -> Region {
        let mut d = Region {
            n: 2,
            ..Region::default()
        };
        d.hi[..2].fill(10 * SCALE);
        d
    }

    #[test]
    fn intersect_all_competing_planes_and_keep_every_improvement() {
        // The three affine functions x+y-6, 6-x and 6-y add to six.
        // Their maximum has the unique minimum two at (4,4).
        let mut work = Workspace {
            branches: vec![Branch {
                j: 0,
                rate: Form::default(),
                limits: 0,
                charges: 1,
            }],
            ends: vec![1],
            charges: vec![super::super::Term {
                line: line(0, 1, 1),
                id: 0,
                start: 0,
                len: 2,
            }],
            planes: vec![line(6, -1, 0), line(6, 0, -1)],
            ..Workspace::default()
        };

        let mut kinks = [Kink {
            threshold: 6,
            fraction: 0,
            higher: vec![],
        }];

        let mut seen = false;
        let bound = work.vertices(&kinks, &square(), 100, &|| false, |x, _| {
            seen |= x[..2] == [4., 4.];
            100
        });
        assert!(seen);
        assert_eq!(bound, Some(2));

        for fraction in [0, 1, ONE / 4, ONE / 2, ONE - 1, ONE] {
            kinks[0].fraction = fraction;

            for cut in 1..=16 {
                let mut d = square();
                let keep = work.contract(&kinks, &mut d, cut, 12);

                for x in 0i64..=10 {
                    for y in 0..=10 {
                        let g = x + y - 6;
                        let price = g.max(0).max(6 - x).max(6 - y);

                        if price * ONE - fraction * g < cut * ONE {
                            assert!(keep);
                            assert!((d.lo[0]..=d.hi[0]).contains(&(x * SCALE)));
                            assert!((d.lo[1]..=d.hi[1]).contains(&(y * SCALE)));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn extreme_allowances_do_not_wrap() {
        let mut d = square();
        let f = line(0, 1, -1);
        assert!(f.limit(&mut d, i128::MAX, true));
        assert!(f.limit(&mut d, i128::MIN, false));
        assert!(d == square());
        assert!(!f.limit(&mut d, i128::MIN, true));
        assert!(!f.limit(&mut d, i128::MAX, false));
    }

    #[test]
    fn the_union_preserves_every_improving_assignment() {
        // Alternatives require x<=2 or x>=8. Either side can win
        // depending on the price and the other demand y.
        let mut work = Workspace {
            linear: line(0, 1, 1),
            limits: vec![line(-2, 1, 0), line(8, -1, 0)],
            charges: [line(0, 1, 2), line(10, -1, 2)]
                .into_iter()
                .map(|line| super::super::Term {
                    line,
                    id: 0,
                    start: 0,
                    len: 0,
                })
                .collect(),
            branches: vec![
                Branch {
                    j: 0,
                    rate: line(10, 0, -1),
                    limits: 1,
                    charges: 1,
                },
                Branch {
                    j: 1,
                    rate: line(0, 0, 1),
                    limits: 2,
                    charges: 2,
                },
            ],
            ends: vec![2],
            ..Workspace::default()
        };

        for fraction in [0, 1, ONE / 2, ONE - 1, ONE] {
            let kinks = [Kink {
                threshold: 7,
                fraction,
                higher: vec![(2 * ONE, 12)],
            }];

            for cut in 1..=31 {
                let mut d = square();
                let keep = work.contract(&kinks, &mut d, cut, 12);

                for x in 0..=10 {
                    for y in 0..=10 {
                        let (load, rate) = if x <= 2 {
                            (x + 2 * y, 10 - y)
                        } else if x >= 8 {
                            (10 - x + 2 * y, y)
                        } else {
                            continue;
                        };

                        if x + y + rate + kinks[0].residual(load, load) < cut {
                            assert!(keep);

                            for (i, t) in [x, y].into_iter().enumerate() {
                                assert!((d.lo[i]..=d.hi[i]).contains(&(t * SCALE)));
                            }
                        }
                    }
                }
            }
        }

        // Increasing the first rate by ten makes its entire range
        // unaffordable, leaving only the second response.
        work.branches[0].rate.base = 20;
        let mut d = square();
        let kinks = [Kink {
            threshold: 7,
            fraction: 0,
            higher: vec![],
        }];
        assert!(work.contract(&kinks, &mut d, 10, 12));
        assert!(d.lo[0] >= 8 * SCALE && d.hi[1] <= 2 * SCALE);
    }
}
