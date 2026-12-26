//! Price overlapping count constraints. Once the number of selected
//! members of the intersection is fixed, each remaining group can
//! choose an independent prefix of its cheapest switches.

use super::Budget;

#[derive(Default)]
struct Group {
    changes: Vec<(f64, u128)>,
    negative: usize,
}

impl Group {
    fn prepare(&mut self) {
        self.changes.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        self.negative = self.changes.partition_point(|v| v.0 < 0.);
        let mut cost = 0.;
        let mut mask = 0;

        for term in &mut self.changes {
            cost = (cost + term.0).next_down();
            mask |= term.1;
            *term = (cost, mask);
        }
    }

    fn price(&self, minimum: usize, maximum: usize) -> Option<(f64, u128)> {
        let maximum = maximum.min(self.changes.len());

        if minimum > maximum {
            return None;
        }
        let count = self.negative.clamp(minimum, maximum);
        Some(if count == 0 {
            (0., 0)
        } else {
            self.changes[count - 1]
        })
    }
}

pub(super) struct Counts {
    group: Vec<usize>,
    choices: [Group; 4],
    lower: [usize; 2],
    upper: [usize; 2],
}

impl Counts {
    pub(super) fn read(rows: &Budget) -> Option<Self> {
        let n = rows.columns.len();
        let mut group = vec![0; n];
        let mut lower = [0; 2];
        let mut upper = [n; 2];

        for i in 0..2 {
            let mut sign = None;

            for (g, w) in group.iter_mut().zip(&rows.columns) {
                if w[i] != 0. {
                    if w[i].abs() != 1. || sign.replace(w[i]).is_some_and(|s| s != w[i]) {
                        return None;
                    }

                    *g |= 1 << i;
                }
            }

            if sign == Some(-1.) {
                lower[i] = (-rows.upper[i]).ceil() as usize;
            } else {
                upper[i] = rows.upper[i].floor() as usize;
            }
        }

        Some(Self {
            group,
            choices: Default::default(),
            lower,
            upper,
        })
    }

    pub(super) fn minimize(&mut self, cost: &[[f64; 2]]) -> (f64, u128) {
        for g in &mut self.choices {
            g.changes.clear();
        }

        let mut base = 0.;

        for (i, (&[off, on], &g)) in cost.iter().zip(&self.group).enumerate() {
            base = (base + off).next_down();
            self.choices[g]
                .changes
                .push(((on - off).next_down(), 1u128 << i));
        }
        for g in &mut self.choices {
            g.prepare();
        }

        let [free, first, second, both] = &self.choices;
        let (cost, mask) = free.price(0, free.negative).unwrap();
        base = (base + cost).next_down();
        let mut best = (f64::INFINITY, 0);
        let last = both.changes.len().min(self.upper[0]).min(self.upper[1]);

        for shared in 0..=last {
            let Some((a, x)) =
                first.price(self.lower[0].saturating_sub(shared), self.upper[0] - shared)
            else {
                continue;
            };

            let Some((b, y)) =
                second.price(self.lower[1].saturating_sub(shared), self.upper[1] - shared)
            else {
                continue;
            };

            let (c, z) = both.price(shared, shared).unwrap();
            let total = [a, b, c].into_iter().fold(base, |p, q| (p + q).next_down());

            if total < best.0 {
                best = (total, mask | x | y | z);
            }
        }

        best
    }
}

#[cfg(test)]
mod tests {
    use super::{Budget, Counts};

    #[test]
    fn intersection_counts_match_all_four_pairs_of_quota_directions() {
        let terms = [
            [-2., -3.],
            [0., -2.],
            [3., -4.],
            [5., 6.],
            [1., 2.],
            [4., 0.],
            [8., 8.],
            [-5., -7.],
        ];

        for signs in [[1., 1.], [-1., 1.], [1., -1.], [-1., -1.]] {
            let columns: Vec<_> = (0..terms.len())
                .map(|i| {
                    [
                        if i & 1 != 0 { signs[0] } else { 0. },
                        if i & 2 != 0 { signs[1] } else { 0. },
                    ]
                })
                .collect();

            for a in 0..5 {
                for b in 0..5 {
                    let budget = Budget {
                        columns: columns.clone(),
                        upper: [
                            signs[0] * f64::from(a) + 0.25,
                            signs[1] * f64::from(b) + 0.25,
                        ],
                    };
                    let mut counts = Counts::read(&budget).unwrap();

                    for costs in [terms, terms.map(|[a, b]| [b, a])] {
                        let (bound, mask) = counts.minimize(&costs);
                        let cost = |bits: u128| {
                            let mut slack = budget.upper;
                            let mut value = 0.;

                            for (i, pair) in costs.iter().enumerate() {
                                let on = bits & (1 << i) != 0;

                                if on {
                                    for (v, w) in slack.iter_mut().zip(columns[i]) {
                                        *v -= w;
                                    }
                                }
                                value += pair[usize::from(on)];
                            }

                            if slack[0].min(slack[1]) < 0. {
                                f64::INFINITY
                            } else {
                                value
                            }
                        };
                        let optimum = (0..256).map(cost).fold(f64::INFINITY, f64::min);
                        assert_eq!(cost(mask), optimum);
                        assert!(bound <= optimum);

                        if optimum.is_finite() {
                            assert!(optimum - bound < 1e-10);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn only_constant_sign_unit_weights_are_counted() {
        for weight in [-1., 1_f64.next_up(), 1_f64.next_down()] {
            let budget = Budget {
                columns: vec![[1., 0.], [weight, 0.]],
                upper: [1., 0.],
            };
            assert!(Counts::read(&budget).is_none());
        }
    }
}
