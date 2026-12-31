//! Cardinality-constrained selections under weighted resource limits.
//!
//! Sort literals by increasing change in cost. For each suffix and
//! remaining count, compute the interval of partial activities that
//! could still satisfy each row. Reject a prefix if even one resource
//! cannot be completed, or if the cheapest completion is too costly.

use super::super::{binary, candidate, rounding, units};
use super::Problem;
use crate::Incumbent;

mod marginal;

const WIDTH: usize = 64;
const ROWS: usize = 128;
const INTERVALS: usize = 1 << 16;
const WORK: usize = 1 << 18;

// Eliminating private continuous variables can expose a small
// selection problem. Require a row containing exactly the binary
// choices, in any input order. The projector checks the pivots.
pub(in crate::pdlp::milp) fn capped(p: &Problem, ids: &[usize]) -> bool {
    (2..=WIDTH).contains(&ids.len())
        && p.num_rows() <= ROWS + 1
        && ids
            .iter()
            .all(|&j| p.var_bounds().lower()[j] == 0. && p.var_bounds().upper()[j] == 1.)
        && (0..p.num_rows()).any(|i| {
            let (cols, values) = p.constraints().row(i);
            cols.len() == ids.len()
                && values[0] != 0.
                && values.iter().all(|v| v.abs() == values[0].abs())
                && ids
                    .iter()
                    .all(|&id| cols.binary_search(&(id as u32)).is_ok())
        })
}

// A negative literal contributes -(1-z). Round out before
// restricting the signed sum to integers, then add the shift.
fn limits(unit: f64, lower: f64, upper: f64, negatives: u32, n: usize) -> Option<(usize, usize)> {
    let l = if lower.is_finite() {
        rounding::quotient(lower, unit).0.ceil()
    } else {
        lower
    };

    let h = if upper.is_finite() {
        rounding::quotient(upper, unit).1.floor()
    } else {
        upper
    };

    if l.is_nan() || h.is_nan() {
        return None;
    }

    let shift = f64::from(negatives);
    let low = (l + shift).max(0.);
    let high = (h + shift).min(n as f64);

    if high < low {
        return None;
    }

    Some((low as usize, high as usize))
}

// Turn negative coefficients into complemented literals. Prefer a fixed
// count (the smaller of the selected and omitted sets). Otherwise keep
// a range whose cost cannot fall when adding an item.
fn count(p: &Problem) -> Option<(usize, usize, usize, u64)> {
    let n = p.num_vars();
    let all = u64::MAX >> (WIDTH - n);
    let mut range = None;

    for i in 0..p.num_rows() {
        let (cols, values) = p.constraints().row(i);

        if cols.len() != n {
            continue;
        }

        let unit = values[0].abs();

        if unit == 0. || !values.iter().all(|v| v.abs() == unit) {
            continue;
        }

        let negative = cols
            .iter()
            .zip(values)
            .fold(0u64, |b, (&j, &v)| b | (u64::from(v < 0.) << j));

        let b = p.row_bounds();
        let Some((low, high)) = limits(unit, b.lower()[i], b.upper()[i], negative.count_ones(), n)
        else {
            continue;
        };

        if low == high && low > 0 && low < n {
            return Some(if low > n - low {
                (i, n - low, n - low, negative ^ all)
            } else {
                (i, low, low, negative)
            });
        }

        if range.is_none() {
            let rising = |bits: u64| {
                p.objective().iter().enumerate().all(|(j, &price)| {
                    let c = p.sense().sign() * price;

                    if bits & (1 << j) == 0 {
                        c >= 0.
                    } else {
                        c <= 0.
                    }
                })
            };

            if low > 0 && rising(negative) {
                range = Some((i, low, high, negative));
            } else if high < n && rising(negative ^ all) {
                range = Some((i, n - high, n - low, negative ^ all));
            }
        }
    }

    range
}

#[derive(Clone, Copy, Default)]
struct Interval {
    lo: i32,
    hi: i32,
}

struct Selection {
    n: usize,
    m: usize,
    columns: [usize; WIDTH],
    prefix: [i64; WIDTH + 1],
    weights: Vec<i32>,
    // With a fixed count the suffix depends on how many items
    // are still needed and how many columns we have skipped.
    required: usize,
    suffix: Vec<Interval>,
    activity: [i32; ROWS],
    best: i64,
    point: u64,
    work: usize,
}

impl Selection {
    fn offset(&self, left: usize, first: usize) -> usize {
        if left == 0 {
            return 0;
        }
        let skipped = first - (self.required - left);
        (1 + (left - 1) * (self.n + 1 - self.required) + skipped) * self.m
    }

    fn prepare(&mut self, stop: &impl Fn() -> bool) -> Option<()> {
        // The row interval after the final choice is independent
        // of position. Keep it once at the start of the table.
        for left in 1..self.required {
            if stop() {
                return None;
            }

            for j in (self.required - left..=self.n - left).rev() {
                let b = self.offset(left, j);
                let prev = self.offset(left - 1, j + 1);

                for i in 0..self.m {
                    let a = self.weights[j * self.m + i];
                    let take = self.suffix[prev + i];
                    let mut lo = take.lo - a;
                    let mut hi = take.hi - a;

                    // Skipping is possible until we have omitted n-k
                    // columns. That interval is in the next block.
                    if j < self.n - left {
                        let omit = self.suffix[b + self.m + i];
                        lo = lo.min(omit.lo);
                        hi = hi.max(omit.hi);
                    }
                    self.suffix[b + i] = Interval { lo, hi };
                }
            }
        }
        Some(())
    }

    // For a count range, bound the activity of any subset of the
    // suffix. This visits each prefix once for all allowable counts.
    // The last block holds the original limits for a completed prefix.
    fn any_count(&mut self) {
        let m = self.m;
        self.suffix.copy_within(0..m, self.n * m);

        for r in (0..self.n * m).rev() {
            let prev = self.suffix[r + m];
            let a = self.weights[r];
            self.suffix[r] = Interval {
                lo: prev.lo - a.max(0),
                hi: prev.hi - a.min(0),
            };
        }
    }

    fn visit<const RANGE: bool>(
        &mut self,
        first: usize,
        left: usize,
        allowed: usize,
        chosen: u64,
        cost: i64,
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        for j in first..=self.n - left {
            self.work = self.work.checked_sub(1)?;

            if self.work.is_multiple_of(64) && stop() {
                return None;
            }
            // Subsequent siblings have no cheaper consecutive block.
            if cost + self.prefix[j + left] - self.prefix[j] >= self.best {
                break;
            }
            let a = j * self.m;
            let b = if RANGE {
                if allowed == 1 {
                    self.n * self.m
                } else {
                    (j + 1) * self.m
                }
            } else {
                self.offset(left - 1, j + 1)
            };

            let fits = |offset: usize| {
                (0..self.m).all(|i| {
                    let s = self.activity[i] + self.weights[a + i];
                    let limit = self.suffix[offset + i];
                    limit.lo <= s && s <= limit.hi
                })
            };

            if !fits(b) {
                continue;
            }

            let next = cost + self.prefix[j + 1] - self.prefix[j];
            let mask = chosen ^ (1u64 << self.columns[j]);

            // A feasible prefix at this count beats all of its
            // supersets and all later choices of the last item.
            if left == 1 && (!RANGE || allowed == 1 || fits(self.n * self.m)) {
                self.best = next;
                self.point = mask;
                break;
            }
            for i in 0..self.m {
                self.activity[i] += self.weights[a + i];
            }
            self.visit::<RANGE>(j + 1, (left - 1).max(1), allowed - 1, mask, next, stop)?;

            for i in 0..self.m {
                self.activity[i] -= self.weights[a + i];
            }
        }
        Some(())
    }
}

pub(in crate::pdlp::milp) enum Outcome {
    Optimal(Incumbent),
    Infeasible,
}

pub(in crate::pdlp::milp) fn select(
    p: &Problem,
    ids: &[usize],
    limit: u64,
    tolerance: f64,
    stop: &impl Fn() -> bool,
) -> Option<Outcome> {
    let n = p.num_vars();

    if ids.len() != n {
        return marginal::solve(p, ids, limit, tolerance, stop).map(Outcome::Optimal);
    }
    solve(p, ids, limit, stop)
}

fn solve(p: &Problem, ids: &[usize], limit: u64, stop: &impl Fn() -> bool) -> Option<Outcome> {
    let n = p.num_vars();

    let m = p.num_rows().checked_sub(1)?;

    if !(2..=WIDTH).contains(&n) || !(1..=ROWS).contains(&m) {
        return None;
    }

    let (choice, k, maximum, negative) = count(p)?;
    // A selected prefix needs at least k visits. Respect short
    // iteration limits even though the search uses no LP iterations.
    // Pure feasibility models have no price ordering to exploit.
    let work = limit.min(WORK as u64) as usize;

    if work < k || p.objective().iter().all(|&v| v == 0.) {
        return None;
    }
    let blocks = if k == maximum {
        1 + (k - 1) * (n + 1 - k)
    } else {
        n + 1
    };

    let size = blocks * m;

    // Keep at most half a MiB of intervals. A stopped or incomplete
    // search leaves the full problem to the ordinary solver.
    if size > INTERVALS || !binary(p, ids) || stop() {
        return None;
    }

    let complemented = |j: usize| negative & (1u64 << j) != 0;
    let sign = p.sense().sign();
    let unit = units::divisor(p.objective(), 0., 0.);
    // At most 64 items, each with a price of magnitude at most 2^40.
    // The corner and all prefix differences fit exactly as integers.
    let mut price = [0i64; WIDTH];
    let mut base = 0;
    let mut columns = [0; WIDTH];

    for (j, &v) in p.objective().iter().enumerate() {
        let c = units::quotient(sign * v, unit)?;

        if c.fract() != 0. || c.abs() > (1u64 << 40) as f64 {
            return None;
        }
        price[j] = c as i64;

        if complemented(j) {
            base += price[j];
            price[j] = -price[j];
        }
        columns[j] = j;
    }

    columns[..n].sort_unstable_by_key(|&j| (price[j], j));
    let mut position = [0; WIDTH];
    let mut prefix = [0; WIDTH + 1];

    for (i, &j) in columns[..n].iter().enumerate() {
        prefix[i + 1] = prefix[i] + price[j];
        position[j] = i;
    }

    let mut weights = vec![0; n * m];

    let mut suffix = vec![Interval::default(); size];

    for (r, i) in (0..p.num_rows()).filter(|&i| i != choice).enumerate() {
        let (cols, values) = p.constraints().row(i);
        let b = p.row_bounds();
        let (lo, hi) = (b.lower()[i], b.upper()[i]);
        let scale = units::divisor(values, lo, hi);
        let mut shift = 0;

        for (&j, &a) in cols.iter().zip(values) {
            let j = j as usize;
            let x = units::quotient(a, scale)?;

            if x.fract() != 0. || x.abs() > (1 << 20) as f64 {
                return None;
            }
            let mut w = x as i32;

            if complemented(j) {
                shift += w;
                w = -w;
            }
            weights[position[j] * m + r] = w;
        }

        // Every attainable integer sum is exactly representable and
        // has magnitude at most 2^26. Monotone division cannot round
        // an endpoint past such a sum. Clamping beyond that range
        // leaves room for both translations.
        let limit = (1 << 27) as f64;
        suffix[r] = Interval {
            lo: (lo / scale).ceil().clamp(-limit, limit) as i32 - shift,
            hi: (hi / scale).floor().clamp(-limit, limit) as i32 - shift,
        };
    }

    let mut search = Selection {
        n,
        m,
        columns,
        prefix,
        weights,
        required: k,
        suffix,
        activity: [0; ROWS],
        best: i64::MAX,
        point: 0,
        work,
    };

    if k == maximum {
        search.prepare(stop)?;
        search.visit::<false>(0, k, k, negative, 0, stop)?;
    } else {
        search.any_count();
        search.visit::<true>(0, k, maximum, negative, 0, stop)?;
    }

    if stop() {
        return None;
    }

    // Budget exhaustion or cancellation exits through ? above. Until
    // we find a point, no prefix can be excluded by price. The row
    // intervals contain every completion, so an exhausted search with
    // no leaf proves the feasible set is empty.
    if search.best == i64::MAX {
        return Some(Outcome::Infeasible);
    }
    let (l, h) = rounding::product(sign * unit, (base + search.best) as f64);

    if l != h {
        return None;
    }
    let (l, h) = rounding::sum(p.offset(), l);

    if l != h {
        return None;
    }

    let x = (0..n)
        .map(|j| f64::from(search.point & (1u64 << j) != 0))
        .collect();

    candidate(p, x, ids, 0.)
        .filter(|point| point.objective == l)
        .map(Outcome::Optimal)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn stored_intervals_match_every_reachable_suffix() {
        for n in 2..=10 {
            for k in 1..=n / 2 {
                let weights: Vec<_> = (0..n).map(|j| (j as i32 * 7) % 11 - 5).collect();
                let mut s = Selection {
                    n,
                    m: 1,
                    required: k,
                    weights,
                    columns: [0; WIDTH],
                    prefix: [0; WIDTH + 1],
                    suffix: vec![Interval::default(); 1 + (k - 1) * (n + 1 - k)],
                    activity: [0; ROWS],
                    best: i64::MAX,
                    point: 0,
                    work: 0,
                };
                s.suffix[0] = Interval { lo: -2, hi: 3 };
                s.prepare(&|| false).unwrap();

                for left in 0..k {
                    for j in k - left..=n - left {
                        let sums = (0..1usize << (n - j))
                            .filter(|bits| bits.count_ones() as usize == left)
                            .map(|bits| {
                                s.weights[j..]
                                    .iter()
                                    .enumerate()
                                    .filter(|(i, _)| bits & (1 << i) != 0)
                                    .map(|(_, a)| *a)
                                    .sum::<i32>()
                            });

                        let got = s.suffix[s.offset(left, j)];
                        assert_eq!(got.lo, -2 - sums.clone().max().unwrap());
                        assert_eq!(got.hi, 3 - sums.min().unwrap());
                    }
                }
            }
        }
    }

    #[test]
    fn suffix_bounds_match_all_signed_selections() {
        let n = 8;
        let ids = (0..n).rev().collect::<Vec<_>>();
        let mut state = 7891u32;
        let mut value = || {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            f64::from((state >> 16) % 15) - 7.
        };

        for mask in 0u32..256 {
            let k = 1 + mask % 7;
            let mut rows = Vec::new();

            for j in 0..n {
                rows.push((0, j, if mask & (1 << j) == 0 { 1.5 } else { -1.5 }));

                for i in 1..4 {
                    rows.push((i, j, value() / 4.));
                }
            }

            let cost = (0..n).map(|_| value() * 0.5).collect();
            let build = if mask & 1 == 0 {
                Problem::maximize
            } else {
                Problem::minimize
            };

            let rhs = 1.5 * (f64::from(k) - f64::from(mask.count_ones()));
            let p = build(
                cost,
                Csr::from_triplets(4, n, rows).unwrap(),
                Bounds::new(
                    vec![rhs, -2., f64::NEG_INFINITY, -1.3],
                    vec![rhs, 1., 2., 3.1],
                )
                .unwrap(),
                Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
            )
            .unwrap()
            .with_offset(-2.25)
            .unwrap();
            let sign = p.sense().sign();
            let expected = (0u32..256)
                .filter(|x| (x ^ mask).count_ones() == k)
                .filter_map(|x| {
                    let point = (0..n)
                        .map(|j| f64::from(x & (1 << j) != 0))
                        .collect::<Vec<_>>();

                    let b = p.row_bounds();
                    (1..4)
                        .all(|i| {
                            let v = p.constraints().row_dot(i, &point);
                            b.lower()[i] <= v && v <= b.upper()[i]
                        })
                        .then(|| sign * p.objective_value(&point))
                })
                .min_by(f64::total_cmp);

            let found = match solve(&p, &ids, u64::MAX, &|| false).unwrap() {
                Outcome::Optimal(v) => Some(sign * v.objective),
                Outcome::Infeasible => None,
            };
            assert_eq!(found, expected, "mask {mask}");
        }
    }

    #[test]
    fn signed_ranges_match_exhaustive_weighted_covers() {
        let n = 8;
        let ids = (0..n).rev().collect::<Vec<_>>();
        let mut outcomes = [0; 2];

        for mask in 0u32..256 {
            let neg = |j: usize| if mask & (1 << j) == 0 { 1. } else { -1. };
            let sign = if mask & 1 == 0 { 1. } else { -1. };
            let dir = if mask & 2 == 0 { 1. } else { -1. };
            let k = 1 + mask % 4;
            let cap = k + 2;
            let shift = f64::from(mask.count_ones());
            let lower = (f64::from(k) - shift - 0.25) * dir;
            let upper = (f64::from(cap) - shift + 0.5) * dir;
            let build = if sign > 0. {
                Problem::minimize
            } else {
                Problem::maximize
            };

            let p = build(
                (0..n)
                    .map(|j| sign * neg(j) * ((3 * j + mask as usize) % 7) as f64)
                    .collect(),
                Csr::from_triplets(
                    3,
                    n,
                    (0..n).flat_map(|j| {
                        [
                            (0, j, neg(j) * dir),
                            (1, j, (j % 4) as f64 - 1.),
                            (2, j, 2. - (j % 5) as f64),
                        ]
                    }),
                )
                .unwrap(),
                Bounds::new(
                    vec![lower.min(upper), f64::from(mask % 7), -1.],
                    vec![lower.max(upper), 6., 0.],
                )
                .unwrap(),
                Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
            )
            .unwrap()
            .with_offset(-3.25)
            .unwrap();

            let expected = (0u32..256)
                .filter(|x| (k..=cap).contains(&(x ^ mask).count_ones()))
                .filter_map(|x| {
                    let point = (0..n)
                        .map(|j| f64::from(x & (1 << j) != 0))
                        .collect::<Vec<_>>();

                    let b = p.row_bounds();
                    (1..3)
                        .all(|i| {
                            let v = p.constraints().row_dot(i, &point);
                            b.lower()[i] <= v && v <= b.upper()[i]
                        })
                        .then(|| sign * p.objective_value(&point))
                })
                .min_by(f64::total_cmp);

            let found = match solve(&p, &ids, u64::MAX, &|| false).unwrap() {
                Outcome::Optimal(v) => Some(sign * v.objective),
                Outcome::Infeasible => None,
            };
            outcomes[usize::from(found.is_some())] += 1;
            assert_eq!(found, expected, "mask {mask}");
        }
        assert!(outcomes.iter().all(|&n| n > 0));
    }

    #[test]
    fn more_items_can_cost_less_and_require_extra_work() {
        // A single item covers both rows at cost ten. The two
        // specialists together cover them for three.
        for direction in [-1., 1.] {
            let rhs = direction;
            let p = Problem::minimize(
                vec![1., 2., 10.],
                Csr::from_triplets(
                    3,
                    3,
                    [
                        (0, 0, direction),
                        (0, 1, direction),
                        (0, 2, direction),
                        (1, 0, 1.),
                        (1, 2, 1.),
                        (2, 1, 1.),
                        (2, 2, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![
                        if direction > 0. {
                            rhs
                        } else {
                            f64::NEG_INFINITY
                        },
                        1.,
                        1.,
                    ],
                    vec![if direction < 0. { rhs } else { f64::INFINITY }, 1., 1.],
                )
                .unwrap(),
                Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
            )
            .unwrap();

            let ids = [2, 0, 1];
            assert!(solve(&p, &ids, 3, &|| false).is_none());
            assert!(solve(&p, &ids, u64::MAX, &|| true).is_none());
            let Some(Outcome::Optimal(point)) = solve(&p, &ids, u64::MAX, &|| false) else {
                panic!("expected an optimal choice");
            };
            assert_eq!(point.objective, 3.);
        }
    }

    #[test]
    fn only_a_finished_search_can_exclude_all_choices() {
        let p = Problem::minimize(
            vec![1., 2., 3., 4.],
            Csr::from_triplets(3, 4, (0..4).flat_map(|j| [(0, j, 1.), (1 + j / 2, j, 1.)]))
                .unwrap(),
            Bounds::new(vec![3., 0., 0.], vec![3.25, 1., 1.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2, 3];
        assert!(solve(&p, &ids, 3, &|| false).is_none());
        assert!(solve(&p, &ids, 4, &|| true).is_none());
        assert!(matches!(
            solve(&p, &ids, 4, &|| false),
            Some(Outcome::Infeasible)
        ));
    }

    #[test]
    fn one_suffix_layer_covers_the_full_range_through_bit_63() {
        let ids = (0..WIDTH).collect::<Vec<_>>();
        let count = (0..WIDTH).map(|j| (0, j, 1.));
        let required = (0..ROWS).map(|i| (1 + i, i % WIDTH, 1.));
        let mut lower = vec![1.; ROWS + 1];
        lower[0] = (WIDTH - 1) as f64;
        let p = Problem::minimize(
            (1..=WIDTH).map(|v| v as f64).collect(),
            Csr::from_triplets(ROWS + 1, WIDTH, count.chain(required)).unwrap(),
            Bounds::new(lower, vec![f64::INFINITY; ROWS + 1]).unwrap(),
            Bounds::new(vec![0.; WIDTH], vec![1.; WIDTH]).unwrap(),
        )
        .unwrap();
        assert!(solve(&p, &ids, WIDTH as u64 - 1, &|| false).is_none());
        let Some(Outcome::Optimal(point)) = solve(&p, &ids, u64::MAX, &|| false) else {
            panic!("expected every item");
        };
        assert_eq!(point.objective, 2080.);
        assert_eq!(point.x, vec![1.; WIDTH]);
    }

    #[test]
    fn count_limits_and_cancellation_include_bit_63() {
        let ids = (0..64).collect::<Vec<_>>();
        let p = Problem::maximize(
            ids.iter().map(|&j| j as f64).collect(),
            Csr::from_triplets(
                2,
                64,
                (0..64)
                    .map(|j| (0, j, 2.))
                    .chain([(1, 62, -4.), (1, 63, 2.)]),
            )
            .unwrap(),
            Bounds::new(vec![3.9, -2.], vec![4.1, 2.]).unwrap(),
            Bounds::new(vec![0.; 64], vec![1.; 64]).unwrap(),
        )
        .unwrap();

        let Some(Outcome::Optimal(point)) = solve(&p, &ids, u64::MAX, &|| false) else {
            panic!("expected an optimal choice");
        };
        assert_eq!(point.objective, 125.);
        assert!(solve(&p, &ids, u64::MAX, &|| true).is_none());

        for budget in 0..=2 {
            assert!(solve(&p, &ids, budget, &|| false).is_none());
        }

        let mut duplicate = ids.clone();
        duplicate[0] = 1;
        assert!(solve(&p, &duplicate, u64::MAX, &|| false).is_none());
    }
}
