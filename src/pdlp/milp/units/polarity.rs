//! Some formulations use a bit to mark an unused option. Recover
//! common choice, capacity and cost conventions before recognizing
//! structure. The suggestions only choose coordinates. Every accepted
//! substitution must preserve the linear model exactly.

use super::reduce::{consecutive, shifted};
use super::{Bounds, Problem, flip};

#[derive(Default, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Signal {
    #[default]
    Unknown,
    Monotone,
    Load,
    Price,
    Clause,
    Implication,
    Capacity,
    Activation,
    Gate,
    Assignment,
    Objective,
}

#[derive(Clone, Copy)]
struct Vote {
    // New integral lower bound, or u8::MAX for the original domain.
    // Switches start at zero. An opening inventory sale can retain
    // a compulsory amount up to the reader's limit of 127.
    base: u8,
    level: Signal,
    direction: Option<bool>,
}

impl Default for Vote {
    fn default() -> Self {
        Self {
            base: u8::MAX,
            level: Signal::Unknown,
            direction: None,
        }
    }
}

impl Vote {
    fn anchored(self) -> bool {
        self.base != u8::MAX
    }

    fn translated(self, lower: f64) -> bool {
        self.anchored() && lower != f64::from(self.base)
    }

    fn record(&mut self, level: Signal, reverse: bool) {
        if level > self.level {
            self.level = level;
            self.direction = Some(reverse);
        } else if level == self.level && self.direction != Some(reverse) {
            self.direction = None;
        }
    }

    fn reverse(self) -> bool {
        self.direction == Some(true)
    }
}

pub(super) struct Change<'a> {
    pub(super) problem: Problem,
    source: &'a Bounds,
    votes: Vec<Vote>,
}

impl Change<'_> {
    pub(super) fn expand(&self, x: &mut [f64]) {
        for (j, (v, choice)) in x.iter_mut().zip(&self.votes).enumerate() {
            if choice.reverse() {
                *v = if choice.anchored() {
                    self.source.upper()[j] - *v
                } else {
                    -*v
                };
            } else if choice.anchored() {
                *v += self.source.lower()[j] - f64::from(choice.base);
            }
        }
    }
}

// A network balance with just one incoming or outgoing arc also
// admits a one-of-many representation. A two-equation column in
// such a network belongs to two conservation laws, while a third
// occurrence can identify the actual service assignment.
fn mixed_degrees(p: &Problem, votes: &[Vote], degree: &mut [u8]) -> bool {
    if p.num_rows() < 3
        || p.num_vars() > degree.len()
        || p.num_rows() > 8192
        || p.constraints().nnz() > 1_000_000
    {
        return false;
    }
    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        if rows.lower()[i] != rows.upper()[i] {
            continue;
        }
        let (cols, a) = p.constraints().row(i);

        if cols.len() <= 1 || !cols.iter().all(|&j| votes[j as usize].anchored()) {
            continue;
        }

        if a[0] == 0. || !a.iter().all(|v| v.abs() == a[0].abs()) {
            return false;
        }

        for &j in cols {
            let d = &mut degree[j as usize];
            *d += 1;

            if *d > 3 {
                return false;
            }
        }
    }
    let used = &degree[..p.num_vars()];
    !used.contains(&1) && used.contains(&2) && used.contains(&3)
}

// Reversing the price of an arc can give it a misleading orientation.
// If the assigned arcs in a one-sided row have a common direction,
// try that same direction for the other arcs in the row. Intersect
// the evidence across rows. The model reader checks all balances.
fn orient_arcs(
    p: &Problem,
    votes: &mut [Vote],
    degree: &mut [u8],
    stop: &dyn Fn() -> bool,
) -> Option<()> {
    const FORWARD: u8 = 1 << 2;
    const REVERSE: u8 = 1 << 3;
    let b = p.row_bounds();

    for i in 0..p.num_rows() {
        if i.is_multiple_of(256) && stop() {
            return None;
        }
        if b.lower()[i].is_finite() == b.upper()[i].is_finite() {
            continue;
        }
        let (cols, a) = p.constraints().row(i);
        let mut signs = cols.iter().zip(a).filter_map(|(&j, &v)| {
            let j = j as usize;

            if degree[j] == 3 && votes[j].level >= Signal::Assignment {
                votes[j].direction.map(|reverse| (v < 0.) != reverse)
            } else {
                None
            }
        });
        let Some(direction) = signs.next() else {
            continue;
        };

        if signs.any(|s| s != direction) {
            continue;
        }

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            // The low two bits hold the degree. Collect both possible
            // directions before changing any choice. A conflicting pair
            // of inequalities must leave independent evidence intact.
            if degree[j] & 3 == 2 {
                degree[j] |= if (v < 0.) != direction {
                    REVERSE
                } else {
                    FORWARD
                };
            }
        }
    }

    for (vote, &d) in votes.iter_mut().zip(degree.iter()) {
        match d & (FORWARD | REVERSE) {
            FORWARD => vote.record(Signal::Assignment, false),
            REVERSE => vote.record(Signal::Assignment, true),
            _ => {}
        }
    }
    Some(())
}

fn advise(p: &Problem, ids: &[usize], stop: &dyn Fn() -> bool) -> Option<Vec<Vote>> {
    let vars = p.var_bounds();
    let bit = |j| consecutive(vars.lower()[j], vars.upper()[j]);

    let c = p.objective();
    let total = super::reduce::total_column(p);
    let reverse_free = |j: usize| {
        c[j] * p.sense().sign() < 0.
            && Some(j) != total
            && vars.lower()[j] == f64::NEG_INFINITY
            && vars.upper()[j] == f64::INFINITY
    };

    if let Some(signs) = super::super::renewal::orientations(p, ids, stop) {
        let votes: Vec<_> = signs
            .map(|sign| Vote {
                base: sign.map_or(u8::MAX, |(_, base)| base),
                direction: sign.map(|(reverse, _)| reverse),
                ..Vote::default()
            })
            .collect();

        return ids
            .iter()
            .any(|&j| votes[j].reverse() || votes[j].translated(vars.lower()[j]))
            .then_some(votes);
    }

    if !ids.iter().any(|&j| bit(j)) && !(0..c.len()).any(reverse_free) {
        return None;
    }

    // A free response or cost column can be represented by its
    // negative. Prefer a positive marginal cost in minimization units.
    // Negation needs no constant shift. Keep a single explicit total
    // in its original units until its defining row has been projected.
    let mut votes = vec![Vote::default(); p.num_vars()];

    for (j, vote) in votes.iter_mut().enumerate() {
        if reverse_free(j) {
            vote.record(Signal::Price, true);
        }
    }

    let base = ids
        .iter()
        .filter(|&&j| bit(j))
        .fold(p.offset(), |v, &j| v + c[j] * vars.lower()[j]);

    let mut shift = base;

    for &j in ids {
        if bit(j) {
            votes[j].base = 0;

            if c[j].is_sign_negative() != base.is_sign_negative() {
                shift += c[j];
            }
        }
    }

    // Give direct prices priority when reorienting them removes the
    // offset. If a smaller fixed charge remains, use them as a fallback
    // for switches without other evidence.
    if shift.abs() < base.abs() {
        let signal = if shift == 0. {
            Signal::Objective
        } else {
            Signal::Price
        };

        for &j in ids {
            if votes[j].anchored() && c[j] != 0. {
                votes[j].record(signal, c[j].is_sign_negative() != base.is_sign_negative());
            }
        }
    }

    let bounds = p.row_bounds();
    let mut degree = [0; 4096];
    let flow = mixed_degrees(p, &votes, &mut degree);

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, a) = p.constraints().row(i);
        let mut min = 0.;
        let mut max = 0.;
        let mut count = 0;
        let mut uniform = true;
        let (lo, hi) = (bounds.lower()[i], bounds.upper()[i]);

        for (&j, &v) in cols.iter().zip(a) {
            let vote = &mut votes[j as usize];

            if vote.anchored() {
                // A zero-price bit that always relaxes the same side
                // can start at its favorable endpoint. A second side
                // or an opposite occurrence cancels this weak signal.
                if vote.level <= Signal::Monotone && c[j as usize] == 0. {
                    if hi.is_finite() {
                        vote.record(Signal::Monotone, v < 0.);
                    }
                    if lo.is_finite() {
                        vote.record(Signal::Monotone, v > 0.);
                    }
                }

                count += 1;
                let start = v * vars.lower()[j as usize];
                min += start + v.min(0.);
                max += start + v.max(0.);
                uniform &= v.abs() == a[0].abs();
            }
        }
        if count == 0 || min == max {
            continue;
        }

        let eq = lo == hi;

        if !eq && lo.is_finite() && hi.is_finite() {
            continue;
        }
        let side = if hi.is_finite() { hi } else { lo };

        // A two-way assignment equality is symmetric. A priced upper
        // envelope can still identify the positive load direction of
        // each option. More specific choice and switch votes prevail.
        if !eq
            && count + 1 == cols.len()
            && let Some(k) = cols.iter().position(|&j| !votes[j as usize].anchored())
        {
            let price = c[cols[k] as usize] * p.sense().sign();
            let upper = hi.is_finite();

            // The bound 0 <= z <= M*b identifies which endpoint
            // switches a quantity off. The companion x-z <= M*(1-b)
            // also has a zero residual at one endpoint but couples two
            // quantities and gives the opposite capacity suggestion.
            if count == 1
                && vars.lower()[cols[k] as usize] == 0.
                && (a[k] > 0.) == upper
                && side == if upper { max } else { min }
            {
                let j = 1 - k;
                votes[cols[j] as usize].record(Signal::Gate, (a[j] > 0.) == upper);
            }
            let increases = if upper { a[k] < 0. } else { a[k] > 0. };

            if price != 0. && (price > 0.) == increases {
                for (&j, &v) in cols.iter().zip(a) {
                    let j = j as usize;

                    if votes[j].anchored() && c[j] == 0. {
                        votes[j].record(Signal::Load, (v < 0.) == upper);
                    }
                }
            }
        }

        let mut gate = None;
        let (level, negate) = if count == cols.len() && count >= 2 && uniform {
            // A sum of literals may encode an exact choice, an at-most-one
            // constraint or a cover. For two equal alternatives a partition
            // gives no information about their common sign.
            if eq && flow && cols.iter().any(|&j| degree[j as usize] == 2) {
                continue;
            }

            let low = side - min == a[0].abs();
            let high = max - side == a[0].abs();

            if !(low || high) || (low && high && eq) {
                continue;
            }
            let negative = if low && high { !hi.is_finite() } else { high };
            (
                if eq {
                    Signal::Assignment
                } else {
                    Signal::Clause
                },
                negative,
            )
        } else if eq
            && count + 1 == cols.len()
            && let Some(j) = total
            && let Ok(k) = cols.binary_search(&(j as u32))
        {
            // A switch can occur only in a free price definition.
            // Suggest the same sign as for direct marginal costs.
            (Signal::Price, (a[k] > 0.) == (c[j] * p.sense().sign() > 0.))
        } else if count < cols.len() && (side == min || side == max) {
            // In a capacity link the inactive configuration often
            // leaves a homogeneous row in the other variables.
            (Signal::Capacity, side == max)
        } else if !eq && count >= 2 {
            // In a link sum(a*x) <= M*y with positive charges, the
            // distance to the minimum binary activity stays M under
            // arbitrary bit reversals. Look for a unique largest bit
            // of that magnitude and orient it opposite the charges.
            let upper = hi.is_finite();
            let limit = if upper { side - min } else { max - side };
            let mut large = cols
                .iter()
                .zip(a)
                .filter(|&(&j, w)| votes[j as usize].anchored() && w.abs() >= limit);
            let Some((&j, &w)) = large.next() else {
                continue;
            };

            if w.abs() != limit || large.next().is_some() {
                continue;
            }

            gate = Some(j);

            (Signal::Activation, !upper)
        } else {
            continue;
        };

        for (&j, &v) in cols.iter().zip(a) {
            let vote = &mut votes[j as usize];

            if vote.anchored() {
                let negative = if gate == Some(j) { !negate } else { negate };
                vote.record(level, (v < 0.) != negative);
            }
        }
    }

    // A selector often appears in both an implication and a packing
    // constraint. When these disagree about its orientation, use the
    // value forced by activating a switch with independent evidence.
    if votes
        .iter()
        .any(|v| v.level == Signal::Clause && v.direction.is_none())
    {
        for i in 0..p.num_rows() {
            if i.is_multiple_of(256) && stop() {
                return None;
            }
            let (cols, a) = p.constraints().row(i);
            let &[j, k] = cols else { continue };
            let (j, k) = (j as usize, k as usize);

            if !votes[j].anchored()
                || !votes[k].anchored()
                || a[0].abs() != a[1].abs()
                || a[0] == 0.
            {
                continue;
            }

            let (lo, hi) = (bounds.lower()[i], bounds.upper()[i]);
            let lower = lo.is_finite();

            if lower == hi.is_finite()
                || (if lower { lo } else { hi })
                    != a[0] * vars.lower()[j]
                        + a[1] * vars.lower()[k]
                        + a[0].min(0.)
                        + a[1].min(0.)
                        + a[0].abs()
            {
                continue;
            }

            let forbidden = |v: f64| (v < 0.) == lower;

            for (s, t, b, c) in [(j, k, a[0], a[1]), (k, j, a[1], a[0])] {
                let source = votes[s];
                let target = &mut votes[t];

                if source.level >= Signal::Capacity
                    && source.direction == Some(!forbidden(b))
                    && (target.level == Signal::Implication
                        || (target.level == Signal::Clause && target.direction.is_none()))
                {
                    target.record(Signal::Implication, forbidden(c));
                }
            }
        }
    }

    if flow {
        orient_arcs(p, &mut votes, &mut degree, stop)?;
    }

    votes.iter().any(|v| v.reverse()).then_some(votes)
}

pub(super) fn restore<'a>(
    p: &'a Problem,
    ids: &[usize],
    stop: &dyn Fn() -> bool,
) -> Option<Change<'a>> {
    let votes = advise(p, ids, stop)?;
    let prices = p.objective();
    let changed = (0..prices.len()).filter(|&j| votes[j].reverse() && prices[j] != 0.);

    // A standalone translation may round a price or a budget even
    // when the combined translation and reversal are exact. Apply
    // the selected endpoint in one dot product.
    let vars = p.var_bounds();
    let term = |j: usize, x: f64| {
        let v = &votes[j];

        if !v.anchored() || x == 0. {
            return None;
        }
        let anchor = if v.reverse() {
            vars.upper()[j]
        } else {
            vars.lower()[j] - f64::from(v.base)
        };
        (anchor != 0.).then_some([anchor, x])
    };

    let offset = shifted(p.offset(), ids.iter().filter_map(|&j| term(j, -prices[j])))?;

    let mut matrix = p.constraints().clone();
    let mut lo = p.row_bounds().lower().to_vec();
    let mut hi = p.row_bounds().upper().to_vec();

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, a) = matrix.row_mut(i);
        let moved = cols
            .iter()
            .zip(a.iter())
            .filter_map(|(&j, &v)| term(j as usize, v));
        lo[i] = shifted(lo[i], moved.clone())?;
        hi[i] = shifted(hi[i], moved)?;

        for (&j, v) in cols.iter().zip(a.iter_mut()) {
            if votes[j as usize].reverse() {
                *v = -*v;
            }
        }

        if flip(a, lo[i], hi[i]) {
            (lo[i], hi[i]) = (-hi[i], -lo[i]);

            for v in a {
                *v = -*v;
            }
        }
    }
    let mut problem = p
        .with_linear_rows(matrix, Bounds::new(lo, hi).ok()?)?
        .with_offset(offset)
        .ok()?;

    let mut changed = changed.peekable();

    if changed.peek().is_some() {
        let mut cost = prices.to_vec();

        for j in changed {
            cost[j] = -cost[j];
        }
        problem.set_objective(cost).ok()?;
    }

    if ids.iter().any(|&j| votes[j].translated(vars.lower()[j])) {
        let mut lo = vars.lower().to_vec();
        let mut hi = vars.upper().to_vec();

        for &j in ids {
            if votes[j].anchored() {
                let base = f64::from(votes[j].base);
                hi[j] -= lo[j] - base;
                lo[j] = base;
            }
        }
        problem.set_var_bounds(Bounds::new(lo, hi).ok()?).ok()?;
    }

    Some(Change {
        problem,
        votes,
        source: vars,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    #[test]
    fn zero_price_switch_needs_full_agreement_to_prefer_one_endpoint() {
        // Both inequalities can be relaxed by x0 = 1. The two sides
        // disagree on x1 and changing x2 has a nonzero cost.
        let p = Problem::minimize(
            vec![0., 0., 1., 0., 0.],
            Csr::from_triplets(
                3,
                5,
                [
                    (0, 0, -1.),
                    (0, 1, -1.),
                    (0, 2, -1.),
                    (0, 3, -1.),
                    (0, 4, 1.),
                    (1, 0, 1.),
                    (1, 1, -1.),
                    (1, 2, 1.),
                    (1, 3, 1.),
                    (1, 4, 1.),
                    (2, 3, 1.),
                    (2, 4, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, 1., 1.],
                vec![-2., f64::INFINITY, 1.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
        )
        .unwrap();
        let change = restore(&p, &[0, 1, 2, 3, 4], &|| false).unwrap();
        let mut point = [0.; 5];
        change.expand(&mut point);
        assert_eq!(point, [1., 0., 0., 0., 0.]);
        assert_eq!(change.problem.objective(), p.objective());
        let holds = |q: &Problem, i, x: &[f64]| {
            let b = q.row_bounds();
            (b.lower()[i]..=b.upper()[i]).contains(&q.constraints().row_dot(i, x))
        };

        for mask in 0..32_u32 {
            let y: [f64; 5] = std::array::from_fn(|j| f64::from((mask >> j) & 1));
            let mut x = y;
            change.expand(&mut x);

            for i in 0..p.num_rows() {
                assert_eq!(holds(&p, i, &x), holds(&change.problem, i, &y));
            }
        }
    }

    #[test]
    fn one_sided_costs_orient_two_way_choices_in_either_sense() {
        for (price, build) in [
            (1., Problem::minimize as fn(_, _, _, _) -> _),
            (-1., Problem::maximize),
        ] {
            // x0 = x1 in stored coordinates. The actual choices are
            // 1 - x0 and x1. The peak covers 3(1 - x0) and 5 x1.
            let p = build(
                vec![0., 0., price],
                Csr::from_triplets(
                    3,
                    3,
                    [
                        (0, 0, 1.),
                        (0, 1, -1.),
                        (1, 0, -3.),
                        (1, 2, -1.),
                        (2, 1, -5.),
                        (2, 2, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![0., f64::NEG_INFINITY, 0.],
                    vec![0., -3., f64::INFINITY],
                )
                .unwrap(),
                Bounds::new(vec![0.; 3], vec![1., 1., f64::INFINITY]).unwrap(),
            )
            .unwrap();
            let change = restore(&p, &[0, 1], &|| false).unwrap();
            assert_eq!(change.problem.constraints().row(0).1, &[1., 1.]);
            assert_eq!(change.problem.row_bounds().lower()[0], 1.);
            assert_eq!(change.problem.row_bounds().upper()[0], 1.);

            for mut x in [[1., 0., 3.], [0., 1., 5.]] {
                let y = x;
                change.expand(&mut x);
                assert_eq!(x, [1. - y[0], y[1], y[2]]);
            }
        }
    }

    #[test]
    fn free_price_signs_need_no_shift_or_binary_decision() {
        for (sign, build) in [
            (1., Problem::minimize as fn(_, _, _, _) -> _),
            (-1., Problem::maximize),
        ] {
            let p = build(
                vec![-3. * sign, 2. * sign, -sign, 0.],
                Csr::from_triplets(1, 4, [(0, 0, -1.), (0, 1, 1.), (0, 2, 2.), (0, 3, -1.)])
                    .unwrap(),
                Bounds::at_least(vec![7.]).unwrap(),
                Bounds::new(
                    vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 0., 0.],
                    vec![f64::INFINITY, f64::INFINITY, f64::INFINITY, 5.],
                )
                .unwrap(),
            )
            .unwrap()
            .with_offset(0.125)
            .unwrap();
            let change = restore(&p, &[3], &|| false).unwrap();
            let q = &change.problem;
            assert_eq!(q.objective(), [3. * sign, 2. * sign, -sign, 0.]);
            assert_eq!(q.offset(), p.offset());
            assert_eq!(q.var_bounds(), p.var_bounds());
            let mut point = [4., 1., 2., 2.];
            let a = q.constraints().row(0).1;
            let v: f64 = a.iter().zip(point).map(|(&w, x)| w * x).sum();
            assert!(q.row_bounds().lower()[0] <= v && v <= q.row_bounds().upper()[0]);
            change.expand(&mut point);
            assert_eq!(point, [-4., 1., 2., 2.]);
        }
    }

    #[test]
    fn decimal_cost_can_be_exact_at_one_integer_endpoint_only() {
        let p = Problem::minimize(
            vec![-0.1, 0.],
            Csr::from_triplets(1, 2, [(0, 0, 0.1), (0, 1, -1.)]).unwrap(),
            Bounds::new(vec![0.], vec![0.4]).unwrap(),
            Bounds::new(vec![3., 0.], vec![4., 1.]).unwrap(),
        )
        .unwrap()
        .with_offset(0.4)
        .unwrap();
        // 3 times this binary64 price rounds, whereas 4 times it is exact.
        assert!(super::super::reduce::translate(&p, &[0], None, 1e-8, || false).is_none());
        let change = restore(&p, &[0], &|| false).unwrap();
        let q = &change.problem;
        assert_eq!(q.var_bounds().lower(), &[0., 0.]);
        assert_eq!(q.var_bounds().upper(), &[1., 1.]);
        assert_eq!(q.objective(), &[0.1, 0.]);
        assert_eq!(q.offset(), 0.);

        for bit in [0., 1.] {
            let mut x = [bit, 0.25];
            change.expand(&mut x);
            assert_eq!(x, [4. - bit, 0.25]);
        }

        let mut bad = p;
        bad.set_row_bounds(Bounds::new(vec![0.05], vec![0.4]).unwrap())
            .unwrap();
        assert!(restore(&bad, &[0], &|| false).is_none());
    }

    #[test]
    fn ambiguous_choice_bits_follow_the_switches_they_enable() {
        // Two paid switches each imply a selection bit, and at most
        // one of the selections can be active. A selection occurs in
        // two binary clauses with opposite signs.
        let rows = [
            (0., [(4, 1.), (0, -7.)]),
            (0., [(0, 1.), (2, -1.)]),
            (1., [(2, 1.), (3, 1.)]),
            (0., [(1, 1.), (3, -1.)]),
            (0., [(5, 1.), (1, -6.)]),
        ];

        for bits in 0..16_usize {
            for signs in 0..32_usize {
                let mut entries = Vec::new();
                let mut lo = Vec::new();
                let mut hi = Vec::new();

                for (i, &(mut rhs, terms)) in rows.iter().enumerate() {
                    let sign = if signs & (1 << i) != 0 { -2. } else { 1. };

                    for (j, mut coef) in terms {
                        if bits & (1 << j) != 0 {
                            rhs -= coef;
                            coef = -coef;
                        }
                        entries.push((i, j, sign * coef));
                    }
                    lo.push(if sign < 0. {
                        sign * rhs
                    } else {
                        f64::NEG_INFINITY
                    });
                    hi.push(if sign < 0. { f64::INFINITY } else { sign * rhs });
                }

                let p = Problem::minimize(
                    vec![0.; 6],
                    Csr::from_triplets(5, 6, entries).unwrap(),
                    Bounds::new(lo, hi).unwrap(),
                    Bounds::new(vec![0.; 6], vec![1., 1., 1., 1., 20., 20.]).unwrap(),
                )
                .unwrap();
                let votes = advise(&p, &[0, 1, 2, 3], &|| false);

                for j in 0..4 {
                    let actual = votes.as_ref().is_some_and(|v| v[j].reverse());
                    assert_eq!(actual, bits & (1 << j) != 0, "{bits} {signs} {j}");
                }
            }
        }
    }

    #[test]
    fn oriented_service_choices_identify_transfers_despite_repricing() {
        // Two services and two depots. Service 0 has three outgoing
        // choices and just one incoming edge, column 7. The last two
        // arcs connect the depots. Neither of the four-term capacity
        // rows gives their orientation without the service choices.
        let rows: &[&[i32]] = &[
            &[1, 2, 3],
            &[4, 5, 6],
            &[1, 2, 3, -7],
            &[4, 5, 6, -1, -2],
            &[7, 8, -3, -9],
            &[9, -4, -5, -6, -8],
            &[7, 4, 5],
            &[1, 2, 7, 8],
            &[-3, -4, -5, -9],
        ];

        for mask in 0..512 {
            let reversed = |j: usize| mask & (1 << j) != 0;
            let mut entries = Vec::new();
            let mut lo = vec![1., 1., 0., 0., 0., 0., 1., 2., -2.];

            for (i, &row) in rows.iter().enumerate() {
                for &edge in row {
                    let j = edge.unsigned_abs() as usize - 1;
                    let sign = f64::from(edge.signum());

                    if reversed(j) {
                        lo[i] -= sign;
                    }
                    entries.push((i, j, if reversed(j) { -sign } else { sign }));
                }
            }
            let mut hi = lo.clone();
            hi[6] = f64::INFINITY;
            lo[7] = f64::NEG_INFINITY;
            hi[8] = f64::INFINITY;
            let p = Problem::minimize(
                vec![-1.; 9],
                Csr::from_triplets(9, 9, entries).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; 9], vec![1.; 9]).unwrap(),
            )
            .unwrap()
            .with_offset(20.)
            .unwrap();
            let result = restore(&p, &[6, 8, 1, 3, 2, 0, 4, 7, 5], &|| false);
            let Some(change) = result else {
                assert_eq!(mask, 0);
                continue;
            };

            let mut point = [0.; 9];
            change.expand(&mut point);

            for (j, &value) in point.iter().enumerate() {
                assert_eq!(value, f64::from(reversed(j)), "mask {mask}, column {j}");
            }
            assert_eq!(p.objective_value(&point), change.problem.offset());
        }
    }

    #[test]
    fn conflicting_transfer_signs_preserve_independent_prices() {
        // Choose a permutation with one diagonal entry. Diagonal bits
        // occur in three equations, the others in two, as in a flow
        // model. Two inequalities suggest opposite directions for
        // three off-diagonal entries. Preserve their price signals.
        let mut entries = Vec::new();

        for j in 0..9 {
            entries.push((j / 3, j, 1.));
            entries.push((3 + j % 3, j, 1.));

            if j % 4 == 0 {
                entries.push((6, j, 1.));
            }
        }
        for j in [0, 1, 5, 7] {
            entries.push((7, j, 1.));
            entries.push((8, j, if j == 0 { 1. } else { -1. }));
        }

        let mut lo = vec![1.; 9];
        let mut hi = lo.clone();
        lo[7..].fill(f64::NEG_INFINITY);
        hi[7] = 2.;
        hi[8] = -1.;
        let p = Problem::minimize(
            vec![1., -1., 1., 1., 1., -1., 1., -1., 1.],
            Csr::from_triplets(9, 9, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 9], vec![1.; 9]).unwrap(),
        )
        .unwrap()
        .with_offset(20.)
        .unwrap();
        let change = restore(&p, &[6, 8, 1, 3, 2, 0, 4, 7, 5], &|| false).unwrap();
        assert_eq!(change.problem.objective(), &[1.; 9]);
        assert_eq!(change.problem.offset(), 17.);
    }

    #[test]
    fn reorienting_an_assignment_preserves_costs_and_both_row_sides() {
        let mut state = 77213u32;
        let mut draw = || {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            state >> 8
        };

        let ids = (0..7).collect::<Vec<_>>();

        for case in 0..96 {
            let sign = if case % 2 == 0 { 1. } else { -1. };
            let mask = (1 + draw() % 127) as usize;
            let mut offset = 0.;
            let mut prices = vec![];

            for &j in &ids {
                let c = sign * (1. + f64::from(draw() % 9));

                if mask & (1 << j) != 0 {
                    offset += c;
                    prices.push(-c);
                } else {
                    prices.push(c);
                }
            }

            let mut terms = Vec::new();
            let mut lo = vec![];
            let mut hi = vec![];

            for i in 0..12 {
                for &j in &ids {
                    terms.push((i, j, f64::from(draw() % 13) - 6.));
                }

                lo.push(f64::from(draw() % 17) - 9.);
                hi.push(lo[i] + f64::from(draw() % 12));
            }
            hi[0] = f64::INFINITY;
            lo[1] = f64::NEG_INFINITY;
            let p = Problem::minimize(
                prices,
                Csr::from_triplets(12, 7, terms).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; 7], vec![1.; 7]).unwrap(),
            )
            .unwrap()
            .with_offset(offset)
            .unwrap();
            let change = restore(&p, &ids, &|| false).unwrap();
            let q = &change.problem;
            assert_eq!(q.offset(), 0.);
            let violations = |p: &Problem, x: &[f64]| {
                (0..p.num_rows())
                    .map(|i| {
                        let lhs = p.constraints().row_dot(i, x);
                        (lhs - p.row_bounds().upper()[i]).max(p.row_bounds().lower()[i] - lhs)
                    })
                    .collect::<Vec<_>>()
            };

            for bits in 0_usize..128 {
                let mut x = ids
                    .iter()
                    .map(|&j| f64::from(bits & (1 << j) != 0))
                    .collect::<Vec<_>>();
                let want = violations(q, &x);
                let price = q
                    .objective()
                    .iter()
                    .zip(&x)
                    .map(|(c, v)| c * v)
                    .sum::<f64>();
                change.expand(&mut x);
                assert_eq!(violations(&p, &x), want);
                assert_eq!(
                    p.offset()
                        + p.objective()
                            .iter()
                            .zip(&x)
                            .map(|(c, v)| c * v)
                            .sum::<f64>(),
                    price
                );
            }
        }
    }

    #[test]
    fn switch_costs_can_have_a_fixed_charge_and_no_other_incidence() {
        let p = Problem::minimize(
            vec![0., 0., -1.],
            Csr::from_triplets(1, 3, [(0, 0, 2.), (0, 1, -3.), (0, 2, 1.)]).unwrap(),
            Bounds::new(vec![-11.], vec![-11.]).unwrap(),
            Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY]).unwrap(),
        )
        .unwrap();
        let change = restore(&p, &[0, 1], &|| false).unwrap();
        let q = &change.problem;
        assert_eq!(q.constraints().row(0).1, &[2., 3., 1.]);
        assert_eq!(q.row_bounds().upper()[0], -8.);
    }

    #[test]
    fn the_single_quantity_gate_orients_a_product_with_opposing_capacity_rows() {
        for sign in [1., -1.] {
            // z <= 5*(3-b), z <= x, x-z <= 5*(b-2). The extra
            // budget 2*b + 5*y <= 9 looks like a switch for y at
            // the opposite orientation of b. Prefer its direct gate.
            let p = Problem::minimize(
                vec![0.; 4],
                Csr::from_triplets(
                    4,
                    4,
                    [
                        (0, 0, sign),
                        (0, 2, 5. * sign),
                        (1, 0, 1.),
                        (1, 1, -1.),
                        (2, 1, 1.),
                        (2, 0, -1.),
                        (2, 2, -5.),
                        (3, 2, 2.),
                        (3, 3, 5.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![
                        if sign > 0. { f64::NEG_INFINITY } else { -15. },
                        f64::NEG_INFINITY,
                        f64::NEG_INFINITY,
                        f64::NEG_INFINITY,
                    ],
                    vec![if sign > 0. { 15. } else { f64::INFINITY }, 0., -10., 9.],
                )
                .unwrap(),
                Bounds::new(vec![0., 0., 2., 0.], vec![5., 5., 3., 1.]).unwrap(),
            )
            .unwrap();

            let change = restore(&p, &[2, 3], &|| false).unwrap();
            let mut off = [0., 2., 0., 1.];
            let mut on = [2., 2., 1., 1.];

            change.expand(&mut off);
            change.expand(&mut on);
            assert_eq!(off[..3], [0., 2., 3.]);
            assert_eq!(on[..3], [2., 2., 2.]);
        }
    }

    #[test]
    fn direct_switch_prices_can_include_a_fixed_charge() {
        let p = Problem::minimize(
            vec![0., 0., -1., 1., -1., 1.],
            Csr::from_triplets(
                4,
                6,
                (0..4).flat_map(|i| {
                    let sign = if i < 2 { 1. } else { -1. };
                    let gain = if i % 2 == 0 { 4. } else { -4. };
                    [(i, 0, sign), (i, 1, -sign), (i, 2 + i, gain * sign)]
                }),
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, f64::NEG_INFINITY, -2.5, 1.5],
                vec![2.5, -1.5, f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(vec![0.; 6], vec![4., 4., 1., 1., 1., 1.]).unwrap(),
        )
        .unwrap()
        .with_offset(13.)
        .unwrap();
        let change = restore(&p, &[2, 3, 4, 5], &|| false).unwrap();
        let q = &change.problem;
        assert_eq!(q.offset(), 11.);
        assert_eq!(q.objective(), &[0., 0., 1., 1., 1., 1.]);

        for i in 0..4 {
            assert_eq!(q.constraints().row(i).1, &[1., -1., -4.]);
            assert_eq!(q.row_bounds().upper()[i], -1.5);
        }
    }

    #[test]
    fn one_switch_can_control_several_binary_quantities() {
        let ids = [0, 1, 2];

        for bits in 1..8 {
            for sign in [-1., 1.] {
                let mut rhs = 0.;
                let mut terms = vec![];

                for (j, w) in [2., 3., -9., 1.].into_iter().enumerate() {
                    let v = if bits & (1 << j) != 0 {
                        rhs -= w;
                        -w
                    } else {
                        w
                    };
                    terms.push((0, j, sign * v));
                }

                // A second row resembles an isolated capacity
                // link if read without the stronger activation row.
                let demand = f64::from(bits & 1 == 0);
                terms.extend([(1, 0, 2. * demand - 1.), (1, 3, 1.)]);
                let row = if sign > 0. {
                    Bounds::new(vec![f64::NEG_INFINITY, demand], vec![rhs, f64::INFINITY])
                } else {
                    Bounds::new(vec![-rhs, demand], vec![f64::INFINITY; 2])
                };

                let p = Problem::minimize(
                    vec![0.; 4],
                    Csr::from_triplets(2, 4, terms).unwrap(),
                    row.unwrap(),
                    Bounds::new(vec![0.; 4], vec![1., 1., 1., 10.]).unwrap(),
                )
                .unwrap();
                let change = restore(&p, &ids, &|| false).unwrap();
                assert_eq!(change.problem.row_bounds().upper()[0], 0.);
                assert_eq!(change.problem.constraints().row(0).1, &[2., 3., -9., 1.]);
            }
        }
    }

    #[test]
    fn intermediate_rounding_can_cancel_on_an_exact_total() {
        let base = (1_u64 << 53) as f64;
        let p = Problem::minimize(
            vec![-0.5, -0.5, 0.],
            Csr::from_triplets(
                2,
                3,
                [
                    (0, 0, -1.),
                    (0, 1, -1.),
                    (0, 2, 1.),
                    (1, 0, 0.5),
                    (1, 1, 0.5),
                ],
            )
            .unwrap(),
            Bounds::new(vec![-1., f64::NEG_INFINITY], vec![-1., base]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap()
        .with_offset(base)
        .unwrap();
        let change = restore(&p, &[0, 1, 2], &|| false).unwrap();
        assert_eq!(change.problem.objective(), &[0.5, 0.5, 0.]);
        assert_eq!(change.problem.offset(), base - 1.);
        assert_eq!(change.problem.row_bounds().lower()[1], -(base - 1.));
    }

    #[test]
    fn a_single_rounded_side_blocks_the_change() {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(2, 3, [(0, 0, -1.), (0, 1, 1.), (0, 2, 1.), (1, 0, 0.1)]).unwrap(),
            Bounds::new(vec![0., f64::NEG_INFINITY], vec![0., 1.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();

        let ids = &[0, 1, 2];
        assert!(advise(&p, ids, &|| false).unwrap()[0].reverse());
        assert!(restore(&p, ids, &|| false).is_none());
        assert!(restore(&p, ids, &|| true).is_none());
        assert!(restore(&p, &[], &|| false).is_none());
    }
}
