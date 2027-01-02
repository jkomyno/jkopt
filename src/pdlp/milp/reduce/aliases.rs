//! Substitute proportional columns before choosing a solver. Only
//! free continuous columns may disappear. A row or price must remain
//! exactly representable after the substitution.

use super::super::{integral::gcd, units};
use super::{Bounds, CopyColumn, Csr, Problem, Reduced, Sense, exact, product, sum};

mod anchors;

// A small ratio fits in the same space as a sign and two padding
// bytes. Keep it reduced, so cancellation precedes a range check.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct Factor {
    numerator: u8,
    denominator: u8,
    negative: bool,
}

impl Factor {
    pub(super) const ONE: Self = Self {
        numerator: 1,
        denominator: 1,
        negative: false,
    };

    fn inverse(self) -> Self {
        Self {
            numerator: self.denominator,
            denominator: self.numerator,
            ..self
        }
    }

    fn compose(self, other: Self) -> Option<Self> {
        let negative = self.negative ^ other.negative;

        if self.numerator == self.denominator {
            return Some(Self { negative, ..other });
        }
        if other.numerator == other.denominator {
            return Some(Self { negative, ..self });
        }
        let a = i64::from(self.numerator) * i64::from(other.numerator);
        let b = i64::from(self.denominator) * i64::from(other.denominator);
        let g = gcd(a, b);
        Some(Self {
            numerator: (a / g).try_into().ok()?,
            denominator: (b / g).try_into().ok()?,
            negative,
        })
    }

    // Division first allows a non-dyadic ratio if the source
    // coefficient contains the necessary odd factor.
    pub(super) fn apply(self, value: f64) -> Option<f64> {
        let value = if self.negative { -value } else { value };

        if self.numerator == self.denominator {
            return Some(value);
        }
        let x = units::quotient(value, f64::from(self.denominator))?;

        if self.numerator == 1 {
            return Some(x);
        }

        exact(product(x, f64::from(self.numerator)))
    }

    // A recovered continuous coordinate can need rounding. Postsolve
    // checks the point against the original rows and objective.
    pub(super) fn restore(self, value: f64) -> f64 {
        let value = if self.negative { -value } else { value };

        if self.numerator == self.denominator {
            return value;
        }
        let (a, b) = (f64::from(self.numerator), f64::from(self.denominator));
        let product = value * a;

        if !product.is_finite() {
            return (value / b) * a;
        }
        let q = product / b;

        if self.numerator == 1 || self.denominator == 1 {
            return q;
        }

        // Correct for the first rounding before dividing.
        let error = value.mul_add(a, -product) + (-q).mul_add(b, product);
        q + error / b
    }
}

#[derive(Clone, Copy)]
struct Link {
    source: u32,
    factor: Factor,
    free: bool,
}

// Compress two links at a time, retaining the conversion from the
// original column to its current representative.
fn root(links: &mut [Link], mut j: usize) -> Option<(usize, Factor)> {
    let mut factor = Factor::ONE;

    while links[j].source as usize != j {
        let parent = links[links[j].source as usize];
        links[j].source = parent.source;
        links[j].factor = links[j].factor.compose(parent.factor)?;
        factor = factor.compose(links[j].factor)?;
        j = parent.source as usize;
    }
    Some((j, factor))
}

// A*x + B*y = 0 gives x = (-B/A)*y. Read the exact powers of
// two and odd factors to avoid accepting a rounded quotient.
fn identity(p: &Problem, i: usize) -> Option<(usize, usize, Factor)> {
    let rows = p.row_bounds();

    if rows.lower()[i] != 0. || rows.upper()[i] != 0. {
        return None;
    }
    let (cols, coeff) = p.constraints().row(i);
    let [a, b] = *cols else { return None };
    let (x, y) = (coeff[0], coeff[1]);
    let negative = x.is_sign_negative() == y.is_sign_negative();
    let mut factor = Factor {
        negative,
        ..Factor::ONE
    };

    if x.abs() != y.abs() {
        if !x.is_normal() || !y.is_normal() {
            return None;
        }
        let (m, u) = units::parts(x);
        let (n, v) = units::parts(y);

        if u.abs_diff(v) >= u8::BITS {
            return None;
        }

        let g = gcd(m, n);
        factor.numerator = ((n / g) << (v - u).max(0)).try_into().ok()?;
        factor.denominator = ((m / g) << (u - v).max(0)).try_into().ok()?;
    }
    (x != 0.).then_some((a as usize, b as usize, factor))
}

// Return false when both components already have an anchor.
// The remaining equality stays in the reduced matrix.
fn join(links: &mut [Link], a: usize, b: usize, factor: Factor) -> Option<bool> {
    let (mut u, na) = root(links, a)?;
    let (mut v, nb) = root(links, b)?;

    if u == v {
        return Some(true);
    }
    if !links[u].free && !links[v].free {
        return Some(false);
    }

    // na*u = factor*nb*v. Attach v to u unless v must survive.
    let mut weight = na.compose(factor.inverse())?.compose(nb.inverse())?;

    if !links[v].free {
        std::mem::swap(&mut u, &mut v);
        weight = weight.inverse();
    }
    links[v].source = u as u32;
    links[v].factor = weight;
    Some(true)
}

// Only a preference for which free member to keep. Conflicting
// indications leave the component alone. The substitution itself
// must still pass every exact row and price check.
fn prefer(slot: &mut f64, units: f64) {
    if *slot == 0. {
        *slot = units;
    } else if *slot != units {
        *slot = -1.;
    }
}

// When both ends of a conversion are free, the surviving unit
// affects which price or balance equations remain recognizable.
// Reuse the objective workspace for preferences.
fn balance(
    p: &Problem,
    links: &mut [Link],
    work: &mut Vec<f64>,
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let mut needed = false;

    for j in 0..links.len() {
        let (source, factor) = root(links, j)?;
        links[j].source = source as u32;
        links[j].factor = factor;
        needed |= links[source].free && factor.numerator != factor.denominator;
    }
    if !needed {
        return Some(());
    }

    work.resize(links.len(), 0.);

    let vars = p.var_bounds();
    let rows = p.row_bounds();
    let free = |j: u32| links[links[j as usize].source as usize].free;
    let total = super::total_column(p).map(|j| j as u32);

    for i in 0..p.num_rows() {
        if i % 512 == 0 && stop() {
            return None;
        }
        let (cols, a) = p.constraints().row(i);

        // A bill can include bounded purchases alongside free
        // subtotals. Only the free terms can choose their units.
        let equation = rows.lower()[i] == rows.upper()[i];
        let totals_only = equation && cols.iter().copied().all(free);

        if totals_only || equation && total.is_some_and(|j| cols.binary_search(&j).is_ok()) {
            let mut prices = cols.iter().zip(a).filter_map(|(&j, &c)| {
                let cost = p.objective()[j as usize];
                (cost != 0.).then(|| (cost / c).abs())
            });

            if let Some(unit) = prices.next()
                && prices.next().is_none()
            {
                for (&j, &c) in cols.iter().zip(a) {
                    let t = links[j as usize];

                    if links[t.source as usize].free && p.objective()[j as usize] == 0. {
                        // On mixed bills a power of two already scales by
                        // exponent alone. Let balance rows decide its sign
                        // and unit. An odd factor can hide a unit charge.
                        let price = t.factor.restore(c).abs() * unit;

                        if totals_only || price.is_normal() && units::parts(price).0 != 1 {
                            prefer(&mut work[t.source as usize], price);
                        }
                    }
                }
            }
        } else if (2..=3).contains(&cols.len()) {
            // Compare a free term to one or two bounded terms of
            // equal magnitude. A private slack supplies no scale.
            let mut quantity = None;
            let mut reference = None;

            for (&j, &c) in cols.iter().zip(a) {
                let t = links[j as usize];
                let k = t.source as usize;
                let value = t.factor.restore(c).abs();

                if links[k].free {
                    if quantity.replace((k, value)).is_some() {
                        quantity = None;
                        break;
                    }
                } else if vars.lower()[k].is_finite()
                    && vars.upper()[k].is_finite()
                    && reference.replace(value).is_some_and(|x| x != value)
                {
                    reference = None;
                    break;
                }
            }

            if let (Some((j, a)), Some(b)) = (quantity, reference) {
                prefer(&mut work[j], a / b);
            }
        }
    }

    for (t, &cost) in links.iter().zip(p.objective()) {
        let k = t.source as usize;

        if cost != 0. && links[k].free && work[k] == 0. {
            work[k] = t.factor.restore(cost).abs();
        }
    }
    for j in 0..links.len() {
        let t = links[j];
        let k = t.source as usize;

        if j != k && work[k] != 1. && work[k] == t.factor.restore(1.).abs() {
            links[k].source = j as u32;
            links[k].factor = t.factor.inverse();
            links[j].source = j as u32;
            links[j].factor = Factor::ONE;
            work[k] = 0.;
        }
    }
    work.clear();
    Some(())
}

fn matrix(
    p: &Problem,
    links: &[Link],
    removed: usize,
    work: &mut [f64],
    stop: &impl Fn() -> bool,
) -> Option<(Csr<f64>, Bounds)> {
    let a = p.constraints();
    let rows = p.row_bounds();
    let m = p.num_rows() - removed;
    let size = a.nnz() - 2 * removed;
    let mut ptr = Vec::with_capacity(m + 1);
    let mut columns = Vec::with_capacity(size);
    let mut values = Vec::with_capacity(size);
    let mut lower = Vec::with_capacity(m);
    let mut upper = Vec::with_capacity(m);

    ptr.push(0);

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, coeff) = a.row(i);

        // Skip a defining equality before adding either index. This
        // keeps the original storage bound even for a trailing link.
        if let [j, k] = *cols {
            let a = links[j as usize];
            let b = links[k as usize];

            if a.source == b.source
                && a.factor.apply(coeff[0])? == -b.factor.apply(coeff[1])?
                && rows.lower()[i] <= 0.
                && rows.upper()[i] >= 0.
            {
                continue;
            }
        }

        // Reuse the zeroed objective for one sparse row at a time.
        // Sort only indices. Taking the sum at its first occurrence
        // leaves zero for duplicates and for the next row.
        let start = values.len();

        for (&j, &value) in cols.iter().zip(coeff) {
            let t = links[j as usize];
            let slot = &mut work[t.source as usize];
            let v = t.factor.apply(value)?;
            *slot = if *slot == 0. {
                v
            } else {
                exact(sum(*slot, v))?
            };
            columns.push(t.source);
        }

        columns[start..].sort_unstable();

        for k in start..columns.len() {
            let j = columns[k];
            let value = std::mem::take(&mut work[j as usize]);

            if value != 0. {
                columns[values.len()] = j;
                values.push(value);
            }
        }
        columns.truncate(values.len());

        // Keep conflicting cycles and impossible constant rows.
        let (lo, hi) = (rows.lower()[i], rows.upper()[i]);

        if values.len() == start && lo <= 0. && hi >= 0. {
            continue;
        }
        ptr.push(values.len() as u32);
        lower.push(lo);
        upper.push(hi);
    }

    let a = Csr::from_raw_parts(lower.len(), links.len() - removed, ptr, columns, values).ok()?;
    Some((a, Bounds::new(lower, upper).ok()?))
}

pub(in crate::pdlp::milp) fn aliases(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Reduced> {
    let n = p.num_vars();
    let vars = p.var_bounds();
    let free = |j: usize| vars.lower()[j] == f64::NEG_INFINITY && vars.upper()[j] == f64::INFINITY;

    if ids.len() == n
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || !(0..n).any(free)
        || stop()
    {
        return None;
    }

    let mut links = Vec::new();
    let mut ambiguous = false;
    let mut multiple_units = false;

    for i in 0..p.num_rows() {
        if i % 512 == 0 && stop() {
            return None;
        }
        let Some((a, b, factor)) = identity(p, i) else {
            continue;
        };

        if !free(a) && !free(b) {
            continue;
        }

        if links.is_empty() {
            links = (0..n)
                .map(|j| Link {
                    source: j as u32,
                    factor: Factor::ONE,
                    free: free(j),
                })
                .collect();

            for &j in ids {
                links.get_mut(j)?.free = false;
            }
        }

        multiple_units |= links[a].free && links[b].free && factor.numerator != factor.denominator;

        if (links[a].free || links[b].free) && !join(&mut links, a, b, factor)? {
            ambiguous = true;
        }
    }

    if ambiguous {
        anchors::resolve(p, ids, &mut links, &stop)?;
    }

    let mut cost = Vec::new();

    if multiple_units {
        balance(p, &mut links, &mut cost, &stop)?;
    }

    let removed = links
        .iter()
        .enumerate()
        .filter(|(j, t)| *j != t.source as usize)
        .count();

    if removed == 0 || stop() {
        return None;
    }
    let mut columns = Vec::with_capacity(n - removed);
    let mut copies = Vec::with_capacity(removed);

    for j in 0..n {
        let (source, factor) = root(&mut links, j)?;

        if source == j {
            columns.push(j);
        } else {
            copies.push(CopyColumn {
                column: j as u32,
                source: source as u32,
                factor,
            });
        }
    }

    for (i, &j) in columns.iter().enumerate() {
        links[j].source = i as u32;
    }
    for copy in &copies {
        let source = links[copy.source as usize].source;
        let t = &mut links[copy.column as usize];
        t.source = source;
        t.factor = copy.factor;
    }

    cost.resize(columns.len(), 0.);
    let (a, rows) = matrix(p, &links, removed, &mut cost, &stop)?;

    for (&v, t) in p.objective().iter().zip(&links) {
        if v != 0. {
            let target = &mut cost[t.source as usize];
            *target = exact(sum(*target, t.factor.apply(v)?))?;
        }
    }

    let pick = |v: &[f64]| columns.iter().map(|&j| v[j]).collect();
    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let vars = Bounds::new(pick(vars.lower()), pick(vars.upper())).ok()?;
    let problem = build(cost, a, rows, vars)
        .ok()?
        .with_offset(p.offset())
        .ok()?;

    Some(Reduced {
        problem,
        integers: ids.iter().map(|&j| links[j].source as usize).collect(),
        columns,
        values: Vec::new(),
        copies,
        singletons: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MilpError, MilpStatus, MilpWarmState, Settings, solve_milp, solve_milp_with_hint};

    fn chain() -> Problem {
        // At original index 4, t is an integer in [5, 6]. The
        // remaining coordinates are -t, t, -t, -t in that order.
        let a = Csr::from_triplets(
            5,
            5,
            [
                (0, 0, 0.5),
                (0, 1, 0.5),
                (1, 2, -3.),
                (1, 1, -3.),
                (2, 2, 7.),
                (2, 3, -7.),
                (3, 3, 1.),
                (3, 4, 1.),
                (4, 1, 1.),
                (4, 2, -2.),
                (4, 3, 1.),
                (4, 4, 1.),
            ],
        )
        .unwrap();

        let mut lo = vec![f64::NEG_INFINITY; 5];
        let mut hi = vec![f64::INFINITY; 5];
        lo[4] = 5.;
        hi[4] = 6.;

        Problem::maximize(
            vec![2., 3., 1., -4., 0.],
            a,
            Bounds::new(vec![0.; 5], vec![0., 0., 0., 0., 18.]).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap()
        .with_offset(0.125)
        .unwrap()
    }

    #[test]
    fn proportional_links_compose_in_both_directions() {
        // y = 3x/4, z = -5y/2. The third equation closes the cycle.
        // The remaining row is 38x <= 76. The objective is 19x.
        for first in 0..3 {
            let links = [(0, 3., 1, -4.), (1, 5., 2, 2.), (2, 8., 0, 15.)];
            let matrix = Csr::from_triplets(
                4,
                3,
                (0..3)
                    .flat_map(|i| {
                        let (j, a, k, b) = links[(i + first) % 3];
                        [(i, j, a), (i, k, b)]
                    })
                    .chain([(3, 0, 2.), (3, 1, 8.), (3, 2, -16.)]),
            )
            .unwrap();

            let p = Problem::maximize(
                vec![1., 4., -8.],
                matrix,
                Bounds::new(vec![0., 0., 0., f64::NEG_INFINITY], vec![0., 0., 0., 76.]).unwrap(),
                Bounds::new(
                    vec![0., f64::NEG_INFINITY, f64::NEG_INFINITY],
                    vec![5., f64::INFINITY, f64::INFINITY],
                )
                .unwrap(),
            )
            .unwrap();
            let r = aliases(&p, &[0], || false).unwrap();
            assert_eq!(r.columns, [0]);
            assert_eq!(r.problem.num_rows(), 1);
            assert_eq!(r.problem.constraints().row(0).1, [38.]);
            assert_eq!(r.problem.objective(), [19.]);
            assert_eq!(r.expand(&p, vec![2.]), [2., 1.5, -3.75]);
            let sol = solve_milp(&p, &[0], Settings::default(), 10).unwrap();
            assert_eq!(sol.status, MilpStatus::Optimal);
            assert_eq!(sol.incumbent.as_ref().unwrap().objective, 38.);
            assert_eq!(sol.incumbent.unwrap().x, [2., 1.5, -3.75]);
        }
    }

    #[test]
    fn exact_reduction_allows_a_fractional_copy_but_never_rounds_a_price() {
        for (price, coeff, expected) in [
            (7., 14., true),
            (7., 14_f64.next_up(), false),
            (7_f64.next_down(), 14., false),
        ] {
            let p = Problem::maximize(
                vec![0., price],
                Csr::from_triplets(2, 2, [(0, 0, -3.), (0, 1, 7.), (1, 1, coeff)]).unwrap(),
                Bounds::new(vec![0., 0.], vec![0., 12.]).unwrap(),
                Bounds::new(vec![0., f64::NEG_INFINITY], vec![4., f64::INFINITY]).unwrap(),
            )
            .unwrap();
            let reduced = aliases(&p, &[0], || false);
            assert_eq!(reduced.is_some(), expected);

            if let Some(r) = reduced {
                assert_eq!(r.problem.objective(), [3.]);
                assert_eq!(r.problem.constraints().row(0).1, [6.]);
                assert_eq!(r.expand(&p, vec![2.]), [2., 6. / 7.]);
                let sol = solve_milp(&p, &[0], Settings::default(), 10).unwrap();
                assert_eq!(sol.status, MilpStatus::Optimal);
                assert_eq!(sol.incumbent.unwrap().objective, 6.);
            }
        }
    }

    #[test]
    fn large_intermediate_ratios_cancel_before_narrowing() {
        let factor = Factor {
            numerator: 179,
            denominator: 197,
            negative: true,
        };
        assert_eq!(factor.compose(factor.inverse()), Some(Factor::ONE));
        assert_eq!(factor.compose(factor), None);
        assert!(factor.apply(f64::from_bits(1)).is_none());
        assert!(factor.inverse().apply(f64::MAX).is_none());
    }

    #[test]
    fn rounded_charge_retains_the_original_bound_and_a_feasible_point() {
        for sign in [1., -1.] {
            for make in [Problem::minimize, Problem::maximize] {
                // Both adjacent representations of +/-3/47 miss
                // the target price of 3 by one ulp in opposite directions.
                let price = 47. * sign;
                let p = make(
                    vec![0., price],
                    Csr::from_triplets(1, 2, [(0, 0, -1.), (0, 1, price)]).unwrap(),
                    Bounds::new(vec![0.], vec![0.]).unwrap(),
                    Bounds::new(vec![3., f64::NEG_INFINITY], vec![3., f64::INFINITY]).unwrap(),
                )
                .unwrap();
                let result = solve_milp(&p, &[0], Settings::default(), 10).unwrap();
                assert_eq!(result.status, MilpStatus::Optimal);
                assert_eq!(result.best_bound, Some(3.));
                let point = result.incumbent.unwrap();
                assert_eq!(point.x[0], 3.);
                assert_eq!(point.objective, price * point.x[1]);
                assert_eq!(
                    point.objective,
                    if p.sense() == Sense::Minimize {
                        3_f64.next_up()
                    } else {
                        3_f64.next_down()
                    }
                );
                assert!(point.violation <= 1e-14);
                assert!(result.gap.is_some_and(|g| g > 0. && g < 1e-14));
            }
        }
    }

    #[test]
    fn free_units_follow_a_balance_a_direct_price_or_a_billed_sum() {
        for (x, z) in [(0, 1), (1, 0)] {
            // x = -6z. Either order must keep x, even if a separate
            // invoice carries the unit charge on x. The last form
            // also buys a bounded quantity on the same invoice.
            for form in 0..4 {
                let mut price = vec![0.; 5];

                let mut terms = vec![(0, x, 1.), (0, z, 6.)];
                let mut upper = vec![0., 5.];

                match form {
                    0 => terms.extend([(1, z, -12.), (1, 2, -2.)]),
                    1 => {
                        price[z] = -6.;
                        terms.push((1, x, 1.));
                    }
                    _ => {
                        price[3] = -1.;
                        upper[1] = 0.;
                        terms.extend([(1, z, 24.), (1, 3, -4.), (1, 4, 2.)]);

                        if form == 3 {
                            terms.push((1, 2, 9.));
                        }
                    }
                }

                let p = Problem::minimize(
                    price,
                    Csr::from_triplets(2, 5, terms).unwrap(),
                    Bounds::new(
                        vec![0., if form >= 2 { 0. } else { f64::NEG_INFINITY }],
                        upper,
                    )
                    .unwrap(),
                    Bounds::new(
                        vec![
                            f64::NEG_INFINITY,
                            f64::NEG_INFINITY,
                            0.,
                            f64::NEG_INFINITY,
                            f64::NEG_INFINITY,
                        ],
                        vec![
                            f64::INFINITY,
                            f64::INFINITY,
                            9.,
                            f64::INFINITY,
                            f64::INFINITY,
                        ],
                    )
                    .unwrap(),
                )
                .unwrap();
                let r = aliases(&p, &[2], || false).unwrap();
                assert_eq!(r.columns, [x, 2, 3, 4]);

                if form == 1 {
                    assert_eq!(r.problem.objective(), [1., 0., 0., 0.]);
                }
                assert_eq!(
                    r.problem.constraints().row(0).1[0],
                    [2., 1., -4., -4.][form]
                );
            }
        }
    }

    #[test]
    fn a_billed_sum_never_replaces_a_bounded_term_with_its_free_copy() {
        // a = 3b and 2x = y. The price is a + 2x. Recover a as
        // subtotal, but the integer x must stay even though y would
        // also carry a unit charge.
        let inf = f64::INFINITY;
        let p = Problem::minimize(
            vec![0., 0., 0., 0., 1.],
            Csr::from_triplets(
                3,
                5,
                [
                    (0, 0, -3.),
                    (0, 1, 1.),
                    (1, 2, -2.),
                    (1, 3, 1.),
                    (2, 0, 3.),
                    (2, 2, 2.),
                    (2, 4, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![0.; 3], vec![0.; 3]).unwrap(),
            Bounds::new(
                vec![-inf, -inf, 0., -inf, -inf],
                vec![inf, inf, 1., inf, inf],
            )
            .unwrap(),
        )
        .unwrap();

        let r = aliases(&p, &[2], || false).unwrap();
        assert_eq!(r.columns, [1, 2, 4]);
        assert_eq!(r.integers, [1]);
        assert_eq!(r.problem.constraints().values(), &[1., 2., -1.]);
        assert_eq!(r.problem.var_bounds().upper()[1], 1.);
    }

    #[test]
    fn mixed_bills_preserve_power_of_two_subtotals() {
        // y = -4x. Using -y in the bill would reverse the free
        // subtotal even though its current price is an exact scale.
        let inf = f64::INFINITY;
        let p = Problem::minimize(
            vec![0., 0., 0., 1.],
            Csr::from_triplets(
                2,
                4,
                [(0, 0, 4.), (0, 1, 1.), (1, 0, 4.), (1, 2, -2.), (1, 3, -1.)],
            )
            .unwrap(),
            Bounds::equal_to(vec![0.; 2]).unwrap(),
            Bounds::new(vec![-inf, -inf, 0., -inf], vec![inf, inf, 1., inf]).unwrap(),
        )
        .unwrap();
        let r = aliases(&p, &[2], || false).unwrap();
        assert_eq!(r.columns, [0, 2, 3]);
        assert_eq!(r.problem.constraints().values(), &[4., -2., -1.]);
    }

    #[test]
    fn signs_compose_before_translating_the_last_integer() {
        let p = chain();
        let ids = [4, 4];
        let r = aliases(&p, &ids, || false).unwrap();
        assert_eq!(r.columns, [4]);
        assert_eq!(r.integers, [0, 0]);
        assert_eq!(r.problem.objective(), [4.]);
        assert_eq!(r.problem.num_rows(), 1);
        assert_eq!(r.problem.constraints().row(0).1, [3.]);
        assert_eq!(r.problem.row_bounds().upper(), [18.]);
        let x = [-5., 5., -5., -5., 5.];
        assert_eq!(r.expand(&p, vec![5.]), x);
        let solve =
            |limit| solve_milp_with_hint(&p, &ids, Settings::default(), limit, Some(&x)).unwrap();
        assert_eq!(solve(0).incumbent.unwrap().x, x);
        let result = solve(1);
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.best_bound, Some(24.125));
        assert_eq!(result.incumbent.unwrap().x, [-6., 6., -6., -6., 6.]);

        let mut state = MilpWarmState::new();

        for _ in 0..2 {
            let result = state.solve(&p, &ids, Settings::default(), 1).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(result.incumbent.unwrap().x, [-6., 6., -6., -6., 6.]);
        }
        assert_eq!(state.seed_objective(), Some(24.125));
    }

    #[test]
    fn anchors_and_conflicting_cycles_retain_their_constraints() {
        let mut p = chain();
        // Treat the free middle coordinate as an integer too.
        let r = aliases(&p, &[1, 4], || false).unwrap();
        assert_eq!(r.columns, [1, 4]);
        assert_eq!(r.integers, [0, 1]);
        assert_eq!(r.problem.num_rows(), 2);
        assert_eq!(r.expand(&p, vec![6., 6.]), [-6., 6., -6., -6., 6.]);
        p.set_var_bounds(Bounds::free(5)).unwrap();
        let r = aliases(&p, &[1], || false).unwrap();
        assert_eq!(r.columns, [1]);

        // x=z and x=-z together force x=0, violating x >= 1.
        let p = Problem::minimize(
            vec![1., 0.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, -1.), (1, 0, 1.), (1, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![0.; 2]).unwrap(),
            Bounds::new(vec![1., f64::NEG_INFINITY], vec![2., f64::INFINITY]).unwrap(),
        )
        .unwrap();
        let r = aliases(&p, &[0], || false).unwrap();
        assert_eq!(r.problem.num_rows(), 1);
        assert_eq!(r.problem.constraints().row(0).1, [2.]);
        assert_eq!(
            solve_milp(&p, &[0], Settings::default(), 5).unwrap().status,
            MilpStatus::Infeasible
        );
    }

    #[test]
    fn bad_ids_and_stop_requests_do_not_create_partial_maps() {
        let p = chain();
        assert!(aliases(&p, &[4], || true).is_none());
        assert_eq!(
            solve_milp(&p, &[5], Settings::default(), 1).unwrap_err(),
            MilpError::InvalidColumn(5)
        );
        let r = aliases(&p, &[4], || false).unwrap();
        assert_eq!(
            r.expand_error(MilpError::InvalidDomain(0)),
            MilpError::InvalidDomain(4)
        );
    }

    #[test]
    fn rounded_costs_rows_and_near_identities_are_skipped() {
        for (c, a, b) in [
            (0.2, 0.125, 1.),
            (0.125, 0.2, 1.),
            (0.125, 0.125, 1_f64.next_up()),
        ] {
            let p = Problem::minimize(
                vec![0.1, c],
                Csr::from_triplets(2, 2, [(0, 0, -1.), (0, 1, b), (1, 0, 0.1), (1, 1, a)]).unwrap(),
                Bounds::new(vec![0., 0.], vec![0., 4.]).unwrap(),
                Bounds::free(2),
            )
            .unwrap();
            assert!(aliases(&p, &[0], || false).is_none());
        }
    }

    #[test]
    fn cancellation_in_one_row_never_erases_a_later_sum_or_the_objective() {
        // y = x and z = -x. The first row contains three contributions
        // to x, the second loses x, and the final link follows both.
        let p = Problem::minimize(
            vec![1., -3., 2., -4.],
            Csr::from_triplets(
                5,
                4,
                [
                    (0, 0, 2.),
                    (0, 1, 3.),
                    (0, 2, -2.),
                    (0, 3, 5.),
                    (1, 0, 7.),
                    (1, 1, 4.),
                    (1, 3, 7.),
                    (2, 0, 1.),
                    (2, 2, -1.),
                    (3, 2, -3.),
                    (3, 3, -2.),
                    (4, 0, -4.),
                    (4, 3, -4.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![0., 0., 0., -1., 0.], vec![8., 8., 0., 0., 0.]).unwrap(),
            Bounds::new(
                vec![0., 0., f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![1., 2., f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
        )
        .unwrap();
        let r = aliases(&p, &[0], || false).unwrap();
        let a = r.problem.constraints();
        assert_eq!(a.row_ptr(), [0, 2, 3, 4]);
        assert_eq!(a.col_idx(), [0, 1, 1, 0]);
        assert_eq!(a.values(), [-5., 3., 4., -1.]);
        assert_eq!(r.problem.objective(), [7., -3.]);
        assert_eq!(r.expand(&p, vec![1., 2.]), [1., 2., 1., -1.]);
    }

    #[test]
    fn ambiguous_joins_keep_separate_prices_and_respect_signs() {
        // Both x and y can represent z. Substituting x into the
        // third row would round the coefficient 0.1 + 0.2.
        for sign in [1., -1.] {
            for i in [0, 1] {
                let p = Problem::minimize(
                    vec![0., 0., sign],
                    Csr::from_triplets(
                        3,
                        3,
                        [
                            (i, 0, 1.),
                            (i, 2, -sign),
                            (1 - i, 1, -7.),
                            (1 - i, 2, 7. * sign),
                            (2, 0, 0.1),
                            (2, 2, 0.2 * sign),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(vec![0.; 3], vec![0., 0., 1.]).unwrap(),
                    Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY])
                        .unwrap(),
                )
                .unwrap();
                let r = aliases(&p, &[0, 1], || false).unwrap();
                assert_eq!(r.problem.constraints().row(1).1, [0.1, 0.2]);
                assert_eq!(r.problem.objective(), [0., 1.]);
                assert_eq!(r.expand(&p, vec![1., 1.]), [1., 1., sign]);
            }
        }
    }

    #[test]
    fn retain_an_integer_in_the_choice_and_price_when_ownership_is_ambiguous() {
        // A free column z can stand for either a discrete choice x or
        // a running total y. The row with y shares more terms with z.
        // Substituting x keeps the choice row entirely discrete.
        for sign in [1., -1.] {
            for x in 0..=1 {
                let y = 1 - x;

                for i in 0..=1 {
                    let p = Problem::minimize(
                        vec![0., 0., 0., 3. * sign],
                        Csr::from_triplets(
                            4,
                            4,
                            [
                                (i, x, -sign),
                                (i, 3, 1.),
                                (1 - i, y, 4.),
                                (1 - i, 3, -4. * sign),
                                (2, y, 1.),
                                (2, 2, -1.),
                                (3, 3, sign),
                                (3, 2, 1.),
                            ],
                        )
                        .unwrap(),
                        Bounds::new(vec![0., 0., -1., 1.], vec![0., 0., 1., 1.]).unwrap(),
                        Bounds::new(
                            vec![0., 0., 0., f64::NEG_INFINITY],
                            vec![1., 1., 1., f64::INFINITY],
                        )
                        .unwrap(),
                    )
                    .unwrap();
                    let r = aliases(&p, &[x, 2], || false).unwrap();
                    assert_eq!(r.integers, [x, 2]);
                    assert_eq!(r.problem.constraints().row(2).0, [x as u32, 2]);
                    assert_eq!(r.problem.objective()[x], 3.);
                    assert_eq!(r.problem.objective()[y], 0.);
                    assert_eq!(r.problem.num_rows(), 3);
                    assert_eq!(r.expand(&p, vec![1., 1., 0.]), [1., 1., 0., sign]);
                }
            }
        }
    }

    #[test]
    fn keep_distinct_sums_and_bounds_along_a_chain_of_equal_quantities() {
        // x = u = y = v = z = w. Both free variables u and v
        // could choose y independently. The same issue arises
        // when the copies hold limits instead of defining sums.
        for limits in [false, true] {
            for sign in [-1., 1.] {
                for [x, y, z, w] in [[0, 1, 2, 3], [3, 2, 1, 0], [1, 0, 3, 2]] {
                    let mut terms = vec![
                        (0, x, 1.),
                        (0, 12, -sign),
                        (1, y, 2.),
                        (1, 12, -2. * sign),
                        (2, y, -1.),
                        (2, 13, sign),
                        (3, z, 3.),
                        (3, 13, -3. * sign),
                        (4, z, 1.),
                        (4, w, -1.),
                    ];

                    let mut c = vec![0.; 14];

                    for (i, (k, a)) in [(x, 1.), (12, sign), (13, sign), (w, 1.)]
                        .into_iter()
                        .enumerate()
                    {
                        let (owner, slope) = if limits {
                            terms.push((9 + i, k, a));
                            ([x, y, z, w][i], 1.)
                        } else {
                            (k, a)
                        };
                        terms.extend([
                            (5 + i, owner, slope),
                            (5 + i, 4 + i, 1.),
                            (5 + i, 8 + i, -1.),
                        ]);
                        c[8 + i] = 1.;
                    }

                    let mut lo = vec![0.; 14];
                    let mut hi = vec![1.; 14];
                    lo[12..].fill(f64::NEG_INFINITY);
                    hi[12..].fill(f64::INFINITY);

                    let rows = if limits { 13 } else { 9 };
                    let mut lower = vec![0.; rows];

                    let mut upper = vec![0.; rows];
                    lower[9..].fill(f64::NEG_INFINITY);
                    upper[9..].fill(0.75);
                    let p = Problem::minimize(
                        c,
                        Csr::from_triplets(rows, 14, terms).unwrap(),
                        Bounds::new(lower, upper).unwrap(),
                        Bounds::new(lo, hi).unwrap(),
                    )
                    .unwrap();
                    let reduced = aliases(&p, &[], || false).unwrap();

                    for (i, j) in [x, y, z, w].into_iter().enumerate() {
                        let (cols, coef) = reduced.problem.constraints().row(3 + i);
                        assert_eq!(cols, [j as u32, 4 + i as u32, 8 + i as u32]);
                        assert_eq!(coef, [1., 1., -1.]);

                        if limits {
                            let (cols, coef) = reduced.problem.constraints().row(7 + i);
                            assert_eq!(cols, [j as u32]);
                            assert_eq!(coef, [1.]);
                        }
                    }

                    let mut point = vec![0.5; 12];
                    point[8..].fill(1.);
                    let full = reduced.expand(&p, point);
                    assert_eq!(&full[12..], &[0.5 * sign; 2]);
                }
            }
        }
    }

    #[test]
    fn ambiguous_gate_preserves_an_inequality_pair_and_a_balance_column() {
        // With zero demand, production and ending stock are equal.
        // Their free copy also appears in a gate. Keep both that
        // gate and the capacity inequality on production, leaving
        // stock in the two consecutive balances.
        for sign in [1., -1.] {
            for x in 0..=1 {
                let stock = 1 - x;

                for i in 0..=1 {
                    let p = Problem::minimize(
                        vec![0., 0., 1., 0., 0., 0.],
                        Csr::from_triplets(
                            5,
                            6,
                            [
                                (i, x, 1.),
                                (i, 5, -sign),
                                (1 - i, stock, -2.),
                                (1 - i, 5, 2. * sign),
                                (2, stock, 1.),
                                (2, 3, 1.),
                                (3, x, 1.),
                                (3, 3, 1.),
                                (3, 4, 1.),
                                (4, 5, sign),
                                (4, 2, -6.),
                            ],
                        )
                        .unwrap(),
                        Bounds::new(
                            vec![0., 0., 4., f64::NEG_INFINITY, f64::NEG_INFINITY],
                            vec![0., 0., 4., 7., 0.],
                        )
                        .unwrap(),
                        Bounds::new(
                            vec![0., 0., 0., 0., 0., f64::NEG_INFINITY],
                            vec![6., 6., 1., 4., 4., f64::INFINITY],
                        )
                        .unwrap(),
                    )
                    .unwrap();
                    let r = aliases(&p, &[2], || false).unwrap();
                    assert_eq!(r.problem.constraints().row(3).0, [x as u32, 2]);
                    assert_eq!(
                        r.expand(&p, vec![2., 2., 1., 2., 1.]),
                        [2., 2., 1., 2., 1., 2. * sign]
                    );
                }
            }
        }
    }

    #[test]
    fn leave_a_private_slack_attached_to_one_row() {
        for sign in [1., -1.] {
            for x in 0..=1 {
                let slack = 1 - x;

                for i in 0..=1 {
                    // A free copy of x participates in a balance and
                    // defines a nonnegative slack. Keep the two uses
                    // of x together so the slack can be projected.
                    let mut upper = vec![f64::INFINITY; 4];
                    upper[x] = 2.;
                    upper[2] = 1.;
                    let p = Problem::minimize(
                        vec![0., 0., 1., 0.],
                        Csr::from_triplets(
                            4,
                            4,
                            [
                                (i, x, 1.),
                                (i, 3, -sign),
                                (1 - i, slack, -3.),
                                (1 - i, 3, 3. * sign),
                                (2, x, 1.),
                                (3, 3, sign),
                                (3, 2, 1.),
                            ],
                        )
                        .unwrap(),
                        Bounds::new(vec![0., 0., 0., 1.], vec![0., 0., 1., 1.]).unwrap(),
                        Bounds::new(vec![0., 0., 0., f64::NEG_INFINITY], upper).unwrap(),
                    )
                    .unwrap();
                    let r = aliases(&p, &[2], || false).unwrap();
                    assert_eq!(r.problem.num_rows(), 3);
                    assert_eq!(r.problem.constraints().row(2).0, [x as u32, 2]);
                    assert_eq!(r.problem.constraints().row(2).1, [1., 1.]);
                    assert_eq!(r.expand(&p, vec![1., 1., 0.]), [1., 1., 0., sign]);
                }
            }
        }
    }

    #[test]
    fn pure_join_uses_the_most_connected_survivor_in_either_order() {
        for center in 0..3 {
            for reverse in [false, true] {
                let mut entries = vec![(3, center, 1.)];

                for j in 0..3 {
                    let i = if reverse { 2 - j } else { j };
                    entries.extend([(i, j, 1.), (i, 3, -1.)]);
                }

                let p = Problem::minimize(
                    vec![0.; 4],
                    Csr::from_triplets(4, 4, entries).unwrap(),
                    Bounds::new(vec![0.; 4], vec![0., 0., 0., 1.]).unwrap(),
                    Bounds::new(
                        vec![0., 0., 0., f64::NEG_INFINITY],
                        vec![1., 1., 1., f64::INFINITY],
                    )
                    .unwrap(),
                )
                .unwrap();
                let r = aliases(&p, &[0, 1, 2], || false).unwrap();
                assert_eq!(r.problem.num_rows(), 3);

                for i in 0..2 {
                    assert!(r.problem.constraints().row(i).0.contains(&(center as u32)));
                }
            }
        }
    }

    #[test]
    fn signed_chains_preserve_every_integer_slice() {
        use crate::pdlp::milp::candidate;
        // Two assignments meet at a free column, and a chain of
        // free columns connects the second and third assignments.
        let edges = [(0, 3), (1, 3), (1, 4), (4, 5), (5, 2)];
        let ids = [0, 1, 2];

        for mask in 0..64 {
            let sign = |i: usize| if mask & (1 << i) == 0 { 1. } else { -1. };
            let mut entries = Vec::new();

            for (i, &(j, k)) in edges.iter().enumerate() {
                let r = if mask < 32 { i } else { 4 - i };
                let a = [0.25, 1., 2., -3., -7.][i];
                entries.extend([(r, j, a), (r, k, -a * sign(i))]);
            }
            entries.extend([(5, 3, 1.), (5, 4, 2.), (5, 5, -1.), (5, 1, 3.)]);
            let p = Problem::minimize(
                vec![1., 2., 3., -1., -2., 1.],
                Csr::from_triplets(6, 6, entries).unwrap(),
                Bounds::new(vec![0., 0., 0., 0., 0., -3.], vec![0., 0., 0., 0., 0., 2.]).unwrap(),
                Bounds::new(
                    [[-1.; 3], [f64::NEG_INFINITY; 3]].concat(),
                    [[1.; 3], [f64::INFINITY; 3]].concat(),
                )
                .unwrap(),
            )
            .unwrap();
            let r = aliases(&p, &ids, || false).unwrap();
            assert_eq!(r.columns, ids);

            for code in 0..27 {
                let x = f64::from(code % 3 - 1);
                let y = f64::from(code / 3 % 3 - 1);
                let z = f64::from(code / 9 - 1);
                let original = vec![x, y, z, sign(0) * x, sign(2) * y, sign(4) * z];
                let prior = candidate(&p, original, &ids, 0.);
                let after = candidate(&r.problem, vec![x, y, z], &r.integers, 0.);
                assert_eq!(prior.map(|p| p.objective), after.map(|p| p.objective));
            }
        }
    }
}
