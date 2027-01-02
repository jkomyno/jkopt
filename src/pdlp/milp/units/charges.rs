//! A price on a balance can obscure the original pattern of zero costs.
//! Look for a sparse representative of the objective modulo equalities.
//! The choice of multiplier is heuristic. The substitution itself is exact.

mod shared;

use super::super::{
    reduce::exact,
    rounding::{product, sum, two_sum},
};
use super::{Problem, parts, quotient};

// A leaf of the input equations gives a price independently of
// the order of elimination. A shared column becomes a leaf only
// after its other rows have already chosen their prices.
#[derive(Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
enum Role {
    PrivateSwitch,
    PrivateInteger,
    Integer,
    PrivateContinuous,
    // These shared flows also appear outside the balance system.
    External,
    #[default]
    Shared,
}

#[derive(Clone, Copy, Default)]
struct Column {
    // At most one occurrence per row and at most 32768 rows.
    degree: u16,
    role: Role,
    // Widest unit balance using this shared flow.
    width: u8,
}

// A column in just one remaining equation nominates the multiplier
// that removes its price. Prefer a strict majority. Two disagreeing
// votes can come from opposite charges with one variable fixed to
// zero. Center the pair instead of choosing one orientation.
fn proposal(mut votes: impl Iterator<Item = (f64, bool)> + Clone) -> Option<f64> {
    let check = votes.clone();
    let (a, fixed) = votes.next()?;
    let Some((b, other)) = votes.next() else {
        return Some(a);
    };

    // Cancel unequal pairs. A strict majority survives. When the
    // remaining count alone is inconclusive, verify with one scan.
    let mut choice = a;
    let mut support = if a == b { 2 } else { 0 };
    let mut n = 2;

    for (price, _) in votes {
        n += 1;

        if support == 0 {
            choice = price;
            support = 1;
        } else if price == choice {
            support += 1;
        } else {
            support -= 1;
        }
    }

    if n == 2 && (fixed || other) {
        return Some(a * 0.5 + b * 0.5);
    }

    if support != 0
        && choice != 0.
        && (support > n / 2 || check.filter(|&(v, _)| v == choice).count() > n / 2)
    {
        Some(choice)
    } else {
        Some(0.)
    }
}

// Short significands are common in changes of units. Two 26-bit
// inputs can be multiplied without losing a significand bit. All
// operations still need an explicit exactness check.
fn compact(v: f64) -> bool {
    v.is_normal() && parts(v).0 < 1 << 26
}

fn update(old: f64, weight: f64, value: f64) -> Option<f64> {
    exact(sum(old, exact(product(weight, value))?))
}

// Every proposed price change goes through the same exact check.
// Partial offsets can need an extra bit until opposite charges
// cancel. Keep the error of each addition until the final sum.
struct Prices {
    cost: Vec<f64>,
    offset: f64,
    tail: f64,
}

impl Prices {
    fn new(p: &Problem) -> Self {
        Self {
            cost: p.objective().to_vec(),
            offset: p.offset(),
            tail: 0.,
        }
    }

    fn remove(&mut self, p: &Problem, row: usize, weight: f64) -> Option<()> {
        if weight == 0. {
            return Some(());
        }
        let term = exact(product(weight, p.row_bounds().lower()[row]))?;
        let (next, loss) = two_sum(self.offset, term);
        self.tail = exact(sum(self.tail, loss))?;
        self.offset = next;
        let (js, a) = p.constraints().row(row);

        for (&j, &value) in js.iter().zip(a) {
            let price = &mut self.cost[j as usize];
            *price = update(*price, -weight, value)?;
        }
        Some(())
    }

    fn sparser(&self, p: &Problem) -> bool {
        let priced = |v: &[f64]| v.iter().filter(|&&c| c != 0.).count();
        priced(&self.cost) < priced(p.objective())
    }

    fn finish(self, p: &Problem) -> Option<Problem> {
        let mut q = p
            .clone()
            .with_offset(exact(sum(self.offset, self.tail))?)
            .ok()?;
        q.set_objective(self.cost).ok()?;
        Some(q)
    }
}

// Removing a charge on a private total can leave the same cost on
// several external flows. Move it back only if every external term
// agrees and those terms form a strict majority. This always removes
// more prices than it can introduce. Keep integer prices untouched.
fn external_charge(col: &[Column], cost: &[f64], js: &[u32], coeff: &[f64]) -> Option<f64> {
    if js.len() < 3 {
        return None;
    }

    let mut common = None;
    let mut count = 0;
    let mut private = false;

    for (&j, &a) in js.iter().zip(coeff) {
        let j = j as usize;

        match col[j].role {
            Role::External => {
                let q = quotient(cost[j], a)?;

                if !compact(q) || common.replace(q).is_some_and(|v| v != q) {
                    return None;
                }

                count += 1;
            }
            Role::PrivateContinuous => private = true,
            Role::Shared => (),
            _ => return None,
        }
    }

    common.filter(|_| private && count > js.len() / 2)
}

fn equations(p: &Problem) -> impl Iterator<Item = usize> + '_ {
    let rows = p.row_bounds();
    (0..p.num_rows()).filter(|&i| rows.lower()[i] == rows.upper()[i])
}

// A price may have a long significand inherited from the column.
// A short exact ratio gives the same evidence of a shared charge
// as a short price, even before allocating incidence counts.
pub(in crate::pdlp::milp) fn shared_costs(p: &Problem) -> bool {
    let a = p.constraints();
    p.num_vars() <= 32768
        && p.num_rows() <= 32768
        && a.nnz() <= 262144
        && equations(p).any(|i| {
            let (js, vs) = a.row(i);
            js.len() >= 2
                && js
                    .iter()
                    .zip(vs)
                    .filter(|&(&j, &v)| {
                        let c = p.objective()[j as usize];
                        compact(c) || c != 0. && quotient(c, v).is_some_and(compact)
                    })
                    .count()
                    > js.len() / 2
        })
}

// A shared flow can appear in both a supply balance and an
// individual order. Prefer the side collecting more distinct flows
// when both sides have a private terminal quantity. Once the wider
// chains are priced, each external flow can vote on its other row.
fn wider_balances(p: &Problem, rows: &[u16], col: &mut [Column]) -> bool {
    let mut differs = false;

    for &i in rows {
        let (js, a) = p.constraints().row(i as usize);

        if !(3..=usize::from(u8::MAX)).contains(&js.len()) || a.iter().any(|x| x.abs() != 1.) {
            return false;
        }

        let mut terms = 0;

        for &j in js {
            let c = &col[j as usize];

            match c.role {
                Role::External if c.degree == 2 => terms += 1,
                Role::PrivateContinuous | Role::Shared if c.degree <= 2 => (),
                _ => return false,
            }
        }
        if terms < 2 || !(1..=2).contains(&(js.len() - terms)) {
            return false;
        }

        for &j in js {
            let c = &mut col[j as usize];

            if c.role == Role::External {
                differs |= c.width != 0 && usize::from(c.width) != terms;
                c.width = c.width.max(terms as u8);
            }
        }
    }

    differs
}

pub(super) fn restore(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Problem> {
    if stop() || !shared_costs(p) {
        return None;
    }
    let a = p.constraints();
    let vars = p.var_bounds();

    let mut col = vec![Column::default(); p.num_vars()];

    for &j in ids {
        col[j].role = Role::Integer;
    }

    let mut rows = Vec::with_capacity(equations(p).count());

    for i in 0..p.num_rows() {
        if i.is_multiple_of(256) && stop() {
            return None;
        }
        let (js, _) = a.row(i);

        if p.row_bounds().lower()[i] != p.row_bounds().upper()[i] {
            for &j in js {
                let t = &mut col[j as usize];

                if t.role == Role::Shared {
                    t.role = Role::External;
                }
            }

            continue;
        }

        // A singleton equation can price the endpoint of a chain.
        // Count it so that endpoint cannot vote on the adjacent link.
        if js.is_empty() {
            continue;
        }

        rows.push(i as u16);

        for &j in js {
            col[j as usize].degree += 1;
        }
    }

    for (j, t) in col.iter_mut().enumerate() {
        if t.degree == 1 {
            t.role = if t.role != Role::Integer {
                Role::PrivateContinuous
            } else if super::reduce::consecutive(vars.lower()[j], vars.upper()[j]) {
                Role::PrivateSwitch
            } else {
                Role::PrivateInteger
            };
        }
    }

    let mut prices = Prices::new(p);

    if shared::cancel(p, &rows, &col, &mut prices, &stop) {
        return if stop() { None } else { prices.finish(p) };
    }

    let external = col.iter().any(|v| v.role == Role::External && v.degree > 1);
    let wider = external && wider_balances(p, &rows, &mut col);
    let mut left = 1_048_576usize;

    // Price private switches before wider integer quantities.
    // Once those are exhausted, new integer leaves can expose
    // the charges on continuous flows. Only the last pass needs
    // to choose arbitrary anchors in closed networks.
    for layer in [
        Role::PrivateSwitch,
        Role::PrivateInteger,
        Role::Integer,
        Role::PrivateContinuous,
        Role::External,
        Role::Shared,
    ] {
        if layer != Role::Shared && !col.iter().any(|v| v.degree != 0 && v.role == layer) {
            continue;
        }

        let supply = wider && layer == Role::PrivateContinuous;

        while !rows.is_empty() {
            if stop() {
                return None;
            }

            let mut first = 0;
            let mut anchor = (0, 0);
            let mut progress = false;

            for processed in 0..rows.len() {
                let row = usize::from(rows[first]);
                let (js, coeff) = a.row(row);
                left = left.checked_sub(js.len())?;

                if processed.is_multiple_of(256) && stop() {
                    return None;
                }

                if supply {
                    let n = js
                        .iter()
                        .filter(|&&j| col[j as usize].role == Role::External)
                        .count();

                    if js.iter().any(|&j| usize::from(col[j as usize].width) > n) {
                        first += 1;
                        continue;
                    }
                }

                let votes = js.iter().zip(coeff).filter_map(|(&j, &value)| {
                    let j = j as usize;

                    let eligible = if supply {
                        // A shared inventory becomes a leaf when its
                        // later balance has already been processed.
                        col[j].role != Role::External
                    } else {
                        col[j].role <= layer
                    };

                    if col[j].degree != 1
                        || !eligible
                        || (vars.lower()[j].is_infinite() && vars.upper()[j].is_infinite())
                    {
                        return None;
                    }

                    // Ignore fine residuals that would spread long
                    // significands to the rest of the equality.
                    let q = quotient(prices.cost[j], value)
                        .filter(|&v| compact(v))
                        .unwrap_or(0.);

                    Some((q, vars.lower()[j] == 0. && vars.upper()[j] == 0.))
                });

                let Some(choice) = proposal(votes) else {
                    if layer == Role::Shared {
                        let pairs = js.iter().filter(|&&j| col[j as usize].degree == 2).count();

                        if pairs > anchor.0 {
                            anchor = (pairs, first);
                        }
                    }

                    first += 1;
                    continue;
                };

                prices.remove(p, row, choice)?;

                for &j in js {
                    col[j as usize].degree -= 1;
                }

                rows.swap_remove(first);
                progress = true;
            }

            if !progress {
                // In a closed network only potential differences
                // matter. Set one price to zero where this exposes
                // the most new leaves. It is safe to do so even
                // outside networks since no coefficient changes.
                if layer != Role::Shared || anchor.0 == 0 {
                    break;
                }

                for &j in a.row(usize::from(rows.swap_remove(anchor.1))).0 {
                    col[j as usize].degree -= 1;
                }
            }
        }
    }

    if external {
        for (k, i) in equations(p).enumerate() {
            let (js, coeff) = a.row(i);

            if js.len() > left {
                break;
            }
            left -= js.len();

            if k.is_multiple_of(256) && stop() {
                return None;
            }

            if let Some(weight) = external_charge(&col, &prices.cost, js, coeff) {
                prices.remove(p, i, weight)?;
            }
        }
    }

    if !prices.sparser(p) || stop() {
        return None;
    }

    prices.finish(p)
}

// An exact substitution changes the price of an approximate point by the
// weighted equality residuals. If that would put the point below its lower
// bound, try one tiny step in a continuous variable retained in both costs.
// Never change the bound. Postsolve checks every original row, the actual
// price, and its distances to the previous price and bound.
pub(super) fn reconcile(
    p: &Problem,
    sparse: &Problem,
    x: &mut [f64],
    cost: &mut f64,
    tolerance: f64,
) {
    use super::super::point_objective;

    let original = point_objective(p, x);
    let delta = *cost - original;
    let tol = tolerance.min(1e-8);
    let limit = tol * cost.abs().max(1.);

    if delta == 0. || !delta.is_finite() || delta.abs() > limit {
        return;
    }

    let sign = p.sense().sign();

    if sign * delta < 0. {
        *cost = original;
        return;
    }

    // Integer coordinates have already been rounded. Prefer a large
    // price so the correction moves the quantity as little as possible.
    let vars = p.var_bounds();
    let c = p.objective();
    let best = (0..x.len())
        .filter(|&j| {
            if x[j].fract() == 0.
                || c[j] == 0.
                || sparse.objective()[j] == 0.
                || c[j].is_sign_positive() != sparse.objective()[j].is_sign_positive()
            {
                return false;
            }
            let next = x[j] + delta / c[j];
            (next - x[j]).abs() <= tol * x[j].abs().max(1.)
                && next >= vars.lower()[j]
                && next <= vars.upper()[j]
        })
        .max_by(|&j, &k| c[j].abs().total_cmp(&c[k].abs()));
    let Some(j) = best else {
        return;
    };
    let prior = x[j];
    let mut next = prior + delta / c[j];

    for _ in 0..2 {
        if next < vars.lower()[j]
            || next > vars.upper()[j]
            || (next - prior).abs() > tol * prior.abs().max(1.)
        {
            break;
        }
        x[j] = next;
        let actual = point_objective(p, x);
        let gap = sign * (actual - *cost);

        if (0. ..=limit).contains(&gap) {
            *cost = actual;
            return;
        }

        next = if sign * c[j] > 0. {
            next.next_up()
        } else {
            next.next_down()
        };
    }

    x[j] = prior;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn signed_roundoff_is_reconciled_without_touching_discrete_quantities() {
        for minimize in [true, false] {
            for sign in [1., -1.] {
                let sense = if minimize {
                    Problem::minimize
                } else {
                    Problem::maximize
                };

                let p = sense(
                    vec![1., 1., sign],
                    Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
                    Bounds::equal_to(vec![1.]).unwrap(),
                    Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
                )
                .unwrap()
                .with_offset(-1.)
                .unwrap();
                let q = restore(&p, &[0], || false).unwrap();

                for drift in [-1e-13, 1e-13] {
                    let mut x = vec![0., 1. + drift, 0.5];
                    let mut price = sign * 0.5;
                    reconcile(&p, &q, &mut x, &mut price, 1e-8);
                    let point = super::super::super::candidate(&p, x, &[0], 1e-8).unwrap();
                    assert_eq!(point.x[0], 0.);
                    assert_eq!(point.x[1], 1. + drift);
                    assert_eq!(price, point.objective);
                    assert!((0. ..=2e-13).contains(&(p.sense().sign() * (price - sign * 0.5))));
                }

                let mut x = [0., 0.9, 0.5];
                let mut price = sign * 0.5;
                reconcile(&p, &q, &mut x, &mut price, 1e-8);
                assert_eq!(x, [0., 0.9, 0.5]);
                assert_eq!(price, sign * 0.5);
            }
        }
    }

    #[test]
    fn no_step_can_leave_the_box_or_move_an_integer() {
        let p = chain(-1.5);
        let q = restore(&p, &[0, 1], || false).unwrap();
        let mut x = [1., 0., 0., 0.5 - 1e-13, 1.];
        let mut price = 5.;
        reconcile(&p, &q, &mut x, &mut price, 1e-8);
        assert_eq!(x, [1., 0., 0., 0.5 - 1e-13, 1.]);
        assert_eq!(price, 5.);
    }

    #[test]
    fn zero_price_slack_keeps_its_balance_until_the_cost_is_recovered() {
        // Two shortages cost one per unit. Subtracting the first balance
        // and adding twice the second cancels one shortage price.
        let p = Problem::minimize(
            vec![4., 2., 1., 0., -2., 3., 1.],
            Csr::from_triplets(
                2,
                7,
                [
                    (0, 0, 2.),
                    (0, 1, 2.),
                    (0, 2, 7.),
                    (0, 3, 1.),
                    (0, 4, 1.),
                    (1, 0, 3.),
                    (1, 1, 2.),
                    (1, 2, 4.),
                    (1, 5, 1.),
                    (1, 6, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![7., 5.]).unwrap(),
            Bounds::new(
                vec![0.; 7],
                vec![1., 1., 1., f64::INFINITY, 0., f64::INFINITY, 0.],
            )
            .unwrap(),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap();

        let ids = [0, 1, 2];
        assert!(super::super::reduce::project(&p, &ids, || false).is_some());
        let q = restore(&p, &ids, || false).unwrap();
        assert_eq!(q.objective(), &[0., 0., 0., 1., -1., 1., -1.]);
        assert_eq!(q.offset(), 0.);
        let answer = crate::solve_milp(&p, &ids, crate::Settings::default(), 1).unwrap();
        assert_eq!(answer.status, crate::MilpStatus::Optimal);
        assert_eq!(answer.best_bound, Some(1.));
        assert_eq!(answer.incumbent.unwrap().objective, 1.);
        assert_eq!(answer.nodes, 0);
    }

    #[test]
    fn inventory_chains_recover_prices_from_wider_signed_balances() {
        // Each stream has several shipment columns per date, all of
        // which also appear in one wide inventory balance and an
        // inequality. Move independent charges onto every balance.
        for n in 2usize..=5 {
            for days in 2..=4 {
                for seed in 0..8 {
                    let trucks = 2 + seed % 3;
                    let m = (n + 1) * days;
                    let width = m + n * days * trucks;

                    let mut lo = vec![f64::NEG_INFINITY; m + 1];

                    let mut hi = vec![90.; m + 1];
                    let mut matrix = Vec::new();

                    let mut original = vec![0.; width];

                    let mut cost = vec![0.; width];
                    let mut offset = 7.;

                    for t in 0..days {
                        for i in 0..=n {
                            let j = t * (n + 1) + i;
                            let row = if seed % 2 == 0 { j } else { m - 1 - j };
                            let sign = if (j + seed).is_multiple_of(3) {
                                -1.
                            } else {
                                1.
                            };

                            let fee = (2 * j + seed + 1) as f64 * sign;
                            lo[row] = sign * (i + 1) as f64;
                            hi[row] = lo[row];
                            offset -= fee * lo[row];

                            if i < n {
                                original[j] = (j + 5) as f64;
                                cost[j] += original[j];
                            }

                            let mut add = |col: usize, v: f64| {
                                matrix.push((row, col, sign * v));
                                cost[col] += fee * sign * v;
                            };
                            add(j, 1.);

                            if t > 0 {
                                add(j - n - 1, -1.);
                            }

                            for u in 0..n * trucks {
                                let col = m + t * n * trucks + u;

                                if i == n || i == u % n {
                                    add(col, 1.);
                                }
                            }
                        }
                    }

                    for col in m..width {
                        matrix.push((m, col, 1.));
                    }

                    let p = Problem::minimize(
                        cost,
                        Csr::from_triplets(m + 1, width, matrix).unwrap(),
                        Bounds::new(lo, hi).unwrap(),
                        Bounds::new(vec![0.; width], vec![100.; width]).unwrap(),
                    )
                    .unwrap()
                    .with_offset(offset)
                    .unwrap();
                    let q = restore(&p, &[], || false).unwrap();
                    assert_eq!(q.objective(), original, "{n} {days} {seed}");
                    assert_eq!(q.offset(), 7.);
                }
            }
        }
    }

    fn chain(offset: f64) -> Problem {
        Problem::minimize(
            vec![-0.5, -0.5, 1.5, 4., 5.],
            Csr::from_triplets(
                2,
                5,
                [(0, 0, 1.), (0, 1, 1.), (0, 2, 1.), (1, 2, 1.), (1, 3, 2.)],
            )
            .unwrap(),
            Bounds::equal_to(vec![1., 1.]).unwrap(),
            Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
        )
        .unwrap()
        .with_offset(offset)
        .unwrap()
    }

    #[test]
    fn integer_leaves_expose_exact_flow_prices_with_an_offset() {
        let p = chain(-1.5);
        let q = restore(&p, &[0, 1], || false).unwrap();
        assert_eq!(q.objective(), &[0., 0., 0., 0., 5.]);
        assert_eq!(q.offset(), 0.);

        for mut x in [
            [1., 0., 0., 0.5, 0.],
            [0., 1., 0., 0.5, 0.],
            [0., 0., 1., 0., 0.],
        ] {
            for y in [0., 0.25, 1.] {
                x[4] = y;
                assert_eq!(q.objective_value(&x), p.objective_value(&x));
            }
        }

        assert!(restore(&q, &[0, 1], || false).is_none());
    }

    #[test]
    fn only_a_common_external_charge_moves_back_to_a_private_total() {
        // 2x-3y+t=10, x+u=3, y+v=4. Both flows also have
        // independent limits. The price is 2t plus a fee on y.
        let inf = f64::INFINITY;

        for [a, b, c] in [[0, 1, 2], [2, 1, 0]] {
            for fee in [0., 0.5] {
                let mut rhs = vec![0.; 3];
                rhs[a] = 10.;
                rhs[b] = 3.;
                rhs[c] = 4.;
                let mut lo = rhs.clone();
                lo.extend([-inf, -inf]);
                rhs.extend([8., 8.]);
                let p = Problem::minimize(
                    vec![2.5, fee - 4., 3., 0.5, -1.],
                    Csr::from_triplets(
                        5,
                        5,
                        [
                            (a, 0, 2.),
                            (a, 1, -3.),
                            (a, 2, 1.),
                            (b, 0, 1.),
                            (b, 3, 1.),
                            (c, 1, 1.),
                            (c, 4, 1.),
                            (3, 0, 1.),
                            (4, 1, 1.),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(lo, rhs).unwrap(),
                    Bounds::new(vec![0.; 5], vec![inf; 5]).unwrap(),
                )
                .unwrap()
                .with_offset(-7.5)
                .unwrap();
                let q = restore(&p, &[], || false).unwrap();

                if fee == 0. {
                    assert_eq!(q.objective(), [0., 0., 2., 0., 0.]);
                    assert_eq!(q.offset(), 0.);
                } else {
                    assert_eq!(q.objective(), [-4., 6. + fee, 0., 0., 0.]);
                    assert_eq!(q.offset(), 20.);
                }

                for x in 0..=3 {
                    for y in 0..=4 {
                        let (x, y) = (f64::from(x), f64::from(y));
                        let z = [x, y, 10. - 2. * x + 3. * y, 3. - x, 4. - y];
                        assert_eq!(p.objective_value(&z), q.objective_value(&z));
                    }
                }
            }
        }
    }

    #[test]
    fn original_leaves_price_their_balances_in_either_order() {
        // x+y=2z, x-y=-2w. Charging the balances at 2 and 1
        // disguises 3x+3y. The shared bits must not outvote z
        // just because their other balance was processed first.
        for first in [0, 1] {
            let other = 1 - first;
            let p = Problem::minimize(
                vec![6., 4., -4., 2.],
                Csr::from_triplets(
                    2,
                    4,
                    [
                        (first, 0, 1.),
                        (first, 1, 1.),
                        (first, 2, -2.),
                        (other, 0, 1.),
                        (other, 1, -1.),
                        (other, 3, 2.),
                    ],
                )
                .unwrap(),
                Bounds::equal_to(vec![0.; 2]).unwrap(),
                Bounds::new(vec![0.; 4], vec![1., 1., 3., 3.]).unwrap(),
            )
            .unwrap();
            let q = restore(&p, &[0, 1, 2, 3], || false).unwrap();
            assert_eq!(q.objective(), [3., 3., 0., 0.]);

            for b in [0., 1.] {
                let x = [b, b, b, 0.];
                assert_eq!(q.objective_value(&x), p.objective_value(&x));
            }
        }
    }

    #[test]
    fn exact_charge_ratios_can_have_long_coefficients() {
        // A price of -1 on a*x-y-s=0 hides the reward -y.
        // The raw price on x has a long significand. Its ratio
        // to the row coefficient is still exactly -1.
        let a = 1.1;
        let p = Problem::minimize(
            vec![-a, 0., 1.],
            Csr::from_triplets(1, 3, [(0, 0, a), (0, 1, -1.), (0, 2, -1.)]).unwrap(),
            Bounds::equal_to(vec![0.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1., 4., f64::INFINITY]).unwrap(),
        )
        .unwrap();
        let q = restore(&p, &[0, 1], || false).unwrap();
        assert_eq!(q.objective(), [0., -1., 0.]);
        let x = [1., 1., a - 1.];
        assert_eq!(p.objective_value(&x), q.objective_value(&x));
        let mut bad = p;
        bad.set_objective(vec![-a.next_up(), 0., 1.]).unwrap();
        assert!(restore(&bad, &[0, 1], || false).is_none());
    }

    #[test]
    fn an_endpoint_fixed_by_an_equation_does_not_vote_on_its_neighbor() {
        let p = Problem::minimize(
            vec![7., -3., 1.],
            Csr::from_triplets(2, 3, [(0, 0, -1.), (0, 1, 1.), (1, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![1., 1.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![4.; 3]).unwrap(),
        )
        .unwrap()
        .with_offset(-1.)
        .unwrap();
        let q = restore(&p, &[2], || false).unwrap();
        assert_eq!(q.objective(), &[0., 0., 1.]);
        assert_eq!(q.offset(), 0.);

        for y in 0..=4 {
            assert_eq!(
                q.objective_value(&[1., 2., y as f64]),
                p.objective_value(&[1., 2., y as f64])
            );
        }
    }

    #[test]
    fn a_cycle_needs_only_price_differences() {
        let p = Problem::maximize(
            vec![3., -5., 2., -7.],
            Csr::from_triplets(
                3,
                4,
                [
                    (0, 0, 1.),
                    (0, 2, -1.),
                    (1, 0, -1.),
                    (1, 1, 1.),
                    (2, 1, -1.),
                    (2, 2, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![0.; 3]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap()
        .with_offset(9.)
        .unwrap();
        let q = restore(&p, &[2, 0, 1], || false).unwrap();
        assert_eq!(q.objective(), &[0., 0., 0., -7.]);

        for x in [[1., 1., 1., 0.], [0., 0., 0., 1.]] {
            assert_eq!(q.objective_value(&x), p.objective_value(&x));
        }
    }

    #[test]
    fn opposite_charges_can_restore_the_lost_low_bit_of_an_offset() {
        let large = (1_u64 << 53) as f64;
        let instance = |b| {
            Problem::minimize(
                vec![1.; 4],
                Csr::from_triplets(2, 4, [(0, 0, 1.), (0, 1, 1.), (1, 2, 1.), (1, 3, 1.)]).unwrap(),
                Bounds::equal_to(vec![1., b]).unwrap(),
                Bounds::new(vec![-large; 4], vec![large; 4]).unwrap(),
            )
            .unwrap()
            .with_offset(large)
            .unwrap()
        };
        let q = restore(&instance(-large), &[0, 1, 2, 3], || false).unwrap();
        assert_eq!(q.objective(), &[0.; 4]);
        assert_eq!(q.offset(), 1.);
        assert!(restore(&instance(0.), &[0, 1, 2, 3], || false).is_none());
    }

    #[test]
    fn interruption_and_loss_of_a_single_bit_leave_the_model_unchanged() {
        let p = chain((1_u64 << 54) as f64);
        assert!(restore(&p, &[0, 1], || false).is_none());
        assert_eq!(p.objective(), &[-0.5, -0.5, 1.5, 4., 5.]);
        assert!(restore(&chain(0.), &[0, 1], || true).is_none());
        assert!(update(1., 1., f64::EPSILON / 2.).is_none());
        assert!(update(0., 3., 1_f64.next_up()).is_none());
        assert!(update(0., 0.5, f64::from_bits(1)).is_none());
    }

    #[test]
    fn cancellation_finds_only_strict_majorities() {
        assert_eq!(proposal(std::iter::empty()), None);

        for n in 1..=8 {
            for mut code in 0..3_usize.pow(n) {
                let votes: Vec<_> = (0..n)
                    .map(|_| {
                        let v = [-2., 0., 3.][code % 3];
                        code /= 3;
                        v
                    })
                    .collect();

                let expected = votes
                    .iter()
                    .copied()
                    .find(|&v| votes.iter().filter(|&&x| x == v).count() > votes.len() / 2)
                    .unwrap_or(0.);
                assert_eq!(
                    proposal(votes.iter().map(|&v| (v, false))),
                    Some(expected),
                    "{votes:?}"
                );
            }
        }
    }

    #[test]
    fn skip_inequalities_and_ambiguous_prices() {
        let p = chain(0.);
        let q = p
            .with_linear_rows(
                p.constraints().clone(),
                Bounds::at_most(vec![1., 1.]).unwrap(),
            )
            .unwrap();
        assert!(restore(&q, &[0, 1], || false).is_none());
        assert_eq!(proposal([(3., false), (7., false)].into_iter()), Some(0.));
        assert_eq!(proposal([(3., false), (7., true)].into_iter()), Some(5.));
    }
}
