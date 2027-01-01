//! Price a family of conflicting switches as a weighted cover.
//! Every cover is only a necessary condition. It gives an optimum
//! when the selected switches admit a point in the original rows.

use super::super::{Incumbent, assess_point, set_cover::masks, units};
use super::{Gate, Problem, bits, rows};

mod domain;

fn conflicts(
    gates: &[Gate],
    side: usize,
    storage: &mut [u128],
    stop: &impl Fn() -> bool,
) -> Option<usize> {
    let (left, right) = gates.split_at(side);
    let mut count = 0;
    let mut insert = |mask| {
        *storage.get_mut(count)? = mask;
        count += 1;
        Some(())
    };

    for (u, g) in right.iter().enumerate() {
        for i in bits(u64::from(g.conflicts)) {
            insert((1 << i) | (1 << (side + u)))?;
        }
    }

    // An irreducible four-way conflict cannot contain a known
    // opposing pair. Skip both endpoints of any such pair.
    for (i, a) in left.iter().enumerate() {
        for (j, b) in left[..i].iter().enumerate() {
            if stop() {
                return None;
            }

            let two = (1 << i) | (1 << j);
            let sum = a.terms.pair(b.terms);

            for (u, g) in right.iter().enumerate() {
                if g.conflicts & two != 0 {
                    continue;
                }

                let Some(need) = sum.remaining(g.terms) else {
                    continue;
                };

                for (v, h) in right[..u].iter().enumerate() {
                    if h.conflicts & two == 0 && need.opposes(h.terms) {
                        insert(u128::from(two) | (1 << (side + u)) | (1 << (side + v)))?;
                    }
                }
            }
        }
    }

    Some(count)
}

fn propose(
    p: &Problem,
    gates: &[Gate],
    selected: u128,
    layout: &rows::Layout,
    mut check: impl FnMut(&[f64; 64]) -> Option<Incumbent>,
) -> Option<Incumbent> {
    let bounds = p.var_bounds();
    let mut positive = 0;
    let mut negative = 0;

    for (i, g) in gates.iter().enumerate() {
        if selected & (1 << i) == 0 {
            positive |= g.terms.positive;
            negative |= g.terms.negative;
        }
    }

    // Work in nonnegative distances from the nearest endpoints.
    // Pick a central threshold, maximize the coordinates that can
    // only help, then share remaining deficits over helpful terms.
    let columns = &layout.columns[..layout.count];
    let pivot = layout.pivot;
    let mut caps = [0.; 64];

    for (k, &j) in columns.iter().enumerate() {
        caps[k] = bounds.upper()[j] - bounds.lower()[j];
    }
    let mid = caps[pivot] * 0.5;

    for threshold in [mid.ceil(), mid, mid.floor()] {
        let mut amount = [0.; 64];

        for k in bits(positive & !negative) {
            amount[k] = caps[k];
        }
        amount[pivot] = threshold.min(caps[pivot]);

        for (i, g) in gates.iter().enumerate() {
            if selected & (1 << i) != 0 {
                continue;
            }

            let sum = |set| bits(set).map(|k| amount[k]).sum::<f64>();
            let need = g.margin + sum(g.terms.negative) - sum(g.terms.positive);
            let free = g.terms.positive & !(1 << pivot);

            if need > 0. && free != 0 {
                let step = need / f64::from(free.count_ones());

                for k in bits(free) {
                    amount[k] = (amount[k] + step).min(caps[k]);
                }
            }
        }

        if let Some(point) = check(&amount) {
            return Some(point);
        }
    }
    None
}

// Only the final point is allocated. Every candidate has to meet
// all original rows, including sides unused by the cover.
fn lift(
    p: &Problem,
    ids: &[usize],
    gates: &[Gate],
    selected: u128,
    layout: &rows::Layout,
    amount: &[f64; 64],
) -> Option<Incumbent> {
    let bounds = p.var_bounds();
    let mut x = [0.; masks::WIDTH + 64];
    let x = &mut x[..p.num_vars()];
    let upper = |j: usize| bounds.upper()[j].abs() < bounds.lower()[j].abs();

    for (j, value) in x.iter_mut().enumerate() {
        *value = if upper(j) {
            bounds.upper()[j]
        } else {
            bounds.lower()[j]
        };
    }

    for (i, g) in gates.iter().enumerate() {
        let paid = selected & (1 << i) != 0;
        x[g.column] = f64::from(paid != g.reversed);
    }

    for (k, &j) in layout.columns[..layout.count].iter().enumerate() {
        if upper(j) {
            x[j] -= amount[k];
        } else {
            x[j] += amount[k];
        }
    }

    let (objective, violation) = assess_point(p, p.row_bounds(), x, ids, 0.)?;
    Some(Incumbent {
        x: x.to_vec(),
        objective,
        violation,
    })
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = ids.len();

    if !(4..=masks::WIDTH).contains(&n)
        || !(n..=4096).contains(&p.num_rows())
        || p.constraints().nnz() > 65536
        || !(n + 1..=n + 64).contains(&p.num_vars())
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || stop()
    {
        return None;
    }

    // The cover accounts for the complete objective up to a constant
    // only when there are no other priced columns.
    if p.objective().iter().filter(|&&c| c != 0.).count() != n {
        return None;
    }

    let mut storage = [Gate::default(); masks::WIDTH];
    let gates = &mut storage[..n];
    let layout = rows::cover(p, ids, gates, &stop)?;
    let tick = units::price_unit(gates.iter().map(|g| Some(g.price)))?;
    let mut cost = [0; masks::WIDTH];

    for (c, g) in cost.iter_mut().zip(gates.iter()) {
        let price = units::quotient(g.price, tick)?;

        if price.fract() != 0. || price > f64::from(u32::MAX) {
            return None;
        }

        *c = price as u32;
    }

    let mut edges = [0; masks::LIMIT];
    let count = conflicts(gates, layout.side, &mut edges, &stop)?;
    let mut work = 1 << 20;
    let mut selected = masks::minimum(&cost[..n], &edges[..count], &mut work, &stop)?;
    let check = |paid, amount: &[f64; 64]| lift(p, ids, gates, paid, &layout, amount);

    if let Some(point) = propose(p, gates, selected, &layout, |x| check(selected, x)) {
        return Some(point);
    }

    let original = domain::Domain::read(p, &layout)?;

    let start = original.conflicts(gates, &mut edges, count);

    if start > count {
        selected = masks::minimum(&cost[..n], &edges[..start], &mut work, &stop)?;
    }

    const LEARN: usize = 32;
    for slot in start..start + LEARN {
        if stop() {
            return None;
        }

        let mut trial = original;
        let mut conflict = trial.tighten::<true>(gates, selected);

        if conflict == 0 {
            if let Some(point) =
                trial.witness(gates, selected, &layout, &stop, |x| check(selected, x))
            {
                return Some(point);
            }
            conflict = trial.separate(&original, gates, selected, &stop)?;
        }

        // Every feasible payment must hit this set. Reprice the
        // cover from scratch and discard all conditional bounds.
        // Spend extra work reducing conflicts only after the
        // ordinary loop has used half its clause budget.
        if slot - start >= LEARN / 2 {
            conflict = original.shrink(gates, conflict, &stop);
        }

        *edges.get_mut(slot)? = conflict;
        selected = masks::minimum(&cost[..n], &edges[..=slot], &mut work, &stop)?;
    }
    None
}
