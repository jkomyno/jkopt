//! A paid switch can release a strict inequality in nonnegative
//! distances from variable bounds. Keep one such necessary condition
//! per switch. Other constraints remain in the model.

use super::{Gate, MAX_LEFT, Problem, Signed};
use crate::pdlp::rounding::{product, quotient, sum};

pub(super) const COLUMNS: usize = 2048;

fn requirement(
    p: &Problem,
    i: usize,
    pivot: usize,
    column: usize,
    features: &mut [u64],
    count: &mut usize,
) -> Option<Gate> {
    let v = p.var_bounds();
    let b = p.row_bounds();
    let c = p.sense().sign() * p.objective()[column];
    let (cols, a) = p.constraints().row(i);
    let reversed = c < 0.;
    let sense = if (a[pivot] < 0.) == reversed { 1. } else { -1. };
    let mut need = if sense > 0. {
        b.lower()[i]
    } else {
        -b.upper()[i]
    };

    let mut terms = Signed::default();
    let mut unit = 0.;

    for (&j, &val) in cols.iter().zip(a) {
        let j = j as usize;
        let (lo, hi) = (v.lower()[j], v.upper()[j]);
        let upper = if j == column {
            reversed
        } else {
            hi.abs() < lo.abs()
        };
        let origin = if upper { hi } else { lo };
        let weight = val * sense;
        need = sum(need, -product(weight, origin).1).0;

        if j == column || lo == hi || val == 0. {
            continue;
        }
        if unit == 0. {
            unit = val.abs();
        } else if unit != val.abs() {
            return None;
        }

        if features[j] == 0 {
            features[j] = 1u64.checked_shl(*count as u32)?;
            *count += 1;
        }

        if (weight > 0.) != upper {
            terms.positive |= features[j];
        } else {
            terms.negative |= features[j];
        }
    }

    (need > 0. && need.is_finite() && unit != 0.).then_some(Gate {
        column,
        price: c.abs(),
        margin: quotient(need, unit).0,
        reversed,
        terms,
        conflicts: 0,
    })
}

pub(super) struct Layout {
    pub side: usize,
    pub base: f64,
    pub columns: [usize; 64],
    pub count: usize,
    pub pivot: usize,
}

pub(super) fn read(
    p: &Problem,
    ids: &[usize],
    gates: &mut [Gate],
    stop: &impl Fn() -> bool,
) -> Option<Layout> {
    let v = p.var_bounds();
    let mut rank = [0u16; COLUMNS];

    for (i, &j) in ids.iter().enumerate() {
        if v.lower()[j] != 0. || v.upper()[j] != 1. || p.objective()[j] == 0. || rank[j] != 0 {
            return None;
        }
        rank[j] = (i + 1) as u16;
    }

    let mut features = [0; COLUMNS];
    let mut count = 0;
    let mut missing = gates.len();

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let cols = p.constraints().row(i).0;
        let mut bits = cols
            .iter()
            .enumerate()
            .filter(|&(_, &j)| rank[j as usize] != 0);

        let Some((pivot, &j)) = bits.next() else {
            continue;
        };
        let slot = usize::from(rank[j as usize]) - 1;

        if gates[slot].price == 0.
            && bits.next().is_none()
            && let Some(gate) = requirement(p, i, pivot, j as usize, &mut features, &mut count)
        {
            gates[slot] = gate;
            missing -= 1;

            if missing == 0 {
                break;
            }
        }
    }

    if missing > 0 {
        return None;
    }

    // A common coordinate gives a partition by sign. We only
    // need a valid subset of conflicts to bound the other cases.
    let common = gates
        .iter()
        .fold(u64::MAX, |m, g| m & (g.terms.positive | g.terms.negative));

    let (side, bit, positive) = super::super::bits(common)
        .filter_map(|j| {
            let bit = 1u64 << j;
            let n = gates.iter().filter(|g| g.terms.positive & bit != 0).count();
            let other = gates.len() - n;
            let small = n.min(other);
            (2..=MAX_LEFT)
                .contains(&small)
                .then_some((small, bit, n <= other))
        })
        .min()?;

    gates.sort_unstable_by_key(|g| ((g.terms.positive & bit != 0) != positive, g.column));
    let (left, right) = gates.split_at_mut(side);

    for g in right {
        for (i, h) in left.iter().enumerate() {
            if h.terms.opposes(g.terms) {
                g.conflicts |= 1 << i;
            }
        }
    }

    // A price moved onto a balance can make the box bound infinite
    // even when that entire charge cancels. Recover the base cost
    // only if all the switch prices used above remain unchanged.
    let priced = p
        .objective()
        .iter()
        .zip(features.iter())
        .any(|(&c, &mask)| c != 0. && mask != 0);

    let restored = if priced {
        super::super::units::restore_prices(p, ids, stop)
    } else {
        None
    };

    let p = restored
        .as_ref()
        .filter(|q| ids.iter().all(|&j| p.objective()[j] == q.objective()[j]))
        .unwrap_or(p);

    let mut base = p.offset() * p.sense().sign();

    for (j, &weight) in p.objective().iter().enumerate() {
        let price = p.sense().sign() * weight;
        let end = if price < 0. {
            v.upper()[j]
        } else {
            v.lower()[j]
        };
        base = sum(base, product(price, end).0).0;
    }

    let mut columns = [0; 64];

    for (j, &mask) in features[..p.num_vars()].iter().enumerate() {
        if mask != 0 {
            columns[mask.trailing_zeros() as usize] = j;
        }
    }
    base.is_finite().then_some(Layout {
        side,
        base,
        columns,
        count,
        pivot: bit.trailing_zeros() as usize,
    })
}
