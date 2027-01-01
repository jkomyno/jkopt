//! Minimize an affine sum of parities of binary inputs. Four triangle
//! inequalities force the third value when two inputs are known bits.
//! Ignoring other constraints gives a relaxation. A matching original
//! point is required before returning an optimum.

use super::{Incumbent, Problem, candidate, units};

mod price;

// A known column is the parity of the selected inputs, possibly
// complemented. The phase needs no extra slot in the input mask.
#[derive(Clone, Copy)]
struct Bit {
    mask: u64,
    phase: bool,
}

impl Bit {
    fn flip(self, phase: bool) -> Self {
        Self {
            mask: self.mask,
            phase: self.phase ^ phase,
        }
    }

    fn value(self, bits: u64) -> i64 {
        i64::from(self.phase ^ ((self.mask & bits).count_ones() & 1 != 0))
    }
}

// A scaled triangle inequality cuts off one corner, identified by
// the signs pointing towards it. Require the exact supporting plane.
// All four corners of one parity must be excluded before a gate can
// determine a real column from two bits.
fn corner(values: &[f64], side: f64, upper: bool) -> u8 {
    if !side.is_finite() {
        return 0;
    }

    let unit = values[0].abs();
    let mut at = 0_u8;

    for (i, &v) in values.iter().enumerate() {
        at |= u8::from((v > 0.) == upper) << i;
    }

    let rhs = if upper { side } else { -side };

    if rhs == (f64::from(at.count_ones()) - 1.) * unit {
        1 << at
    } else {
        0
    }
}

fn identify(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Vec<Option<Bit>>> {
    let rows = p.row_bounds();
    // Every complete gate excludes 000 or 111. Its supporting
    // inequality has three identical coefficients. Count possible
    // gates and copy rows before reserving either table.
    let mut gates = 0;
    let mut pairs = 0;
    let mut uniform = false;

    for (i, w) in p.constraints().row_ptr().windows(2).enumerate() {
        match w[1] - w[0] {
            2 if rows.lower()[i] == rows.upper()[i] => pairs += 1,
            3 => {
                gates += 1;

                if !uniform {
                    let a = p.constraints().row(i).1;
                    uniform = a[0] != 0.
                        && a[0] == a[1]
                        && a[0] == a[2]
                        && (corner(a, rows.upper()[i], true) | corner(a, rows.lower()[i], false))
                            & 0x81
                            != 0;
                }
            }
            _ => {}
        }
    }
    if !uniform || gates < 2 {
        return None;
    }
    let mut triples = Vec::with_capacity(gates);
    let mut copies = Vec::with_capacity(pairs);

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, a) = p.constraints().row(i);
        let (lo, hi) = (rows.lower()[i], rows.upper()[i]);

        match (cols, a) {
            ([j, k], [x, y]) if lo == hi && *x != 0. => {
                if (*x == -*y && hi == 0.) || (*x == *y && hi == *x) {
                    copies.push((*j as u16, *k as u16, *x == *y));
                }
            }
            ([j, k, l], [x, y, z]) if *x != 0. && x.abs() == y.abs() && x.abs() == z.abs() => {
                let flags = corner(a, hi, true) | corner(a, lo, false);

                if flags != 0 {
                    triples.push(([*j as u16, *k as u16, *l as u16], flags));
                }
            }
            _ => {}
        }
    }

    const ODD: u8 = 0b1001_0110;
    const EVEN: u8 = !ODD;
    if triples.len() < 2 {
        return None;
    }

    triples.sort_unstable_by_key(|t| t.0);
    triples.dedup_by(|later, first| {
        if later.0 != first.0 {
            return false;
        }

        first.1 |= later.1;
        true
    });
    triples.retain(|&(_, f)| f & ODD == ODD || f & EVEN == EVEN);

    if triples.is_empty() {
        return None;
    }

    let mut known = vec![None; p.num_vars()];

    for (i, &j) in ids.iter().enumerate() {
        known[j] = Some(Bit {
            mask: 1 << i,
            phase: false,
        });
    }

    // A changed pass determines at least one new column. Drop
    // resolved relations and alternate directions so reversed
    // chains take two passes regardless of their length.
    while !copies.is_empty() || !triples.is_empty() {
        if stop() {
            return None;
        }

        let mut changed = false;

        copies.retain(|&(j, k, flip)| {
            let (j, k) = (usize::from(j), usize::from(k));
            let (out, v) = match (known[j], known[k]) {
                (Some(v), None) => (k, v),
                (None, Some(v)) => (j, v),
                (None, None) => return true,
                (Some(_), Some(_)) => return false,
            };
            known[out] = Some(v.flip(flip));
            changed = true;
            false
        });
        triples.retain(|&(cols, flags)| {
            let [a, b, c] = cols.map(usize::from);
            let (out, x, y) = match (known[a], known[b], known[c]) {
                (None, Some(x), Some(y)) => (a, x, y),
                (Some(x), None, Some(y)) => (b, x, y),
                (Some(x), Some(y), None) => (c, x, y),
                (Some(_), Some(_), Some(_)) => return false,
                _ => return true,
            };

            known[out] = Some(Bit {
                mask: x.mask ^ y.mask,
                phase: x.phase ^ y.phase ^ (flags & EVEN == EVEN),
            });

            changed = true;
            false
        });

        if !changed {
            break;
        }

        copies.reverse();
        triples.reverse();
    }

    Some(known)
}

// Express each charge as at most 10^9 ticks in either direction.
// At most 2048 direct charges and one equation of that length fit
// exactly in a binary64 subtotal, including any flipped bits.
fn small(v: f64) -> Option<i64> {
    (v.fract() == 0. && v.abs() <= 1e9).then_some(v as i64)
}

#[derive(Default)]
struct Cost {
    fixed: i64,
    terms: Vec<(u64, i64)>,
}

impl Cost {
    fn add(&mut self, bit: Bit, price: i64) {
        if bit.phase {
            self.fixed += price;
        }
        if bit.mask != 0 && price != 0 {
            self.terms
                .push((bit.mask, if bit.phase { -price } else { price }));
        }
    }

    // Expand one priced column through an exact equality. Its
    // normalized coefficients can require a finer unit than the
    // direct charges. Settle that unit before adding either group.
    fn expand(&mut self, p: &Problem, known: &[Option<Bit>], h: usize, tick: f64) -> Option<f64> {
        let bounds = p.row_bounds();
        let i = (0..p.num_rows()).find(|&i| {
            if bounds.lower()[i] != bounds.upper()[i] {
                return false;
            }
            let (cols, _) = p.constraints().row(i);
            cols.binary_search(&(h as u32)).is_ok()
                && cols
                    .iter()
                    .all(|&j| j as usize == h || known[j as usize].is_some())
        })?;
        let (cols, a) = p.constraints().row(i);
        let pivot = a[cols.binary_search(&(h as u32)).ok()?];
        let rate = p.sense().sign() * p.objective()[h];
        let charge = |x| {
            let weight = units::quotient(x, pivot)?;
            super::reduce::exact(super::rounding::product(rate, weight))
        };
        let constant = charge(bounds.upper()[i])?;
        let tick = units::price_unit(
            a.iter()
                .copied()
                .map(charge)
                .chain([Some(constant), Some(tick)]),
        )?;
        self.fixed = small(constant / tick)?;
        self.terms.reserve(cols.len() - 1);

        for (&j, &v) in cols.iter().zip(a) {
            if j as usize != h {
                self.add(known[j as usize]?, -small(charge(v)? / tick)?);
            }
        }

        Some(tick)
    }
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();
    let vars = p.var_bounds();

    if !(2..=64).contains(&ids.len())
        || n <= ids.len()
        || n > 2048
        || p.num_rows() > 8192
        || p.constraints().nnz() > 65536
        || ids
            .iter()
            .any(|&j| vars.lower()[j] != 0. || vars.upper()[j] != 1.)
        || stop()
    {
        return None;
    }
    let known = identify(p, ids, &stop)?;
    let sign = p.sense().sign();
    let mut unknown = p
        .objective()
        .iter()
        .zip(&known)
        .enumerate()
        .filter_map(|(j, (&c, b))| (c != 0. && b.is_none()).then_some(j));
    let total = unknown.next();

    if unknown.next().is_some() {
        return None;
    }

    let mut tick = units::price_unit(p.objective().iter().copied().map(Some))?;
    let mut cost = Cost::default();

    if let Some(j) = total {
        tick = cost.expand(p, &known, j, tick)?;
    }

    cost.terms
        .reserve(p.objective().iter().filter(|&&c| c != 0.).count() - usize::from(total.is_some()));

    for (&v, &bit) in p.objective().iter().zip(&known) {
        if v != 0.
            && let Some(bit) = bit
        {
            cost.add(bit, small(sign * v / tick)?);
        }
    }
    let (bits, variable) = price::minimize(cost.terms, stop)?;
    let lower = (cost.fixed + variable) as f64 * tick;
    let mut x: Vec<_> = known
        .into_iter()
        .map(|v| v.map_or(0., |bit| bit.value(bits) as f64))
        .collect();

    if let Some(j) = total {
        // The unknown column still holds zero. Subtract the direct
        // charges to recover its signed value.
        let direct = p
            .objective()
            .iter()
            .zip(&x)
            .map(|(&c, &x)| c * x)
            .sum::<f64>();
        x[j] = units::quotient(sign * lower - direct, p.objective()[j])?;
    }

    let target = super::reduce::exact(super::rounding::sum(sign * lower, p.offset()))?;

    candidate(p, x, ids, 0.).filter(|point| point.objective == target)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn only_a_complete_gate_can_determine_the_affine_objective() {
        // h = 2 - (x XOR y)
        let model = |rhs| {
            Problem::minimize(
                vec![0., 0., 0., 1.],
                Csr::from_triplets(
                    5,
                    4,
                    [
                        (0, 0, -1.),
                        (0, 1, -1.),
                        (0, 2, 1.),
                        (1, 0, 1.),
                        (1, 1, 1.),
                        (1, 2, 1.),
                        (2, 0, -1.),
                        (2, 1, 1.),
                        (2, 2, 1.),
                        (3, 0, 1.),
                        (3, 1, -1.),
                        (3, 2, 1.),
                        (4, 2, 1.),
                        (4, 3, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 0., 0., 2.],
                    vec![0., rhs, f64::INFINITY, f64::INFINITY, 2.],
                )
                .unwrap(),
                Bounds::new(vec![0.; 4], vec![1., 1., 1., 2.]).unwrap(),
            )
            .unwrap()
        };
        assert_eq!(solve(&model(2.), &[0, 1], || false).unwrap().objective, 1.);
        assert!(solve(&model(3.), &[0, 1], || false).is_none());
    }

    #[test]
    fn reversed_copy_chains_do_not_limit_the_recovered_cost() {
        for len in [2, 67, 513] {
            let n = len + 3;
            let mut rows = vec![
                (0, 0, -1.),
                (0, 1, -1.),
                (0, 2, 1.),
                (1, 0, 1.),
                (1, 1, 1.),
                (1, 2, 1.),
                (2, 0, -1.),
                (2, 1, 1.),
                (2, 2, 1.),
                (3, 0, 1.),
                (3, 1, -1.),
                (3, 2, 1.),
            ];

            let mut lo = vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 0., 0.];
            let mut hi = vec![0., 2., f64::INFINITY, f64::INFINITY];

            for i in 0..len {
                let j = n - 1 - i;
                rows.extend([(4 + i, j, 1.), (4 + i, j - 1, 1.)]);
                lo.push(1.);
                hi.push(1.);
            }

            let mut prices = vec![0.; n];
            prices[n - 1] = -1.;
            let p = Problem::minimize(
                prices,
                Csr::from_triplets(len + 4, n, rows).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
            )
            .unwrap();

            let answer = solve(&p, &[0, 1], || false).unwrap();
            assert_eq!(answer.objective, -1.);
            assert_eq!(answer.x[n - 1], 1.);
            assert_eq!(answer.x[2], f64::from(len % 2 == 0));
            assert!(solve(&p, &[0, 1], || true).is_none());
        }
    }

    #[test]
    fn signed_copies_and_gate_outputs_match_all_bit_assignments() {
        let mut draw = super::super::random_index(9189841);

        for seed in 0..512 {
            let maximize = seed & 1 != 0;
            let sign = if maximize { -1. } else { 1. };
            let phase = [seed >> 1 & 1, seed >> 2 & 1, seed >> 3 & 1];
            let mut prices = [0.; 7];

            for v in &mut prices[..6] {
                *v = (draw(25) as f64 - 12.) * [1., 0.125, 0.5, 2.][seed as usize >> 6 & 3];
            }

            let mut rows = Vec::new();
            let mut lo = Vec::new();
            let mut hi = Vec::new();
            let mut add = |rhs: f64, equality: bool, terms: &[(usize, f64)]| {
                let scale = [-7., 0.125, -1.25, 9.][draw(4)];
                let i = lo.len();
                rows.extend(terms.iter().map(|&(j, v)| (i, j, v * scale)));
                lo.push(if equality || scale < 0. {
                    rhs * scale
                } else {
                    f64::NEG_INFINITY
                });
                hi.push(if equality || scale > 0. {
                    rhs * scale
                } else {
                    f64::INFINITY
                });
            };

            let first = phase[0] as f64;
            add(first, true, &[(3, 1.), (0, 2. * first - 1.)]);

            for (gate, cols) in [[3, 1, 4], [4, 2, 5]].into_iter().enumerate() {
                // Cut off every vertex with the wrong output bit.
                for corner in 0_u32..8 {
                    if corner.count_ones() & 1 == phase[gate + 1] {
                        continue;
                    }

                    let terms =
                        [0, 1, 2].map(|i| (cols[i], if corner >> i & 1 == 1 { 1. } else { -1. }));
                    add(f64::from(corner.count_ones()) - 1., false, &terms);
                }
            }

            let output = seed & 16 != 0;
            let unit = if seed & 256 != 0 { 0.03125 } else { 1. };

            if output {
                prices[6] = if seed & 32 != 0 { -1. } else { 1. }
                    * [1., 1.5, 0.125, 3.][seed as usize >> 6 & 3];

                add(
                    7. * unit,
                    true,
                    &[(6, 1.), (3, -2. * unit), (4, 3. * unit), (5, -5. * unit)],
                );
            }

            let build = if maximize {
                Problem::maximize
            } else {
                Problem::minimize
            };

            let p = build(
                prices.to_vec(),
                Csr::from_triplets(lo.len(), 7, rows).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; 7], vec![1., 1., 1., 1., 1., 1., 16.]).unwrap(),
            )
            .unwrap()
            .with_offset(0.125)
            .unwrap();

            let target = (0_u32..8)
                .map(|bits| {
                    let [a, b, c] = [bits & 1, bits >> 1 & 1, bits >> 2];
                    let u = phase[0] ^ a;
                    let v = u ^ b ^ phase[1];
                    let w = v ^ c ^ phase[2];
                    let mut x = [a, b, c, u, v, w, 0].map(f64::from);

                    if output {
                        x[6] = unit * (7. + 2. * x[3] - 3. * x[4] + 5. * x[5]);
                    }

                    sign * (0.125 + prices.iter().zip(x).map(|(p, z)| p * z).sum::<f64>())
                })
                .fold(f64::INFINITY, f64::min);

            let point = solve(&p, &[2, 0, 1], || false).unwrap_or_else(|| panic!("seed {seed}"));
            assert_eq!(point.violation, 0.);
            assert_eq!(sign * point.objective, target, "seed {seed}");
        }
    }

    #[test]
    fn merging_components_matches_exhaustive_enumeration() {
        let terms = [(3, -7), (12, 4), (6, -3), (32, -4), (0, -5), (9, 2)];
        let cost = |bits: u64| {
            terms
                .iter()
                .map(|&(mask, c)| i64::from((bits & mask).count_ones() & 1) * c)
                .sum::<i64>()
        };

        let (bits, minimum) = price::minimize(terms.to_vec(), || false).unwrap();
        assert_eq!(cost(bits), minimum);
        assert_eq!(cost(bits), (0..64).map(cost).min().unwrap());
        assert!(price::minimize(terms.to_vec(), || true).is_none());
        // Even a full-width parity is a single independent choice.
        let (x, price) = price::minimize(vec![(u64::MAX, -1)], || false).unwrap();
        assert_eq!(x.count_ones() & 1, 1);
        assert_eq!(price, -1);
    }
}
