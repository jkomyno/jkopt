//! Minimize an affine sum of parities of binary inputs. Four triangle
//! inequalities force the third value when two inputs are known bits.
//! Ignoring other constraints gives a relaxation. A matching original
//! point is required before returning an optimum.

use super::{Incumbent, Problem, candidate};

fn minimize(terms: &[(u64, i64)], stop: impl Fn() -> bool) -> Option<u64> {
    let mut groups = Vec::<u64>::new();

    for &(mut mask, _) in terms {
        if mask == 0 {
            continue;
        }

        groups.retain(|&g| {
            if g & mask == 0 {
                true
            } else {
                mask |= g;
                false
            }
        });
        groups.push(mask);
    }

    let mut answer = 0;
    let mut work = 4_000_000usize;

    for g in groups {
        if g.count_ones() > 18 {
            return None;
        }

        let local: Vec<_> = terms.iter().copied().filter(|&(m, _)| m & g != 0).collect();
        work = work.checked_sub(local.len() << g.count_ones())?;
        let mut best = (i64::MAX, 0);
        let mut bits = g;

        loop {
            if stop() {
                return None;
            }

            let cost = local
                .iter()
                .map(|&(mask, c)| i64::from((mask & bits).count_ones() & 1) * c)
                .sum::<i64>();
            best = best.min((cost, bits));

            if bits == 0 {
                break;
            }
            bits = (bits - 1) & g;
        }

        answer |= best.1;
    }

    Some(answer)
}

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
    let mut triples = Vec::new();
    let mut copies = Vec::new();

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
    for _ in 0..64 {
        if stop() {
            return None;
        }

        let mut changed = false;

        for &(j, k, flip) in &copies {
            let (j, k) = (usize::from(j), usize::from(k));
            let (out, v) = match (known[j], known[k]) {
                (Some(v), None) => (k, v),
                (None, Some(v)) => (j, v),
                _ => continue,
            };
            known[out] = Some(v.flip(flip));
            changed = true;
        }
        for &(cols, flags) in &triples {
            let [a, b, c] = cols.map(usize::from);
            let (out, x, y) = match (known[a], known[b], known[c]) {
                (None, Some(x), Some(y)) => (a, x, y),
                (Some(x), None, Some(y)) => (b, x, y),
                (Some(x), Some(y), None) => (c, x, y),
                _ => continue,
            };

            known[out] = Some(Bit {
                mask: x.mask ^ y.mask,
                phase: x.phase ^ y.phase ^ (flags & EVEN == EVEN),
            });

            changed = true;
        }
        if !changed {
            break;
        }
    }
    Some(known)
}

// Costs, normalized coefficients and sides are integers of magnitude
// at most 10^9. At most 2048 direct charges and one equation of that
// length fit exactly in a binary64 subtotal.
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

    fn price(&self, bits: u64) -> i64 {
        self.fixed
            + self
                .terms
                .iter()
                .map(|&(mask, c)| i64::from((mask & bits).count_ones() & 1) * c)
                .sum::<i64>()
    }

    // The total may be either sign of a free column, with other
    // charges billed directly. Expand one defining equation exactly.
    fn expand(&mut self, p: &Problem, known: &[Option<Bit>], h: usize, rate: i64) -> Option<()> {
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
        let normalize = |x| small(super::units::quotient(x, pivot)?);
        self.fixed += rate * normalize(bounds.upper()[i])?;

        for (&j, &v) in cols.iter().zip(a) {
            if j as usize != h {
                self.add(known[j as usize]?, -rate * normalize(v)?);
            }
        }
        Some(())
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
    let mut total = None;
    let mut cost = Cost::default();

    for (j, &v) in p.objective().iter().enumerate() {
        if v == 0. {
            continue;
        }
        let c = small(sign * v)?;

        if let Some(bit) = known[j] {
            cost.add(bit, c);
        } else if c.abs() != 1 || total.replace((j, c)).is_some() {
            return None;
        }
    }
    if let Some((j, rate)) = total {
        cost.expand(p, &known, j, rate)?;
    }
    let bits = minimize(&cost.terms, stop)?;
    let lower = cost.price(bits) as f64;
    let mut x: Vec<_> = known
        .into_iter()
        .map(|v| v.map_or(0., |bit| bit.value(bits) as f64))
        .collect();

    if let Some((j, rate)) = total {
        // The unknown column still holds zero. Subtract the direct
        // charges to recover its signed value.
        let direct = p
            .objective()
            .iter()
            .zip(&x)
            .map(|(&c, &x)| c * x)
            .sum::<f64>();
        x[j] = rate as f64 * (lower - sign * direct);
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
    fn signed_copies_and_gate_outputs_match_all_bit_assignments() {
        let mut draw = super::super::random_index(9189841);

        for seed in 0..256 {
            let maximize = seed & 1 != 0;
            let sign = if maximize { -1. } else { 1. };
            let phase = [seed >> 1 & 1, seed >> 2 & 1, seed >> 3 & 1];
            let mut prices = [0.; 7];

            for v in &mut prices[..6] {
                *v = draw(25) as f64 - 12.;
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

            if output {
                prices[6] = if seed & 32 != 0 { -1. } else { 1. };

                add(7., true, &[(6, 1.), (3, -2.), (4, 3.), (5, -5.)]);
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
                        x[6] = 7. + 2. * x[3] - 3. * x[4] + 5. * x[5];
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

        let bits = minimize(&terms, || false).unwrap();
        assert_eq!(cost(bits), (0..64).map(cost).min().unwrap());
        assert!(minimize(&terms, || true).is_none());
        assert!(minimize(&[(u64::MAX, 1)], || false).is_none());
    }
}
