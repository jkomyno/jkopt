//! Some systems charge only private quantities, with a price
//! distributed over all the shared columns via the balance equations.
//! Seek row multipliers w with Aᵀw = c on the shared columns. An
//! approximate solve can only propose multipliers. Before using them,
//! replay every charge exactly and require every shared price to vanish.

use super::{Column, Prices, Problem, exact, sum};

// Keep at most 64 independent rows of the transpose on the stack.
// Read a column at a time instead of assembling the transpose.
const N: usize = 64;

fn propose(
    p: &Problem,
    rows: &[u16],
    col: &[Column],
    stop: &impl Fn() -> bool,
) -> Option<[f64; N]> {
    let m = rows.len();
    let mut basis = [[0.; N + 1]; N];
    let mut pivots = [0usize; N];
    let mut rank = 0;

    for (j, t) in col.iter().enumerate() {
        if t.degree < 2 {
            continue;
        }

        if stop() {
            return None;
        }

        let mut v = [0.; N + 1];

        for (k, &i) in rows.iter().enumerate() {
            let (js, a) = p.constraints().row(usize::from(i));

            if let Ok(index) = js.binary_search(&(j as u32)) {
                v[k] = a[index];
            }
        }
        v[m] = p.objective()[j];

        // Fraction-free elimination delays division by a non-dyadic
        // pivot. The previous pivot limits growth in the minors.
        let mut previous = 1.;

        for (u, &k) in basis.iter().zip(&pivots[..rank]) {
            let b = v[k];

            for i in 0..=m {
                v[i] = (u[k] * v[i] - b * u[i]) / previous;
            }

            previous = u[k];
        }

        let k = (0..m).max_by(|&a, &b| v[a].abs().total_cmp(&v[b].abs()))?;

        if v[k] == 0. {
            if v[m] != 0. {
                return None;
            }

            continue;
        }
        if !v[k].is_finite() {
            return None;
        }

        basis[rank] = v;
        pivots[rank] = k;
        rank += 1;

        if rank == m {
            break;
        }
    }

    // Free row prices can stay at zero, even in a dependent system.
    let mut weights = [0.; N];

    for (v, &k) in basis.iter().zip(&pivots[..rank]).rev() {
        let value = v[..m]
            .iter()
            .zip(&weights)
            .fold(v[m], |x, (&a, &b)| x - a * b);
        weights[k] = value / v[k];

        if !weights[k].is_finite() {
            return None;
        }
    }

    Some(weights)
}

pub(super) fn cancel(
    p: &Problem,
    rows: &[u16],
    col: &[Column],
    prices: &mut Prices,
    stop: &impl Fn() -> bool,
) -> bool {
    let m = rows.len();

    if !(2..=N).contains(&m) || !col.iter().any(|t| t.degree == 1) {
        return false;
    }

    // Require more shared prices than multipliers and bound the
    // dense work. Large sparse networks use leaf elimination.
    let shared = col.iter().filter(|t| t.degree > 1).count();

    if shared <= m || shared > (1 << 20) / (m * m) {
        return false;
    }

    let Some(w) = propose(p, rows, col, stop) else {
        return false;
    };

    if rows
        .iter()
        .zip(w)
        .all(|(&i, q)| prices.remove(p, usize::from(i), q).is_some())
        && prices
            .cost
            .iter()
            .zip(col)
            .all(|(&v, t)| t.degree < 2 || v == 0.)
        && prices.sparser(p)
        && exact(sum(prices.offset, prices.tail)).is_some()
    {
        return true;
    }

    // The usual leaf pass reuses the same objective allocation.
    prices.cost.copy_from_slice(p.objective());
    prices.offset = p.offset();
    prices.tail = 0.;
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    // Each binary vector determines nonnegative private slacks.
    // Charge a different fractional price on each balance and
    // optionally repeat one pattern of shared coefficients.
    fn example(m: usize, dependent: bool) -> Problem {
        let n = m + 2;
        let mut a = Vec::new();

        let mut cost = vec![0.; n + m];
        let mut sides = Vec::new();
        let mut base = 3.25;

        for i in 0..m {
            let w = (2 * i + 1) as f64 / 8.;
            let pivot = if dependent && i + 1 == m { 0 } else { i };
            let mut rhs = 1.;

            for (j, c) in cost[..n].iter_mut().enumerate() {
                let v = if j == pivot { 4. } else { 1. };
                a.push((i, j, v));
                *c += v * w;
                rhs += v;
            }

            sides.push(rhs);
            base -= w * rhs;
            a.push((i, n + i, 1.));
            cost[n + i] = 10. + i as f64 + w;
        }

        let mut hi = vec![1.; n];
        hi.resize(n + m, f64::INFINITY);

        Problem::minimize(
            cost,
            Csr::from_triplets(m, n + m, a).unwrap(),
            Bounds::equal_to(sides).unwrap(),
            Bounds::new(vec![0.; n + m], hi).unwrap(),
        )
        .unwrap()
        .with_offset(base)
        .unwrap()
    }

    #[test]
    fn every_binary_assignment_keeps_its_price_even_with_dependent_balances() {
        for m in 2..=6 {
            let n = m + 2;
            let ids: Vec<_> = (0..n).rev().collect();

            for dependent in [false, true] {
                let p = example(m, dependent);
                let q = super::super::restore(&p, &ids, || false).unwrap();
                assert!(q.objective()[..n].iter().all(|&c| c == 0.));

                if !dependent {
                    assert_eq!(q.offset(), 3.25);
                }

                for mask in 0..1 << n {
                    let mut x = vec![0.; n + m];

                    for (j, v) in x[..n].iter_mut().enumerate() {
                        *v = f64::from((mask >> j) & 1);
                    }

                    for i in 0..m {
                        x[n + i] = p.row_bounds().lower()[i] - p.constraints().row_dot(i, &x);
                        assert!(x[n + i] >= 0.);
                    }
                    assert_eq!(p.objective_value(&x), q.objective_value(&x));
                }
            }
        }
    }

    #[test]
    fn a_missed_price_or_rounded_constant_restores_the_original_workspace() {
        let p = example(2, false);
        let mut near = p.clone();
        let mut c = p.objective().to_vec();
        // The first two columns give full rank. Check the last one too.
        c[3] = c[3].next_up();
        near.set_objective(c).unwrap();

        let tiny = p.clone().with_offset(f64::EPSILON / 16.).unwrap();
        let mut col = [Column::default(); 6];

        for (j, t) in col.iter_mut().enumerate() {
            t.degree = if j < 4 { 2 } else { 1 };
        }

        for (p, halt) in [(&near, false), (&tiny, false), (&p, true)] {
            let mut prices = Prices::new(p);
            assert!(!cancel(p, &[0, 1], &col, &mut prices, &|| halt));
            assert_eq!(prices.cost, p.objective());
            assert_eq!(prices.offset, p.offset());
            assert_eq!(prices.tail, 0.);
        }
    }
}
