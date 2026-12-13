//! Mixed-integer rounding on input rows and reconstructed tableau equations.
//! Floating-point values guide separation, never the validity of a cut.

use super::super::{Backend, Solver};
use crate::Problem;

type Cut = ((Vec<u32>, Vec<f64>), f64);

const LIMIT: f64 = 1048576.;

fn small(v: f64) -> bool {
    v.abs() <= LIMIT && v.fract() == 0.
}

// Translate each variable to its distance from a finite integral endpoint.
// With denominator d and remainder r, multiply the MIR cut by d-r.
// Continuous terms with positive coefficient can only tighten the source.
fn round(
    p: &Problem,
    integer: &[bool],
    x: &[f64],
    mut coefficients: Vec<i128>,
    mut rhs: i128,
    d: i128,
) -> Option<Cut> {
    let n = p.num_vars();
    let mut ends = Vec::new();

    for (j, c) in coefficients.iter_mut().enumerate() {
        if *c == 0 {
            ends.push((0, 1));
            continue;
        }

        let (bounds, k, v) = if j < n {
            (p.var_bounds(), j, x[j])
        } else {
            (p.row_bounds(), j - n, p.constraints().row_dot(j - n, x))
        };
        let (l, u) = (bounds.lower()[k], bounds.upper()[k]);
        let (b, s) = if small(l) && (!small(u) || v - l <= u - v) {
            (l, 1)
        } else if small(u) {
            (u, -1)
        } else {
            return None;
        };

        let b = b as i128;
        rhs -= *c * b;

        if l == u {
            *c = 0;
        }

        *c *= s;
        ends.push((b, s));
    }

    let r = rhs.rem_euclid(d);

    if r == 0 {
        return None;
    }
    rhs = rhs.div_euclid(d) * (d - r);

    for (j, (a, (b, s))) in coefficients.iter_mut().zip(ends).enumerate() {
        let value = if integer[j] {
            a.div_euclid(d) * (d - r) + (a.rem_euclid(d) - r).max(0)
        } else {
            (*a).min(0)
        };
        *a = s * value;
        rhs += *a * b;
    }
    // Eliminate activity variables by exact substitution. With <=2^20
    // entries and inputs, endpoints and multipliers bounded by 2^20,
    // both scatter passes and the translations stay below 2^103.
    for i in 0..coefficients.len() - n {
        let c = coefficients[n + i];

        if c != 0 {
            let (js, vs) = p.constraints().row(i);

            for (&j, &v) in js.iter().zip(vs) {
                coefficients[j as usize] += c * v as i128;
            }
        }
    }

    let mut js = Vec::new();
    let mut vs = Vec::new();

    if rhs.abs() > 1 << 50 {
        return None;
    }
    let mut violation = -(rhs as f64);
    let mut largest = 1f64;

    for (j, &c) in coefficients[..n].iter().enumerate() {
        if c == 0 {
            continue;
        }
        if c.abs() > 1 << 40 {
            return None;
        }
        largest = largest.max((c as f64).abs());
        js.push(j as u32);
        vs.push(c as f64);
        violation += c as f64 * x[j];
    }
    if js.is_empty() || violation <= 1e-6 * largest {
        return None;
    }

    Some(((js, vs), rhs as f64))
}

pub(super) fn separate(
    solver: &Solver,
    ids: &[usize],
    x: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Solver> {
    let Backend::Simplex(simplex) = &solver.backend else {
        return None;
    };

    let p = solver.problem();
    let (n, m) = (p.num_vars(), p.num_rows());
    let a = p.constraints();

    if n > 20000 || m > 4096 || a.nnz() > 500_000 || !a.values().iter().copied().all(small) {
        return None;
    }
    let mut integer = vec![false; n + m];

    for &j in ids {
        integer[j] = true;
    }

    for i in 0..m {
        integer[n + i] = a.row(i).0.iter().all(|&j| integer[j as usize]);
    }

    let mut cuts = Vec::new();
    let mut add = |cut: Cut| {
        if cuts.len() < 8 && !cuts.contains(&cut) {
            cuts.push(cut);
        }
        cuts.len() >= 8
    };

    // Single-row MIR on non-unit coefficients. Try divisors near the
    // largest integer coefficient on each side of the row.
    let rows = p.row_bounds();
    let mut trials = 0;

    'rows: for i in 0..m {
        let (js, vs) = a.row(i);
        let d = vs.iter().map(|v| v.abs() as i128).max().unwrap_or(0);

        if d <= 1 {
            continue;
        }

        for (b, s) in [(rows.upper()[i], 1), (-rows.lower()[i], -1)] {
            if !small(b) {
                continue;
            }

            if trials >= 64 || stop() {
                break 'rows;
            }
            trials += 1;

            let mut c = vec![0; n];

            for (&j, &v) in js.iter().zip(vs) {
                c[j as usize] = s * v as i128;
            }
            if let Some(cut) = round(p, &integer, x, c, b as i128, d)
                && add(cut)
            {
                break 'rows;
            }
        }
    }

    // A rounded row of B^-1 provides integer multipliers for an exact
    // identity sum_i q_i (A_i x - activity_i) = 0. Applying MIR to the
    // identity yields a Gomory mixed-integer cut for a fractional basic.
    let mut fractional: Vec<_> = ids
        .iter()
        .copied()
        .filter(|&j| (x[j].round() - x[j]).abs() > 1e-5)
        .collect();
    fractional.sort_by(|&j, &k| {
        (x[j].fract() - 0.5)
            .abs()
            .total_cmp(&(x[k].fract() - 0.5).abs())
    });

    for j in fractional.into_iter().take(16) {
        if stop() {
            return None;
        }

        let Some(y) = simplex.tableau(j) else {
            continue;
        };

        let mut c = vec![0; n + m];

        for (i, v) in y.into_iter().enumerate() {
            let q = (v * 4096.).round().clamp(-LIMIT, LIMIT) as i128;

            if q == 0 {
                continue;
            }
            c[n + i] = -q;
            let (js, vs) = a.row(i);

            for (&j, &v) in js.iter().zip(vs) {
                c[j as usize] += q * v as i128;
            }
        }
        if let Some(cut) = round(p, &integer, x, c, 0, 4096)
            && add(cut)
        {
            break;
        }
    }

    super::partition::append_many(solver, cuts)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Settings, Status};

    #[test]
    fn tableau_cuts_close_an_odd_cycle_without_rounding_the_lp_solution() {
        let p = Problem::maximize(
            vec![1.; 3],
            Csr::from_triplets(
                3,
                3,
                (0..3).flat_map(|i| [(i, i, 1.), (i, (i + 1) % 3, 1.)]),
            )
            .unwrap(),
            Bounds::at_most(vec![1.; 3]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert_eq!(root.objective, 1.5);
        let mut next = separate(&solver, &[0, 1, 2], &root.x, || false).unwrap();
        let lp = next.solve();
        assert_eq!(lp.status, Status::Optimal);
        assert_eq!(lp.objective, 1.);
    }

    #[test]
    fn signed_mir_preserves_continuous_endpoints_and_every_integer_slice() {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(1, 3, [(0, 0, 4.), (0, 1, -3.), (0, 2, -1.)]).unwrap(),
            Bounds::at_most(vec![5.]).unwrap(),
            Bounds::new(vec![-2., -2., 0.], vec![4., 4., 8.]).unwrap(),
        )
        .unwrap();
        let ((js, vs), b) = round(
            &p,
            &[true, true, false],
            &[1.25, 0., 0.],
            vec![4, -3, -1],
            5,
            4,
        )
        .unwrap();

        for i in -2..=4 {
            for j in -2..=4 {
                for z in [(4 * i - 3 * j - 5).max(0), 8] {
                    if z <= 8 && 4 * i - 3 * j - z <= 5 {
                        let x = [i as f64, j as f64, z as f64];
                        assert!(
                            js.iter()
                                .zip(&vs)
                                .map(|(&k, &c)| c * x[k as usize])
                                .sum::<f64>()
                                <= b
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn seeded_cuts_preserve_all_mixed_integer_slices() {
        // Each binary assignment leaves one continuous interval. Checking
        // both endpoints proves a linear cut holds throughout that slice.
        let mut seed = 2843_u32;
        let mut draw = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            f64::from((seed >> 16) % 11) - 5.
        };

        let mut checked = 0;

        for _ in 0..256 {
            let values = (0..30).map(|k| (k / 6, k % 6, draw())).collect::<Vec<_>>();
            let p = Problem::minimize(
                (0..6).map(|_| draw()).collect(),
                Csr::from_triplets(5, 6, values).unwrap(),
                Bounds::at_most((0..5).map(|_| draw().abs()).collect()).unwrap(),
                Bounds::new(vec![0., 0., 0., 0., 0., -2.], vec![1., 1., 1., 1., 1., 3.]).unwrap(),
            )
            .unwrap();
            let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
            let root = solver.solve();
            assert_eq!(root.status, Status::Optimal);
            let Some(next) = separate(&solver, &[0, 1, 2, 3, 4], &root.x, || false) else {
                continue;
            };
            let q = next.problem();
            assert!(q.num_rows() <= p.num_rows() + 8);

            for mask in 0..32_u32 {
                let mut x = [0.; 6];

                for (j, v) in x[..5].iter_mut().enumerate() {
                    *v = f64::from(mask >> j & 1);
                }

                let (mut lo, mut hi) = (-2_f64, 3_f64);

                for i in 0..p.num_rows() {
                    let rhs = p.row_bounds().upper()[i] - p.constraints().row_dot(i, &x);
                    let a = p.constraints().row_dot(i, &[0., 0., 0., 0., 0., 1.]);

                    if a < 0. {
                        lo = lo.max(rhs / a);
                    } else if a > 0. {
                        hi = hi.min(rhs / a);
                    } else if rhs < 0. {
                        hi = f64::NEG_INFINITY;
                    }
                }
                if lo > hi {
                    continue;
                }

                for z in [lo, hi] {
                    x[5] = z;

                    for i in p.num_rows()..q.num_rows() {
                        let rhs = q.row_bounds().upper()[i];
                        assert!(
                            q.constraints().row_dot(i, &x) <= rhs + 1e-7,
                            "mask {mask}, z {z}, cut {i}"
                        );
                        checked += 1;
                    }
                }
            }
        }
        assert!(checked > 1000);
    }
}
