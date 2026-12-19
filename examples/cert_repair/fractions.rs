//! Paired reconstruction diagnostics on a single automatic solve.
//! Only the existing exact replay can accept any proposal.

use super::{Problem, Solver, WALL, exact, reconstruct, round, settings};
use std::time::Instant;

pub(super) const HEADER: &str = "name\tmethod\tstatus\tsolver\tx\ty\tobjective_num\tshared_ns\tproposal_ns\treplay_ns\ttotal_ns\tblocks";
const SMALL: i128 = 1_000_000;
const LARGE: i128 = 1_000_000_000_000_000;

type Vector = Result<(Vec<i128>, i128), &'static str>;

#[derive(Clone, Copy)]
enum Method {
    Original,
    Fraction { cap: i128, scaled: bool },
    Blocks,
}

fn scale(v: f64, d: i128, cap: i128, scaled: bool) -> Result<i128, &'static str> {
    if !v.is_finite() || v.abs() >= 1e10 {
        return Err("range");
    }
    let mut t = (v * d as f64).abs();
    let (mut prev, mut q) = (1i128, 0i128);

    for _ in 0..64 {
        if !t.is_finite() {
            return Err("precision");
        }
        let b = t.floor();

        (prev, q) = (
            q,
            q.checked_mul(b as i128)
                .and_then(|a| a.checked_add(prev))
                .ok_or("overflow")?,
        );
        let den = d.checked_mul(q).ok_or("overflow")?;

        if den > cap {
            return Err("cap");
        }
        let a = v * den as f64;
        let tol = if scaled {
            (1e-12 * den as f64).min(0.49)
        } else {
            1e-8
        };

        if (a - a.round()).abs() < tol {
            return Ok(den);
        }

        t = 1. / (t - b);
    }
    Err("precision")
}

fn candidate(values: &[f64], deadline: Instant, method: Method) -> Vector {
    let Method::Fraction { cap, scaled } = method else {
        return reconstruct(values, deadline).ok_or("unresolved");
    };

    let mut d = 1;

    for (j, &v) in values.iter().enumerate() {
        if j % 256 == 0 && Instant::now() >= deadline {
            return Err("deadline");
        }

        d = scale(v, d, cap, scaled)?;
    }
    Ok((round(values, d).ok_or("range")?, d))
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

// Treat near-bound variables as fixed and near-tight rows as equalities
// for proposal generation only. Replay still checks every original row.
fn blocks(p: &Problem, x: &[f64], deadline: Instant, count: &mut usize) -> Vector {
    let mut parent: Vec<_> = (0..x.len()).collect();
    let mut guess = x.to_vec();

    let mut free = vec![true; x.len()];
    let bounds = p.var_bounds();

    for (j, v) in guess.iter_mut().enumerate() {
        for b in [bounds.lower()[j], bounds.upper()[j]] {
            if (*v - b).abs() <= 1e-8 {
                *v = b;
                free[j] = false;
                break;
            }
        }
    }

    let a = p.constraints();
    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        if i % 256 == 0 && Instant::now() >= deadline {
            return Err("deadline");
        }
        let ax = a.row_dot(i, x);

        if (ax - rows.lower()[i])
            .abs()
            .min((ax - rows.upper()[i]).abs())
            > 1e-7
        {
            continue;
        }
        let (cols, vals) = a.row(i);
        let mut active = cols
            .iter()
            .zip(vals)
            .filter_map(|(&j, &v)| (free[j as usize] && v != 0.).then_some(j as usize));

        if let Some(first) = active.next() {
            let r = root(&mut parent, first);

            for j in active {
                let s = root(&mut parent, j);
                parent[s] = r;
            }
        }
    }

    let mut scales = vec![0; x.len()];

    for (j, &v) in guess.iter().enumerate() {
        if free[j] {
            let r = root(&mut parent, j);

            if scales[r] == 0 {
                *count += 1;
            }
            scales[r] = scale(v, scales[r].max(1), LARGE, true)?;
        }
    }

    let mut d = 1i128;

    for &q in scales.iter().filter(|&&q| q > 1) {
        let (mut a, mut b) = (d, q);

        while b != 0 {
            (a, b) = (b, a % b)
        }
        d = (d / a).checked_mul(q).ok_or("overflow")?;
    }

    let mut nums = Vec::with_capacity(x.len());

    for (j, &v) in guess.iter().enumerate() {
        let q = scales[root(&mut parent, j)].max(1);
        let n = v * q as f64;

        if !n.is_finite() || n.abs() >= 2f64.powi(52) {
            return Err("range");
        }
        nums.push((n.round() as i128).checked_mul(d / q).ok_or("overflow")?);
    }
    Ok((nums, d))
}

fn describe(v: &Vector) -> String {
    match v {
        Ok((_, d)) => d.to_string(),
        Err(reason) => reason.to_string(),
    }
}

pub(super) fn run(
    name: &str,
    p: &Problem,
    integral: bool,
    start: Instant,
) -> Result<(), Box<dyn std::error::Error>> {
    if !integral {
        eprintln!("{name} outside integral domain");
        return Ok(());
    }

    let mut solver = Solver::new_auto(p, settings(start + WALL))?;
    let z = solver.solve();
    let shared = start.elapsed();
    let mut spent = shared;

    for (label, method) in [
        ("original", Method::Original),
        (
            "retry",
            Method::Fraction {
                cap: LARGE,
                scaled: true,
            },
        ),
        (
            "cf_strict",
            Method::Fraction {
                cap: SMALL,
                scaled: false,
            },
        ),
        (
            "cf_scaled",
            Method::Fraction {
                cap: SMALL,
                scaled: true,
            },
        ),
        (
            "cf_wide",
            Method::Fraction {
                cap: LARGE,
                scaled: false,
            },
        ),
        ("blocks", Method::Blocks),
    ] {
        let paired = label == "retry";
        let base = if paired { spent } else { shared };
        let now = Instant::now();
        let end = now + WALL.saturating_sub(base);
        let mut count = 0;
        let (x, y) = if base >= WALL {
            (Err("deadline"), Err("deadline"))
        } else if matches!(method, Method::Blocks) {
            (
                blocks(p, &z.x, end, &mut count),
                candidate(
                    &z.y,
                    end,
                    Method::Fraction {
                        cap: LARGE,
                        scaled: true,
                    },
                ),
            )
        } else {
            (candidate(&z.x, end, method), candidate(&z.y, end, method))
        };

        let proposal = now.elapsed();
        let replay = Instant::now();
        let obj = match (&x, &y) {
            (Ok((x, dx)), Ok((y, dy))) => exact::replay(p, x, *dx, y, *dy),
            _ => None,
        };

        let elapsed = replay.elapsed();
        let total = base + now.elapsed();
        let status = if total > WALL {
            "late"
        } else if obj.is_some() {
            "exact"
        } else if x.is_ok() && y.is_ok() {
            "rejected"
        } else {
            "abstain"
        };

        let num = obj.map_or_else(|| "-".to_string(), |n| n.to_string());

        println!(
            "{name}\t{label}\t{status}\t{:?}\t{}\t{}\t{num}\t{}\t{}\t{}\t{}\t{count}",
            z.status,
            describe(&x),
            describe(&y),
            shared.as_nanos(),
            proposal.as_nanos(),
            elapsed.as_nanos(),
            total.as_nanos()
        );

        if label == "original" {
            if status == "exact" || status == "late" {
                break;
            }

            spent = total;
        }
    }
    Ok(())
}

pub(super) fn wide(values: &[f64], deadline: Instant) -> Option<(Vec<i128>, i128)> {
    candidate(
        values,
        deadline,
        Method::Fraction {
            cap: LARGE,
            scaled: true,
        },
    )
    .ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use jkopt::{Bounds, Csr};

    #[test]
    fn large_scale_needs_wider_cap_and_exact_replay() {
        let d = 1009 * 1013;
        let x = [1. / 1009., -1. / 1013.];
        let end = Instant::now() + WALL;
        let method = |cap| Method::Fraction { cap, scaled: true };

        assert_eq!(candidate(&x, end, method(SMALL)), Err("cap"));
        assert_eq!(
            candidate(&x, end, method(LARGE)),
            Ok((vec![1013, -1009], d))
        );
        assert_eq!(scale(f64::NAN, 1, LARGE, true), Err("range"));
        assert_eq!(scale(0.5, i128::MAX, LARGE, true), Err("cap"));
        assert_eq!(
            candidate(&x, Instant::now(), method(LARGE)),
            Err("deadline")
        );
    }

    #[test]
    fn independent_blocks_recombine_and_replay_original_constraints() {
        let p = Problem::minimize(
            vec![0., 0., 0.],
            Csr::from_triplets(
                3,
                3,
                [(0, 0, 3.), (1, 1, 5.), (2, 0, 1.), (2, 1, 1.), (2, 2, 1.)],
            )
            .unwrap(),
            Bounds::new(vec![1., 1., 0.], vec![1., 1., 1.]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        let mut count = 0;
        let (mut x, d) = blocks(
            &p,
            &[1. / 3., 1. / 5., 1e-10],
            Instant::now() + WALL,
            &mut count,
        )
        .unwrap();
        assert_eq!(count, 2);
        assert_eq!((x.as_slice(), d), ([5, 3, 0].as_slice(), 15));
        assert_eq!(exact::replay(&p, &x, d, &[0; 3], 1), Some(0));
        x[2] = 15;
        assert_eq!(exact::replay(&p, &x, d, &[0; 3], 1), None);
    }
}
