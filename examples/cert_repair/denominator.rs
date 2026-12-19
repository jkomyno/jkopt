//! Seek the smallest primal grid on a supported LP face. Every upper bound
//! goes through exact replay. Search failure never excludes a denominator.

use super::{Problem, Row, Solver, WALL, dual, exact, fractions, reconstruct, settings};
use jkopt::Bounds;
use std::collections::BTreeMap;
use std::time::{Duration, Instant};

pub(super) const HEADER: &str = "name\tstatus\tobjective\tdx\tdy\tobjective_divisor\tface_divisor\tzero\thash\tgrid\tguided\tplain\tbase_ns\tdivisor_ns\tzero_ns\thash_ns\tgrid_ns\tguided_ns\tplain_ns\tforward\tbase_bytes\tzero_bytes\thash_bytes\tgrid_bytes\tguided_bytes\tplain_bytes";
const BUDGET: Duration = Duration::from_millis(150);

fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}

type Equation = (BTreeMap<usize, i128>, i128);

// A primitive integer equation a*x=b forces gcd(a) to divide every
// feasible scale. Eliminate old pivots and collect divisors along the way.
fn insert(
    mut row: Equation,
    basis: &mut BTreeMap<usize, Equation>,
    divisor: &mut i128,
    deadline: Instant,
) -> Option<()> {
    while let Some((&j, &a)) = row.0.first_key_value() {
        if row.0.len() > 2048 || Instant::now() >= deadline {
            return None;
        }
        let g = row.0.values().copied().fold(0, gcd);
        let h = gcd(g, row.1);
        let required = g / h;
        *divisor = (*divisor / gcd(*divisor, required)).checked_mul(required)?;
        let Some((other, b)) = basis.get(&j) else {
            for v in row.0.values_mut() {
                *v /= h
            }

            row.1 /= h;
            basis.insert(j, row);
            return Some(());
        };
        let pivot = other[&j];
        let common = gcd(a, pivot);
        let u = pivot / common;
        let v = a / common;
        let combine = |x: i128, y: i128| {
            x.checked_mul(u)?
                .checked_sub(y.checked_mul(v)?)
                .filter(|n| *n != i128::MIN)
        };
        row.1 = combine(row.1, *b)?;
        let mut next = BTreeMap::new();

        for (&k, &x) in &row.0 {
            let val = combine(x, other.get(&k).copied().unwrap_or(0))?;

            if val != 0 {
                next.insert(k, val);
            }
        }
        for (&k, &y) in other {
            if !row.0.contains_key(&k) {
                next.insert(k, combine(0, y)?);
            }
        }
        row.0 = next;
        let factor = row.0.values().copied().fold(row.1, gcd);

        if factor > 1 {
            for x in row.0.values_mut() {
                *x /= factor
            }

            row.1 /= factor;
        }
    }
    Some(())
}

fn obstruction(rows: &[Row], mut d: i128, end: Instant) -> (i128, i128) {
    let mut eq: Vec<_> = rows
        .iter()
        .filter(|r| r.lo.is_some() && r.lo == r.hi)
        .collect();
    eq.sort_by_key(|r| r.terms.len());
    let mut basis = BTreeMap::new();

    for row in eq {
        if Instant::now() >= end {
            break;
        }

        let terms: BTreeMap<_, _> = row.terms.iter().copied().collect();

        if terms.len() != row.terms.len() || terms.values().any(|&v| v == 0) {
            continue;
        }
        let _ = insert((terms, row.lo.unwrap()), &mut basis, &mut d, end);
    }

    let forward = d;
    // Reverse the triangular pivots, leaving free columns last.
    let mut back = BTreeMap::new();

    for (row, b) in basis.values().rev() {
        if Instant::now() >= end {
            break;
        }

        let permuted = row
            .iter()
            .map(|(&j, &v)| {
                let k = if basis.contains_key(&j) {
                    u32::MAX as usize - j
                } else {
                    u32::MAX as usize + 1 + j
                };
                (k, v)
            })
            .collect();
        let _ = insert((permuted, *b), &mut back, &mut d, end);
    }

    (forward, d)
}

// Unsigned base-128 denominator followed by signed zigzag base-128 entries.
// Vector length is known from the original LP.
fn payload(w: &Witness) -> usize {
    let bytes = |x: u128| (128 - x.leading_zeros() as usize).max(1).div_ceil(7);
    bytes(w.d as u128)
        + w.x
            .iter()
            .map(|&v| bytes(((v as u128) << 1) ^ ((v >> 127) as u128)))
            .sum::<usize>()
}

fn proposal(v: &[f64], deadline: Instant) -> Option<(Vec<i128>, i128)> {
    reconstruct(v, deadline).or_else(|| fractions::wide(v, deadline))
}

struct Witness {
    x: Vec<i128>,
    d: i128,
    obj: i128,
}

fn replay(p: &Problem, mut x: Vec<i128>, mut d: i128, y: &[i128], dy: i128) -> Option<Witness> {
    let g = x.iter().copied().fold(d, gcd);

    for a in &mut x {
        *a /= g
    }

    d /= g;
    let obj = exact::replay(p, &x, d, y, dy)?;
    Some(Witness { x, d, obj })
}

fn secondary(
    face: &Problem,
    guess: &[f64],
    scale: i128,
    mode: &str,
    end: Instant,
) -> Option<Vec<f64>> {
    let mut other = face.clone();

    if mode == "grid" {
        let change = |b: &Bounds| {
            let side = |s: &[f64]| s.iter().map(|&v| v * scale as f64).collect();
            Bounds::new(side(b.lower()), side(b.upper())).ok()
        };
        other.set_row_bounds(change(face.row_bounds())?).ok()?;
        other.set_var_bounds(change(face.var_bounds())?).ok()?;
        let vars: Vec<_> = (0..face.num_vars()).collect();
        let z = jkopt::solve_milp(&other, &vars, settings(end), 128).ok()?;
        let z = z.incumbent?;

        if z.x.len() != vars.len() {
            return None;
        }

        return Some(z.x.iter().map(|v| v.round() / scale as f64).collect());
    }

    if mode != "zero" {
        let b = face.var_bounds();
        let costs = guess
            .iter()
            .enumerate()
            .map(|(j, &v)| {
                let l = b.lower()[j];
                let h = b.upper()[j];

                if !l.is_finite() || !h.is_finite() || l >= h {
                    return 0.;
                }

                let hash = (j as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15);
                let weight = ((hash >> 32) as i32) as f64 / (1_u64 << 31) as f64;

                if mode == "hash" {
                    return weight;
                }

                let t = v * scale as f64;
                let residual = t - t.round();
                residual + weight * 1e-5
            })
            .collect();
        other.set_objective(costs).ok()?;
    }

    Some(Solver::new_auto(&other, settings(end)).ok()?.solve().x)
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

    let end = start + WALL;
    let z = Solver::new_auto(p, settings(end))?.solve();
    let prices = proposal(&z.y, end);

    if std::env::var_os("JKOPT_DUMP_FLOAT").is_some() {
        let (y, dy) = prices.as_ref().map_or((&[][..], 0), |(y, d)| (&y[..], *d));

        eprintln!("{name} {dy} {:?} {y:?} {:?}", z.x, z.y);
        return Ok(());
    }

    let Some((y, dy)) = prices else {
        println!("{name}\tno_price");
        return Ok(());
    };
    let Some(face) = dual::tightened(p, &y, dy) else {
        println!("{name}\tunsupported");
        return Ok(());
    };

    let mut w = proposal(&z.x, end).and_then(|(x, d)| replay(p, x, d, &y, dy));

    for mode in ["zero", "hash"] {
        if w.is_some() || Instant::now() >= end {
            break;
        }

        w = secondary(&face, &z.x, 1, mode, end)
            .and_then(|v| proposal(&v, end))
            .and_then(|(x, d)| replay(p, x, d, &y, dy));
    }

    let Some(w) = w.filter(|_| Instant::now() < end) else {
        println!("{name}\tno_point");
        return Ok(());
    };

    let base = start.elapsed().as_nanos();
    let before = Instant::now();
    let obj_d = w.d / gcd(w.obj, w.d);
    let rows = exact::face(p, &y, dy, 1).unwrap();
    let (forward, d) = obstruction(&rows, obj_d, before + Duration::from_millis(500));
    let elapsed = before.elapsed().as_nanos();
    assert_eq!(w.d % d, 0, "{name}");

    if std::env::var_os("JKOPT_DUMP_SEED").is_some()
        || (d == w.d && std::env::var_os("JKOPT_DUMP_GRID").is_some())
    {
        eprintln!("{name} {} {dy} {:?} {:?}", w.d, w.x, y);
    }

    let guess: Vec<_> = w.x.iter().map(|&a| a as f64 / w.d as f64).collect();
    let mut result = [0; 5];
    let mut bytes = [0; 5];
    let mut times = [0; 5];

    for (i, mode) in ["zero", "hash", "grid", "guided", "plain"]
        .iter()
        .enumerate()
    {
        if d == w.d {
            break;
        }

        let now = Instant::now();
        let deadline = now + BUDGET;
        let (method, target) = if *mode == "plain" {
            ("grid", obj_d)
        } else {
            (*mode, d)
        };

        let answer = secondary(&face, &guess, target, method, deadline)
            .and_then(|v| {
                if method == "grid" {
                    Some((super::round(&v, target)?, target))
                } else {
                    proposal(&v, deadline)
                }
            })
            .and_then(|(x, dx)| replay(p, x, dx, &y, dy));

        times[i] = now.elapsed().as_nanos();

        if let Some(q) = answer.filter(|_| Instant::now() < deadline) {
            assert_eq!(q.d % d, 0, "{name}");
            result[i] = q.d;
            bytes[i] = payload(&q) as i128;

            if *mode == "grid" && q.d == d && std::env::var_os("JKOPT_DUMP_GRID").is_some() {
                eprintln!("{name} {} {dy} {:?} {:?}", q.d, q.x, y);
            }
        }
    }

    let cols = |v: &[i128]| v.iter().map(i128::to_string).collect::<Vec<_>>().join("\t");
    println!(
        "{name}\tok\t{}\t{}\t{dy}\t{obj_d}\t{d}\t{}\t{base}\t{elapsed}\t{}\t{forward}\t{}\t{}",
        w.obj,
        w.d,
        cols(&result),
        cols(&times.map(|t| t as i128)),
        payload(&w),
        cols(&bytes)
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn equality(terms: Vec<(usize, i128)>, b: i128) -> Row {
        Row {
            terms,
            lo: Some(b),
            hi: Some(b),
        }
    }

    #[test]
    fn back_substitution_exposes_a_divisor_and_normalizes() {
        // 4x + 2y = 2 and y = 0. Forward pivots alone miss the parity condition.
        let rows = [equality(vec![(0, 4), (1, 2)], 2), equality(vec![(1, 1)], 0)];
        let (_, d) = obstruction(&rows, 1, Instant::now() + BUDGET);
        assert_eq!(d, 2);
        // Equal-length triangular rows keep the first pivot ahead of the second.
        let rows = [
            equality(vec![(0, 2), (1, 1)], 1),
            equality(vec![(1, 1), (2, 2)], 0),
        ];
        // Reverse substitution leaves the free column even.
        assert_eq!(obstruction(&rows, 1, Instant::now() + BUDGET), (1, 2));
    }

    #[test]
    fn all_enumerated_scales_are_multiples() {
        for seed in 0..243i128 {
            let coeff = |k: u32| (seed / 3i128.pow(k)) % 3 - 1;
            let rows = [
                equality(
                    vec![(0, 1 + coeff(0).abs()), (1, 1 + coeff(1).abs())],
                    coeff(2),
                ),
                equality(vec![(0, 2), (1, 1 + coeff(3).abs())], coeff(4)),
            ];
            let (f, d) = obstruction(&rows, 1, Instant::now() + BUDGET);
            assert_eq!(d % f, 0, "seed {seed}");
            for scale in 1..=6 {
                for x in -6..=6 {
                    for y in -6..=6 {
                        if rows
                            .iter()
                            .all(|r| r.terms[0].1 * x + r.terms[1].1 * y == scale * r.lo.unwrap())
                        {
                            assert_eq!(scale % d, 0, "seed {seed} point ({x},{y})/{scale}")
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn incompatible_half_grid_fails_replay() {
        let p = Problem::minimize(
            vec![0.],
            jkopt::Csr::from_triplets(1, 1, [(0, 0, 3.)]).unwrap(),
            Bounds::equal_to(vec![1.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        assert!(replay(&p, vec![1], 2, &[0], 1).is_none());
        let w = replay(&p, vec![2], 6, &[0], 1).unwrap();
        assert_eq!((w.d, payload(&w)), (3, 2));
    }
}
