//! An equality can define a private integer total from shared switches.
//! Once the switches are fixed, exact division decides the total. Count
//! only the remaining choices after the ordinary integer cuts.

use super::{Cuts, Problem, WIDTH};
use crate::pdlp::milp::{Incumbent, candidate};

const BITS: usize = 16;
const LIMIT: f64 = 65_535.;

#[derive(Clone, Copy, Default)]
struct Toggle {
    column: usize,
    price: i64,
    first: f64,
    other: f64,
}

fn small(v: f64) -> bool {
    v.abs() <= LIMIT && v.fract() == 0.
}

fn complete(p: &Problem, totals: &[usize], x: &mut [f64]) -> Result<(), usize> {
    for (i, &j) in totals.iter().enumerate() {
        let (cols, a) = p.constraints().row(i);
        let mut rhs = p.row_bounds().lower()[i] as i64;
        let mut divisor = 0;

        for (&k, &v) in cols.iter().zip(a) {
            if k as usize == j {
                divisor = v as i64;
            } else {
                rhs -= v as i64 * x[k as usize] as i64;
            }
        }
        if rhs % divisor != 0 {
            return Err(i);
        }
        let total = (rhs / divisor) as f64;

        if total < p.var_bounds().lower()[j] || total > p.var_bounds().upper()[j] {
            return Err(i);
        }
        x[j] = total;
    }
    Ok(())
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();
    let rows = p.row_bounds();
    let vars = p.var_bounds();

    if n != ids.len()
        || n > WIDTH
        || m == 0
        || m >= n
        || rows.lower() != rows.upper()
        || !small(p.offset())
        || !rows.lower().iter().all(|&b| small(b))
        || !p.objective().iter().all(|&c| small(c))
        || vars
            .lower()
            .iter()
            .chain(vars.upper())
            .any(|&v| v.is_finite() && !small(v))
        || stop()
    {
        return None;
    }

    let a = p.constraints();
    let mut degree = [0_u16; WIDTH];

    for (&j, &v) in a.col_idx().iter().zip(a.values()) {
        if !small(v) {
            return None;
        }

        degree[j as usize] += 1;
    }

    if degree[..n].contains(&0) {
        return None;
    }

    // One unpriced, private count in every row. Prefer an actual
    // integer interval over a zero-price switch when both are private.
    let mut totals = [0; WIDTH];
    let totals = &mut totals[..m];

    for (i, j) in totals.iter_mut().enumerate() {
        let (cols, vs) = a.row(i);
        let total = cols
            .iter()
            .zip(vs)
            .filter_map(|(&k, &v)| {
                let k = k as usize;
                (degree[k] == 1 && p.objective()[k] == 0. && v.abs() >= 2.).then_some((
                    vars.upper()[k] - vars.lower()[k] > 1.,
                    v.abs() as i64,
                    k,
                ))
            })
            .max()?
            .2;
        *j = total;
        degree[total] = 0;
    }

    let mut x = vars.lower().to_vec();
    let mut tightened;
    let hi = if n - m > BITS {
        tightened = vars.upper().to_vec();
        Cuts::derive(p, ids, &mut x, &mut tightened, &stop)?;

        if stop() {
            return None;
        }

        tightened.as_slice()
    } else {
        vars.upper()
    };

    // At most WIDTH products of two 16-bit integers contribute to
    // a price or a residual. Both are exact in i64 and binary64.
    let sign = p.sense().sign();
    let mut base = (sign * p.offset()) as i64;
    let mut switches = [Toggle::default(); BITS];
    let mut size = 0;

    for j in 0..n {
        if degree[j] == 0 {
            continue;
        }
        let c = (sign * p.objective()[j]) as i64;
        let (lo, h) = (x[j], hi[j]);

        if !small(lo) || !small(h) || h - lo > 1. || h < lo {
            return None;
        }
        let (first, other) = if c < 0 { (h, lo) } else { (lo, h) };
        base += c * first as i64;

        if lo != h {
            *switches.get_mut(size)? = Toggle {
                column: j,
                price: c.abs(),
                first,
                other,
            };

            size += 1;
        }
    }

    let switches = &mut switches[..size];
    switches.sort_unstable_by_key(|s| s.price);
    let mut best = i64::MAX;
    let mut answer = None;
    let mut work = 8_000_000usize;

    // Reuse the now idle degree table to locate the first changing
    // switch in each failed equality. A fixed column never changes.
    let mut rank = degree;
    rank[..n].fill(size as u16);

    for (k, s) in switches.iter().enumerate() {
        rank[s.column] = k as u16;
        x[s.column] = s.first;
    }

    let mut mask = 0usize;
    let mut cost = 0;

    loop {
        if mask.is_multiple_of(128) && stop() {
            return None;
        }
        // Every switch adds a nonnegative amount to the box minimum.
        // No cheaper subset is possible until a set bit clears.
        let mut skip = mask.trailing_zeros();

        if cost < best {
            work = work.checked_sub(a.nnz())?;

            match complete(p, totals, &mut x) {
                Ok(()) => {
                    best = cost;
                    answer = Some(mask);

                    if cost == 0 {
                        break;
                    }
                }
                Err(i) => {
                    // Reject the whole run until some bit of this row
                    // changes. The private count cannot change by itself.
                    skip = u32::from(a.row(i).0.iter().map(|&j| rank[j as usize]).min()?);
                }
            }
        }

        let next = (mask | ((1 << skip) - 1)) + 1;

        if next >= 1 << size {
            break;
        }
        let mut changed = mask ^ next;

        while changed != 0 {
            let k = changed.trailing_zeros() as usize;
            changed &= changed - 1;
            let s = switches[k];

            if next & (1 << k) == 0 {
                x[s.column] = s.first;
                cost -= s.price;
            } else {
                x[s.column] = s.other;
                cost += s.price;
            }
        }

        mask = next;
    }

    let winner = answer?;

    if winner != mask {
        for (k, s) in switches.iter().enumerate() {
            x[s.column] = if winner & (1 << k) == 0 {
                s.first
            } else {
                s.other
            };
        }
        complete(p, totals, &mut x).ok()?;
    }

    if stop() {
        return None;
    }

    let point = candidate(p, x, ids, 0.)?;
    (point.violation == 0. && sign * point.objective == (base + best) as f64).then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn single(size: f64, stock: f64, upper: f64) -> Problem {
        Problem::minimize(
            vec![-7., 3., 0.],
            Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.), (0, 2, -size)]).unwrap(),
            Bounds::new(vec![-stock], vec![-stock]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1., 1., upper]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn division_and_the_final_count_limit_both_matter() {
        for (size, stock, upper, cost) in [
            (2., 0., 1., -4.),
            (2., 1., 1., -7.),
            (2., 0., 0., 0.),
            (3., 0., 2., 0.),
            (3., 1., 1., -4.),
        ] {
            let p = single(size, stock, upper);
            let point = solve(&p, &[0, 2, 1], || false).unwrap();
            assert_eq!(point.objective, cost);
            assert_eq!(point.violation, 0.);
            assert!(solve(&p, &[0, 1], || false).is_none());
            assert!(solve(&p, &[0, 1, 2], || true).is_none());
        }

        let p = single(3., 1., 0.);
        assert!(solve(&p, &[0, 1, 2], || false).is_none());
        let p = single(2.5, 0., 1.);
        assert!(solve(&p, &[0, 1, 2], || false).is_none());
    }

    #[test]
    fn skipping_switches_matches_all_masks_even_with_shared_or_free_choices() {
        let ids = (0..12).collect::<Vec<_>>();
        let mut draw = crate::pdlp::milp::random_index(48139);

        for case in 0..128 {
            let mut rows = Vec::new();
            let mut rhs = Vec::new();
            let mut cost = vec![0.; 12];
            let mut hi = vec![1.; 12];

            for v in &mut cost[..8] {
                *v = draw(9) as f64 - 4.;
            }

            for i in 0..4 {
                for j in 0..8 {
                    if i == j % 4 || draw(3) == 0 {
                        let amount = if i == j % 4 { 1. } else { draw(7) as f64 - 3. };

                        if amount != 0. {
                            rows.push((i, j, amount));
                        }
                    }
                }
                rows.push((i, i + 8, -(2. + draw(3) as f64)));
                rhs.push(-(draw(4) as f64));
                hi[i + 8] = 2. + draw(3) as f64;
            }

            let p = Problem::minimize(
                cost,
                Csr::from_triplets(4, 12, rows).unwrap(),
                Bounds::new(rhs.clone(), rhs).unwrap(),
                Bounds::new(vec![0.; 12], hi).unwrap(),
            )
            .unwrap();

            let mut x = [0.; 12];
            let mut best = None;

            for mask in 0..256 {
                for (j, v) in x[..8].iter_mut().enumerate() {
                    *v = f64::from(mask & (1 << j) != 0);
                }

                if complete(&p, &[8, 9, 10, 11], &mut x).is_ok() {
                    let value = p.objective_value(&x);
                    best = Some(best.map_or(value, |v: f64| v.min(value)));
                }
            }
            assert_eq!(
                solve(&p, &ids, || false).map(|p| p.objective),
                best,
                "case {case}"
            );
        }
    }

    #[test]
    fn bound_cuts_determine_more_switches_than_the_scan_can_visit() {
        let n = 94;
        let mut a = Vec::new();
        let mut rhs = Vec::new();

        for j in 0..n {
            a.push((j, j, 1.));

            if j > 0 {
                a.push((j, j - 1, 1.));
            }
            a.push((j, n + j, -2.));
            rhs.push(1.);
        }
        let mut hi = vec![f64::INFINITY; 2 * n];
        hi[..n].fill(1.);
        let mut cost = vec![0.; 2 * n];
        cost[..n].fill(3.);
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(n, 2 * n, a).unwrap(),
            Bounds::new(rhs.clone(), rhs).unwrap(),
            Bounds::new(vec![0.; 2 * n], hi).unwrap(),
        )
        .unwrap();

        let ids = (0..2 * n).collect::<Vec<_>>();
        let point = solve(&p, &ids, || false).unwrap();
        assert_eq!(point.objective, 141.);
        assert_eq!(point.violation, 0.);
    }
}
