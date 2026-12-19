//! Optimize prices shared by groups of rows, then split groups using
//! violations of the relaxed solution. Only original-space replay accepts.

use super::{Problem, Solver, WALL, exact, fractions, integer, reconstruct, round, settings};
use jkopt::{Bounds, Csr, Status};
use std::collections::BTreeMap;
use std::time::{Duration, Instant};

pub(super) const HEADER: &str = "name\tarm\trounds\tgroups\tbound_num\tdy\tstatus\tvia\tobjective_num\tdx\tshared_ns\tprice_ns\ttotal_ns\tfirst_num\tfirst_dy";
const MAX_GROUPS: usize = 512;

struct Price {
    y: Vec<i128>,
    dy: i128,
    lower: i128,
}

fn support(b: &Bounds, i: usize, price: i128) -> Option<i128> {
    if price == 0 {
        return Some(0);
    }
    let end = if price > 0 {
        b.lower()[i]
    } else {
        b.upper()[i]
    };
    integer(end)?.checked_mul(price)
}

impl Price {
    // Exact lower bound even when the restricted primal has no useful lift.
    fn new(p: &Problem, y: Vec<i128>, dy: i128) -> Option<Self> {
        if dy <= 0 || y.len() != p.num_rows() {
            return None;
        }
        let mut lower = integer(p.offset())?.checked_mul(dy)?;
        let mut r = p
            .objective()
            .iter()
            .map(|&v| integer(v)?.checked_mul(dy))
            .collect::<Option<Vec<_>>>()?;

        for (i, &v) in y.iter().enumerate() {
            if v == 0 {
                continue;
            }
            lower = lower.checked_add(support(p.row_bounds(), i, v)?)?;
            let (cols, a) = p.constraints().row(i);

            for (&j, &c) in cols.iter().zip(a) {
                let j = j as usize;
                r[j] = r[j].checked_sub(integer(c)?.checked_mul(v)?)?;
            }
        }
        for (j, &v) in r.iter().enumerate() {
            lower = lower.checked_add(support(p.var_bounds(), j, v)?)?;
        }
        Some(Self { y, dy, lower })
    }

    fn improves(&self, old: &Self) -> bool {
        match (
            self.lower.checked_mul(old.dy),
            old.lower.checked_mul(self.dy),
        ) {
            (Some(a), Some(b)) => a > b,
            _ => false,
        }
    }
}

fn partition(keys: impl Iterator<Item = (usize, i64)>) -> (Vec<usize>, usize) {
    let mut ids = BTreeMap::new();
    let groups = keys
        .map(|key| {
            let next = ids.len();
            *ids.entry(key).or_insert(next)
        })
        .collect();
    (groups, ids.len())
}

fn initial(p: &Problem, hint: Option<&[f64]>) -> (Vec<usize>, usize) {
    let rows = p.row_bounds();
    let scale = hint.map_or(0., |y| y.iter().map(|v| v.abs()).fold(0., f64::max));
    partition((0..p.num_rows()).map(|i| {
        let l = rows.lower()[i];
        let h = rows.upper()[i];
        let kind = if l == h {
            0
        } else if !l.is_finite() {
            1
        } else if !h.is_finite() {
            2
        } else {
            3
        };
        let bin = match hint {
            Some(y) if scale > 0. => (32. * (y[i] / scale)).round() as i64,
            _ => 0,
        };
        (kind, bin)
    }))
}

// Adding the bounds and coefficients within a group restricts its rows to
// a common multiplier. Splitting preserves every previous price assignment.
fn aggregate(p: &Problem, group: &[usize], m: usize) -> Option<Problem> {
    let mut lo = vec![0.; m];

    let mut hi = vec![0.; m];
    let mut entries = Vec::with_capacity(p.constraints().values().len());

    for (i, &g) in group.iter().enumerate() {
        lo[g] += p.row_bounds().lower()[i];
        hi[g] += p.row_bounds().upper()[i];
        let (cols, a) = p.constraints().row(i);
        entries.extend(cols.iter().zip(a).map(|(&j, &v)| (g, j as usize, v)));
    }

    Problem::minimize(
        p.objective().to_vec(),
        Csr::from_triplets(m, p.num_vars(), entries).ok()?,
        Bounds::new(lo, hi).ok()?,
        p.var_bounds().clone(),
    )
    .ok()
}

fn split(p: &Problem, group: &[usize], x: &[f64]) -> (Vec<usize>, usize) {
    partition(group.iter().enumerate().map(|(i, &g)| {
        let ax = p.constraints().row_dot(i, x);
        let side = if ax < p.row_bounds().lower()[i] - 1e-8 {
            -1
        } else if ax > p.row_bounds().upper()[i] + 1e-8 {
            1
        } else {
            0
        };
        (g, side)
    }))
}

struct Attempt {
    best: Option<Price>,
    first: Option<(i128, i128)>,
    rounds: usize,
    groups: usize,
    lift: Option<Vec<f64>>,
}

fn rational(v: &[f64], end: Instant) -> Option<(Vec<i128>, i128)> {
    reconstruct(v, end).or_else(|| fractions::wide(v, end))
}

impl Attempt {
    fn new() -> Self {
        Self {
            best: None,
            first: None,
            rounds: 0,
            groups: 0,
            lift: None,
        }
    }

    fn consider(&mut self, price: Option<Price>) {
        if let Some(q) = price
            && self.best.as_ref().is_none_or(|old| q.improves(old))
        {
            self.best = Some(q);
        }
    }

    fn refine(&mut self, p: &Problem, hint: Option<&[f64]>, deadline: Instant) {
        let (mut group, mut m) = initial(p, hint);

        while self.rounds < 8 && m <= MAX_GROUPS && Instant::now() < deadline {
            let Some(small) = aggregate(p, &group, m) else {
                break;
            };
            let Ok(mut solver) = Solver::new_simplex(&small, settings(deadline)) else {
                break;
            };
            let z = solver.solve();
            self.rounds += 1;
            self.groups = m;

            if z.status != Status::Optimal {
                break;
            }

            if let Some((prices, dy)) = rational(&z.y, deadline) {
                let y = group.iter().map(|&g| prices[g]).collect();
                self.consider(Price::new(p, y, dy));
            }

            if self.rounds == 1 {
                self.first = self.best.as_ref().map(|q| (q.lower, q.dy));
            }

            let (next, n) = split(p, &group, &z.x);

            if n == m {
                self.lift = Some(z.x);
                break;
            }

            group = next;
            m = n;
        }
    }
}

pub(super) fn tightened(p: &Problem, y: &[i128], dy: i128) -> Option<Problem> {
    let rows = exact::face(p, y, dy, 1)?;
    let (a, b) = rows.split_at(p.num_rows());
    let bounds = |rows: &[super::Row]| {
        Bounds::new(
            rows.iter()
                .map(|r| r.lo.map_or(f64::NEG_INFINITY, |v| v as f64))
                .collect(),
            rows.iter()
                .map(|r| r.hi.map_or(f64::INFINITY, |v| v as f64))
                .collect(),
        )
        .ok()
    };

    let mut face = p.clone();
    face.set_row_bounds(bounds(a)?).ok()?;
    face.set_var_bounds(bounds(b)?).ok()?;
    face.set_objective(vec![0.; p.num_vars()]).ok()?;

    Some(face)
}

fn recover(
    p: &Problem,
    attempt: &Attempt,
    deadline: Instant,
) -> Option<(&'static str, i128, i128)> {
    let q = attempt.best.as_ref()?;
    let verify = |x: &[f64]| {
        let (x, dx) = rational(x, deadline)?;
        let obj = exact::replay(p, &x, dx, &q.y, q.dy)?;
        Some((obj, dx))
    };

    if let Some(x) = &attempt.lift
        && let Some((obj, d)) = verify(x)
    {
        return Some(("lift", obj, d));
    }

    if Instant::now() >= deadline {
        return None;
    }

    let face = tightened(p, &q.y, q.dy)?;
    let mut solver = Solver::new_auto(&face, settings(deadline)).ok()?;
    let z = solver.solve();

    if let Some((obj, d)) = verify(&z.x) {
        return Some(("face", obj, d));
    }

    if Instant::now() >= deadline {
        return None;
    }

    // Select a different vertex of the same face. Use bounded variables only.
    let b = face.var_bounds();
    let costs = b
        .lower()
        .iter()
        .zip(b.upper())
        .enumerate()
        .map(|(j, (&l, &h))| {
            if l.is_finite() && h.is_finite() && l < h {
                let hash = (j as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15);
                ((hash >> 32) as i32) as f64 / (1_u64 << 31) as f64
            } else {
                0.
            }
        })
        .collect();

    let mut other = face;
    other.set_objective(costs).ok()?;
    let z = Solver::new_auto(&other, settings(deadline)).ok()?.solve();
    let (obj, d) = verify(&z.x)?;
    Some(("vertex", obj, d))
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

    let parse = start.elapsed();
    let now = Instant::now();
    let mut opts = settings(now + Duration::from_millis(100));
    opts.iteration_limit = 64;
    let z = Solver::new(p, opts)?.solve();
    let warm = parse + now.elapsed();

    for arm in ["zero", "rounded", "cold", "warm"] {
        let shared = if matches!(arm, "rounded" | "warm") {
            warm
        } else {
            parse
        };

        let t = Instant::now();
        let end = t + WALL.saturating_sub(shared);
        let until = end.min(t + Duration::from_millis(250));
        let mut attempt = Attempt::new();

        match arm {
            "zero" => attempt.consider(Price::new(p, vec![0; p.num_rows()], 1)),
            "rounded" => {
                for d in super::DENOMINATORS {
                    if Instant::now() >= until {
                        break;
                    }

                    attempt.consider(round(&z.y, d).and_then(|y| Price::new(p, y, d)));
                }
            }
            _ => attempt.refine(p, (arm == "warm").then_some(z.y.as_slice()), until),
        }

        let price_ns = t.elapsed().as_nanos();
        let result = recover(p, &attempt, end);
        let total = shared + t.elapsed();
        emit(
            name,
            arm,
            attempt,
            result,
            [shared.as_nanos(), price_ns, total.as_nanos()],
        );
    }

    // Reuse a completed automatic solve. Charge the baseline and all failed
    // attempts to this route. Never use a reference objective in selection.
    let now = Instant::now();
    let end = now + WALL.saturating_sub(parse);
    let z = Solver::new_auto(p, settings(end))?.solve();
    let shared = parse + now.elapsed();
    let mut attempt = Attempt::new();
    let mut outcome = None;
    let price = Instant::now();

    if Instant::now() < end {
        for wide in [false, true] {
            let propose = if wide { fractions::wide } else { reconstruct };
            let Some((y, d)) = propose(&z.y, end) else {
                continue;
            };
            let Some(q) = Price::new(p, y, d) else {
                continue;
            };

            if let Some((x, dx)) = propose(&z.x, end)
                && let Some(obj) = exact::replay(p, &x, dx, &q.y, q.dy)
            {
                attempt.best = Some(q);
                outcome = Some((if wide { "wide" } else { "original" }, obj, dx));
                break;
            }
            attempt.consider(Some(q));
        }
    }

    if outcome.is_none() {
        for d in super::DENOMINATORS {
            if Instant::now() >= end {
                break;
            }

            attempt.consider(round(&z.y, d).and_then(|y| Price::new(p, y, d)));
        }
    }

    let price_ns = price.elapsed().as_nanos();

    if outcome.is_none() && Instant::now() < end {
        attempt.lift = Some(z.x);
        outcome = recover(p, &attempt, end);
    }

    let total = parse + now.elapsed();
    emit(
        name,
        "reuse",
        attempt,
        outcome,
        [shared.as_nanos(), price_ns, total.as_nanos()],
    );
    Ok(())
}

fn emit(
    name: &str,
    arm: &str,
    attempt: Attempt,
    result: Option<(&str, i128, i128)>,
    [shared, price_ns, total]: [u128; 3],
) {
    let status = if total > WALL.as_nanos() {
        "late"
    } else if result.is_some() {
        "exact"
    } else if attempt.best.is_some() {
        "bound"
    } else {
        "abstain"
    };

    let (via, obj, dx) = result.unwrap_or(("-", 0, 0));
    let (lower, dy) = attempt.best.map_or((0, 0), |q| (q.lower, q.dy));
    let (first, fd) = attempt.first.unwrap_or_default();
    println!(
        "{name}\t{arm}\t{}\t{}\t{lower}\t{dy}\t{status}\t{via}\t{obj}\t{dx}\t{}\t{price_ns}\t{}\t{first}\t{fd}",
        attempt.rounds, attempt.groups, shared, total
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_bound_includes_offset_and_checks_support() {
        let mut p = Problem::minimize(
            vec![3.],
            Csr::from_triplets(1, 1, [(0, 0, 2.)]).unwrap(),
            Bounds::at_least(vec![5.]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();
        p.set_offset(-7.).unwrap();
        assert!(Price::new(&p, vec![-1], 1).is_none());
        assert!(Price::new(&p, vec![1], 1).is_none());
        assert!(Price::new(&p, vec![3], 0).is_none());
        assert!(Price::new(&p, vec![i128::MAX], 2).is_none());
        let q = Price::new(&p, vec![3], 2).unwrap();
        assert_eq!(q.lower, 1);
        assert_eq!(exact::replay(&p, &[5], 2, &q.y, q.dy), Some(1));
    }

    #[test]
    fn violation_splits_a_shared_price_and_recovers_the_optimum() {
        let p = Problem::minimize(
            vec![1., 3.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap(),
            Bounds::at_least(vec![1., 1.]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let mut a = Attempt::new();
        let end = Instant::now() + WALL;
        a.refine(&p, None, end);
        assert_eq!(a.first, Some((2, 1)));
        assert_eq!((a.rounds, a.groups), (2, 2));
        assert_eq!(a.best.as_ref().unwrap().lower, 4);
        assert_eq!(recover(&p, &a, end), Some(("lift", 4, 1)));
    }

    #[test]
    fn generated_bounds_and_refinements_match_enumeration() {
        for seed in 0..243 {
            let val = |j: usize| ((seed + 17 * j + j * j) % 5) as i128 - 2;
            let entries = (0..4).flat_map(|i| (0..3).map(move |j| (i, j, val(i * 3 + j) as f64)));
            let p = Problem::minimize(
                (0..3).map(|j| val(12 + j) as f64).collect(),
                Csr::from_triplets(4, 3, entries).unwrap(),
                Bounds::new(vec![-2.; 4], vec![3.; 4]).unwrap(),
                Bounds::new(vec![-1.; 3], vec![2.; 3]).unwrap(),
            )
            .unwrap();
            let y: Vec<_> = (0..4)
                .map(|i| ((seed / 3usize.pow(i)) % 3) as i128 - 1)
                .collect();
            let q = Price::new(&p, y.clone(), 2).unwrap();
            let mut min = i128::MAX;
            let mut feasible = i128::MAX;
            for k in 0..64 {
                let x: Vec<_> = (0..3)
                    .map(|j| ((k / 4usize.pow(j)) % 4) as i128 - 1)
                    .collect();
                let dot = |i: usize| {
                    x.iter()
                        .enumerate()
                        .map(|(j, &v)| val(i * 3 + j) * v)
                        .sum::<i128>()
                };
                let cost = 2 * dot(4);
                let lagrange = cost
                    + y.iter()
                        .enumerate()
                        .map(|(i, &v)| v * (if v > 0 { -2 } else { 3 } - dot(i)))
                        .sum::<i128>();
                min = min.min(lagrange);
                if (0..4).all(|i| (-2..=3).contains(&dot(i))) {
                    feasible = feasible.min(cost)
                }
            }
            assert_eq!(q.lower, min, "seed {seed}");
            assert!(q.lower <= feasible, "seed {seed}");
            let groups = [0, 0, 1, 1];
            let x = [val(1) as f64, val(2) as f64, val(3) as f64];
            let (new, n) = split(&p, &groups, &x);
            let mut lifted = vec![0; n];
            for i in 0..4 {
                lifted[new[i]] = groups[i]
            }
            for i in 0..4 {
                assert_eq!(lifted[new[i]], groups[i], "seed {seed}")
            }
            let agg = aggregate(&p, &new, n).unwrap();
            for g in 0..n {
                let sum: f64 = (0..4)
                    .filter(|&i| new[i] == g)
                    .map(|i| p.constraints().row_dot(i, &x))
                    .sum();
                assert_eq!(agg.constraints().row_dot(g, &x), sum, "seed {seed}");
            }
        }
    }
}
