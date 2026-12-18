//! Eliminate unpenalized free state variables from equality-constrained QPs.

use super::{Instant, Point, Problem, Settings, equality};
use crate::{Bounds, Csr};

pub(super) fn candidate(p: &Problem) -> bool {
    let n = p.num_vars();
    let m = p.num_rows();
    (128..=50_000).contains(&n)
        && m > 0
        && m < n
        && p.constraints().nnz() <= 8 * n
        && p.quadratic().is_some_and(|q| q.nnz() > 0 && q.nnz() < n)
        && p.row_bounds().lower() == p.row_bounds().upper()
        && p.row_bounds().lower().iter().all(|v| v.is_finite())
        && {
            let vars = p.var_bounds();
            let free = vars
                .lower()
                .iter()
                .zip(vars.upper())
                .filter(|(l, h)| !l.is_finite() && !h.is_finite())
                .count();
            free > 0 && (1..=8).contains(&m.saturating_sub(free))
        }
}

pub(super) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints();
    let q = p.quadratic()?;
    let vars = p.var_bounds();
    let sign = p.sense().sign();

    let mut x = vec![0.; n];

    let mut state = vec![false; n];
    let mut controls = Vec::new();
    let mut diag = Vec::new();
    let mut free = 0;

    for j in 0..n {
        let lo = vars.lower()[j];
        let hi = vars.upper()[j];

        match q.row(j) {
            ([], []) if lo == hi => x[j] = lo,
            ([], []) if !lo.is_finite() && !hi.is_finite() && p.objective()[j] == 0. => {
                state[j] = true;
                free += 1;
            }
            ([i], [d])
                if *i as usize == j && sign * d > 0. && (lo.is_finite() || hi.is_finite()) =>
            {
                let k = controls.len();
                diag.push((k, k, sign * d));
                controls.push(j);
            }
            _ => return None,
        }
    }
    let count = m.checked_sub(free)?;

    if !(1..=8).contains(&count) || free == 0 || count >= controls.len() || settings.expired(start)
    {
        return None;
    }

    // Every pivot row contains just one state not yet expressed in terms
    // of controls. The other state coefficients refer to earlier pivots.
    let at = a.transpose();
    let mut remaining = Vec::with_capacity(m);
    let mut queue = Vec::new();

    for i in 0..m {
        let degree = a.row(i).0.iter().filter(|&&j| state[j as usize]).count();
        remaining.push(degree);

        if degree == 1 {
            queue.push(i);
        }
    }
    let mut pivoted = vec![false; m];
    let mut order = Vec::with_capacity(free);

    while let Some(i) = queue.pop() {
        if remaining[i] != 1 {
            continue;
        }
        let (cols, values) = a.row(i);
        let k = cols.iter().position(|&j| state[j as usize])?;
        let j = cols[k] as usize;
        let scale = values[k].recip();

        let peak = values.iter().fold(0.0_f64, |v, a| v.max(a.abs()));

        if !scale.is_normal() || values[k].abs() < f64::EPSILON.sqrt() * peak {
            return None;
        }
        order.push((i, j, scale));
        state[j] = false;
        pivoted[i] = true;

        for &r in at.row(j).0 {
            let d = &mut remaining[r as usize];
            *d -= 1;

            if *d == 1 {
                queue.push(r as usize);
            }
        }
    }

    if order.len() != free || settings.expired(start) {
        return None;
    }

    *used += 1;
    settings.report(*used);

    // A reverse substitution maps a residual row price to all original
    // prices, annihilating the free columns. Apply that map one row at a
    // time instead of storing a dense map or expanding all state equations.
    let lift = |y: &mut [f64]| {
        for &(i, j, scale) in order.iter().rev() {
            y[i] = -scale * at.row_dot(j, y);
        }
    };

    let mut rhs = vec![0.; m];
    a.mul_vec(&x, &mut rhs);

    for (r, b) in rhs.iter_mut().zip(p.row_bounds().lower()) {
        *r = *b - *r;
    }

    let mut y = vec![0.; m];
    let mut reduced = Vec::with_capacity(count);
    let mut entries = Vec::new();
    let residual: Vec<_> = (0..m).filter(|&i| !pivoted[i]).collect();

    for (r, &i) in residual.iter().enumerate() {
        y.fill(0.);
        y[i] = 1.;
        lift(&mut y);

        if !y.iter().all(|price| price.is_finite()) {
            return None;
        }

        reduced.push(y.iter().zip(&rhs).map(|(price, b)| price * b).sum());

        for (k, &j) in controls.iter().enumerate() {
            let coeff = at.row_dot(j, &y);

            if coeff != 0. {
                entries.push((r, k, coeff));
            }
        }
    }

    let size = controls.len();
    let gather = |v: &[f64]| controls.iter().map(|&j| v[j]).collect();
    let small = Problem::minimize(
        controls.iter().map(|&j| sign * p.objective()[j]).collect(),
        Csr::from_triplets(count, size, entries).ok()?,
        Bounds::equal_to(reduced).ok()?,
        Bounds::new(gather(vars.lower()), gather(vars.upper())).ok()?,
    )
    .ok()?
    .with_quadratic(Csr::from_triplets(size, size, diag).ok()?)
    .ok()?;

    let point = equality::solve(&small, settings, start, used)?;

    y.fill(0.);

    for (&i, v) in residual.iter().zip(point.y) {
        y[i] = v;
    }
    lift(&mut y);

    for (&j, v) in controls.iter().zip(point.x) {
        x[j] = v;
    }
    for (i, j, scale) in order {
        x[j] = (p.row_bounds().lower()[i] - a.row_dot(i, &x)) * scale;
    }

    x.iter()
        .chain(&y)
        .all(|v| v.is_finite())
        .then_some(Point { x, y })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Solver, Status};

    #[test]
    fn nontriangular_state_cycle_declines_before_charging_elimination() {
        let n = 128;
        let entries = (0..3).flat_map(|i| [(i, 0, 1.), (i, 1, 1.), (i, i + 2, 1.)]);

        let mut lower = vec![0.; n];
        lower[..2].fill(f64::NEG_INFINITY);
        let p = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(3, n, entries).unwrap(),
            Bounds::equal_to(vec![1.; 3]).unwrap(),
            Bounds::new(lower, vec![f64::INFINITY; n]).unwrap(),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (2..n).map(|j| (j, j, 1.))).unwrap())
        .unwrap();
        assert!(candidate(&p));
        let mut used = 0;
        assert!(solve(&p, &Settings::default(), Instant::now(), &mut used).is_none());
        assert_eq!(used, 0);
    }

    #[test]
    fn recover_integrated_controls_with_nonzero_fixed_endpoints() {
        let m = 100;
        let n = 2 * m + 1;
        let a = Csr::from_triplets(
            m,
            n,
            (0..m).flat_map(|i| [(i, i, -1.), (i, i + 1, 1.), (i, m + 1 + i, -1.)]),
        )
        .unwrap();

        let mut lo = vec![f64::NEG_INFINITY; m + 1];

        let mut hi = vec![f64::INFINITY; m + 1];
        lo[0] = 3.;
        lo[m] = 53.;
        hi[0] = lo[0];
        hi[m] = lo[m];
        lo.resize(n, -1.);
        hi.resize(n, 1.);
        let q = Csr::from_triplets(n, n, (m + 1..n).map(|j| (j, j, -2.))).unwrap();
        let p = Problem::maximize(
            vec![0.; n],
            a,
            Bounds::equal_to(vec![0.; m]).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap()
        .with_quadratic(q)
        .unwrap();
        assert!(candidate(&p));
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let solution = solver.solve();
        assert_eq!(solution.status, Status::Optimal);
        assert_eq!(solution.iterations, 2);

        for i in 0..m {
            assert!((solution.x[i] - (3. + 0.5 * i as f64)).abs() < 1e-10);
            assert!((solution.x[m + 1 + i] - 0.5).abs() < 1e-10);
            assert!((solution.y[i] - 1.).abs() < 1e-10);
        }
    }
}
