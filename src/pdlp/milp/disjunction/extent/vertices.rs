//! Intersections for a small continuous core. For any selection of
//! alternatives the feasible set is a polyhedron with finite lower
//! bounds. Partition it according to which affine function realizes the
//! peak. A linear price attains its minimum at a vertex of one piece.
//! Extra planes from inactive alternatives merely add points to check.

use super::{Extent, Incumbent, Problem, product, quotient, sum, units};

use super::super::super::take_candidate;
use crate::scalar::products::product_sum_sign;

type Row = [i64; 4];

// Use the common power of two only when every entry is a small
// exact integer after rescaling. Three-row minors are below 2^42,
// so the homogeneous coordinates convert exactly to f64. The
// four-term feasibility tests use fewer than 58 signed bits.
fn plane(a: [f64; 4]) -> Option<Row> {
    let e = a
        .iter()
        .filter(|x| **x != 0.)
        .map(|&x| units::parts(x).1)
        .min()?;

    if !(-250..=250).contains(&e) {
        return None;
    }
    let scale = 2_f64.powi(-e);
    let r = a.map(|x| x * scale);

    r.iter()
        .all(|v| v.abs() <= 8192. && v.fract() == 0.)
        .then(|| r.map(|v| v as i64))
}

fn subtract(a: f64, b: f64) -> Option<f64> {
    let (lo, hi) = sum(a, -b);
    (lo == hi).then_some(lo)
}

fn planes(m: &Extent) -> Option<(Vec<Row>, usize)> {
    let n = m.axes.len();
    // Cap the number of systems before allocating. Pure differences
    // are cheaper to handle by directly raising the lower bounds.
    let cap = match n {
        2 => 80,
        3 => 24,
        _ => return None,
    };

    if m.faces.len() > cap || m.faces.iter().all(|f| f.difference.is_some()) {
        return None;
    }
    let mut rows = Vec::with_capacity(m.faces.len() + 12);

    // Face order follows the original arm ranges. The following
    // rows enforce the domain and partition by peak ties.
    for g in &m.groups {
        for arm in &m.arms[g.arms.clone()] {
            for f in &m.faces[arm.faces.clone()] {
                let mut row = [0., 0., 0., f.rhs];

                for (&j, &a) in g.axes.iter().zip(&f.a) {
                    if a != 0. {
                        row[j] = a;
                    }
                }
                rows.push(plane(row)?);
            }
        }
    }

    for (j, v) in m.axes.iter().enumerate() {
        let mut row = [0.; 4];
        row[j] = 1.;
        row[3] = v.lo;
        rows.push(plane(row)?);

        if v.hi.is_finite() {
            row[3] = v.hi;
            rows.push(plane(row.map(|a| -a))?);
        }
    }

    let sides = rows.len();

    for (j, v) in m.axes.iter().enumerate() {
        let mut row = [0.; 4];
        row[j] = 1.;

        if v.tail.is_finite() {
            row[3] = subtract(m.peak.lo, v.tail)?;
            rows.push(plane(row)?);

            for (i, u) in m.axes[..j].iter().enumerate() {
                if u.tail.is_finite() {
                    row[i] = -1.;
                    row[3] = subtract(u.tail, v.tail)?;
                    rows.push(plane(row)?);
                    row[i] = 0.;
                }
            }
        }
    }
    Some((rows, sides))
}

fn meet(a: Row, b: Row, c: Row) -> Option<Row> {
    let det = |i: usize, j: usize, k: usize| {
        a[i] * (b[j] * c[k] - b[k] * c[j])
            + a[j] * (b[k] * c[i] - b[i] * c[k])
            + a[k] * (b[i] * c[j] - b[j] * c[i])
    };
    // Cramer's rule with a positive common denominator.
    let d = det(0, 1, 2);

    if d == 0 {
        return None;
    }
    let x = [det(3, 1, 2), det(0, 3, 2), det(0, 1, 3), d];

    Some(if d > 0 { x } else { x.map(|v| -v) })
}

fn bound(m: &Extent, x: Row) -> f64 {
    let mut price = 0.;
    let mut peak = m.peak.lo;

    for (j, v) in m.axes.iter().enumerate() {
        let lo = quotient(x[j] as f64, x[3] as f64).0;
        price = sum(price, product(v.cost, lo).0).0;

        if v.tail.is_finite() {
            peak = peak.max(sum(lo, v.tail).0);
        }
    }
    sum(price, product(m.peak.cost, peak).0).0
}

fn holds(r: &Row, x: Row) -> bool {
    r[0] * x[0] + r[1] * x[1] + r[2] * x[2] >= r[3] * x[3]
}

fn best(m: &Extent, rows: &[Row], sides: usize, stop: &impl Fn() -> bool) -> Option<(Row, f64)> {
    let mut lower = f64::INFINITY;
    let mut best = None;
    // Embed the two-coordinate case in the plane z = 0.
    let flat = [[0, 0, 1, 0]];

    for (i, &a) in rows.iter().enumerate() {
        if stop() {
            return None;
        }

        for (j, &b) in rows[..i].iter().enumerate() {
            let rest = if m.axes.len() == 2 {
                &flat[..]
            } else {
                &rows[..j]
            };

            for &c in rest {
                let Some(x) = meet(a, b, c) else {
                    continue;
                };

                let ok = |r: &Row| holds(r, x);

                if rows[m.faces.len()..sides].iter().all(ok)
                    && m.groups.iter().all(|g| {
                        m.arms[g.arms.clone()]
                            .iter()
                            .any(|a| rows[a.faces.clone()].iter().all(ok))
                    })
                {
                    let price = bound(m, x);

                    if price >= lower {
                        continue;
                    }
                    lower = price;
                    best = Some(x);
                }
            }
        }
    }

    Some((best?, lower))
}

// Interpret the selected point before binary64 export. For each
// column the exact value is base + numerator / D. Multiplication by
// D lets us check every original row, including disabled arms, using
// exact sums of products of the input coefficients.
fn exact(m: &Extent, p: &Problem, x: &[f64], v: Row) -> bool {
    let den = v[3] as f64;
    let mut peak = (m.peak.lo, 0.);

    for (j, a) in m.axes.iter().enumerate() {
        if a.tail.is_finite()
            && product_sum_sign(
                [
                    [a.tail, den],
                    [v[j] as f64, 1.],
                    [-peak.0, den],
                    [-peak.1, 1.],
                ]
                .into_iter(),
            )
            .is_gt()
        {
            peak = (a.tail, v[j] as f64);
        }
    }

    let column = |j: usize| {
        if j == m.peak.column {
            return peak;
        }

        if let Some(k) = m.axes.iter().position(|a| a.column == j) {
            return (0., v[k] as f64);
        }

        (x[j], 0.)
    };

    let rows = p.row_bounds();

    for r in 0..p.num_rows() {
        let (cols, coeff) = p.constraints().row(r);
        let compare = |rhs: f64| {
            let lhs = cols.iter().zip(coeff).flat_map(|(&j, &a)| {
                let (base, num) = column(j as usize);
                [[base, a, den], [num, a, 1.]]
            });
            product_sum_sign(lhs.chain([[-rhs, 1., den]]))
        };

        let lo = rows.lower()[r];
        let hi = rows.upper()[r];

        if lo.is_finite() && compare(lo).is_lt() || hi.is_finite() && compare(hi).is_gt() {
            return false;
        }
    }
    true
}

fn witness(
    m: &Extent,
    p: &Problem,
    ids: &[usize],
    rows: &[Row],
    v: Row,
    tolerance: f64,
) -> Option<Incumbent> {
    let mut x = p.var_bounds().lower().to_vec();

    for arm in &m.arms {
        x[arm.switch] = arm.off;
    }

    for g in &m.groups {
        let arm = m.arms[g.arms.clone()]
            .iter()
            .find(|arm| rows[arm.faces.clone()].iter().all(|r| holds(r, v)))?;
        x[arm.switch] = arm.on;
    }

    // Try the adjacent binary64 endpoints before resorting to a
    // numerical representation of an exactly feasible rational point.
    let mut bits = 0usize;
    let mut coords = [[0.; 2]; 3];

    for (j, coord) in coords[..m.axes.len()].iter_mut().enumerate() {
        let (lo, hi) = quotient(v[j] as f64, v[3] as f64);
        *coord = [lo, hi];

        if lo != hi {
            bits |= 1 << j;
        }
    }

    let largest = coords.iter().flatten().map(|x| x.abs()).fold(0., f64::max);
    let mut step = largest.next_up() - largest;

    for _ in 0..5 {
        let mut mask = bits;

        loop {
            let mut peak = m.peak.lo;

            for (j, a) in m.axes.iter().enumerate() {
                let val = coords[j][(mask >> j) & 1];
                x[a.column] = val;

                if a.tail.is_finite() {
                    peak = peak.max(sum(val, a.tail).1);
                }
            }
            x[m.peak.column] = peak;

            if let Some(point) = take_candidate(p, p.row_bounds(), &mut x, ids, 0.) {
                return Some(point);
            }

            if mask == 0 {
                break;
            }
            mask = (mask - 1) & bits;
        }

        if bits == 0 {
            return None;
        }

        // A tight slope can force both coordinates to move. Try
        // corners on a common power-of-two mesh before rounding.
        for pair in &mut coords[..m.axes.len()] {
            let base = (pair[0] / step).floor() * step;
            *pair = [base, base + step];
        }
        bits = (1 << m.axes.len()) - 1;
        step *= 2.;
    }

    if !exact(m, p, &x, v) {
        return None;
    }

    let mut peak = m.peak.lo;

    for (j, a) in m.axes.iter().enumerate() {
        let val = v[j] as f64 / v[3] as f64;
        x[a.column] = val;
        peak = peak.max(val + a.tail);
    }
    x[m.peak.column] = peak;
    take_candidate(p, p.row_bounds(), &mut x, ids, tolerance.min(1e-8))
}

pub(super) fn solve(
    m: &Extent,
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: &impl Fn() -> bool,
) -> Option<(Incumbent, f64)> {
    let (rows, sides) = planes(m)?;
    let (v, price) = best(m, &rows, sides, stop)?;
    let sign = p.sense().sign();
    let mut lower = sum(price, sign * p.offset()).0;

    for (j, &c) in p.objective().iter().enumerate() {
        if p.var_bounds().lower()[j] == p.var_bounds().upper()[j] {
            lower = sum(lower, product(sign * c, p.var_bounds().lower()[j]).0).0;
        }
    }
    if !lower.is_finite() {
        return None;
    }

    let point = witness(m, p, ids, &rows, v, tolerance)?;

    // A large fixed term or offset must not hide a change to the
    // price of the coordinates themselves during export.
    if (m.upper(&point) - price).abs() > tolerance * price.abs().max(1.) {
        return None;
    }

    Some((point, lower))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn third(disabled: f64) -> Problem {
        // Arm A forces 3x = 17. Even when arm B is off, 3x must
        // still cover its lower bound. Turning B on exceeds x <= 6.
        Problem::minimize(
            vec![1., 1., 2., 0., 0.],
            Csr::from_triplets(
                6,
                5,
                [
                    (0, 0, -1.),
                    (0, 2, 1.),
                    (1, 1, -1.),
                    (1, 2, 1.),
                    (2, 3, 1.),
                    (2, 4, 1.),
                    (3, 0, 3.),
                    (3, 3, -32.),
                    (4, 0, -3.),
                    (4, 3, -32.),
                    (5, 0, 3.),
                    (5, 4, -3.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![0., 0., 1., -15., -49., disabled],
                vec![
                    f64::INFINITY,
                    f64::INFINITY,
                    1.,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                ],
            )
            .unwrap(),
            Bounds::new(vec![0.; 5], vec![6., 3., f64::INFINITY, 1., 1.]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn rational_singleton_needs_both_exact_original_rows_and_export_tolerance() {
        let ids = [3, 4];
        let p = third(17.);
        let m = Extent::read(&p, &ids).unwrap();
        let (point, lower) = solve(&m, &p, &ids, 1e-8, &|| false).unwrap();
        assert_eq!(point.x[0], 17. / 3.);
        assert!(point.violation > 0. && point.violation <= 1e-14);
        assert!(lower <= 17. && lower > 16.999999999999);
        assert!(exact(&m, &p, &point.x, [17, 0, 0, 3]));
        assert!(solve(&m, &p, &ids, 1e-17, &|| false).is_none());
        let bad = third(17_f64.next_up());
        let wrong = Extent::read(&bad, &ids).unwrap();
        assert!(!exact(&wrong, &bad, &point.x, [17, 0, 0, 3]));
        assert!(solve(&wrong, &bad, &ids, 1e-8, &|| false).is_none());
    }

    #[test]
    fn signed_three_plane_intersection_and_parallel_rows() {
        let rows = [[1, 1, 0, 5], [1, 0, 1, 4], [0, 1, 1, 3]];
        let [a, b, c] = rows;

        for (u, v, w) in [(a, b, c), (b, a, c), (c, b, a)] {
            let h = meet(u, v, w).unwrap();
            assert_eq!(h, [6, 4, 2, 2]);
            assert!(rows.iter().all(|r| holds(r, h)));
        }
        assert!(meet(a, a, b).is_none());
        assert_eq!(plane([0.25, -0.5, 0., 1.]), Some([1, -2, 0, 4]));
        assert!(plane([1., 1_f64.next_up(), 0., 1.]).is_none());
    }

    #[test]
    fn large_exact_minors_have_safe_dot_products() {
        let a = [8192, 8192, -8192, -8192];
        let b = [-8192, 8192, 8192, -8192];
        let c = [8192, -8192, 8192, 8192];
        let x = meet(a, b, c).unwrap();
        assert!(x.iter().all(|v| v.abs() < 1_i64 << 42));

        for row in [a, b, c] {
            assert!(holds(&row, x));
            assert!(holds(&row.map(|v| -v), x));
        }
    }
}
