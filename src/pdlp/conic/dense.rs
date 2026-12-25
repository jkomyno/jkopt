//! Infeasible-start predictor-corrector for Ax = b with a Cartesian product
//! of nonnegative and Lorentz cones. Factor the small equality system once
//! per iteration, then reuse it for both directions.

mod affine;

pub(in crate::pdlp) use affine::solve as solve_affine;

use super::super::{Instant, Point, Problem, Settings, kkt};
use super::exhausted;
use core::ops::Range;
use faer::{Col, Mat, Side, linalg::solvers::Solve};

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn det(x: &[f64]) -> f64 {
    x[0] * x[0] - dot(&x[1..], &x[1..])
}

// W is the symmetric Nesterov-Todd scaling with W²s = x. Its Lorentz
// transformation needs only a head and a rank-one update to the tail.
pub(in crate::pdlp) struct Block {
    pub(in crate::pdlp) cols: Range<usize>,
    pub(in crate::pdlp) eta: f64,
}

impl Block {
    pub(in crate::pdlp) fn scale(&mut self, x: &[f64], s: &[f64], w: &mut [f64]) -> Option<()> {
        let x = &x[self.cols.clone()];
        let s = &s[self.cols.clone()];
        let w = &mut w[self.cols.clone()];

        if x[0] <= 0. || s[0] <= 0. {
            return None;
        }
        let a = det(x).sqrt();
        let b = det(s).sqrt();
        self.eta = (a / b).sqrt();
        let denom = (2. * (1. + dot(x, s) / (a * b))).sqrt();
        w[0] = (x[0] / a + s[0] / b) / denom;

        for i in 1..x.len() {
            w[i] = (x[i] / a - s[i] / b) / denom;
        }
        (self.eta.is_finite() && w[0].is_finite()).then_some(())
    }

    // Add L(v)⁻¹(σμe − dx ∘ ds) to the scaled affine right hand side.
    pub(in crate::pdlp) fn center(
        &self,
        v: &[f64],
        dx: &[f64],
        ds: &[f64],
        mu: f64,
        rhs: &mut [f64],
    ) {
        let v = &v[self.cols.clone()];
        let dx = &dx[self.cols.clone()];
        let ds = &ds[self.cols.clone()];
        let rhs = &mut rhs[self.cols.clone()];
        let mut head = mu - dot(dx, ds);

        for i in 1..v.len() {
            let tail = -dx[0] * ds[i] - ds[0] * dx[i];
            head -= v[i] * tail / v[0];
            rhs[i] += tail / v[0];
        }
        head *= v[0] / det(v);
        rhs[0] += head;

        for i in 1..v.len() {
            rhs[i] -= head * v[i] / v[0];
        }
    }

    pub(in crate::pdlp) fn limit(&self, x: &[f64], d: &[f64], mut step: f64) -> f64 {
        let x = &x[self.cols.clone()];
        let d = &d[self.cols.clone()];
        let a = det(d);
        let b = x[0] * d[0] - dot(&x[1..], &d[1..]);
        let c = det(x);

        if d[0] < 0. {
            step = step.min(-x[0] / d[0]);
        }
        if (a * step + 2. * b) * step + c <= 0. {
            step = step.min(c / ((b * b - a * c).max(0.).sqrt() - b));
        }
        step
    }
}

pub(in crate::pdlp) fn transform(blocks: &[Block], w: &[f64], z: &mut [f64], inverse: bool) {
    for block in blocks {
        let w = &w[block.cols.clone()];
        let z = &mut z[block.cols.clone()];
        let sign = if inverse { -1. } else { 1. };
        let scale = if inverse {
            block.eta.recip()
        } else {
            block.eta
        };

        let t = dot(&w[1..], &z[1..]);
        let tail = sign * z[0] + t / (1. + w[0]);
        z[0] = scale * (w[0] * z[0] + sign * t);

        for (u, &weight) in z[1..].iter_mut().zip(&w[1..]) {
            *u = scale * (*u + tail * weight);
        }
    }
}

// Limit the dense normal matrix and the two rectangular workspaces.
const MAX_ROWS: usize = 192;
const MAX_ENTRIES: usize = 1_000_000;

fn structure(p: &Problem) -> Option<(usize, Vec<Block>)> {
    let n = p.num_vars();
    let m = p.cones().first()?.rows().start;

    if m == 0
        || n < m
        || n > MAX_ENTRIES
        || p.quadratic().is_some()
        || (m > MAX_ROWS && p.constraints().row(m - 1).1 != [1., -1.])
    {
        return None;
    }
    let vars = p.var_bounds();
    let rows = p.row_bounds();

    if rows.lower()[..m] != rows.upper()[..m] || vars.upper().iter().any(|u| u.is_finite()) {
        return None;
    }

    let mut blocks = Vec::new();
    let mut col = 0;

    while col < n && vars.lower()[col] == 0. {
        blocks.push(Block {
            cols: col..col + 1,
            eta: 1.,
        });
        col += 1;
    }

    let mut row = m;

    for cone in p.cones() {
        if cone.rows().start != row || cone.offset().iter().any(|&v| v != 0.) {
            return None;
        }

        let first = col;

        for i in cone.rows() {
            let (cols, a) = p.constraints().row(i);

            if col >= n || cols != [col as u32] || a != [1.] || vars.lower()[col].is_finite() {
                return None;
            }
            col += 1;
            row += 1;
        }
        blocks.push(Block {
            cols: first..col,
            eta: 1.,
        });
    }

    (row == p.num_rows() && col == n).then_some((m, blocks))
}

// Disjoint equations linking one scalar and one cone head stay
// orthogonal after scaling. Project them out of the dense factorization.
struct Link {
    scalar: usize,
    block: usize,
    row: usize,
    norm: f64,
    rhs: f64,
    dual: f64,
    projection: Vec<f64>,
}

pub(in crate::pdlp) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    if exhausted(settings, start, *used) {
        return None;
    }

    let (cone_start, blocks) = structure(p)?;
    let n = p.num_vars();
    let first = blocks.iter().find(|b| b.cols.len() > 1)?.cols.start;
    let mut links = Vec::new();
    let mut m = cone_start;

    if m > MAX_ROWS {
        let mut seen = vec![false; blocks.len()];

        while m > 0 {
            let ([j, k], [a, b]) = p.constraints().row(m - 1) else {
                break;
            };
            let (j, k) = (*j as usize, *k as usize);

            if j >= first || k < first || *a != 1. || *b != -1. {
                break;
            }

            let block = blocks
                .binary_search_by_key(&k, |block| block.cols.start)
                .ok()?;

            if seen[j] || seen[block] {
                return None;
            }

            m -= 1;
            seen[j] = true;
            seen[block] = true;
            links.push(Link {
                scalar: j,
                block,
                row: m,
                norm: 0.,
                rhs: 0.,
                dual: 0.,
                projection: Vec::new(),
            });
        }
    }
    if !(1..=MAX_ROWS).contains(&m)
        || n > MAX_ENTRIES / m
        || (p.constraints().row_ptr()[m] as usize) < m * n / 8
    {
        return None;
    }
    for l in &mut links {
        l.projection.resize(m, 0.);
    }

    let mut at = Mat::zeros(n, m);

    for i in 0..m {
        let (cols, vals) = p.constraints().row(i);

        for (&j, &a) in cols.iter().zip(vals) {
            at[(j as usize, i)] = a;
        }
    }

    let system = System {
        at,
        blocks,
        links,
        cost: p.objective().iter().map(|c| p.sense().sign() * c).collect(),
        bounds: &p.row_bounds().lower()[..cone_start],
    };

    newton(system, p, settings, start, used, |x, y, s, point| {
        point.x.copy_from_slice(x);
        point.y[..cone_start].copy_from_slice(y);
        point.y[cone_start..].copy_from_slice(&s[first..]);
    })
}

// Standard form min costᵀx, A x = b, x in a product of self-dual cones.
// Only the unprojected equations are stored in Aᵀ.
struct System<'a> {
    at: Mat<f64>,
    blocks: Vec<Block>,
    links: Vec<Link>,
    cost: Vec<f64>,
    bounds: &'a [f64],
}

fn newton(
    system: System<'_>,
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
    mut recover: impl FnMut(&[f64], &[f64], &[f64], &mut Point),
) -> Option<Point> {
    let System {
        at,
        mut blocks,
        mut links,
        cost,
        bounds,
    } = system;
    let (n, m) = (at.nrows(), at.ncols());
    let mut point = Point::zero(p);

    let mut primal = vec![0.; n];

    let mut prices = vec![0.; bounds.len()];

    let mut s = vec![0.; n];

    for block in &blocks {
        primal[block.cols.start] = 1.;
        s[block.cols.start] = 1.;
    }

    let mut w = vec![0.; n];
    let mut scaled = Mat::zeros(n, m);
    let mut products = kkt::Products::default();

    let mut local = vec![0.; n];
    let mut accepted: Option<(Point, kkt::Kkt)> = None;

    'newton: for _ in 0..64 {
        if exhausted(settings, start, *used) {
            break;
        }

        *used += 1;
        settings.report(*used);

        let x = &mut primal;
        let y = &mut prices;

        for block in &mut blocks {
            if block.scale(x, &s, &mut w).is_none() {
                break 'newton;
            }
        }

        let mut rd: Vec<_> = cost.iter().zip(&s).map(|(c, s)| c - s).collect();

        let mut rp = vec![0.; m];

        for i in 0..m {
            let a = at.col_as_slice(i);
            rp[i] = bounds[i] - dot(a, x);

            for (r, coef) in rd.iter_mut().zip(a) {
                *r -= y[i] * coef;
            }

            let col = scaled.col_as_slice_mut(i);
            col.copy_from_slice(a);
            transform(&blocks, &w, col, false);
        }

        // Subtract the projection of each global equation onto the
        // normalized link and apply the same operation to its RHS.
        for l in &mut links {
            let j = l.scalar;
            let block = &blocks[l.block];
            let h = block.cols.start;
            let range = block.cols.clone();
            rd[j] -= y[l.row];
            rd[h] += y[l.row];
            local[j] = blocks[j].eta;

            for k in range.clone() {
                local[k] = -block.eta * w[k];
            }
            l.norm = local[j].hypot(dot(&local[range.clone()], &local[range.clone()]).sqrt());

            if !l.norm.is_finite() || l.norm <= 0. {
                break 'newton;
            }
            local[j] /= l.norm;

            for k in range.clone() {
                local[k] /= l.norm;
            }

            l.rhs = (bounds[l.row] - x[j] + x[h]) / l.norm;

            for (i, r) in rp.iter_mut().enumerate() {
                let col = scaled.col_as_slice_mut(i);
                let a = local[j] * col[j] + dot(&local[range.clone()], &col[range.clone()]);
                l.projection[i] = a;
                *r -= a * l.rhs;
                col[j] -= a * local[j];

                for k in range.clone() {
                    col[k] -= a * local[k];
                }
            }
        }

        transform(&blocks, &w, &mut rd, false);

        let mut v = s.clone();
        transform(&blocks, &w, &mut v, false);

        let normal = scaled.transpose() * &scaled;

        let llt = normal.llt(Side::Lower).ok();
        // Fall back to an orthogonal factorization when forming the Gram
        // matrix erases a small singular value.
        let qr = llt.is_none().then(|| scaled.qr());
        let solve = |dy: &mut Col<f64>| {
            if let Some(llt) = &llt {
                llt.solve_in_place(dy);
            } else if let Some(qr) = &qr {
                let r = qr.thin_R();
                r.transpose().solve_lower_triangular_in_place(&mut *dy);
                r.solve_upper_triangular_in_place(dy);
            }
        };

        // In scaled coordinates B = A W, v = W s. Eliminate dx and ds
        // from B dx = rp, ds + Bᵀ dy = rd and dx + ds = rhs.
        let mut rhs: Vec<_> = v.iter().map(|z| -z).collect();

        let mut dx = vec![0.; n];

        let mut ds = vec![0.; n];
        let mut dy = Col::zeros(m);

        for correct in [false, true] {
            for j in 0..n {
                dx[j] = rhs[j] - rd[j];
            }
            for i in 0..m {
                dy[i] = rp[i] - dot(scaled.col_as_slice(i), &dx);
            }
            solve(&mut dy);
            ds.copy_from_slice(&rd);

            for i in 0..m {
                for (u, coef) in ds.iter_mut().zip(scaled.col_as_slice(i)) {
                    *u -= dy[i] * coef;
                }
            }

            for j in 0..n {
                dx[j] = rhs[j] - ds[j];
            }

            // Conditioning can worsen near the cone boundary.
            // Refine the projected residual twice during polishing.
            let passes = if correct {
                1 + usize::from(accepted.is_some())
            } else {
                0
            };

            for _ in 0..passes {
                let mut correction = Col::zeros(m);

                for i in 0..m {
                    correction[i] = rp[i] - dot(scaled.col_as_slice(i), &dx);
                }
                solve(&mut correction);

                for i in 0..m {
                    dy[i] += correction[i];

                    for (u, coef) in ds.iter_mut().zip(scaled.col_as_slice(i)) {
                        *u -= correction[i] * coef;
                    }
                }

                for j in 0..n {
                    dx[j] = rhs[j] - ds[j];
                }
            }

            // Restore the orthogonal part and undo elimination on the
            // dual step. The affine pass only needs the primal and slack.
            for l in &mut links {
                let j = l.scalar;
                let range = blocks[l.block].cols.clone();
                let step =
                    l.rhs - local[j] * dx[j] - dot(&local[range.clone()], &dx[range.clone()]);

                if correct {
                    l.dual = (step - (0..m).map(|i| l.projection[i] * dy[i]).sum::<f64>()) / l.norm;
                }

                dx[j] += step * local[j];
                ds[j] -= step * local[j];

                for k in range {
                    dx[k] += step * local[k];
                    ds[k] -= step * local[k];
                }
            }

            let (mut ap, mut ad) = (1., 1.);

            for block in &blocks {
                ap = block.limit(&v, &dx, ap);
                ad = block.limit(&v, &ds, ad);
            }

            if !correct {
                let gap = dot(x, &s);
                let mu = gap / blocks.len() as f64;
                let affine: f64 = (0..n)
                    .map(|j| (v[j] + ap * dx[j]) * (v[j] + ad * ds[j]))
                    .sum();
                let sigma = (affine / gap).clamp(0., 1.).powi(3);

                for block in &blocks {
                    block.center(&v, &dx, &ds, sigma * mu, &mut rhs);
                }
            } else {
                transform(&blocks, &w, &mut dx, false);
                transform(&blocks, &w, &mut ds, true);

                let fraction = if accepted.is_some() { 0.99999 } else { 0.99 };

                for j in 0..n {
                    x[j] += fraction * ap * dx[j];
                    s[j] += fraction * ad * ds[j];
                }

                for i in 0..m {
                    y[i] += fraction * ad * dy[i];
                }
                for l in &links {
                    y[l.row] += fraction * ad * l.dual;
                }
            }
        }

        recover(x, y, &s, &mut point);
        let check = kkt::evaluate(p, &point.x, &point.y, &mut products);

        let error = check.worst();

        if !error.is_finite() || settings.expired(start) {
            break;
        }
        if let Some((previous, best)) = accepted {
            return Some(if error < best.worst() && check.gap <= best.gap {
                point
            } else {
                previous
            });
        }

        if error <= settings.tolerance {
            if check.gap <= 1e-12 || exhausted(settings, start, *used) {
                return Some(point);
            }
            accepted = Some((point.clone(), check));
        }
    }

    accepted.map(|(point, _)| point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, SecondOrderCone};

    fn model() -> Problem {
        // min t + z subject to (t,x,y) in Q, x + z = 3, y = 4, z >= 0.
        // The triangle inequality gives t + z >= 5, attained with z = 0.
        Problem::minimize(
            vec![1., 1., 0., 0.],
            Csr::from_triplets(
                5,
                4,
                [
                    (0, 0, 1.),
                    (0, 2, 1.),
                    (1, 3, 1.),
                    (2, 1, 1.),
                    (3, 2, 1.),
                    (4, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![
                    3.,
                    4.,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![3., 4., f64::INFINITY, f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(
                vec![0., f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![f64::INFINITY; 4],
            )
            .unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(2, vec![0.; 3]).unwrap()])
        .unwrap()
    }

    #[test]
    fn eliminate_disjoint_shifted_cone_heads_and_recover_prices() {
        // Each cone costs its radius minus one. Their first tail
        // coordinates sum to 2n, so equal radii of two attain the bound n.
        let n = 192;
        let m = n + 1;
        let mut entries = Vec::new();

        let mut cost = vec![0.; 4 * n];

        let mut lower = vec![f64::NEG_INFINITY; 4 * n];

        let mut lo = vec![f64::NEG_INFINITY; m + 3 * n];

        let mut hi = vec![f64::INFINITY; m + 3 * n];
        let mut cones = Vec::new();
        lo[0] = 2. * n as f64;
        hi[0] = lo[0];

        for i in 0..n {
            let h = n + 3 * i;
            cost[i] = 1.;
            lower[i] = 0.;
            lo[1 + i] = -1.;
            hi[1 + i] = -1.;
            entries.extend([(0, h + 1, 1.), (1 + i, i, 1.), (1 + i, h, -1.)]);
            entries.extend((0..3).map(|j| (m + 3 * i + j, h + j, 1.)));
            cones.push(SecondOrderCone::new(m + 3 * i, vec![0.; 3]).unwrap());
        }

        let p = Problem::minimize(
            cost,
            Csr::from_triplets(m + 3 * n, 4 * n, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(lower, vec![f64::INFINITY; 4 * n]).unwrap(),
        )
        .unwrap()
        .with_cones(cones)
        .unwrap();

        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };

        let mut used = 0;
        let point = solve(&p, &settings, Instant::now(), &mut used).unwrap();
        assert!((p.objective_value(&point.x) - n as f64).abs() < 1e-5);
        assert!(point.y[1..m].iter().all(|&price| (price - 1.).abs() < 1e-6));
    }

    #[test]
    fn original_coordinates_recover_a_norm_and_its_supporting_price() {
        let p = model();
        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };

        let mut used = 0;
        let point = solve(&p, &settings, Instant::now(), &mut used).unwrap();
        assert!((p.objective_value(&point.x) - 5.).abs() < 1e-10);

        for (&actual, expected) in point.y.iter().zip([0.6, 0.8, 1., -0.6, -0.8]) {
            assert!((actual - expected).abs() < 1e-4);
        }

        let mut used = 0;
        let last_step = Settings {
            tolerance: 1e-6,
            iteration_limit: 12,
            ..Settings::default()
        };
        let point = solve(&p, &last_step, Instant::now(), &mut used).unwrap();
        assert_eq!(used, 6);
        assert!((p.objective_value(&point.x) - 5.).abs() < 5e-6);

        let mut used = 31;
        let limited = Settings {
            iteration_limit: 64,
            ..settings
        };
        assert!(solve(&p, &limited, Instant::now(), &mut used).is_none());
        assert_eq!(used, 32);
    }

    #[test]
    fn maximize_a_shared_linear_function_over_two_disks() {
        let p = Problem::maximize(
            vec![0., 3., 4., 0., -2., 1.],
            Csr::from_triplets(
                8,
                6,
                [(0, 0, 1.), (0, 3, 1.), (1, 0, 1.), (1, 3, -1.)]
                    .into_iter()
                    .chain((0..6).map(|j| (2 + j, j, 1.))),
            )
            .unwrap(),
            Bounds::new(
                vec![
                    3.,
                    1.,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![
                    3.,
                    1.,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                ],
            )
            .unwrap(),
            Bounds::free(6),
        )
        .unwrap()
        .with_cones(vec![
            SecondOrderCone::new(2, vec![0.; 3]).unwrap(),
            SecondOrderCone::new(5, vec![0.; 3]).unwrap(),
        ])
        .unwrap();

        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };

        let mut used = 0;
        let point = solve(&p, &settings, Instant::now(), &mut used).unwrap();
        assert!((p.objective_value(&point.x) - (10. + 5_f64.sqrt())).abs() < 3e-7);
    }
}
