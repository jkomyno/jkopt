//! Bound a common interval containing variables with prescribed moments.
//! Try the face with the lower endpoint at its floor. The original KKT
//! test checks whether the price paid for this restriction is justified.

use super::{Instant, Point, Problem, Settings, separable};

pub(super) fn candidate(p: &Problem) -> bool {
    let n = p.num_vars();
    (5..=250_000).contains(&n)
        && (2 * (n - 2) + 1..=2 * (n - 2) + 128).contains(&p.num_rows())
        && p.quadratic().is_some_and(|q| q.nnz() == 2)
        && separable::diagonal(p)
}

struct Block {
    row: usize,
    // (column, mass, moment per unit mass)
    items: Vec<(usize, f64, f64)>,
    mass: f64,
    moment: f64,
}

impl Block {
    // After subtracting the floor, 0 <= x <= width. For every price
    // pair (s,t), s*mass+t*moment <= width*sum a_j max(0,s+t*r_j).
    // Only the breakpoints s = -t*r_j and the mass bound are needed.
    fn required(&self) -> (f64, f64, f64) {
        let total: f64 = self.items.iter().map(|&(_, a, _)| a).sum();
        let mut best = (self.mass / total, 1. / total, 0.);

        for sign in [-1., 1.] {
            let mut weight = 0.;
            let mut capacity = 0.;
            let mut last = 0.;

            for k in 0..self.items.len() {
                let (_, a, r) = self.items[if sign < 0. {
                    k
                } else {
                    self.items.len() - 1 - k
                }];
                capacity += weight * sign * (last - r);

                if capacity > 0. {
                    let width = sign * (self.moment - r * self.mass) / capacity;

                    if width > best.0 {
                        best = (width, -sign * r / capacity, sign / capacity);
                    }
                }

                weight += a;
                last = r;
            }
        }
        best
    }

    // Fill by increasing and decreasing ratio, then interpolate the two
    // extreme moments. Both allocations already satisfy the mass row.
    fn fill(&self, x: &mut [f64], floor: f64, width: f64) {
        let allocation = |reverse: bool| {
            let mut v = vec![0.; self.items.len()];
            let mut remaining = self.mass;
            let mut moment = 0.;

            for k in 0..v.len() {
                let j = if reverse { v.len() - 1 - k } else { k };
                let (_, a, r) = self.items[j];
                v[j] = (remaining / a).max(0.).min(width);
                remaining -= a * v[j];
                moment += r * a * v[j];
            }
            (v, moment)
        };
        let (low, min) = allocation(false);
        let (high, max) = allocation(true);
        let alpha = if max > min {
            ((self.moment - min) / (max - min)).clamp(0., 1.)
        } else {
            0.
        };

        for (k, &(j, _, _)) in self.items.iter().enumerate() {
            x[j] = floor + low[k] + alpha * (high[k] - low[k]);
        }
    }
}

pub(super) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let n = p.num_vars() - 2;
    let m = p.num_rows() - 2 * n;
    let a = p.constraints();
    let rows = p.row_bounds();
    let floor = p.var_bounds().lower()[n];
    let q = p.quadratic()?;
    let sign = p.sense().sign();
    let h = sign * q.row(n + 1).1.first()?;

    if h <= 0.
        || !floor.is_finite()
        || p.objective()[..n].iter().any(|&v| v != 0.)
        || rows.lower()[..m] != rows.upper()[..m]
        || settings.expired(start)
    {
        return None;
    }
    for j in 0..n {
        for (i, k, v) in [(m + j, n, [1., -1.]), (m + n + j, n + 1, [-1., 1.])] {
            let (cols, values) = a.row(i);

            if cols != [j as u32, k as u32] || values != v || rows.lower()[i] != 0. {
                return None;
            }
        }
    }

    let mut blocks = Vec::new();

    let mut seen = vec![false; n];
    let mut i = 0;
    let mut width = (-sign * p.objective()[n + 1] / h - floor).max(0.);
    let mut price = None;

    while i < m {
        if settings.expired(start) {
            return None;
        }

        let (ids, weights) = a.row(i);
        let pair = i + 1 < m && a.row(i + 1).0 == ids;
        let mut mass = rows.lower()[i];
        let mut moment = if pair { rows.lower()[i + 1] } else { 0. };
        let mut items = Vec::with_capacity(ids.len());

        for (k, (&j, &w)) in ids.iter().zip(weights).enumerate() {
            let j = j as usize;

            if j >= n || w <= 0. || std::mem::replace(&mut seen[j], true) {
                return None;
            }

            let b = if pair { a.row(i + 1).1[k] } else { 0. };
            mass -= w * floor;
            moment -= b * floor;
            items.push((j, w, b / w));
        }
        if items.is_empty() {
            return None;
        }

        items.sort_unstable_by(|a, b| a.2.total_cmp(&b.2));
        let block = Block {
            row: i,
            items,
            mass,
            moment,
        };
        let (need, s, t) = block.required();

        if need > width {
            width = need;
            price = Some((i, s, t));
        }

        blocks.push(block);
        i += 1 + usize::from(pair);
    }

    *used += 1;
    settings.report(*used);

    let mut point = Point::zero(p);
    point.x.fill(floor);
    point.x[n + 1] += width;

    if let Some((i, s, t)) = price {
        let g = h * point.x[n + 1] + sign * p.objective()[n + 1];
        point.y[i] = s * g;

        if t != 0. {
            point.y[i + 1] = t * g;
        }
    }
    for block in blocks {
        block.fill(&mut point.x, floor, width);

        for &(j, w, r) in &block.items {
            let v = w * (point.y[block.row] + r * point.y[block.row + 1]);
            point.y[m + j] = (-v).max(0.);
            point.y[m + n + j] = v.max(0.);
        }
    }
    Some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, pdlp::kkt};

    #[test]
    fn a_binding_moment_sets_the_interval_and_prices_its_endpoints() {
        let mut a = Vec::new();

        for j in 0..3 {
            a.extend([
                (0, j, 1.),
                (1, j, 1. + j as f64),
                (2 + j, j, 1.),
                (2 + j, 3, -1.),
                (5 + j, j, -1.),
                (5 + j, 4, 1.),
            ]);
        }

        let mut hi = vec![f64::INFINITY; 8];
        hi[..2].copy_from_slice(&[3., 8.]);
        let p = Problem::minimize(
            vec![0.; 5],
            Csr::from_triplets(8, 5, a).unwrap(),
            Bounds::new(vec![3., 8., 0., 0., 0., 0., 0., 0.], hi).unwrap(),
            Bounds::nonnegative(5),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(5, 5, [(3, 3, 1.), (4, 4, 1.)]).unwrap())
        .unwrap();
        assert!(candidate(&p));
        let point = solve(&p, &Settings::default(), Instant::now(), &mut 0).unwrap();
        assert_eq!(point.x, vec![0., 1., 2., 0., 2.]);
        assert!(
            kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default()).worst() < 1e-12
        );
    }
}
