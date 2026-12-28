//! Search a binary allocation in integer coordinates, using the box
//! test of Wassermann (2026), Algorithm 1. Prices are suggestions only.
//! Every rejection uses an integer linear inequality in the customers.
//!
//! Write y = 2*x-1 = p + 2 sum_i z_i k_i, where p is a particular
//! solution and k_i has zero load. For any price vector v a binary
//! assignment must satisfy v.y <= sum |v_j|.

use super::{Allocation, MAX, frame::Frame};

// Each accepted price is at most 12*SCALE in magnitude. Even
// summing MAX products at each of MAX levels fits signed i64.
// The rounded inverse can use all of i32. The checked limits on
// p (2^20) and k (2^14) also keep the residual sums below 2^59.
const SCALE: i64 = 1 << 22;
const _: () = assert!(MAX <= 80 && SCALE <= 1 << 22);

type Vector = [f64; MAX];
type Signed = [i64; MAX];

fn dot(a: &[i32], b: &[i32]) -> i64 {
    a.iter()
        .zip(b)
        .map(|(&x, &y)| i64::from(x) * i64::from(y))
        .sum()
}

struct Axes {
    unit: Vec<Vector>,
    projection: Vec<Vector>,
    inverse: Vec<Vector>,
}

impl Axes {
    fn new(frame: &Frame, n: usize) -> Option<Self> {
        let d = frame.steps.len();
        let mut unit = vec![[0.; MAX]; d];

        let mut projection = vec![[0.; MAX]; d];

        let mut inverse = vec![[0.; MAX]; d];

        for (i, k) in frame.steps.iter().enumerate() {
            let mut u = [0.; MAX];

            for (v, &y) in u.iter_mut().zip(k) {
                *v = f64::from(y);
            }

            for (j, b) in unit[..i].iter().enumerate() {
                let c = u[..n].iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
                projection[i][j] = c;

                for (v, &x) in u[..n].iter_mut().zip(b) {
                    *v -= c * x;
                }
            }

            let z = u.iter().map(|x| x * x).sum::<f64>().sqrt();

            if !z.is_finite() || z < 1e-8 {
                return None;
            }
            projection[i][i] = z;

            for x in &mut u {
                *x /= z;
            }
            unit[i] = u;
        }

        // Approximate left inverse of the columns k_i. This will
        // supply a certified bound on the integer coordinates.
        for i in (0..d).rev() {
            let mut v = unit[i];

            for j in i + 1..d {
                for (x, &y) in v[..n].iter_mut().zip(&inverse[j]) {
                    *x -= projection[j][i] * y;
                }
            }

            for x in &mut v {
                *x /= projection[i][i];
            }
            inverse[i] = v;
        }

        Some(Self {
            unit,
            projection,
            inverse,
        })
    }

    fn center(
        &self,
        frame: &Frame,
        problem: &Allocation,
        drop: Option<usize>,
    ) -> Option<[i32; MAX]> {
        let n = problem.n;
        let mut p = [-1_i64; MAX];

        for (i, r) in problem.rows.iter().enumerate() {
            let b = i64::from(r.rhs) - i64::from(drop == Some(i));

            for (x, &v) in p[..n].iter_mut().zip(&frame.start[i]) {
                *x = (*x).checked_add((2 * b).checked_mul(i64::from(v))?)?;
            }
        }

        for (i, k) in frame.steps.iter().enumerate().rev() {
            let z = p[..n]
                .iter()
                .zip(&self.unit[i])
                .map(|(&x, &y)| x as f64 * y)
                .sum::<f64>();

            let amount = (z / (2. * self.projection[i][i])).round() as i64;

            for (x, &v) in p[..n].iter_mut().zip(k) {
                *x = (*x).checked_sub(amount.checked_mul(2 * i64::from(v))?)?;
            }
        }

        if p.iter().any(|&v| v.unsigned_abs() > 1 << 20) {
            return None;
        }

        Some(p.map(|x| x as i32))
    }

    fn limit(&self, frame: &Frame, p: &[i32]) -> Option<i64> {
        // For each row r, r.k_j approximates S*[i=j]. If |z_i|
        // is the largest coordinate M, then 2*(S-error)*M is at
        // most sum |r| + |r.p|. Recheck all residuals exactly.
        let mut limit = 0;

        for (i, dual) in self.inverse.iter().enumerate() {
            let r = dual.map(|v| (v * SCALE as f64).round() as i32);
            let mut err = 0;

            for (j, k) in frame.steps.iter().enumerate() {
                err += (dot(&r, k) - if i == j { SCALE } else { 0 }).abs();
            }
            if err >= SCALE {
                return None;
            }

            let amount = dot(&r, p).abs() + r.iter().map(|&x| i64::from(x).abs()).sum::<i64>();
            limit = limit.max(amount / (2 * (SCALE - err)));
        }

        (limit <= 1024).then_some(limit)
    }
}

// Let q be the row of weights. After choosing z_i through z_last,
// q.y = price + e, where price is computed from initial and delta.
// The remaining terms satisfy |e| <= error. Thus |price| <= width.
// Adding price*q to our running prices increases the required
// revenue by at least |price|*(|price|-error). Reject only if that
// exceeds what *any* binary assignment could supply in total.
struct Row {
    weights: [i32; MAX],
    delta: [i32; MAX],
    error: i64,
    width: i64,
    initial: i64,
}

struct Plan<'a> {
    base: [i32; MAX],
    rows: Vec<Row>,
    limit: i64,
    n: usize,
    frame: &'a Frame,
}

impl<'a> Plan<'a> {
    fn new(
        frame: &'a Frame,
        problem: &Allocation,
        axes: &Axes,
        drop: Option<usize>,
    ) -> Option<Self> {
        let n = problem.n;
        let base = axes.center(frame, problem, drop)?;
        let limit = axes.limit(frame, &base)?;
        let mut rows = Vec::with_capacity(frame.steps.len());

        for (i, u) in axes.unit.iter().enumerate() {
            let weights = u.map(|x| (x * SCALE as f64).round() as i32);

            if weights.iter().any(|&v| i64::from(v).abs() > SCALE) {
                return None;
            }

            let mut delta = [0; MAX];
            let mut error = 0;

            for (j, k) in frame.steps.iter().enumerate() {
                let a = 2 * dot(&weights, k);

                if j < i {
                    error += limit * a.abs();
                } else {
                    delta[j] = i32::try_from(a).ok()?;
                }
            }

            let width = weights.iter().map(|&x| i64::from(x).abs()).sum::<i64>() + error;

            if width > 12 * SCALE || delta[i] <= 0 {
                return None;
            }

            let initial = dot(&weights, &base);
            rows.push(Row {
                weights,
                delta,
                error,
                width,
                initial,
            });
        }

        Some(Self {
            base,
            rows,
            limit,
            n,
            frame,
        })
    }

    fn point(&self, coordinates: &[i32; MAX]) -> Option<u128> {
        let mut mask = 0;

        for j in 0..self.n {
            let mut y = i64::from(self.base[j]);

            for (&z, k) in coordinates.iter().zip(&self.frame.steps) {
                y += 2 * i64::from(z) * i64::from(k[j]);
            }
            match y {
                1 => mask |= 1_u128 << j,
                -1 => (),
                _ => return None,
            }
        }
        Some(mask)
    }
}

enum Outcome {
    Found(u128),
    Exhausted,
}

struct Search<'a> {
    moves: [i32; MAX],
    dual: Vec<Signed>,
    visits: u64,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    fn visit(&mut self, p: &Plan<'_>, depth: usize, required: i64) -> Option<Outcome> {
        if depth == 0 {
            return Some(
                p.point(&self.moves)
                    .map_or(Outcome::Exhausted, Outcome::Found),
            );
        }

        self.visits += 1;

        if self.visits.is_multiple_of(4096) && (self.visits >= 8_000_000 || (self.stop)()) {
            return None;
        }

        let i = depth - 1;
        let r = &p.rows[i];
        let d = p.rows.len();
        let base = r.initial + dot(&self.moves[depth..d], &r.delta[depth..d]);
        let step = i64::from(r.delta[i]);
        let lo = (-(r.width + base).div_euclid(step)).max(-p.limit);
        let hi = (r.width - base).div_euclid(step).min(p.limit);
        let mid = (-base).div_euclid(step);
        let mut down = hi.min(mid);
        let mut up = lo.max(mid + 1);

        while down >= lo || up <= hi {
            let high = down < lo || (up <= hi && 2 * base + step * (down + up) <= 0);
            let z = if high {
                up += 1;
                up - 1
            } else {
                down -= 1;
                down + 1
            };

            let price = base + step * z;
            let rhs = required + price.abs() * (price.abs() - r.error);
            let (left, right) = self.dual.split_at_mut(depth);
            let mut sum = 0;

            for ((x, &y), &q) in left[i][..p.n].iter_mut().zip(&right[0]).zip(&r.weights) {
                *x = y + i64::from(q) * price;
                sum += x.abs();
            }

            if rhs > sum {
                // Keep this multiplier for any point farther out on
                // the same side. Its contribution can only increase.
                if high {
                    up = hi + 1;
                } else {
                    down = lo - 1;
                }
            } else {
                self.moves[i] = z as i32;

                if let found @ Outcome::Found(_) = self.visit(p, i, rhs)? {
                    return Some(found);
                }
            }
        }
        Some(Outcome::Exhausted)
    }
}

pub(super) fn attempt(
    p: &Allocation,
    frame: &Frame,
    cheapest: impl Iterator<Item = usize>,
    stop: &dyn Fn() -> bool,
) -> Option<u128> {
    if frame
        .steps
        .iter()
        .flatten()
        .any(|&w| w.unsigned_abs() > 16384)
    {
        return None;
    }
    let axes = Axes::new(frame, p.n)?;
    let mut search = Search {
        moves: [0; MAX],
        dual: vec![[0; MAX]; frame.steps.len() + 1],
        visits: 0,
        stop,
    };

    for drop in std::iter::once(None).chain(cheapest.map(Some)) {
        if stop() {
            return None;
        }

        let q = Plan::new(frame, p, &axes, drop)?;

        if let Outcome::Found(mask) = search.visit(&q, q.rows.len(), 0)? {
            return Some(mask);
        }
    }
    None
}
