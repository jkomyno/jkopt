//! Keep one inequality per private step or linear penalty. This
//! relaxation gives a lower bound. Check every original row before
//! accepting its optimum, including any duplicate or extra constraints.
//! The remaining function of at most three bounded coordinates is
//! affine on each cell cut out by the thresholds and capacities.
//! At a cell boundary a step can only get cheaper. Some optimum is
//! therefore at an intersection of three planes (pad missing axes
//! with zero). Evaluate all such intersections in integer arithmetic.

use super::super::{Incumbent, Problem, candidate, units};

const ROWS: usize = 32;
pub(in crate::pdlp::milp) const MAX_COLUMNS: usize = ROWS + 3;
const MAX: i64 = 1 << 16;

type Point = [i64; 3];

#[derive(Default, Clone, Copy, PartialEq, Eq)]
struct Plane {
    a: Point,
    b: i64,
}

fn dot(a: Point, b: Point) -> i64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

// The normals have entries in {-1, 0, 1}. The determinant is at
// most four in magnitude, so all vertices lie on the 1/12 grid.
// Each numerator is a sum of three products of a minor of size
// at most two and an intercept of magnitude at most 2^18.
const GRID: i64 = 12;

fn meet(a: Plane, b: Plane, c: Plane) -> Option<Point> {
    let ab = cross(a.a, b.a);
    let det = dot(ab, c.a);

    if det == 0 {
        return None;
    }

    let bc = cross(b.a, c.a);
    let ca = cross(c.a, a.a);
    let scale = GRID / det;

    Some(std::array::from_fn(|i| {
        (a.b * bc[i] + b.b * ca[i] + c.b * ab[i]) * scale
    }))
}

#[derive(Clone, Copy, Default)]
struct Bill {
    edge: Plane,
    column: usize,
    origin: i64,
    direction: i64,
    step: bool,
    capacity: i64,
    price: i64,
}

impl Bill {
    fn amount(self, x: Point) -> Option<i64> {
        let needed = self.edge.b * GRID - dot(self.edge.a, x);

        if needed <= 0 {
            Some(0)
        } else if needed > self.capacity * GRID {
            None
        } else if self.step {
            Some(GRID)
        } else {
            Some(needed)
        }
    }
}

fn integer(x: f64) -> Option<i64> {
    (x.fract() == 0. && x.abs() <= MAX as f64).then_some(x as i64)
}

fn read(p: &Problem, i: usize, axes: &[usize], step: &[bool], tick: f64) -> Option<Bill> {
    let b = p.row_bounds();
    let v = p.var_bounds();
    let (lo, hi) = (b.lower()[i], b.upper()[i]);
    let (sense, rhs) = match (lo.is_finite(), hi.is_finite()) {
        (true, false) => (1., lo),
        (false, true) => (-1., -hi),
        _ => return None,
    };

    let (cols, a) = p.constraints().row(i);
    let mut normal = [0; 3];
    let mut unit = 0.;
    let mut private = None;

    for (&j, &value) in cols.iter().zip(a) {
        let j = j as usize;

        if let Some(axis) = axes.iter().position(|&id| id == j) {
            if value == 0. || (unit != 0. && value.abs() != unit) {
                return None;
            }
            unit = value.abs();
            normal[axis] = if sense * value > 0. { 1 } else { -1 };
        } else if private.replace((j, sense * value)).is_some() {
            return None;
        }
    }

    let (column, weight) = private?;
    let price = integer(units::quotient(
        p.objective()[column] * p.sense().sign(),
        tick,
    )?)?;

    let (low, high) = (integer(v.lower()[column])?, integer(v.upper()[column])?);
    let (origin, direction) = if price > 0 { (low, 1) } else { (high, -1) };
    let weight = integer(units::quotient(weight, unit)?)?;
    let rate = weight * direction;
    let step = step[column];

    if rate <= 0 || (step && high - low != 1) || (!step && rate != 1) {
        return None;
    }

    let demand = integer(units::quotient(rhs, unit)?)? - weight * origin;

    if demand.abs() > MAX {
        return None;
    }

    Some(Bill {
        edge: Plane {
            a: normal,
            b: demand,
        },
        column,
        origin,
        direction,
        step,
        capacity: rate * (high - low),
        price: price.abs(),
    })
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();

    if !(2..=MAX_COLUMNS).contains(&n)
        || !(n.saturating_sub(3)..=1024).contains(&m)
        || ids.is_empty()
        || ids.len() > m
        || p.quadratic().is_some()
        || !p.cones().is_empty()
    {
        return None;
    }

    let mut step = [false; MAX_COLUMNS];

    for &j in ids {
        *step[..n].get_mut(j)? = true;
    }

    let mut shared = [0; 3];
    let mut d = 0;

    for (j, &c) in p.objective().iter().enumerate() {
        if c == 0. {
            if step[j] || d == shared.len() {
                return None;
            }
            shared[d] = j;
            d += 1;
        }
    }
    if d == 0 || n - d > ROWS.min(m) || stop() {
        return None;
    }
    let axes = &shared[..d];
    let (low, high) = super::bounds::<3>(p, axes)?;
    let mut lo = [0; 3];
    let mut hi = [0; 3];
    let mut planes = [Plane::default(); 2 * ROWS + 6];
    let mut count = 0;
    let mut insert = |plane: Plane| {
        if !planes[..count].contains(&plane) {
            planes[count] = plane;
            count += 1;
        }
    };

    for k in 0..3 {
        if k < d {
            lo[k] = integer(low[k])?;
            hi[k] = integer(high[k])?;
        }

        let mut a = [0; 3];
        a[k] = 1;
        insert(Plane { a, b: lo[k] });
        insert(Plane { a, b: hi[k] });
    }

    let mut storage = [Bill::default(); ROWS];
    let rows = &mut storage[..n - d];
    let tick = units::price_tick(p)?;
    let mut used = 0u64;
    let mut filled = 0;

    for i in 0..m {
        let Some(bill) = read(p, i, axes, &step, tick) else {
            continue;
        };
        let bit = 1u64 << bill.column;

        if used & bit != 0 {
            continue;
        }
        used |= bit;
        rows[filled] = bill;
        filled += 1;

        if filled == rows.len() {
            break;
        }
    }
    if filled < rows.len() {
        return None;
    }

    for bill in rows.iter() {
        let Plane { a, b } = bill.edge;
        let min = dot(
            a,
            std::array::from_fn(|j| if a[j] > 0 { lo[j] } else { hi[j] }),
        );

        let max = dot(
            a,
            std::array::from_fn(|j| if a[j] > 0 { hi[j] } else { lo[j] }),
        );

        for edge in [b, b - bill.capacity] {
            if edge > min && edge < max {
                insert(Plane { a, b: edge });
            }
        }
    }

    // Up to 32 prices bounded by 2^16 and amounts by 12 * 2^17.
    // The constant cost at the cheap endpoints cancels in comparisons.
    let planes = &planes[..count];
    let mut cost = i64::MAX;
    let mut best = None;

    for (k, &c) in planes.iter().enumerate().skip(2) {
        if stop() {
            return None;
        }

        for (j, &b) in planes[..k].iter().enumerate().skip(1) {
            'point: for &a in &planes[..j] {
                let Some(x) = meet(a, b, c) else { continue };

                if (0..3).any(|i| x[i] < lo[i] * GRID || x[i] > hi[i] * GRID) {
                    continue;
                }

                let mut value = 0;

                for bill in rows.iter() {
                    let Some(amount) = bill.amount(x) else {
                        continue 'point;
                    };
                    value += amount * bill.price;

                    if value >= cost {
                        continue 'point;
                    }
                }

                best = Some(x);
                cost = value;
            }
        }
    }

    let x = best?;

    // Only return a vertex whose coordinates are exact in binary64.
    if x.iter().any(|v| v % 3 != 0) {
        return None;
    }

    let mut full = vec![0.; n];

    for (&j, coord) in axes.iter().zip(x) {
        full[j] = coord as f64 / GRID as f64;
    }
    for bill in rows {
        full[bill.column] =
            (bill.origin * GRID + bill.direction * bill.amount(x)?) as f64 / GRID as f64;
    }
    candidate(p, full, ids, 0.)
}
