//! Try the face minimizing the signed objective over the unit box.
//! All deductions are local to this trial. A conflict only excludes this face.

use super::{Point, Problem};

pub(super) fn candidate(p: &Problem) -> bool {
    let b = p.var_bounds();
    p.objective().contains(&0.)
        && b.lower().iter().all(|&l| l == 0.)
        && b.upper().iter().all(|&u| u == 1.)
}

#[derive(Clone)]
struct Face {
    // Free coordinates use their midpoint until the final feasibility trial.
    x: Vec<f64>,
    rows: Vec<usize>,
}

impl Face {
    fn new(p: &Problem) -> Self {
        let sign = p.sense().sign();
        Self {
            x: p.objective()
                .iter()
                .map(|c| {
                    if sign * c > 0. {
                        0.
                    } else if sign * c < 0. {
                        1.
                    } else {
                        0.5
                    }
                })
                .collect(),
            rows: (0..p.num_rows()).collect(),
        }
    }

    // Skip rows where the box extrema might round. Partial sums of integers
    // with absolute sum <= 2^52 are exact, even when signs cancel.
    fn range(&self, p: &Problem, i: usize) -> Option<(f64, f64)> {
        let (cols, values) = p.constraints().row(i);
        let (mut low, mut high, mut mass) = (0., 0., 0.);

        for (&j, &a) in cols.iter().zip(values) {
            let v = self.x[j as usize];

            if v == 0. {
                continue;
            }

            mass += a.abs();

            if mass > (1_u64 << 52) as f64 || a.fract() != 0. {
                return None;
            }

            if v == 1. {
                low += a;
                high += a;
            } else {
                low += a.min(0.);
                high += a.max(0.);
            }
        }
        Some((low, high))
    }

    // Keep only rows which still restrict the box. Reaching the pass limit
    // leaves valid partial deductions. None means the trial ran out of time.
    fn propagate(&mut self, p: &Problem, binary: bool, expired: impl Fn() -> bool) -> Option<bool> {
        let bounds = p.row_bounds();

        for _ in 0..8 {
            let mut changed = false;
            let mut kept = 0;

            for k in 0..self.rows.len() {
                if k % 256 == 0 && expired() {
                    return None;
                }
                let i = self.rows[k];
                let Some((min, max)) = self.range(p, i) else {
                    continue;
                };

                let (lo, hi) = (bounds.lower()[i], bounds.upper()[i]);

                if min > hi || max < lo {
                    return Some(false);
                }
                if min >= lo && max <= hi {
                    continue;
                }

                self.rows[kept] = i;
                kept += 1;

                if binary || max == lo || min == hi {
                    let (cols, values) = p.constraints().row(i);

                    for (&j, &a) in cols.iter().zip(values) {
                        let v = &mut self.x[j as usize];

                        if *v != 0.5 || a == 0. {
                            continue;
                        }
                        // For binaries the other endpoint loses |a| units
                        // of activity. Compare exact attainable extrema.
                        let maximize = max == lo || (binary && max - a.abs() < lo);
                        let minimize = min == hi || (binary && min + a.abs() > hi);

                        if maximize && minimize {
                            return Some(false);
                        }

                        if maximize || minimize {
                            *v = if (a > 0.) == maximize { 1. } else { 0. };
                            changed = true;
                        }
                    }
                }
            }
            self.rows.truncate(kept);

            if !changed {
                break;
            }
        }
        Some(true)
    }

    // A uniform sum equality has a natural feasible point on its free
    // coordinates. Overlapping rows are only a heuristic, checked by KKT.
    fn balance(&mut self, p: &Problem) {
        let b = p.row_bounds();

        for &i in &self.rows {
            if b.lower()[i] != b.upper()[i] {
                continue;
            }
            let (cols, values) = p.constraints().row(i);

            if !values.iter().all(|&a| a == 1.) {
                continue;
            }

            let mut rhs = b.lower()[i];
            let mut free = 0;

            for &j in cols {
                let v = self.x[j as usize];

                if v == 0.5 {
                    free += 1;
                } else {
                    rhs -= v;
                }
            }
            if free > 0 {
                let share = (rhs / f64::from(free)).clamp(0., 1.);

                for &j in cols {
                    if self.x[j as usize] == 0.5 {
                        self.x[j as usize] = share;
                    }
                }
            }
        }
    }
}

pub(super) fn trial(p: &Problem, expired: impl Fn() -> bool) -> Option<Point> {
    if !candidate(p) || expired() {
        return None;
    }
    balanced(p, expired)
}

// Also used below a verified unit-box root. Branches can fix coordinates
// at either endpoint. Rebuild the face for each node so a sibling never
// inherits the other branch's deductions.
pub(super) fn balanced(p: &Problem, expired: impl Fn() -> bool) -> Option<Point> {
    let mut face = Face::new(p);
    let b = p.var_bounds();

    for (j, v) in face.x.iter_mut().enumerate() {
        *v = v.clamp(b.lower()[j], b.upper()[j]);
    }
    if !face.propagate(p, false, &expired)? || expired() {
        return None;
    }
    face.balance(p);

    Some(Point {
        x: face.x,
        y: vec![0.; p.num_rows()],
    })
}

// Probe one high-degree free column after propagation. A feasible branch
// or an inconclusive pass cannot certify the strictly higher bound.
fn excluded(p: &Problem, expired: impl Fn() -> bool) -> Option<bool> {
    let mut face = Face::new(p);

    if !face.propagate(p, true, &expired)? {
        return Some(true);
    }
    let mut degree = vec![0usize; p.num_vars()];

    for &i in &face.rows {
        for &col in p.constraints().row(i).0 {
            degree[col as usize] += 1;
        }
    }

    let j = (0..degree.len())
        .filter(|&j| face.x[j] == 0.5 && degree[j] != 0)
        .max_by_key(|&j| degree[j])?;

    for value in [0., 1.] {
        let mut branch = face.clone();
        branch.x[j] = value;

        if branch.propagate(p, true, &expired)? {
            return Some(false);
        }
    }
    Some(true)
}

// Only the signed bound survives. For an all-binary model with nonnegative
// signed costs, leaving the zero-cost face costs at least one priced bit.
pub(super) fn binary_bound(
    p: &Problem,
    integers: &[usize],
    expired: impl Fn() -> bool,
) -> Option<f64> {
    if integers.len() < p.num_vars() || !candidate(p) {
        return None;
    }
    let sign = p.sense().sign();
    let mut step = f64::INFINITY;

    for &cost in p.objective() {
        let c = sign * cost;

        if c < 0. {
            return None;
        }
        if c > 0. {
            step = step.min(c);
        }
    }
    let base = sign * p.offset();

    if !step.is_finite() {
        return Some(base);
    }

    let mut discrete = vec![false; p.num_vars()];

    for &j in integers {
        discrete[j] = true;
    }
    if discrete.contains(&false) || expired() || excluded(p, expired) != Some(true) {
        return Some(base);
    }

    if base == 0. {
        Some(step)
    } else {
        Some(base.max((base + step).next_down()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn probing_never_cuts_off_a_feasible_binary_assignment() {
        let mut seed = 71u64;
        let mut sample = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((seed >> 32) % 11) as f64 - 5.
        };

        let mut raised = 0;

        for instance in 0..512 {
            let entries = (0..24)
                .map(|k| (k / 6, k % 6, sample()))
                .collect::<Vec<_>>();

            let b = [(); 4].map(|_| sample());
            let p = Problem::minimize(
                vec![0., 0., 0., 0., 1., 2.],
                Csr::from_triplets(4, 6, entries).unwrap(),
                Bounds::new(b.map(|v| v - 1.5).to_vec(), b.map(|v| v + 2.).to_vec()).unwrap(),
                Bounds::new(vec![0.; 6], vec![1.; 6]).unwrap(),
            )
            .unwrap()
            .with_offset(-0.75)
            .unwrap();
            let bound = binary_bound(&p, &[0, 1, 2, 3, 4, 5], || false).unwrap();

            for mask in 0..64 {
                let x = std::array::from_fn::<_, 6, _>(|j| ((mask >> j) & 1) as f64);

                if (0..4).all(|i| {
                    let v = p.constraints().row_dot(i, &x);
                    (b[i] - 1.5..=b[i] + 2.).contains(&v)
                }) {
                    assert!(bound <= p.objective_value(&x), "{instance} {mask}");

                    if bound > -0.75 {
                        raised += 1;
                    }
                }
            }
        }
        assert!(raised > 0);
    }
}
