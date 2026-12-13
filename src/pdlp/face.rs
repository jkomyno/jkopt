//! Try the face minimizing the signed objective over the unit box.
//! All deductions are local to this trial. A conflict only excludes this face.

use super::{Point, Problem};

pub(super) fn candidate(p: &Problem) -> bool {
    let b = p.var_bounds();
    p.objective().contains(&0.)
        && b.lower().iter().all(|&l| l == 0.)
        && b.upper().iter().all(|&u| u == 1.)
}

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
    fn propagate(&mut self, p: &Problem, expired: impl Fn() -> bool) -> Option<bool> {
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
                if max == lo || min == hi {
                    let (cols, values) = p.constraints().row(i);
                    for (&j, &a) in cols.iter().zip(values) {
                        let v = &mut self.x[j as usize];
                        if *v == 0.5 && a != 0. {
                            *v = if (a > 0.) == (max == lo) { 1. } else { 0. };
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
    let mut face = Face::new(p);
    if !face.propagate(p, &expired)? || expired() {
        return None;
    }
    face.balance(p);
    Some(Point {
        x: face.x,
        y: vec![0.; p.num_rows()],
    })
}
