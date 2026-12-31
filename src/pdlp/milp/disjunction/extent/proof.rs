//! Bound the continuous relaxation in boxes, keeping disjunctions intact.

use super::{AXES, Extent, Face, GROUPS, Incumbent, WIDTH, product, quotient, sum, units};

// Each box owns only coordinate intervals and masks of possible arms.
// Input coefficients and all face lists are shared.
#[derive(Clone, Copy)]
struct Domain {
    lo: [f64; AXES],
    hi: [f64; AXES],
    live: [u32; GROUPS],
}

impl Face {
    fn restrict(&self, lo: &mut [f64; WIDTH], hi: &mut [f64; WIDTH]) -> bool {
        if let Some((i, j)) = self.difference {
            let (i, j) = (i as usize, j as usize);
            lo[i] = lo[i].max(sum(lo[j], self.rhs).0);
            hi[j] = hi[j].min(sum(hi[i], -self.rhs).1);
            return lo[i] <= hi[i] && lo[j] <= hi[j];
        }
        // S is an upper bound on the slack at the maximizing corner.
        // Moving any one term away from that corner can consume at
        // most S, irrespective of how the others move.
        let mut slack = -self.rhs;

        for (k, &a) in self.a.iter().enumerate() {
            if a != 0. {
                let x = if a > 0. { hi[k] } else { lo[k] };
                let ax = if a.abs() == 1. {
                    a * x
                } else {
                    product(a, x).1
                };
                slack = sum(slack, ax).1;
            }
        }
        if slack < 0. {
            return false;
        }
        for (k, &a) in self.a.iter().enumerate() {
            if a.abs() * (hi[k] - lo[k]) <= slack {
                continue;
            }
            if a > 0. {
                let width = if a == 1. { slack } else { quotient(slack, a).1 };
                lo[k] = lo[k].max(sum(hi[k], -width).0);
            } else if a < 0. {
                let width = if a == -1. {
                    slack
                } else {
                    quotient(slack, -a).1
                };
                hi[k] = hi[k].min(sum(lo[k], width).1);
            }
        }
        true
    }
}

// For any fixed choice of difference rows, a feasible point dominates
// the longest paths from the variable lower bounds. Those paths satisfy
// every selected row and upper bound and never cost more. Searching the
// binary multiples containing all path lengths is therefore sufficient,
// even if disabled rows were relaxed. Keep all other models continuous.
fn path_step(m: &Extent) -> Option<f64> {
    if m.faces.iter().any(|f| f.difference.is_none()) {
        return None;
    }

    let mut exponent = 0;

    for x in m
        .axes
        .iter()
        .map(|a| a.lo)
        .chain(m.faces.iter().map(|f| f.rhs))
    {
        if x != 0. {
            if !x.is_normal() {
                return None;
            }
            exponent = exponent.min(units::parts(x).1);
        }
    }

    (exponent >= -1022).then(|| 2f64.powi(exponent))
}

fn sides(mid: f64, step: Option<f64>) -> (f64, f64) {
    // Dividing by a binary power no larger than one cannot underflow.
    // Split adjacent integers only when both are exactly representable.
    if let Some(unit) = step {
        let q = (mid / unit).floor();

        if q.abs() < (1_u64 << 52) as f64 {
            return (q * unit, (q + 1.) * unit);
        }
    }

    (mid, mid)
}

impl Domain {
    fn root(m: &Extent) -> Self {
        let mut d = Self {
            lo: [0.; AXES],
            hi: [0.; AXES],
            live: [0; GROUPS],
        };

        for (j, v) in m.axes.iter().enumerate() {
            d.lo[j] = v.lo;
            d.hi[j] = v.hi;
        }

        for (t, g) in m.groups.iter().enumerate() {
            d.live[t] = u32::MAX >> (32 - g.arms.len());
        }
        d
    }

    fn intersect(&mut self, m: &Extent, t: usize, dirty: &mut u32) -> bool {
        let g = &m.groups[t];
        let lo = g.axes.map(|j| self.lo[j]);
        let hi = g.axes.map(|j| self.hi[j]);
        let mut lower = [f64::INFINITY; WIDTH];
        let mut upper = [f64::NEG_INFINITY; WIDTH];
        let mut choices = self.live[t];
        let mut keep = 0;

        while choices != 0 {
            let k = choices.trailing_zeros() as usize;
            choices &= choices - 1;
            let arm = &m.arms[g.arms.start + k];
            let mut l = lo;
            let mut h = hi;

            if m.faces[arm.faces.clone()]
                .iter()
                .any(|f| !f.restrict(&mut l, &mut h))
            {
                continue;
            }

            // Join the alternatives before intersecting with other
            // groups. Each feasible point survives at least one arm.
            keep |= 1 << k;

            for k in 0..WIDTH {
                lower[k] = lower[k].min(l[k]);
                upper[k] = upper[k].max(h[k]);
            }
        }

        if keep == 0 {
            return false;
        }
        self.live[t] = keep;

        for k in 0..g.support.count_ones() as usize {
            if lower[k] > lo[k] || upper[k] < hi[k] {
                let j = g.axes[k];
                self.lo[j] = lower[k];
                self.hi[j] = upper[k];
                *dirty |= 1 << j;
            }
        }
        true
    }

    fn open(&mut self, m: &Extent, target: f64, step: Option<f64>, pending: &mut u32) -> bool {
        // Further contraction is optional. Branch after three sweeps
        // even if the remaining widths are still decreasing.
        for _ in 0..3 {
            let mut changed = *pending;
            let mut cost = 0.;
            let mut first = m.peak.lo;

            for (j, v) in m.axes.iter().enumerate() {
                cost = sum(cost, product(v.cost, self.lo[j]).0).0;

                if v.tail.is_finite() {
                    first = first.max(sum(self.lo[j], v.tail).0);
                }
            }

            let lower = sum(cost, product(m.peak.cost, first).0).0;

            if lower >= target {
                return false;
            }
            let last = quotient(sum(target, -cost).1, m.peak.cost).1;

            if first > last {
                return false;
            }

            let spare = sum(target, -lower).1;

            for (j, v) in m.axes.iter().enumerate() {
                let lo = self.lo[j];
                let mut h = self.hi[j];

                if v.tail.is_finite() {
                    let end = sum(last, -v.tail).1;

                    if end < lo {
                        return false;
                    }
                    if end <= h {
                        h = end;

                        if v.cost > 0. && end > lo {
                            // The cap from T ignores the extra cost of x.
                            // For prices p of T and c of x, improvement
                            // requires p*x + c*(x-lo) <= p*end. The bound
                            // increases with end. Subtract a lower bound
                            // on the correction at the rounded upper end.
                            let charge = product(v.cost, sum(end, -lo).0).0;
                            let cut = quotient(charge, sum(v.cost, m.peak.cost).1).0;
                            h = sum(end, -cut).1;
                        }
                    }
                }
                // Independent of the peak, each coordinate can use
                // at most the entire remaining budget on its own.
                if v.cost > 0. && v.cost * (h - lo) > spare {
                    h = h.min(sum(lo, quotient(spare, v.cost).1).1);
                }
                if let Some(unit) = step {
                    h = (h / unit).floor() * unit;
                }
                if h < lo {
                    return false;
                }

                if h < self.hi[j] {
                    self.hi[j] = h;
                    changed |= 1 << j;
                }
            }

            let mut next = 0;

            for (t, group) in m.groups.iter().enumerate() {
                if group.support & (changed | next) != 0 && !self.intersect(m, t, &mut next) {
                    return false;
                }
            }

            // The final sweep can tighten a coordinate after one of
            // its neighbors already ran. Both children still need it.
            *pending = next;

            if next == 0 {
                break;
            }
        }
        true
    }

    // S = max(T - T*, 0). Bound each displacement from the incumbent
    // by -down[j] S <= x[j] - x*[j] <= up[j] S. An infinite coefficient
    // means there is no such bound yet, even if S is zero.
    fn supported(&self, m: &Extent, point: &Incumbent) -> bool {
        let peak = point.x[m.peak.column];
        let mut down = [f64::INFINITY; AXES];
        let mut up = [f64::INFINITY; AXES];
        let mut tight = 0_u32;

        for (j, v) in m.axes.iter().enumerate() {
            let x = point.x[v.column];

            if self.lo[j] >= x {
                down[j] = 0.;
            }
            if self.hi[j] <= x {
                up[j] = 0.;
            }
            if v.tail.is_finite() && sum(x, v.tail).0 >= peak {
                up[j] = up[j].min(1.);
                tight |= 1 << j;
            }
        }

        for _ in 0..m.axes.len() {
            let mut changed = false;

            for (t, g) in m.groups.iter().enumerate() {
                if !self.live[t].is_power_of_two() {
                    continue;
                }
                let arm = &m.arms[g.arms.start + self.live[t].trailing_zeros() as usize];

                for face in &m.faces[arm.faces.clone()] {
                    let mut at = -face.rhs;

                    for (&j, &a) in g.axes.iter().zip(&face.a) {
                        at = sum(at, product(a, point.x[m.axes[j].column]).1).1;
                    }
                    if at > 0. {
                        continue;
                    }

                    // The selected row implies a.(x - x*) >= 0. Bound
                    // all other contributions from above to limit each
                    // coordinate in the adverse direction.
                    for (k, &a) in face.a.iter().enumerate() {
                        if a == 0. {
                            continue;
                        }

                        let j = g.axes[k];
                        let mut total = 0.;

                        for (i, &b) in face.a.iter().enumerate() {
                            if i == k || b == 0. {
                                continue;
                            }
                            let u = g.axes[i];
                            let slope = if b > 0. { up[u] } else { down[u] };

                            if !slope.is_finite() {
                                total = f64::INFINITY;
                                break;
                            }
                            total = sum(total, product(b.abs(), slope).1).1;
                        }

                        if total.is_finite() {
                            let slope = quotient(total, a.abs()).1;
                            let old = if a > 0. { &mut down[j] } else { &mut up[j] };

                            if slope < *old {
                                *old = slope;
                                changed = true;
                            }
                        }
                    }
                }
            }

            if !changed {
                break;
            }
        }

        // If a tight finish cannot move left at S = 0, then T < T*
        // is impossible. Paying for extra T covers all remaining savings.
        let mut no_earlier = m.peak.lo >= peak;
        let mut savings = 0.;

        for (j, v) in m.axes.iter().enumerate() {
            if !down[j].is_finite() {
                if v.cost != 0. {
                    return false;
                }

                continue;
            }
            no_earlier |= tight & (1 << j) != 0;
            savings = sum(savings, product(v.cost, down[j]).1).1;
        }
        no_earlier && savings <= m.peak.cost
    }

    fn split(&self, m: &Extent, step: Option<f64>) -> Option<(usize, f64, f64)> {
        // Favor wide intervals involved in several nearly decided
        // choices. A bounded coordinate gets a little extra weight
        // because tightening T already restricts unbounded ones.
        let mut links = [1_f64; AXES];

        for (t, g) in m.groups.iter().enumerate() {
            let extra = self.live[t].count_ones() - 1;

            if extra != 0 {
                for &j in &g.axes[..g.support.count_ones() as usize] {
                    links[j] += 1. / f64::from(extra);
                }
            }
        }

        let mut best = 0.;
        let mut which = None;

        for (j, v) in m.axes.iter().enumerate() {
            let mid = 0.5 * (self.lo[j] + self.hi[j]);
            let factor = if v.hi.is_finite() { 2. } else { 1. };
            let score = (self.hi[j] - self.lo[j]) * links[j].powi(4) * factor;

            if score <= best {
                continue;
            }

            let (left, right) = sides(mid, step);

            if left >= self.lo[j] && left < self.hi[j] && right > self.lo[j] && right <= self.hi[j]
            {
                best = score;
                which = Some((j, left, right));
            }
        }
        which
    }
}

pub(super) fn prove(m: &Extent, point: &Incumbent, mut stop: impl FnMut() -> bool) -> bool {
    // Drop the objective offset and all fixed terms on both sides.
    // The target must cover the exact cost of the checked incumbent.
    let target = m.upper(point);
    let step = path_step(m);

    // Save only the used coordinates and live masks. A root proof
    // needs no heap storage, even for the largest recognized shape.
    let n = m.axes.len();
    let groups = m.groups.len();
    let mut bounds = Vec::new();
    let mut stack = Vec::new();
    let mut d = Domain::root(m);
    let mut depth = 0u32;
    let mut dirty = u32::MAX;

    loop {
        if stop() {
            return false;
        }

        if d.open(m, target, step, &mut dirty)
            && !((depth >= n as u32 || d.live[..groups].iter().all(|v| v.is_power_of_two()))
                && d.supported(m, point))
        {
            if depth >= 64 {
                return false;
            }

            let Some((j, left, right)) = d.split(m, step) else {
                // A last change may have fixed the box to a single
                // point. Recheck its cost and remaining implications.
                if dirty != 0 {
                    continue;
                }
                return false;
            };

            depth += 1;
            dirty |= 1 << j;

            if bounds.capacity() == 0 {
                let levels = (2 * n).min(32);
                bounds.reserve_exact(2 * n * levels);
                stack.reserve_exact((groups + 2) * levels);
            }
            // Continuous children share the midpoint. Path children
            // can skip the open interval between adjacent grid values.
            let k = bounds.len();
            bounds.extend_from_slice(&d.lo[..n]);
            bounds[k + j] = right;
            bounds.extend_from_slice(&d.hi[..n]);
            stack.extend_from_slice(&d.live[..groups]);
            stack.extend([depth, dirty]);
            d.hi[j] = left;
            continue;
        }

        let Some((previous, &[level, branch])) = stack.split_last_chunk() else {
            return stack.is_empty();
        };
        dirty = branch;
        depth = level;
        let k = bounds.len() - 2 * n;
        d.lo[..n].copy_from_slice(&bounds[k..k + n]);
        d.hi[..n].copy_from_slice(&bounds[k + n..]);
        bounds.truncate(k);

        let tail = previous.len() - groups;
        d.live[..groups].copy_from_slice(&previous[tail..]);
        stack.truncate(tail);
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Arm, Axis, Group};
    use super::*;

    fn chain(edges: usize) -> Extent {
        let axis = Axis {
            column: 0,
            cost: 1.,
            lo: 0.,
            hi: 20.,
            tail: f64::NEG_INFINITY,
        };
        Extent {
            peak: axis,
            axes: (0..edges + 2)
                .map(|j| Axis {
                    column: j + 1,
                    ..axis
                })
                .collect(),
            groups: (0..edges)
                .rev()
                .map(|j| Group {
                    axes: [j, j + 1, 0, 0],
                    support: 3 << j,
                    arms: 0..2,
                })
                .collect(),
            arms: (0..2)
                .map(|switch| Arm {
                    switch,
                    on: 1.,
                    off: 0.,
                    faces: 0..1,
                })
                .collect(),
            faces: vec![Face::new([-1., 1., 0., 0.], 1.)],
        }
    }

    #[test]
    fn path_steps_include_origins_and_keep_the_split_exact_across_zero() {
        let mut m = chain(3);
        assert_eq!(path_step(&m), Some(1.));
        m.faces[0].rhs = 0.25;
        assert_eq!(path_step(&m), Some(0.25));
        m.axes[1].lo = -1.125;
        let step = path_step(&m);
        assert_eq!(step, Some(0.125));
        assert_eq!(sides(-0.2, step), (-0.25, -0.125));
        assert_eq!(sides(-0.01, step), (-0.125, 0.));
        assert_eq!(sides(0., step), (0., 0.125));
        let big = 2f64.powi(53);
        assert_eq!(sides(big, step), (big, big));
        m.faces[0] = Face::new([-2., 1., 0., 0.], 1.);
        assert_eq!(path_step(&m), None);
    }

    #[test]
    fn charge_a_later_finish_and_the_individual_start_only_once() {
        // With x >= 1, y >= 0 and T >= x+3, the budget
        // 2x+5y+3T <= 44 implies x <= 7 and y <= 6.
        for c in [2_f64.next_down(), 2., 2_f64.next_up()] {
            let mut m = chain(0);
            m.axes[0].lo = 1.;
            m.axes[0].tail = 3.;
            m.axes[0].cost = c;
            m.axes[1].cost = 5.;
            m.peak.cost = 3.;
            let mut pending = u32::MAX;
            let mut d = Domain::root(&m);
            let x = Incumbent {
                x: vec![10., 7., 0.],
                objective: 44.,
                violation: 0.,
            };

            let y = Incumbent {
                x: vec![4., 1., 6.],
                objective: 44.,
                violation: 0.,
            };
            let target = m.upper(&x).max(m.upper(&y));
            assert!(d.open(&m, target, None, &mut pending));
            assert!((7.0..7. + 1e-12).contains(&d.hi[0]));
            assert!((6.0..6. + 1e-12).contains(&d.hi[1]));
        }
    }

    #[test]
    fn a_final_change_can_leave_a_single_point_without_a_split() {
        let mut m = chain(3);

        for (j, a) in m.axes.iter_mut().enumerate() {
            a.hi = j as f64;
        }
        m.axes[4].hi = 0.;
        let point = Incumbent {
            x: vec![0., 0., 1., 2., 3., 0.],
            objective: 6.,
            violation: 0.,
        };

        let mut checks = 0;
        assert!(prove(&m, &point, || {
            checks += 1;
            checks > 2
        }));
        assert_eq!(checks, 2);
    }

    #[test]
    fn unfinished_propagation_survives_a_split_on_an_unrelated_coordinate() {
        // Four edges in reverse order. Three sweeps leave the last
        // implication pending, even after splitting the sixth axis.
        let m = chain(4);
        let mut d = Domain::root(&m);
        let mut pending = u32::MAX;
        assert!(d.open(&m, 100., path_step(&m), &mut pending));
        assert_eq!(d.lo[4], 3.);
        assert_ne!(pending & (1 << 3), 0);
        d.hi[5] = 10.;
        pending |= 1 << 5;
        assert!(d.open(&m, 100., path_step(&m), &mut pending));
        assert_eq!(d.lo[4], 4.);
        assert_eq!(pending, 0);
    }
}
