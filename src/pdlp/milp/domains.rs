//! Finite representatives for one-sided integer domains.

use super::Problem;

const EXACT: f64 = (1u64 << 53) as f64;

// Orient each missing side as t -> +infinity. A smaller t must never
// worsen the objective. Keep all other variables fixed. Rows in which
// decreasing t could hurt must reduce to either:
//   * a covering row with a finite worst-case demand, or
//   * a difference t_i >= t_j + d with a finite upper bound on d.
//
// Choose a feasible representative minimizing sum(t) below the given
// point. If every t exceeds the demand ceiling H, decrease all by one.
// If a gap in sorted t exceeds D >= max d, decrease only the upper
// group by one (provided it stays >= H). Each move preserves differences
// crossing the gap. Thus k values fit below H + (k-1)D. These are search
// bounds only, never LP certificates on the unrestricted model.
pub(super) fn cap(
    p: &Problem,
    ids: &[usize],
    lo: &mut [f64],
    hi: &mut [f64],
    stop: impl Fn() -> bool,
) -> Option<()> {
    let mut direction = vec![0.; lo.len()];
    let mut base = f64::NEG_INFINITY;
    let mut count = 0;
    for &j in ids {
        let cost = p.sense().sign() * p.objective()[j];
        let (d, l) = if lo[j].is_finite() && hi[j].is_infinite() && cost >= 0. {
            (1., lo[j])
        } else if hi[j].is_finite() && lo[j].is_infinite() && cost <= 0. {
            (-1., -hi[j])
        } else {
            continue;
        };
        if direction[j] == 0. {
            count += 1;
        }
        direction[j] = d;
        base = base.max(l.ceil());
    }
    if count == 0 {
        return None;
    }
    let mut step = 0f64;
    let b = p.row_bounds();
    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, vs) = p.constraints().row(i);
        for (s, mut demand) in [(1., b.lower()[i]), (-1., -b.upper()[i])] {
            if !demand.is_finite() {
                continue;
            }
            let mut positive = 0;
            let mut negative = 0;
            let mut gain = 0.;
            let mut loss = 0.;
            let mut minimum = 0.;
            for (&j, &a) in cols.iter().zip(vs) {
                let j = j as usize;
                let v = a * s;
                let w = v * direction[j];
                let endpoint = if v > 0. { lo[j] } else { hi[j] };
                if w > 0. {
                    positive += 1;
                    gain = w;
                    minimum = (minimum + (v * endpoint).next_down()).next_down();
                } else if w < 0. {
                    negative += 1;
                    loss = -w;
                } else {
                    demand = (demand - (v * endpoint).next_down()).next_up();
                }
            }
            if positive == 0 {
                continue;
            }
            if !demand.is_finite() {
                return None;
            }
            if negative != 0 {
                if positive != 1 || negative != 1 || gain != loss {
                    return None;
                }
                step = step.max((demand / gain).next_up().ceil());
                continue;
            }
            for (&j, &a) in cols.iter().zip(vs) {
                let j = j as usize;
                let w = s * a * direction[j];
                if w > 0. {
                    let l = if direction[j] > 0. { lo[j] } else { -hi[j] };
                    let other = (minimum - (w * l).next_up()).next_down();
                    let cap = ((demand - other).next_up() / w).next_up().ceil();
                    if !cap.is_finite() {
                        return None;
                    }
                    base = base.max(cap);
                }
            }
        }
    }
    if base.abs() > EXACT || step > EXACT {
        return None;
    }
    let max = base as i128 + (count as i128 - 1) * step as i128;
    if max > EXACT as i128 {
        return None;
    }
    for &j in ids {
        if direction[j] > 0. {
            hi[j] = max as f64;
        }
        if direction[j] < 0. {
            lo[j] = -(max as f64);
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    #[test]
    fn shift_an_entire_tight_cycle_and_keep_the_cheapest_point() {
        // With t = -z the rows require x >= y+5 and y >= t+3,
        // with equality on the first difference. Every common shift
        // preserves those differences. A fixed cap on x alone is unsafe.
        let p = Problem::minimize(
            vec![1., 0., -1.],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, -1.), (1, 1, 1.), (1, 2, 1.)]).unwrap(),
            Bounds::new(vec![5., 3.], vec![5., f64::INFINITY]).unwrap(),
            Bounds::new(
                vec![0., 0., f64::NEG_INFINITY],
                vec![f64::INFINITY, f64::INFINITY, -1.],
            )
            .unwrap(),
        )
        .unwrap();
        let r = solve_milp(&p, &[0, 1, 2], Settings::default(), 100).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().x, [9., 4., -1.]);
    }

    #[test]
    fn worst_case_cover_needs_the_other_variables_lower_endpoints() {
        let p = Problem::maximize(
            vec![-1., -2., 0.],
            Csr::from_triplets(1, 3, [(0, 0, 2.), (0, 1, 3.), (0, 2, -2.)]).unwrap(),
            Bounds::at_least(vec![5.5]).unwrap(),
            Bounds::new(vec![0., -4., 3.], vec![f64::INFINITY, f64::INFINITY, 4.]).unwrap(),
        )
        .unwrap();
        let r = solve_milp(&p, &[0, 1], Settings::default(), 100).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().objective, -4.);
    }
}
