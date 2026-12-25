//! Try all available units online, recover start-up and capacity variables,
//! project the remaining flows onto the original linear rows, then lift
//! their quadratic costs. This heuristic supplies no objective bound.

use super::Problem;

pub(super) fn solve(p: &Problem, ints: &[usize], stop: impl Fn() -> bool) -> Option<Vec<f64>> {
    if ints.len() != p.cones().len() || ints.is_empty() {
        return None;
    }
    let mut fixed = vec![false; p.num_vars()];
    let mut flow = fixed.clone();

    for &j in ints {
        fixed[j] = true;
    }

    let mut costs = Vec::new();

    for c in p.cones() {
        let (mut j, mut k, t, a) = super::rotated(p, c)?;

        if !fixed[j] {
            std::mem::swap(&mut j, &mut k);
        }
        if !fixed[j] || fixed[k] || fixed[t] {
            return None;
        }
        flow[t] = true;
        costs.push((j, k, t, a));
    }

    let mut x: Vec<_> = p
        .var_bounds()
        .lower()
        .iter()
        .zip(p.var_bounds().upper())
        .map(|(&l, &h)| 0_f64.clamp(l, h))
        .collect();

    for &j in ints {
        x[j] = p.var_bounds().upper()[j].min(1.);
    }
    let rows = p.row_bounds();

    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);

        if let ([j], [1.]) = (cols, a)
            && fixed[*j as usize]
        {
            x[*j as usize] = x[*j as usize].clamp(rows.lower()[r], rows.upper()[r]);
        }
    }
    // A closed gate forces the entire tail to zero. Removing these
    // coordinates from the projections avoids oscillating at the bounds.
    for &(j, _, t, _) in &costs {
        if x[j] == 0. {
            flow[t] = false;
            fixed[t] = true;
            x[t] = 0.;
        }
    }

    // A lower bound involving only switches and one auxiliary variable
    // recovers the minimum start-up charge or a transition indicator.
    let mut projected = Vec::new();

    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);

        if cols.iter().any(|&j| flow[j as usize]) {
            let d = cols
                .iter()
                .zip(a)
                .filter(|&(&j, _)| flow[j as usize])
                .map(|(_, v)| v * v)
                .sum::<f64>();

            if !d.is_normal() {
                return None;
            }
            projected.push((r, d));
            continue;
        }

        let mut single = None;
        let mut sum = 0.;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if fixed[j] {
                sum += v * x[j];
            } else if single.replace((j, v)).is_some() {
                single = None;
                break;
            }
        }
        if let Some((j, v)) = single {
            let rhs = if v > 0. {
                rows.lower()[r]
            } else {
                rows.upper()[r]
            };
            x[j] = x[j].max((rhs - sum) / v);
        }
    }

    // Project normally first. Over-relax slow sequences of nearly
    // parallel ramp and balance rows after the initial sweeps.
    for sweep in 0..4096 {
        let step = if sweep < 64 { 1. } else { 1.5 };

        if stop() {
            return None;
        }

        let mut worst = 0_f64;

        for &(r, d) in &projected {
            let (cols, a) = p.constraints().row(r);
            let sum = cols
                .iter()
                .zip(a)
                .map(|(&j, v)| x[j as usize] * v)
                .sum::<f64>();

            let diff = sum.clamp(rows.lower()[r], rows.upper()[r]) - sum;

            if diff == 0. {
                continue;
            }
            worst = worst.max(diff.abs());

            for (&j, &v) in cols.iter().zip(a) {
                let j = j as usize;

                if flow[j] {
                    x[j] = (x[j] + step * diff * v / d)
                        .clamp(p.var_bounds().lower()[j], p.var_bounds().upper()[j]);
                }
            }
        }

        if worst < 1e-9 {
            break;
        }
    }

    for (j, k, t, a) in costs {
        x[k] = if x[j] == 0. {
            0.
        } else {
            (x[t] / a).powi(2) / x[j]
        };
    }
    Some(x)
}
