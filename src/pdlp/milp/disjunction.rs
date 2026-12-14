//! A primal dive for exactly-one choices that activate affine inequalities.
//! Assign the continuous variables in order. When only one variable remains
//! in a group, each alternative admits an interval of values for it.

use super::{Incumbent, Problem, candidate};

struct Alternative {
    switch: Option<usize>,
    rows: Vec<usize>,
}

impl Alternative {
    // Return the first permitted increment from the current lower endpoint.
    fn advance(&self, p: &Problem, x: &[f64], j: usize) -> Option<f64> {
        let mut lo = 0f64;
        let mut hi = p.var_bounds().upper()[j] - x[j];

        for &i in &self.rows {
            let (cols, values) = p.constraints().row(i);
            let mut a = 0.;
            let mut gap = p.row_bounds().lower()[i];

            for (&k, &v) in cols.iter().zip(values) {
                let k = k as usize;

                if k == j {
                    a = v;
                }
                gap -= v * if self.switch == Some(k) { 1. } else { x[k] };
            }
            if a > 0. {
                lo = lo.max(gap / a);
            } else if a < 0. {
                hi = hi.min(gap / a);
            } else if gap > 0. {
                return None;
            }
        }
        (lo <= hi && lo.is_finite()).then_some(lo)
    }
}

type Group = Vec<Alternative>;

fn choices(p: &Problem, ids: &[usize]) -> Option<Vec<Group>> {
    let b = p.row_bounds();
    let a = p.constraints();
    let vars = p.var_bounds();

    let mut owner = vec![None; p.num_vars()];
    let mut groups = Vec::new();

    let mut binary = vec![false; p.num_vars()];

    for &j in ids {
        if vars.lower()[j] != 0. || vars.upper()[j] != 1. {
            return None;
        }
        binary[j] = true;
    }

    for i in 0..p.num_rows() {
        if b.upper()[i].is_infinite() {
            continue;
        }
        let (cols, values) = a.row(i);

        if b.lower()[i] != 1. || b.upper()[i] != 1. || values.iter().any(|&v| v != 1.) {
            return None;
        }

        let mut group = Vec::new();

        for &j in cols {
            let j = j as usize;

            if !binary[j] || owner[j].is_some() {
                return None;
            }
            owner[j] = Some((groups.len(), group.len()));
            group.push(Alternative {
                switch: Some(j),
                rows: vec![],
            });
        }

        groups.push(group);
    }

    if ids.iter().any(|&j| owner[j].is_none()) {
        return None;
    }

    for i in 0..p.num_rows() {
        if b.upper()[i].is_finite() {
            continue;
        }
        let (cols, values) = a.row(i);
        let mut active = None;

        for (&j, &v) in cols.iter().zip(values) {
            if let Some(pair) = owner[j as usize] {
                if active.is_some() || v >= 0. {
                    return None;
                }
                active = Some(pair);
            }
        }

        if let Some((g, k)) = active {
            groups[g][k].rows.push(i);
        } else {
            groups.push(vec![Alternative {
                switch: None,
                rows: vec![i],
            }]);
        }
    }

    Some(groups)
}

fn place(
    p: &Problem,
    groups: &[Group],
    order: &[usize],
    mut x: Vec<f64>,
    stop: &impl Fn() -> bool,
) -> Option<Vec<f64>> {
    let mut rank = vec![0; p.num_vars()];

    for (i, &j) in order.iter().enumerate() {
        rank[j] = i;
    }
    let mut due = vec![vec![]; order.len()];

    for group in groups {
        let last = group
            .iter()
            .flat_map(|alt| &alt.rows)
            .flat_map(|&i| p.constraints().row(i).0)
            .map(|&k| rank[k as usize])
            .max()
            .unwrap_or(0);
        due[last].push(group);
    }

    for (&j, active) in order.iter().zip(due) {
        // Jump to the nearest admissible interval and recheck earlier
        // choices. Each jump crosses at least one interval endpoint.
        let mut remaining = active.iter().map(|g| g.len()).sum::<usize>().min(64) + 1;

        loop {
            if stop() || remaining == 0 {
                return None;
            }
            remaining -= 1;
            let mut step = 0f64;

            for group in &active {
                let (alt, d) = group
                    .iter()
                    .filter_map(|a| Some((a, a.advance(p, &x, j)?)))
                    .min_by(|a, b| a.1.total_cmp(&b.1))?;
                step = step.max(d);

                if let Some(k) = alt.switch {
                    for a in group.iter() {
                        if let Some(col) = a.switch {
                            x[col] = f64::from(col == k);
                        }
                    }
                }
            }

            if step == 0. {
                break;
            }
            x[j] += step;
        }
    }

    Some(x)
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
    mut found: impl FnMut(),
) -> Option<Incumbent> {
    if ids.is_empty()
        || p.num_vars() > 4096
        || p.num_rows() > 4096
        || p.constraints().nnz() > 32768
        || stop()
    {
        return None;
    }
    let vars = p.var_bounds();
    let mut order: Vec<_> = (0..p.num_vars())
        .filter(|&j| vars.upper()[j].is_infinite())
        .collect();

    if !(2..=64).contains(&order.len()) || vars.lower().iter().any(|v| !v.is_finite()) {
        return None;
    }

    let groups = choices(p, ids)?;
    let sign = p.sense().sign();
    order.sort_by(|&i, &j| (sign * p.objective()[i]).total_cmp(&(sign * p.objective()[j])));
    let mut best: Option<Incumbent> = None;
    let mut state = 1u32;

    let mut continuous = vec![true; p.num_vars()];

    for &j in ids {
        continuous[j] = false;
    }

    // Keep the most expensive variable last, cycling the others.
    // After the first cycle, sample bounded endpoints deterministically.
    let passes = if (0..p.num_vars())
        .any(|j| continuous[j] && vars.upper()[j].is_finite() && vars.upper()[j] > vars.lower()[j])
    {
        64
    } else {
        order.len() - 1
    };

    for pass in 0..passes {
        if stop() {
            break;
        }

        let mut initial = vars.lower().to_vec();

        if pass >= order.len() - 1 {
            for (j, v) in initial.iter_mut().enumerate() {
                if continuous[j] && vars.upper()[j].is_finite() {
                    state = state.wrapping_mul(1664525).wrapping_add(1013904223);

                    if state >> 31 != 0 {
                        *v = vars.upper()[j];
                    }
                }
            }
        }

        if let Some(x) = place(p, &groups, &order, initial, &stop)
            && let Some(point) = candidate(p, x, ids, 0.)
            && best
                .as_ref()
                .is_none_or(|old| sign * point.objective < sign * old.objective)
        {
            if best.is_none() {
                found();
            }
            best = Some(point);
        }
        let n = order.len();
        order[..n - 1].rotate_left(1);
    }

    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn revisit_a_choice_after_a_lower_bound_rules_out_its_first_interval() {
        // x <= 2 or x >= 5. The other rows require x >= 3 and t >= x + 1.
        let p = Problem::minimize(
            vec![1., 10., 0., 0.],
            Csr::from_triplets(
                5,
                4,
                [
                    (0, 2, 1.),
                    (0, 3, 1.),
                    (1, 0, -1.),
                    (1, 2, -10.),
                    (2, 0, 1.),
                    (2, 3, -10.),
                    (3, 0, 1.),
                    (4, 1, 1.),
                    (4, 0, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![1., -12., -5., 3., 1.],
                vec![
                    1.,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                ],
            )
            .unwrap(),
            Bounds::new(vec![0.; 4], vec![f64::INFINITY, f64::INFINITY, 1., 1.]).unwrap(),
        )
        .unwrap()
        .with_offset(1e20)
        .unwrap();
        assert!(trial(&p, &[2, 3], || true, || {}).is_none());
        let mut calls = 0;
        let point = trial(&p, &[2, 3], || false, || calls += 1).unwrap();
        assert_eq!(point.x, [5., 6., 0., 1.]);
        assert_eq!(calls, 1);
        let mut upper = p.var_bounds().upper().to_vec();
        super::super::domains::bound_cost(&p, p.var_bounds().lower(), &mut upper, &point);
        assert!((65. ..65.000001).contains(&upper[0]));
        assert!((6.5..6.500001).contains(&upper[1]));
    }
}
