//! Try to attain a quota on the objective using switches that cost no
//! extra delay in a feasible schedule. Failure leaves the full MILP intact.

use super::{Incumbent, Problem, candidate};

struct Arc {
    from: usize,
    to: usize,
    lag: f64,
    switch: Option<(usize, f64)>,
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();
    let vars = p.var_bounds();
    let rows = p.row_bounds();
    let sign = p.sense().sign();
    let c = p.objective();

    if ids.is_empty()
        || ids.len() >= n
        || n > 150_000
        || p.num_rows() > 250_000
        || p.constraints().nnz() > 750_000
        || p.offset().fract() != 0.
        || p.offset().abs() > (1_u64 << 51) as f64
        || ids.iter().any(|&j| {
            vars.lower()[j] != 0.
                || vars.upper()[j] != 1.
                || sign * c[j] <= 0.
                || c[j].fract() != 0.
        })
        || stop()
    {
        return None;
    }

    let mut x = vars.lower().to_vec();

    let mut available = vec![false; n];

    for &j in ids {
        if std::mem::replace(&mut available[j], true) {
            return None;
        }
    }

    if (0..n).any(|j| !x[j].is_finite() || (!available[j] && c[j] != 0.)) {
        return None;
    }

    let mut target = None;
    let mut arcs = vec![];

    for (i, &lag) in rows.lower().iter().enumerate() {
        if i % 1024 == 0 && stop() {
            return None;
        }
        let (js, vs) = p.constraints().row(i);

        // The CSR row has distinct columns. Matching every nonzero cost
        // proves sign * c'x >= ceil(lag) for every integer solution.
        if js.len() == ids.len()
            && js
                .iter()
                .zip(vs)
                .all(|(&j, &a)| a > 0. && a == sign * c[j as usize])
            && (1. ..=65536.).contains(&lag)
        {
            target = Some(lag.ceil() as usize);
            continue;
        }
        if !(2..=3).contains(&js.len()) || !lag.is_finite() {
            return None;
        }

        let (mut from, mut to, mut switch) = (None, None, None);

        for (&j, &a) in js.iter().zip(vs) {
            let j = j as usize;

            if available[j] && a < 0. {
                switch = Some((j, -a));
            } else if !available[j] && a == -1. {
                from = Some(j);
            } else if !available[j] && a == 1. {
                to = Some(j);
            } else {
                return None;
            }
        }
        arcs.push(Arc {
            from: from?,
            to: to?,
            lag,
            switch,
        });
    }

    let target = target?;

    if ids.len().checked_mul(target)? > 4_000_000 {
        return None;
    }

    // Bounded longest-path sweeps. An incomplete pass or a cycle never
    // establishes infeasibility. Recheck the full candidate below.
    for _ in 0..16 {
        let mut changed = false;

        for arc in &arcs {
            let value = (x[arc.from] + arc.lag).next_up();

            if value > x[arc.to] {
                x[arc.to] = value;
                changed = true;
            }
        }

        if stop() {
            return None;
        }

        if !changed {
            break;
        }
    }
    for arc in &arcs {
        if let Some((j, delay)) = arc.switch
            && x[arc.to] - x[arc.from] < arc.lag + delay
        {
            available[j] = false;
        }
    }

    // Descending subset sums use each switch at most once and retain a
    // single predecessor per attainable total.
    let mut via = vec![usize::MAX; target + 1];

    for &j in ids {
        if !available[j] || sign * c[j] > target as f64 {
            continue;
        }
        let weight = c[j].abs() as usize;

        for t in (weight..=target).rev() {
            if via[t] == usize::MAX && (t == weight || via[t - weight] != usize::MAX) {
                via[t] = j;
            }
        }

        if stop() {
            return None;
        }

        if via[target] != usize::MAX {
            let mut t = target;

            while t > 0 {
                let j = via[t];
                x[j] = 1.;
                t -= c[j].abs() as usize;
            }

            let point = candidate(p, x, ids, 0.)?;
            return (sign * point.objective == target as f64 + sign * p.offset()).then_some(point);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn quota_requires_a_matching_objective_and_a_feasible_schedule() {
        // y >= x+3. The first two switches fit that slack, the last
        // requires an extra unit of time. The quota rounds up to five.
        let model = |limit, costs| {
            Problem::maximize(
                costs,
                Csr::from_triplets(
                    4,
                    5,
                    [
                        (0, 0, -1.),
                        (0, 1, 1.),
                        (1, 0, -1.),
                        (1, 1, 1.),
                        (1, 2, -8.),
                        (2, 0, -1.),
                        (2, 1, 1.),
                        (2, 4, -9.),
                        (3, 2, 2.),
                        (3, 3, 3.),
                        (3, 4, 5.),
                    ],
                )
                .unwrap(),
                Bounds::at_least(vec![3., -5., -5., 4.5]).unwrap(),
                Bounds::new(vec![0.; 5], vec![1., limit, 1., 1., 1.]).unwrap(),
            )
            .unwrap()
            .with_offset(12.)
            .unwrap()
        };

        let costs = vec![0., 0., -2., -3., -5.];
        let p = model(5., costs.clone());
        let trial = |p: &Problem| solve(p, &[4, 2, 3], || false);
        let point = trial(&p).unwrap();
        assert_eq!(point.objective, 7.);
        assert_eq!(&point.x[2..], &[1., 1., 0.]);
        assert!(trial(&model(2., costs)).is_none());
        assert!(trial(&model(5., vec![0., 0., -2., -3., -4.])).is_none());
        assert!(solve(&p, &[2, 2, 4], || false).is_none());
    }
}
