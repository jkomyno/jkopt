//! Improve a periodic timetable by shifting linked events together.

use super::{Incumbent, Problem, candidate};

struct Link {
    from: usize,
    to: usize,
    count: usize,
    lo: f64,
    hi: f64,
}

// Each link has one private period count. A single ranged constraint
// and two separate constraints for its sides represent the same link.
fn links(p: &Problem, ids: &[usize]) -> Option<(Vec<Link>, f64)> {
    let a = p.constraints();
    let b = p.row_bounds();
    let m = p.num_rows();

    // A fixed count can disappear during presolve. Allow extra
    // constraints and check them on every proposed timetable.
    if ids.is_empty() || m > 3 * ids.len() || p.num_vars() > 4096 || a.nnz() > 3 * m {
        return None;
    }

    let cols = a.transpose();
    let period = *cols.row(ids[0]).1.first()?;

    if period.fract() != 0. || !(2.0..=256.).contains(&period) {
        return None;
    }

    let mut links = Vec::with_capacity(ids.len());

    for &count in ids {
        let (rows, _) = cols.row(count);
        let &i = rows.first()?;
        let (js, vs) = a.row(i as usize);
        let index = |v| vs.iter().position(|&x| x == v).map(|k| js[k] as usize);

        if js.len() != 3 || index(period)? != count {
            return None;
        }

        let mut lo = f64::NEG_INFINITY;
        let mut hi = f64::INFINITY;

        for &row in rows {
            let r = row as usize;

            if a.row(r) != (js, vs) {
                return None;
            }
            lo = lo.max(b.lower()[r]);
            hi = hi.min(b.upper()[r]);
        }
        if !(0.0..period).contains(&(hi - lo)) {
            return None;
        }
        links.push(Link {
            from: index(-1.)?,
            to: index(1.)?,
            count,
            lo,
            hi,
        });
    }

    Some((links, period))
}

pub(in crate::pdlp::milp) fn improve(
    p: &Problem,
    ids: &[usize],
    seed: &Incumbent,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if stop() {
        return None;
    }

    let (links, period) = links(p, ids)?;
    let grid = candidate(p, seed.x.iter().map(|v| v.round()).collect(), ids, 0.)?;
    let n = p.num_vars();
    let sign = p.sense().sign();
    let mut point: Option<Incumbent> = None;

    // Wrapping a phase subtracts a full period from its linear cost,
    // increases incoming counts and decreases outgoing counts.
    let mut wrap = vec![0.; n];

    let mut phase = vec![false; n];

    for link in &links {
        let price = p.objective()[link.count];
        wrap[link.from] -= price;
        wrap[link.to] += price;
        phase[link.from] = true;
        phase[link.to] = true;
    }

    let phases: Vec<_> = (0..n).filter(|&j| phase[j]).collect();

    for &j in &phases {
        wrap[j] -= period * p.objective()[j];
    }

    let mut price = vec![0.; n];

    let mut next = vec![Vec::new(); n];

    let mut joint = vec![Vec::new(); n];

    let mut seen = vec![false; n];
    let mut group = Vec::new();
    let mut best = Vec::new();

    for _ in 0..64 {
        let current = point.as_ref().unwrap_or(&grid);
        let x = &current.x;
        let mut best_score = 0.;
        let mut shift = 0.;

        for step in 1..period as usize {
            if stop() {
                return point;
            }

            let t = step as f64;

            let step = if t * 2. > period { t - period } else { t };

            for &j in &phases {
                next[j].clear();
                joint[j].clear();
                price[j] = step * p.objective()[j] + ((x[j] + step) / period).floor() * wrap[j];
            }
            for &Link {
                from,
                to,
                lo,
                hi,
                count,
            } in &links
            {
                let d = x[to] - x[from] + period * x[count] - lo;
                // When shifting just one endpoint breaks the time window,
                // the other event must follow it by the same amount.
                let a = d - step;
                let b = d + step;
                let left = a.rem_euclid(period) > hi - lo;
                let right = b.rem_euclid(period) > hi - lo;

                if left {
                    next[from].push(to);
                }
                if right {
                    next[to].push(from);
                }

                // Reprice a change of window. If one endpoint must follow
                // the other, assign opposite prices so a joint shift is free.
                let cost = p.objective()[count];

                if cost != 0. {
                    let change = if !left {
                        -(a / period).floor()
                    } else if !right {
                        (b / period).floor()
                    } else {
                        0.
                    };
                    price[from] += cost * change;
                    price[to] -= cost * change;

                    if !left && !right {
                        // Wide windows can admit both single shifts with
                        // different count changes. A joint shift cancels both.
                        let extra = cost * (change - (b / period).floor());

                        if extra != 0. {
                            price[to] += extra;
                            joint[from].push((to, extra));
                        }
                    }
                }
            }

            for &j in &phases {
                if price[j] * sign >= 0. {
                    continue;
                }

                if stop() {
                    return point;
                }

                group.clear();
                group.push(j);
                seen[j] = true;
                let mut score = 0.;
                let mut i = 0;

                while i < group.len() {
                    let k = group[i];
                    score += sign * price[k];

                    for &other in &next[k] {
                        if !seen[other] {
                            seen[other] = true;
                            group.push(other);
                        }
                    }

                    i += 1;
                }
                for &k in &group {
                    for &(other, extra) in &joint[k] {
                        if seen[other] {
                            score -= sign * extra;
                        }
                    }
                }
                for &k in &group {
                    seen[k] = false;
                }

                if score < best_score {
                    best_score = score;
                    best.clone_from(&group);
                    shift = t;
                }
            }
        }
        if shift == 0. {
            break;
        }

        let mut trial = x.clone();

        for &j in &best {
            trial[j] = (trial[j] + shift).rem_euclid(period);
        }
        for link in &links {
            trial[link.count] = ((link.lo - trial[link.to] + trial[link.from]) / period).ceil();
        }
        let Some(improved) = candidate(p, trial, ids, 0.) else {
            break;
        };

        if sign * improved.objective >= (sign * current.objective).min(sign * seed.objective) {
            break;
        }
        point = Some(improved);
    }
    point
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn reprice_a_wrap_before_discarding_other_moves() {
        // Moving the first event two ticks wraps from 8 to 0 and
        // increases the objective. Moving just one tick improves it.
        for copies in [1, 3] {
            let p = Problem::minimize(
                vec![-1., 1., 0.],
                Csr::from_triplets(
                    copies,
                    3,
                    (0..copies).flat_map(|i| [(i, 0, -1.), (i, 1, 1.), (i, 2, 10.)]),
                )
                .unwrap(),
                Bounds::new(vec![1.; copies], vec![3.; copies]).unwrap(),
                Bounds::new(vec![0.; 3], vec![9., 9., 1.]).unwrap(),
            )
            .unwrap();
            let seed = candidate(&p, vec![8., 1., 1.], &[2], 0.).unwrap();
            let improved = improve(&p, &[2], &seed, || false).unwrap();
            assert_eq!(improved.objective, -9.);
            assert_eq!(improved.violation, 0.);
        }
    }

    #[test]
    fn shift_both_ends_of_a_fixed_link_across_the_period() {
        let p = Problem::minimize(
            vec![-1., 1., 0., 0., 10., 0., 0.],
            Csr::from_triplets(
                4,
                7,
                [
                    (0, 0, -1.),
                    (0, 1, 1.),
                    (0, 4, 10.),
                    (1, 0, -1.),
                    (1, 2, 1.),
                    (1, 5, 10.),
                    (2, 1, -1.),
                    (2, 3, 1.),
                    (2, 6, 10.),
                    (3, 0, 1.),
                    (3, 2, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![1., 0., 0., 0.], vec![3., 0., 0., 0.]).unwrap(),
            Bounds::new(vec![0.; 7], vec![9., 9., 9., 9., 1., 1., 1.]).unwrap(),
        )
        .unwrap();

        let ids = [4, 5, 6];
        let seed = candidate(&p, vec![8., 1., 8. + 2e-15, 1., 1., 0., 0.], &ids, 1e-8).unwrap();
        assert_eq!(seed.objective, 3.);
        let point = improve(&p, &ids, &seed, || false).unwrap();
        assert_eq!(point.objective, 1.);
        assert_eq!(point.violation, 0.);
        assert_eq!(point.x[4], 0.);
        assert!(improve(&p, &ids, &point, || false).is_none());
        assert!(improve(&p, &ids, &seed, || true).is_none());
    }
}
