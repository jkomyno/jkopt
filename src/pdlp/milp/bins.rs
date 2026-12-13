//! Unit-cost bins with optional bundled assignments. The sum of the
//! capacity rows gives a lower bound even when a column places several
//! items in different bins. Only a packing attaining that bound can win.

use super::{Incumbent, Problem, candidate};

const LIMIT: usize = 256;
const MAX_WEIGHT: i64 = 1 << 20;

#[derive(Default)]
struct Placement {
    items: usize,
    load: i64,
    bin: Option<usize>,
}

pub(super) fn solve(p: &Problem, integers: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();

    if p.sense() != crate::Sense::Minimize
        || !(2..=2 * LIMIT).contains(&p.num_rows())
        || !super::binary(p, integers)
        || stop()
    {
        return None;
    }
    let bounds = p.row_bounds();
    let a = p.constraints();
    let costs = p.objective();
    let mut items = Vec::new();
    let mut switches = Vec::new();
    let mut capacity = 0;
    let mut placements: Vec<_> = (0..n).map(|_| Placement::default()).collect();

    for i in 0..p.num_rows() {
        if stop() {
            return None;
        }

        let (cols, values) = a.row(i);

        match (bounds.lower()[i], bounds.upper()[i]) {
            (1., 1.) if values.iter().all(|&v| v == 1.) => {
                items.push(i);

                for &j in cols {
                    placements[j as usize].items += 1;
                }
            }
            (f64::NEG_INFINITY, 0.) => {
                let mut switch = None;

                for (&j, &v) in cols.iter().zip(values) {
                    let j = j as usize;

                    if v.fract() != 0. || v.abs() > MAX_WEIGHT as f64 {
                        return None;
                    }
                    if v < 0. {
                        if switch.replace(j).is_some() || costs[j] != 1. || switches.contains(&j) {
                            return None;
                        }

                        capacity = capacity.max(-v as i64);
                    } else if v > 0. {
                        let slot = &mut placements[j];
                        slot.bin = if slot.load == 0 {
                            Some(switches.len())
                        } else {
                            None
                        };

                        slot.load += v as i64;
                    }
                }
                switches.push(switch?);
            }
            _ => return None,
        }
    }

    if capacity == 0
        || items.is_empty()
        || items.len() > LIMIT
        || switches.len() > LIMIT
        || costs.iter().any(|&v| v < 0.)
    {
        return None;
    }

    // For the constructive pass, use only unbundled columns with one
    // destination. Prove the load inequality separately on ALL columns.
    let mut choice = vec![vec![None; switches.len()]; items.len()];
    let mut weights = Vec::new();

    for (k, &i) in items.iter().enumerate() {
        let cols = a.row(i).0;
        let w = cols
            .iter()
            .map(|&j| &placements[j as usize])
            .filter(|c| c.items == 1 && c.load > 0)
            .map(|c| c.load)
            .min()?;

        if w > capacity {
            return None;
        }
        weights.push(w);

        for &j in cols {
            let j = j as usize;
            let c = &mut placements[j];

            if c.items == 1
                && c.load == w
                && costs[j] == 0.
                && let Some(b) = c.bin
            {
                choice[k][b] = Some(j);
            }
            c.load -= w;
        }
    }

    if placements.iter().any(|c| c.load < 0) {
        return None;
    }

    let total = weights.iter().sum::<i64>();
    let count = ((total + capacity - 1) / capacity) as usize;

    if count > switches.len() {
        return None;
    }
    let mut bins = balance(&weights, count, capacity, stop)?;

    let mut x = vec![0.; n];
    // Handle the most restricted packs first. Failure to find an
    // injection, or any extra load in the original rows, falls back.
    let allowed = |pack: &[usize], b: usize| pack.iter().all(|&i| choice[i][b].is_some());
    bins.sort_by_cached_key(|pack| (0..switches.len()).filter(|&b| allowed(pack, b)).count());

    for pack in bins {
        let b = (0..switches.len()).find(|&b| x[switches[b]] == 0. && allowed(&pack, b))?;
        x[switches[b]] = 1.;

        for i in pack {
            x[choice[i][b]?] = 1.;
        }
    }

    candidate(p, x, integers, 0.)
}

fn balance(
    weights: &[i64],
    count: usize,
    capacity: i64,
    stop: impl Fn() -> bool,
) -> Option<Vec<Vec<usize>>> {
    let mut order: Vec<_> = (0..weights.len()).collect();
    order.sort_by_key(|&j| std::cmp::Reverse(weights[j]));
    let mut bins = vec![Vec::new(); count];

    let mut left = vec![capacity; count];

    // Best fit decreasing, temporarily allowing overload on the least
    // loaded bin when no feasible placement remains.
    for j in order {
        let i = (0..count).min_by_key(|&i| {
            if left[i] >= weights[j] {
                (false, left[i])
            } else {
                (true, -left[i])
            }
        })?;
        bins[i].push(j);
        left[i] -= weights[j];
    }

    for _ in 0..weights.len() {
        if stop() {
            return None;
        }

        if left.iter().all(|&v| v >= 0) {
            return Some(bins);
        }

        let mut best = None;
        let mut gain = 0;

        // Moving net weight w from i to k decreases the sum of squared
        // loads by twice w * (load[i] - load[k] - w).
        for (i, src) in bins.iter().enumerate() {
            for (k, dst) in bins.iter().enumerate() {
                let gap = left[k] - left[i];

                if gap <= 1 {
                    continue;
                }

                for (a, &j) in src.iter().enumerate() {
                    for b in 0..=dst.len() {
                        let w = weights[j] - dst.get(b).map_or(0, |&l| weights[l]);
                        let score = w * (gap - w);

                        if score > gain {
                            gain = score;
                            best = Some((i, k, a, b, w));
                        }
                    }
                }
            }
        }

        let (i, k, a, b, w) = best?;
        let j = bins[i].swap_remove(a);

        if b < bins[k].len() {
            let l = bins[k].swap_remove(b);
            bins[i].push(l);
        }
        bins[k].push(j);
        left[i] += w;
        left[k] -= w;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn bundled(load: f64) -> Problem {
        // Either place the items separately at load three each, or
        // choose a single bundled column serving both in the first bin.
        Problem::minimize(
            vec![1., 1., 0., 0., 0., 0., 0.],
            Csr::from_triplets(
                4,
                7,
                [
                    (0, 2, 1.),
                    (0, 3, 1.),
                    (0, 6, 1.),
                    (1, 4, 1.),
                    (1, 5, 1.),
                    (1, 6, 1.),
                    (2, 0, -5.),
                    (2, 2, 3.),
                    (2, 4, 3.),
                    (2, 6, load),
                    (3, 1, -5.),
                    (3, 3, 3.),
                    (3, 5, 3.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![1., 1., f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![1., 1., 0., 0.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 7], vec![1.; 7]).unwrap(),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap()
    }

    #[test]
    fn volume_bound_checks_every_bundle() {
        let cols = [0, 1, 2, 3, 4, 5, 6];
        let point = solve(&bundled(6.), &cols, || false).unwrap();
        assert_eq!((point.objective, point.violation), (-1., 0.));
        let discount = bundled(5.);
        assert!(solve(&discount, &cols, || false).is_none());
        let result = crate::solve_milp(&discount, &cols, Default::default(), 100).unwrap();
        assert_eq!(result.incumbent.unwrap().objective, -2.);
    }

    #[test]
    fn exchanges_repair_a_failed_best_fit() {
        let weights = [6, 5, 3, 2, 2, 2];
        let packs = balance(&weights, 2, 10, || false).unwrap();
        assert!(
            packs
                .iter()
                .all(|pack| pack.iter().map(|&j| weights[j]).sum::<i64>() == 10)
        );
        assert!(balance(&weights, 2, 10, || true).is_none());
    }
}
