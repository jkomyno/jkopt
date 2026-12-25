//! Separable reciprocal costs under one shared capacity.
//! For (a(x+y), a(x-y), z) in Q with z fixed and x integral,
//! x >= 1 and y >= (z/(2a))² / x. Minimize the resulting separable
//! lower bound, then require a feasible lift with a closed objective gap.

use super::{Incumbent, Problem, Sense, candidate};

struct Item {
    x: usize,
    y: usize,
    linear: f64,
    reciprocal: f64,
    product: f64,
    weight: f64,
}

// Recover the first two variables of a rotated cone, including the
// equality copies used for conic variables in CBF.
fn items(
    p: &Problem,
    integers: &[usize],
    point: &mut [f64],
) -> Option<(Vec<Item>, Vec<usize>, f64)> {
    if p.sense() != Sense::Minimize || integers.len() != p.cones().len() || integers.len() > 2048 {
        return None;
    }
    let mut alias: Vec<_> = (0..p.num_vars()).collect();
    let mut capacity = None;

    let mut discrete = vec![false; p.num_vars()];

    let mut weights = vec![0.; p.num_vars()];

    let mut fixed = vec![false; p.num_vars()];

    for &j in integers {
        discrete[j] = true;
    }

    for i in 0..p.num_rows() {
        let (cols, vals) = p.constraints().row(i);
        let lo = p.row_bounds().lower()[i];
        let hi = p.row_bounds().upper()[i];

        if lo == hi {
            match (cols, vals) {
                ([j], [v]) if v.abs() == 1. => {
                    point[*j as usize] = hi / v;
                    fixed[*j as usize] = true;
                }
                ([j, k], [a, b]) if hi == 0. && a.abs() == 1. && *a == -*b => {
                    let (j, k) = (*j as usize, *k as usize);
                    let (copy, original) = if p.objective()[j] == 0. {
                        (j, k)
                    } else {
                        (k, j)
                    };

                    if alias[copy] != copy
                        || p.objective()[original] == 0.
                        || p.objective()[copy] != 0.
                    {
                        return None;
                    }
                    alias[copy] = original;
                }
                _ => return None,
            }
        } else if hi.is_finite() {
            if capacity.replace(hi).is_some() || hi <= 0. {
                return None;
            }

            for (&j, &a) in cols.iter().zip(vals) {
                if a < 0. || !discrete[j as usize] {
                    return None;
                }
                weights[j as usize] = a;
            }
        }
    }

    let mut used = vec![false; p.num_vars()];
    let mut items = Vec::new();

    for cone in p.cones() {
        let i = cone.rows().start;

        if cone.offset().len() != 3 || cone.offset()[..2] != [0., 0.] {
            return None;
        }

        let (cols, values) = p.constraints().row(i);
        let (other, signs) = p.constraints().row(i + 1);
        let ([j, k], [a, b]) = (cols, values) else {
            return None;
        };

        if cols != other || *a <= 0. || a != b || signs[0].abs() != *a || signs[0] != -signs[1] {
            return None;
        }

        let (u, v) = (alias[*j as usize], alias[*k as usize]);
        let (x, y) = if discrete[u] { (u, v) } else { (v, u) };

        if !discrete[x] || discrete[y] || used[x] || used[y] {
            return None;
        }
        used[x] = true;
        used[y] = true;
        let z = match p.constraints().row(i + 2) {
            ([], []) => cone.offset()[2],
            ([j], [v])
                if fixed[*j as usize]
                    && alias[*j as usize] == *j as usize
                    && v.abs() == 1.
                    && cone.offset()[2] == 0. =>
            {
                point[*j as usize] * v
            }
            _ => return None,
        };

        let product = (z / a * 0.5).powi(2);
        let linear = p.objective()[x];
        let reciprocal = p.objective()[y] * product;

        if !product.is_normal() || !reciprocal.is_normal() || reciprocal <= 0. || linear <= 0. {
            return None;
        }
        items.push(Item {
            x,
            y,
            linear,
            reciprocal,
            product,
            weight: weights[x],
        });
    }

    if p.objective()
        .iter()
        .enumerate()
        .any(|(j, &c)| c != 0. && !used[j])
    {
        return None;
    }

    Some((items, alias, capacity?))
}

// Round weights to a small integer lattice. Choose the unit *below*
// every weight / tick count, so this can only relax the budget.
fn grid(items: &[Item], capacity: f64) -> Option<(Vec<usize>, usize)> {
    let largest = items.iter().map(|i| i.weight).fold(0., f64::max);

    if largest <= 0. {
        return None;
    }

    for scale in 1..=1024 {
        let units = items.iter().map(|i| i.weight / largest * f64::from(scale));

        if units.clone().any(|x| (x - x.round()).abs() > 1e-5) {
            continue;
        }

        let weights: Vec<_> = units.map(|x| x.round() as usize).collect();
        let unit = items
            .iter()
            .zip(&weights)
            .filter(|(_, w)| **w > 0)
            .map(|(i, &w)| (i.weight / w as f64).next_down())
            .fold(f64::INFINITY, f64::min);

        if unit <= 0. {
            return None;
        }
        let limit = (capacity / unit).next_up() as usize;

        if limit > 65536 || (limit + 1) * items.len() > 2_000_000 {
            return None;
        }

        return Some((weights, limit));
    }
    None
}

pub(super) fn solve(
    p: &Problem,
    integers: &[usize],
    tol: f64,
    stop: impl Fn() -> bool,
) -> Option<(Incumbent, f64)> {
    let mut point = vec![0.; p.num_vars()];
    let (items, alias, capacity) = items(p, integers, &mut point)?;
    let (weights, mut limit) = grid(&items, capacity)?;
    let mut previous = vec![0.; limit + 1];
    let mut choices = Vec::new();
    let mut work = 0;

    for (item, &w) in items.iter().zip(&weights) {
        // Past this point both resource consumption and cost increase.
        let peak = (item.reciprocal / item.linear).sqrt().ceil();

        if peak > 1024. || stop() {
            return None;
        }

        let first = p.var_bounds().lower()[item.x].ceil().max(1.) as usize;
        let last = p.var_bounds().upper()[item.x].floor() as usize;
        let end = (peak as usize + 1).max(first).min(last);

        if first > end || end > u16::MAX as usize {
            return None;
        }
        work += (limit + 1) * (end - first + 1);

        if work > 20_000_000 {
            return None;
        }

        let mut next = vec![f64::INFINITY; limit + 1];

        let mut picks = vec![0_u16; limit + 1];

        for n in first..=end {
            let resource = w * n;

            if resource > limit {
                break;
            }

            let value = item.linear * n as f64 + item.reciprocal / n as f64;
            // Allow for rounding in the product, division and local cost.
            let lower = value * (1. - 16. * f64::EPSILON);

            for b in resource..=limit {
                let score = previous[b - resource] + lower;

                if !score.is_finite() {
                    continue;
                }
                let score = score.next_down();

                if score < next[b] {
                    next[b] = score;
                    picks[b] = n as u16;
                }
            }
        }
        choices.push(picks);
        previous = next;
    }

    let bound = (previous[limit] + p.offset()).next_down();

    if !bound.is_finite() {
        return None;
    }

    for ((item, w), picks) in items.iter().zip(weights).zip(choices).rev() {
        let n = usize::from(picks[limit]);

        if n == 0 {
            return None;
        }
        point[item.x] = n as f64;
        point[item.y] = item.product / n as f64;
        limit -= w * n;
    }
    for (j, original) in alias.into_iter().enumerate() {
        point[j] = point[original];
    }
    let pt = candidate(p, point, integers, tol)?;
    (bound <= pt.objective && pt.objective - bound <= tol * pt.objective.abs().max(1.))
        .then_some((pt, bound))
}
