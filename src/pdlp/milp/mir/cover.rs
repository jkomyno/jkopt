//! Lift binary covers of a knapsack relaxation. Prices guide the order
//! only. Round capacity up and all weight lower bounds down.

use super::super::odd_cycle;
use super::super::rounding::{product, sum};
use super::{Cut, Problem};

struct Item {
    column: u32,
    weight: f64,
    complemented: bool,
    value: f64,
    coefficient: usize,
}

pub(super) fn candidates(
    p: &Problem,
    integer: &[bool],
    x: &[f64],
    rows: usize,
    stop: &dyn Fn() -> bool,
) -> Vec<Cut> {
    let mut result = Vec::new();
    let mut edges = Vec::new();
    let bounds = p.row_bounds();
    let mut items = Vec::new();

    for i in 0..rows {
        if i % 32 == 0 && stop() {
            break;
        }
        let (js, vs) = p.constraints().row(i);

        // Bound the quadratic lifting work and skip integral projections.
        if !(2..=256).contains(&js.len())
            || !js.iter().any(|&j| {
                let j = j as usize;
                integer[j] && x[j] > 1e-6 && x[j] < 1. - 1e-6
            })
        {
            continue;
        }
        for (sign, mut capacity) in [(1., bounds.upper()[i]), (-1., -bounds.lower()[i])] {
            if !capacity.is_finite() {
                continue;
            }

            items.clear();

            for (&j, &v) in js.iter().zip(vs) {
                let k = j as usize;
                let (lo, hi) = (p.var_bounds().lower()[k], p.var_bounds().upper()[k]);
                let a = sign * v;
                // Relax nonbinary terms at their cheapest endpoints and
                // rewrite negative binary terms as |a| (1-x) - |a|.
                let minimum = product(a, if a < 0. { hi } else { lo }).0;
                capacity = sum(capacity, -minimum).1;

                if integer[k] && lo == 0. && hi == 1. && a != 0. {
                    items.push(Item {
                        column: j,
                        weight: a.abs(),
                        complemented: a < 0.,
                        value: if a < 0. { 1. - x[k] } else { x[k] },
                        coefficient: 0,
                    });
                }
            }
            if !capacity.is_finite() || capacity < 0. || items.len() < 2 {
                continue;
            }

            if let Some(cut) = lift(&mut items, capacity) {
                result.push(cut);

                if result.len() >= super::ROUND || stop() {
                    return result;
                }
            } else if result.is_empty() && edges.len() < odd_cycle::MAX_EDGES {
                conflicts(&mut items, capacity, x.len(), &mut edges);
            }
        }
    }

    if result.is_empty() {
        return odd_cycle::separate(x, &edges, stop);
    }

    result
}

fn conflicts(items: &mut Vec<Item>, capacity: f64, n: usize, edges: &mut Vec<(usize, usize)>) {
    items.retain(|i| i.value > 1e-6 && i.value < 1. - 1e-6);
    items.sort_unstable_by(|a, b| b.weight.total_cmp(&a.weight));
    let vertex = |i: &Item| i.column as usize + usize::from(i.complemented) * n;

    for (k, a) in items.iter().enumerate() {
        for b in items[..k]
            .iter()
            .take_while(|b| sum(a.weight, b.weight).0 > capacity)
        {
            edges.push((vertex(a), vertex(b)));

            if edges.len() == odd_cycle::MAX_EDGES {
                return;
            }
        }
    }
}

fn lift(items: &mut [Item], capacity: f64) -> Option<Cut> {
    // Seek a cover with low total fractional loss. Remove redundant
    // members before lifting the remaining columns.
    let loss = |i: &Item| (1. - i.value).max(0.) / i.weight;
    items.sort_unstable_by(|a, b| {
        loss(a)
            .total_cmp(&loss(b))
            .then_with(|| b.weight.total_cmp(&a.weight))
    });
    let mut weight = 0.;
    let end = items.iter().position(|i| {
        weight = sum(weight, i.weight).0;
        weight > capacity
    })? + 1;

    if !weight.is_finite() {
        return None;
    }
    for i in items[..end].iter_mut().rev() {
        let reduced = sum(weight, -i.weight).0;

        if reduced > capacity {
            weight = reduced;
        } else {
            i.coefficient = 1;
        }
    }

    let mut cover: Vec<_> = items
        .iter()
        .filter(|i| i.coefficient == 1)
        .map(|i| i.weight)
        .collect();
    let rhs = cover.len().checked_sub(1)?;
    cover.sort_unstable_by(f64::total_cmp);
    // minimum[k] bounds below the weight needed for score k. A new
    // literal can add at most rhs minus the highest score that could
    // still fit beside it. Update backwards to use it at most once.
    let mut minimum = vec![0.; rhs + 1];

    for k in 1..=rhs {
        minimum[k] = sum(minimum[k - 1], cover[k - 1]).0;
    }

    for item in items.iter_mut().filter(|i| i.coefficient == 0) {
        let Some(top) = (0..=rhs)
            .rev()
            .find(|&k| sum(minimum[k], item.weight).0 <= capacity)
        else {
            continue;
        };
        let lift = rhs - top;

        if lift == 0 {
            continue;
        }
        item.coefficient = lift;

        for k in (0..=top).rev() {
            minimum[k + lift] = minimum[k + lift].min(sum(minimum[k], item.weight).0);
        }
    }

    let activity: f64 = items.iter().map(|i| i.value * i.coefficient as f64).sum();

    if activity <= rhs as f64 + 1e-5 {
        return None;
    }
    let mut bound = rhs as f64;
    items.sort_unstable_by_key(|i| i.column);
    let row = items
        .iter()
        .filter(|i| i.coefficient > 0)
        .map(|i| {
            let c = i.coefficient as f64;

            if i.complemented {
                bound -= c;
            }
            (i.column, if i.complemented { -c } else { c })
        })
        .unzip();

    Some((row, bound))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn lifts_a_heavy_literal_twice_after_relaxing_a_continuous_column() {
        // At t=1 this is 4x + 4y + 4(1-z) + 7w <= 10.
        let p = Problem::maximize(
            vec![1.; 5],
            Csr::from_triplets(
                1,
                5,
                [4., 4., -4., 7., -2.]
                    .into_iter()
                    .enumerate()
                    .map(|(j, a)| (0, j, a)),
            )
            .unwrap(),
            Bounds::at_most(vec![4.]).unwrap(),
            Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
        )
        .unwrap();

        let cuts = candidates(
            &p,
            &[true, true, true, true, false],
            &[1., 1., 0.5, 0., 1.],
            1,
            &|| false,
        );
        assert_eq!(cuts, vec![((vec![0, 1, 2, 3], vec![1., 1., -1., 2.]), 1.)]);
    }

    #[test]
    fn signed_cycles_preserve_every_feasible_assignment() {
        for n in 3..=7 {
            for signs in 0..1usize << n {
                let negative = |j: usize| (signs >> j) & 1 == 1;
                let mut entries = Vec::new();

                let mut upper = vec![1.; n];

                for (i, rhs) in upper.iter_mut().enumerate() {
                    for j in [i, (i + 1) % n] {
                        if negative(j) {
                            *rhs -= 1.;
                        }
                        entries.push((i, j, if negative(j) { -1. } else { 1. }));
                    }
                }

                let p = Problem::maximize(
                    vec![1.; n],
                    Csr::from_triplets(n, n, entries).unwrap(),
                    Bounds::at_most(upper).unwrap(),
                    Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
                )
                .unwrap();
                let cuts = candidates(&p, &vec![true; n], &vec![0.5; n], n, &|| false);
                assert_eq!(cuts.len(), n % 2);

                for ((js, vs), rhs) in cuts {
                    assert!(vs.iter().sum::<f64>() * 0.5 > rhs);

                    for mask in 0..1usize << n {
                        let chosen = mask ^ signs;

                        if (0..n).any(|j| chosen >> j & chosen >> ((j + 1) % n) & 1 != 0) {
                            continue;
                        }

                        let activity: f64 = js
                            .iter()
                            .zip(&vs)
                            .filter(|(j, _)| mask >> **j & 1 != 0)
                            .map(|(_, a)| a)
                            .sum();
                        assert!(activity <= rhs, "n={n}, signs={signs}, mask={mask}");
                    }
                }
            }
        }
    }

    #[test]
    fn lifted_rows_preserve_every_feasible_binary_assignment() {
        let mut state = 1234567_u64;
        let mut draw = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };

        let mut count = 0;

        for _ in 0..512 {
            let weights: Vec<_> = (0..9).map(|_| 1 + draw() % 40).collect();
            let cap = 10 + draw() % 100;
            let mut items: Vec<_> = weights
                .iter()
                .enumerate()
                .map(|(j, &w)| Item {
                    column: j as u32,
                    weight: w as f64,
                    complemented: draw() % 2 == 0,
                    value: (draw() % 101) as f64 / 100.,
                    coefficient: 0,
                })
                .collect();
            // The truth of a cut must not depend on the trial point.
            let Some(((js, vs), rhs)) = lift(&mut items, cap as f64) else {
                continue;
            };

            count += 1;

            for mask in 0u32..512 {
                let selected = |j: u32| mask & (1 << j) != 0;
                let weight: usize = items
                    .iter()
                    .filter(|i| selected(i.column) != i.complemented)
                    .map(|i| weights[i.column as usize])
                    .sum();

                if weight <= cap {
                    let value: f64 = js
                        .iter()
                        .zip(&vs)
                        .filter(|(j, _)| selected(**j))
                        .map(|(_, a)| a)
                        .sum();
                    assert!(value <= rhs);
                }
            }
        }
        assert!(count > 100);
    }
}
