//! Price contiguous placements with weighted averages of period loads.
//! Search separately for a schedule attaining the rounded lower bound.

use super::{Incumbent, Problem, candidate};
use std::ops::Range;

struct Job {
    weight: i64,
    choices: Vec<(usize, Range<usize>)>,
}

fn read(group: &[usize], loads: &[(Vec<usize>, usize)]) -> Option<Job> {
    let mut weight = None;
    let mut choices = Vec::new();

    for &j in group {
        let start = loads.iter().position(|(row, _)| row[j] > 0)?;
        let end = loads.iter().rposition(|(row, _)| row[j] > 0)? + 1;
        let w = *weight.get_or_insert(loads[start].0[j]);

        if loads[start..end].iter().any(|(row, _)| row[j] != w) {
            return None;
        }
        choices.push((j, start..end));
    }

    Some(Job {
        weight: weight? as i64,
        choices,
    })
}

// For any nonnegative prices, the cheapest placement of each job
// bounds the total priced load from below. Integer prices keep the
// numerator exact, including when a period has a fixed contribution.
fn price(jobs: &[Job], fixed: &[i64], stop: &impl Fn() -> bool) -> i64 {
    let n = fixed.len();
    let mut prices = vec![1.; n];

    let mut prefix = vec![0_i64; n + 1];
    let mut load = fixed.to_vec();
    let mut best = 0;
    let mut average = 0.0_f64;

    for step in 1..=1024 {
        if stop() {
            break;
        }

        let peak = prices.iter().copied().fold(0_f64, f64::max);

        if !peak.is_finite() || peak <= 0. {
            break;
        }

        let mut total = 0;

        for i in 0..n {
            prices[i] /= peak;
            let unit = (prices[i] * 1e6).round() as i64;
            prefix[i + 1] = prefix[i] + unit;
            total += fixed[i] * unit;
        }

        load.copy_from_slice(fixed);

        for job in jobs {
            let cost = |r: &Range<usize>| prefix[r.end] - prefix[r.start];
            let (_, span) = job.choices.iter().min_by_key(|(_, r)| cost(r)).unwrap();
            total += job.weight * cost(span);

            for v in &mut load[span.clone()] {
                *v += job.weight;
            }
        }

        // At most 64 jobs of weight 65535, 256 periods and 10^6 per price.
        best = best.max((total + prefix[n] - 1) / prefix[n]);
        let value = total as f64 / prefix[n] as f64;
        average = average.max(value);
        let norm: f64 = load.iter().map(|&v| (v as f64 - value).powi(2)).sum();

        if norm == 0. {
            break;
        }
        let rate =
            prices.iter().sum::<f64>() * (average - value + average / (step as f64).sqrt()) / norm;

        for (price, &v) in prices.iter_mut().zip(&load) {
            *price = (*price + rate * (v as f64 - value)).max(0.);
        }
    }

    best
}

// Alternate earliest and latest starts. Promote the job that could not
// fit, then restart in a fresh order after a bounded number of repairs.
fn schedule(
    jobs: &[Job],
    fixed: &[i64],
    lower: i64,
    x: &mut [f64],
    stop: impl Fn() -> bool,
) -> i64 {
    let mut next = super::super::random_index(42);

    let mut best = i64::MAX;
    let mut load = fixed.to_vec();
    let mut order: Vec<_> = (0..jobs.len()).collect();

    let mut selected = vec![0; jobs.len()];

    for step in 0..16_384 {
        if stop() {
            break;
        }

        let target = if best <= lower + 1 {
            lower
        } else {
            (lower + 1 + (step / 64) % 6).min(best - 1)
        };

        load.copy_from_slice(fixed);

        if step % 64 == 0 {
            for i in 1..jobs.len() {
                order.swap(i, next(i + 1));
            }
        }

        let mut count = 0;

        for &i in &order {
            let job = &jobs[i];
            let rev = next(2) == 0;
            let idx = |k| if rev { job.choices.len() - 1 - k } else { k };
            let Some(k) = (0..job.choices.len()).map(idx).find(|&k| {
                load[job.choices[k].1.clone()]
                    .iter()
                    .all(|&v| v + job.weight <= target)
            }) else {
                break;
            };
            selected[i] = k;

            for v in &mut load[job.choices[k].1.clone()] {
                *v += job.weight;
            }

            count += 1;
        }

        if count < jobs.len() {
            order[next(count + 1)..=count].rotate_right(1);
        } else {
            let peak = *load.iter().max().unwrap();

            if peak < best {
                best = peak;
                x.fill(0.);

                for (job, &k) in jobs.iter().zip(&selected) {
                    x[job.choices[k].0] = 1.;
                }

                if best == lower {
                    break;
                }
            }
        }
    }

    best
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    h: usize,
    groups: &[Vec<usize>],
    loads: &[(Vec<usize>, usize)],
    stop: impl Fn() -> bool,
) -> Option<(f64, Option<Incumbent>)> {
    let mut jobs = groups
        .iter()
        .map(|g| read(g, loads))
        .collect::<Option<Vec<_>>>()?;
    jobs.sort_by_key(|job| std::cmp::Reverse(job.weight));
    let fixed: Vec<_> = loads.iter().map(|&(_, v)| v as i64).collect();
    let lower = price(&jobs, &fixed, &stop);

    let mut x = vec![0.; p.num_vars()];
    let peak = schedule(&jobs, &fixed, lower, &mut x, stop);
    let point = if peak == i64::MAX {
        None
    } else {
        x[h] = peak as f64;
        candidate(p, x, ids, 0.)
    };
    Some((lower as f64, point))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn weighted_prices_respect_all_overlapping_schedules() {
        let jobs = [
            Job {
                weight: 5,
                choices: vec![(0, 0..2), (1, 2..4)],
            },
            Job {
                weight: 3,
                choices: vec![(2, 0..3), (3, 1..4)],
            },
        ];

        for i in 0..12 {
            let fixed = [i % 3, i / 3, 1, 2];
            let bound = price(&jobs, &fixed, &|| false);

            for (_, a) in &jobs[0].choices {
                for (_, b) in &jobs[1].choices {
                    let peak = (0..4)
                        .map(|t| {
                            fixed[t] + 5 * i64::from(a.contains(&t)) + 3 * i64::from(b.contains(&t))
                        })
                        .max()
                        .unwrap();
                    assert!(bound <= peak);
                }
            }
        }
    }

    #[test]
    fn schedule_beyond_one_mask_with_fixed_demand() {
        let entries = [(0, 0, 1.), (0, 1, 1.)]
            .into_iter()
            .chain((1..=66).flat_map(|i| [(i, usize::from(i > 33), 4.), (i, 2, -1.)]));

        let mut lo = vec![f64::NEG_INFINITY; 67];
        lo[0] = 1.;
        let mut hi = vec![-1.; 67];
        hi[0] = 1.;
        let p = Problem::minimize(
            vec![0., 0., 1.],
            Csr::from_triplets(67, 3, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        let (bound, point) = super::super::evaluate(&p, &[0, 1], || false).unwrap();
        assert_eq!(bound, 3.);
        assert_eq!(point.unwrap().objective, 5.);
    }
}
