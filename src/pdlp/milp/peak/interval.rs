//! Price contiguous placements with weighted averages of period loads.
//! Search separately for a schedule attaining the rounded lower bound.

mod pack;
mod sweep;

use super::{Incumbent, Problem, candidate};
use std::ops::Range;

struct Job {
    weight: i64,
    choices: Vec<(usize, Range<usize>)>,
}

impl Job {
    fn duration(&self) -> usize {
        self.choices.iter().map(|(_, r)| r.len()).max().unwrap()
    }
}

fn read(group: &[usize], loads: &[(Vec<u16>, usize)]) -> Option<Job> {
    let mut weight = None;
    let mut choices = Vec::with_capacity(group.len());

    for &j in group {
        let start = loads.iter().position(|(row, _)| row[j] > 0)?;
        let end = loads.iter().rposition(|(row, _)| row[j] > 0)? + 1;
        let w = *weight.get_or_insert(loads[start].0[j]);

        if loads[start..end].iter().any(|(row, _)| row[j] != w) {
            return None;
        }
        choices.push((j, start..end));
    }

    choices.sort_unstable_by_key(|(_, r)| (r.start, r.end));

    Some(Job {
        weight: i64::from(weight?),
        choices,
    })
}

// Charge each job its longest duration, even when some placements
// cross fewer periods. The prefix differences are nonnegative period
// prices. A longest path through the placements guarantees each span
// costs at least its charge, with the smallest possible total price.
fn overlap(jobs: &[Job], fixed: &[i64], stop: &impl Fn() -> bool) -> i64 {
    let n = fixed.len();
    // One forward list per period. The disjoint assignment
    // groups contain at most 4096 columns across 256 periods.
    let mut head = [0u16; 256];
    let mut edges = Vec::with_capacity(jobs.iter().map(|j| j.choices.len()).sum());
    let mut lengths = [0; 64];

    for (job, d) in jobs.iter().zip(&mut lengths) {
        *d = job.duration();

        for (_, r) in &job.choices {
            edges.push((r.end as u16, *d as u16, head[r.start]));
            head[r.start] = edges.len() as u16;
        }
    }

    let mut prefix = [0; 257];

    for (i, &first) in head[..n].iter().enumerate() {
        prefix[i + 1] = prefix[i + 1].max(prefix[i]);
        let mut start = first;

        while start != 0 {
            let (end, length, next) = edges[usize::from(start) - 1];
            let dest = usize::from(end);
            prefix[dest] = prefix[dest].max(prefix[i] + usize::from(length));
            start = next;
        }
    }

    // Score each active job in whole units. Somewhere the score must
    // reach the rounded average. Find the lightest subset reaching it.
    let max = jobs.iter().map(|j| j.weight).max().unwrap();
    let mut best = max;
    let mut last = 0;

    let mut load = Vec::with_capacity(jobs.len() + 1);

    for k in 1..=16 {
        let unit = max / k;

        if unit == 0 || stop() {
            break;
        }
        if unit == last {
            continue;
        }
        last = unit;
        let score = |j: &Job| (j.weight / unit) as usize;
        let total: usize = jobs.iter().zip(&lengths).map(|(j, &d)| score(j) * d).sum();
        let need = total.div_ceil(prefix[n]);

        // At most 64 jobs with scores below 32.
        load.clear();
        load.resize(need + 1, i64::MAX);
        load[0] = 0;

        for job in jobs {
            let v = score(job);

            for t in (1..=need).rev() {
                load[t] = load[t].min(load[t.saturating_sub(v)].saturating_add(job.weight));
            }
        }
        best = best.max(load[need]);
    }

    // Uneven fixed loads also contribute to the same weighted
    // average. Use the actual demand alongside the rounded scores.
    let area: i64 = jobs
        .iter()
        .zip(&lengths)
        .map(|(j, &d)| j.weight * d as i64)
        .sum();

    let used: i64 = fixed
        .iter()
        .zip(prefix.windows(2))
        .map(|(&w, p)| w * (p[1] - p[0]) as i64)
        .sum();

    let sum = prefix[n] as i64;
    let average = (area + used + sum - 1) / sum;
    (best + fixed.iter().min().unwrap())
        .max(average)
        .max(*fixed.iter().max().unwrap())
}

// For any nonnegative prices, the cheapest placement of each job
// bounds the total priced load from below. Integer prices keep the
// numerator exact, including when a period has a fixed contribution.
fn price(jobs: &[Job], fixed: &[i64], mut best: i64, stop: &impl Fn() -> bool) -> i64 {
    let n = fixed.len();
    let mut prices = vec![1.; n];

    let mut prefix = vec![0_i64; n + 1];
    let mut load = fixed.to_vec();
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

// Give priority to placements that consume more total capacity.
// Frequent resets limit how far repairs move jobs from this order.
fn priority(jobs: &[Job]) -> [usize; 64] {
    let mut area = [0; 64];

    for (size, job) in area.iter_mut().zip(jobs) {
        *size = job.weight * job.duration() as i64;
    }

    let mut order = std::array::from_fn(|i| i);
    order[..jobs.len()].sort_unstable_by_key(|&i| std::cmp::Reverse(area[i]));

    order
}

// Alternate earliest and latest starts. Promote the job that could not
// fit, then restart in a fresh order after a bounded number of repairs.
fn schedule(
    jobs: &[Job],
    fixed: &[i64],
    lower: i64,
    guide: Option<&[usize]>,
    x: &mut [f64],
    stop: impl Fn() -> bool,
) -> i64 {
    let mut next = super::super::random_index(42);

    let mut best = i64::MAX;
    let mut period = [0; 256];
    let load = &mut period[..fixed.len()];
    let mut indices = std::array::from_fn::<_, 64, _>(|i| i);
    let order = &mut indices[..jobs.len()];
    let mut selected = [0; 64];
    let attempts = if guide.is_some() {
        super::TRIES / 8
    } else {
        super::TRIES
    };

    for step in 0..attempts as i64 {
        if stop() {
            break;
        }

        let target = if guide.is_some() || best <= lower + 1 {
            lower
        } else {
            (lower + 1 + (step / 64) % 6).min(best - 1)
        };

        load.copy_from_slice(fixed);

        if let Some(base) = guide {
            if step % 8 == 0 {
                order.copy_from_slice(base);
            }
        } else if step % 64 == 0 {
            for i in 1..jobs.len() {
                order.swap(i, next(i + 1));
            }
        }

        let mut count = 0;

        for &i in order.iter() {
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

// From a valid endpoint, the other rows can only lose columns
// active at that endpoint. Their intersections with it must nest.
// Sorting by intersection size exposes a violation in adjacent rows.
fn endpoint<'a>(row: impl Fn(usize) -> &'a [u64], start: usize, rest: &[usize]) -> bool {
    let a = row(start);
    let mut ranked = [(0u16, 0u16); 256];

    for (&i, r) in rest.iter().zip(&mut ranked) {
        let size = a
            .iter()
            .zip(row(i))
            .map(|(x, y)| (x & y).count_ones() as u16)
            .sum();
        *r = (size, i as u16);
    }
    let ranks = &mut ranked[..rest.len()];
    ranks.sort_unstable();

    ranks.windows(2).all(|p| {
        let b = row(usize::from(p[0].1));
        let c = row(usize::from(p[1].1));
        a.iter().zip(b).zip(c).all(|((&x, &y), &z)| x & y & !z == 0)
    })
}

// A column that has appeared and is still present in the suffix
// must occur in the next period. Prefer sparse rows, breaking ties
// with the endpoint test. Always check the full intervals afterwards.
fn reorder(loads: &mut [(Vec<u16>, usize)], stop: &impl Fn() -> bool) -> Option<()> {
    let n = loads.len();
    let width = loads[0].0.len().div_ceil(64);
    let mut support = vec![0u64; n * width];
    let mut sizes = [0u32; 256];

    for (((row, _), bits), size) in loads
        .iter()
        .zip(support.chunks_exact_mut(width))
        .zip(&mut sizes)
    {
        for (src, word) in row.chunks(64).zip(bits) {
            *word = src.iter().fold(0, |mask, &w| mask << 1 | u64::from(w > 0));
            *size += word.count_ones();
        }
    }

    let row = |i: usize| &support[i * width..(i + 1) * width];
    let mut order = std::array::from_fn::<_, 256, _>(|i| i);
    let mut need = [0u64; 64];
    let mut eligible = [0usize; 256];

    for i in 0..n {
        if stop() {
            return None;
        }

        if i > 0 {
            need[..width].fill(0);

            for &j in &order[i..n] {
                for (u, &r) in need.iter_mut().zip(row(j)) {
                    *u |= r;
                }
            }

            for (u, &r) in need.iter_mut().zip(row(order[i - 1])) {
                *u &= r;
            }
        }

        let mut count = 0;

        for (j, &k) in order.iter().enumerate().take(n).skip(i) {
            if row(k).iter().zip(&need).all(|(&x, &r)| r & !x == 0) {
                eligible[count] = j;
                count += 1;
            }
        }

        let candidates = &mut eligible[..count];
        candidates.sort_unstable_by_key(|&j| (sizes[order[j]], j));
        let next = candidates
            .iter()
            .copied()
            .find(|&j| count == 1 || endpoint(row, order[j], &order[i..n]))?;
        order.swap(i, next);
        loads.swap(i, next);
    }
    Some(())
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    h: usize,
    groups: &[Vec<usize>],
    loads: &mut [(Vec<u16>, usize)],
    stop: impl Fn() -> bool,
) -> Option<(f64, Option<Incumbent>)> {
    // Give the placement search the same sparse end first when rows
    // are already consecutive but presented in the opposite direction.
    let width = |i: usize| loads[i].0.iter().filter(|&&w| w > 0).count();

    if width(0) > width(loads.len() - 1) {
        loads.reverse();
    }

    let parse = |rows: &[(Vec<u16>, usize)]| {
        groups
            .iter()
            .map(|g| read(g, rows))
            .collect::<Option<Vec<_>>>()
    };
    let mut jobs = parse(loads).or_else(|| {
        reorder(loads, &stop)?;
        parse(loads)
    })?;
    jobs.sort_by_key(|job| (std::cmp::Reverse(job.weight), job.choices.len()));
    let fixed: Vec<_> = loads.iter().map(|&(_, v)| v as i64).collect();
    // Meeting the overlap bound also settles every weighted
    // average. Price further only after the guided search misses.
    let mut lower = overlap(&jobs, &fixed, &stop);

    let mut x = vec![0.; p.num_vars()];
    let mut peak = if pack::place(&jobs, &fixed, lower, &mut x, &stop) {
        lower
    } else {
        let order = priority(&jobs);
        schedule(
            &jobs,
            &fixed,
            lower,
            Some(&order[..jobs.len()]),
            &mut x,
            &stop,
        )
    };

    if peak > lower && !stop() && sweep::fill(&jobs, &fixed, lower, &mut x, &stop) {
        peak = lower;
    }
    if peak > lower && !stop() {
        lower = price(&jobs, &fixed, lower, &stop);
        peak = schedule(&jobs, &fixed, lower, None, &mut x, &stop);
    }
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
    fn overlap_uses_all_placements_at_the_storage_limits() {
        let jobs: Vec<_> = (0..64)
            .map(|k| Job {
                weight: 65535,
                choices: (0..64).rev().map(|j| (k * 64 + j, j..256)).collect(),
            })
            .collect();

        assert_eq!(overlap(&jobs, &[1; 256], &|| false), 64 * 65535 + 1);
    }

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
            let bound = price(&jobs, &fixed, overlap(&jobs, &fixed, &|| false), &|| false);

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
    fn two_jobs_must_share_an_interval_even_when_one_is_shorter() {
        let jobs = [4, 4, 5].map(|weight| Job {
            weight,
            choices: vec![(0, 0..1), (1, 1..3)],
        });

        // Fractional placements balance the two disjoint slots at 6.5.
        // Every integral plan places at least two jobs on the same slot.
        for base in [0, 8] {
            let fixed = [base; 3];
            let lower = overlap(&jobs, &fixed, &|| false);
            assert_eq!(price(&jobs, &fixed, lower, &|| false), base + 8);
        }
    }

    #[test]
    fn overlap_bounds_hold_for_each_integral_schedule() {
        let mut next = super::super::super::random_index(196501);

        for trial in 0..1024 {
            let periods = 3 + next(9);
            let scale = [1, 17, 2114][trial % 3];
            let fixed: Vec<_> = (0..periods).map(|_| next(16) as i64 * scale).collect();
            let jobs: Vec<_> = (0..5)
                .map(|_| Job {
                    weight: (1 + next(31)) as i64 * scale,
                    choices: (0..2)
                        .map(|j| {
                            let s = next(periods);
                            (j, s..s + 1 + next(periods - s))
                        })
                        .collect(),
                })
                .collect();

            let bound = overlap(&jobs, &fixed, &|| false);

            for mask in 0_usize..32 {
                let mut load = fixed.clone();

                for (i, j) in jobs.iter().enumerate() {
                    let span = &j.choices[(mask >> i) & 1].1;

                    for v in &mut load[span.clone()] {
                        *v += j.weight;
                    }
                }
                assert!(bound <= *load.iter().max().unwrap(), "trial {trial}");
            }
        }
    }

    #[test]
    fn an_interior_row_can_tie_an_endpoint_for_the_smallest_support() {
        // The middle row shares column 0 with one neighbor and column
        // 4 with the other. Neither intersection contains the other.
        let mut rows = vec![
            (vec![1, 0, 1, 0, 1, 0], 0),
            (vec![1, 0, 1, 0, 0, 1], 1),
            (vec![1, 0, 0, 0, 1, 0], 2),
            (vec![0, 0, 0, 1, 1, 0], 3),
            (vec![0, 1, 1, 0, 0, 0], 4),
        ];

        for (row, _) in &mut rows {
            // Also cover a partial last word in the support.
            row.resize(128, 0);
            row.swap(0, 124);
            row.push(1);
        }

        reorder(&mut rows, &|| false).unwrap();
        assert_ne!(rows[0].1, 2);

        for j in [124, 1, 2, 3, 4, 5, 128] {
            assert!(read(&[j], &rows).is_some());
        }
    }

    #[test]
    fn reorder_retries_the_interval_check_and_keeps_fixed_loads_attached() {
        let mut rows = vec![
            (vec![0, 3, 0], 4),
            (vec![2, 0, 0], 1),
            (vec![0, 3, 4], 3),
            (vec![2, 0, 4], 2),
        ];
        assert!(read(&[0], &rows).is_none());
        let mut original = rows.clone();
        let cancelled = || true;
        assert!(reorder(&mut rows, &cancelled).is_none());
        assert_eq!(rows, original);
        reorder(&mut rows, &|| false).unwrap();

        for j in 0..3 {
            assert!(read(&[j], &rows).is_some());
        }

        original.sort();
        rows.sort();
        assert_eq!(rows, original);

        let mut impossible = vec![(vec![0, 2, 3], 0), (vec![1, 0, 3], 0), (vec![1, 2, 0], 0)];
        assert!(reorder(&mut impossible, &|| false).is_none());
        assert!((0..3).any(|j| read(&[j], &impossible).is_none()));
    }

    #[test]
    fn small_search_can_prove_the_peak_when_loads_change_inside_a_slot() {
        let entries = [
            (0, 0, 1.),
            (0, 1, 1.),
            (1, 2, 1.),
            (1, 3, 1.),
            (2, 0, 2.),
            (2, 3, 3.),
            (3, 1, 4.),
            (3, 2, 5.),
        ]
        .into_iter()
        .chain((2..68).map(|i| (i, 4, -1.)))
        .chain((4..68).flat_map(|i| (0..4).map(move |j| (i, j, 1.))));

        let mut lower = vec![f64::NEG_INFINITY; 68];
        let mut upper = vec![0.; 68];
        lower[..2].fill(1.);
        upper[..2].fill(1.);
        upper[2] = -1.;
        let problem = Problem::minimize(
            vec![0., 0., 0., 0., 1.],
            Csr::from_triplets(68, 5, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::nonnegative(5),
        )
        .unwrap();
        let (bound, point) = super::super::evaluate(&problem, &[0, 1, 2, 3], || false).unwrap();
        assert_eq!(bound, 4.);
        assert_eq!(point.unwrap().x, [0., 1., 0., 1., 4.]);
    }

    #[test]
    fn fixed_loads_contribute_at_their_actual_period_prices() {
        let jobs = [Job {
            weight: 5,
            choices: vec![(0, 0..2), (1, 2..4)],
        }];

        let fixed = [0, 5, 0, 5];
        // Each two-period span must pay two price units. The last
        // period of each span carries both, so 30/4 rounds up to 8.
        assert_eq!(overlap(&jobs, &fixed, &|| false), 8);
        let fixed = [3, 3, 7, 7];
        assert_eq!(overlap(&jobs, &fixed, &|| false), 8);
        let fixed = [11, 0, 0, 0];
        assert_eq!(overlap(&jobs, &fixed, &|| false), 11);
    }

    #[test]
    fn guided_placements_keep_heavy_long_jobs_first_and_respect_stops() {
        let jobs = [
            Job {
                weight: 6,
                choices: vec![(0, 0..1), (1, 1..2)],
            },
            Job {
                weight: 4,
                choices: vec![(2, 0..2), (3, 2..4)],
            },
        ];
        let order = priority(&jobs);
        let guide = Some(&order[..2]);
        assert_eq!(&order[..2], &[1, 0]);
        let mut x = [0.; 4];
        assert_eq!(
            schedule(&jobs, &[0; 4], 6, guide, &mut x, || true),
            i64::MAX
        );
        assert_eq!(x, [0.; 4]);
        assert_eq!(schedule(&jobs, &[0; 4], 6, guide, &mut x, || false), 6);
        assert_eq!(x[0] + x[1], 1.);
        assert_eq!(&x[2..], &[0., 1.]);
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
        assert_eq!(bound, 5.);
        assert_eq!(point.unwrap().objective, 5.);
    }
}
