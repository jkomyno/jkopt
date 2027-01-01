use super::super::Job;
use super::*;

fn exact(jobs: &[Task], free: Times, count: usize) -> i64 {
    let Some((j, rest)) = jobs.split_first() else {
        return 0;
    };
    (0..count)
        .map(|k| {
            let mut next = free;
            next[k] += j.duration;
            j.weight * i64::from(free[k]) + exact(rest, next, count)
        })
        .min()
        .unwrap()
}

fn generated(seed: usize, n: usize) -> Floor {
    let mut draw = crate::pdlp::milp::random_index(827213 + seed as u64);
    let count = 2 + seed % 3;
    let size = match count {
        2 => [40, 20],
        3 => [90, 20],
        _ => [40, 40],
    };

    let jobs = (0..n)
        .map(|i| {
            let duration = (1 + draw(2048)) as u16;
            let weight = match seed / 3 % 5 {
                0 => i64::from(duration),
                1 => 1,
                2 => (i64::from(duration) * 400 + i as i64).min(1_000_000),
                3 => 1 + draw(1_000_000) as i64,
                _ => [1, 999_999, 7, 1_000_000][i % 4],
            };
            Job {
                size: [
                    if count == 3 {
                        23 + draw(8) as u8
                    } else {
                        14 + draw(7) as u8
                    },
                    if count == 4 {
                        14 + draw(7) as u8
                    } else {
                        11 + draw(10) as u8
                    },
                ],
                duration,
                weight,
            }
        })
        .collect();

    Floor { size, jobs }
}

#[test]
fn lower_bounds_underestimate_every_branch_on_partial_assignments() {
    for seed in 0..96 {
        let floor = generated(seed, 6 + seed % 2);
        let count = Grid::build(&floor).unwrap().count;
        let mut list = by_rate(&floor);
        prepare(&mut list[..floor.jobs.len()]);
        let jobs = &list[..floor.jobs.len()];
        let mut prices = Prices::default();
        prices.prepare(jobs, count, if seed % 2 == 0 { 4096 } else { 256 });

        let mut free = [0; LANES];
        let balance = Balance::new(jobs, count);

        for (i, &j) in jobs.iter().enumerate() {
            let optimum = exact(&jobs[i..], free, count);
            assert!(delay_bound(&jobs[i..], &free[..count]) <= optimum);

            if i + 1 < jobs.len() {
                let mut lower = [0; LANES];
                prices.branch(i, j, &free[..count], &mut lower);

                for k in 0..count {
                    let mut next = free;
                    next[k] += j.duration;
                    let best = i64::from(free[k]) * j.weight + exact(&jobs[i + 1..], next, count);
                    assert!(lower[k] <= best, "{seed} step {i} lane {k}");
                }
            }

            if seed / 3 % 5 == 0 {
                assert!(balance.as_ref().unwrap().bound(i, &free[..count]) <= optimum);
            }
            let k = (seed + i * i) % count;
            free[k] += j.duration;
            free[..count].sort_unstable();
        }
    }
}

fn partition(jobs: &[Job], count: usize) -> i64 {
    fn extend(jobs: &[Job], count: usize, assigned: &mut [usize; N], i: usize) -> i64 {
        let Some(a) = jobs.get(i) else {
            return 0;
        };

        let mut best = i64::MAX;

        for k in 0..count {
            let mut add = 0;

            for (j, b) in jobs[..i].iter().enumerate() {
                if assigned[j] == k {
                    add += (i64::from(a.duration) * b.weight).min(i64::from(b.duration) * a.weight);
                }
            }
            assigned[i] = k;
            best = best.min(add + extend(jobs, count, assigned, i + 1));
        }
        best
    }

    extend(jobs, count, &mut [0; N], 0)
}

#[test]
fn different_dimensions_and_rates_match_unordered_partitions() {
    for seed in 0..48 {
        let floor = generated(seed, 5 + seed % 4);
        let answer = solve(&floor, &|| false).unwrap();
        let best = partition(&floor.jobs, 2 + seed % 3);
        assert_eq!(answer.0.delay, best, "seed {seed}");
    }

    let mut mixed = generated(2, 8);
    assert!(solve(&mixed, &|| true).is_none());
    mixed.jobs[0].size[0] = 13;
    assert!(solve(&mixed, &|| false).is_none());
}

#[test]
fn even_durations_reject_odd_targets() {
    let floor = Floor {
        size: [5, 5],
        jobs: vec![
            Job {
                size: [2, 2],
                duration: 2,
                weight: 2
            };
            22
        ],
    };
    let list = by_rate(&floor);
    let bounds = Balance::new(&list[..22], 4).unwrap();
    // Four loads of 11 would give a delay of 198. Splitting the work
    // into two tens and two twelves is the best even alternative.
    assert_eq!(bounds.bound(0, &[0; 4]), 200);
    assert_eq!(solve(&floor, &|| false).unwrap().0.delay, 200);
}

fn many(seed: usize, n: usize) -> Floor {
    let mut draw = crate::pdlp::milp::random_index(4718012 + seed as u64);
    let mut floor = generated(seed, n);
    let m = seed / 3 % 13;

    for (i, j) in floor.jobs.iter_mut().enumerate() {
        let d = match m {
            0..=2 => 100 + draw(10),
            3..=5 => [10, 184, 199, 199][draw(4)],
            6 | 7 => 1 + draw(4),
            8 | 9 => {
                if i == 0 {
                    2048
                } else {
                    1987 + draw(62)
                }
            }
            10 => [1, 2048, 2000, 234, 44, 55, 302][draw(7)],
            11 => {
                if i % 3 == 0 {
                    9
                } else {
                    500 + draw(35)
                }
            }
            _ => 1 + draw(2048),
        } as i64;
        j.duration = d as u16;
        j.weight = match m {
            0 | 1 => d * 2 + if m == 0 { -7 } else { 5 },
            2 | 3 | 9 => d * 300 + draw(3) as i64 - 1,
            4 => d * 17 + draw(7) as i64,
            5 => d - 2,
            6 => 1 + draw(4) as i64,
            7 => d * 1000,
            8 => d * 470,
            10 => d * 400 + if i == n - 1 { -3 } else { 0 },
            11 => d * 2 + draw(7) as i64,
            _ => d * 351 + if i % 2 == 0 { 12 } else { -3 },
        };
    }
    floor
}

#[test]
fn perturbed_and_repeated_jobs_match_pairwise_partitions() {
    for seed in 0..78 {
        let floor = many(seed, 6 + (seed / 3) % 3);
        let q = 2 + seed % 3;
        let best = partition(&floor.jobs, q);
        let (plan, layout) = solve(&floor, &|| false).unwrap();
        assert_eq!(plan.delay, best, "seed {seed}, {:?}", floor.jobs);
        let mut cost = 0;

        for (i, a) in floor.jobs.iter().enumerate() {
            cost += a.weight * i64::from(plan.starts[i]);

            for k in 0..2 {
                assert!(layout.positions[k][i] + a.size[k] <= floor.size[k]);
            }

            for (j, b) in floor.jobs[..i].iter().enumerate() {
                if plan.starts[i] >= plan.starts[j] + b.duration
                    || plan.starts[j] >= plan.starts[i] + a.duration
                {
                    continue;
                }
                assert!((0..2).any(|k| layout.positions[k][i] + a.size[k]
                    <= layout.positions[k][j]
                    || layout.positions[k][j] + b.size[k] <= layout.positions[k][i]));
            }
        }
        assert_eq!(plan.delay, cost);
    }
}

#[test]
fn weight_intercepts_of_either_sign_keep_the_pairwise_optimum() {
    for seed in 0..36 {
        let q = 2 + seed % 3;
        let mut floor = generated(seed, 2 * q);

        for (i, j) in floor.jobs.iter_mut().enumerate() {
            j.duration = 31 + ((i * 3 + seed * 2) % 7) as u16;
            j.weight = 11 * i64::from(j.duration) + if seed % 2 == 0 { 27 } else { -99 };
        }
        let list = by_rate(&floor);
        let jobs = &list[..floor.jobs.len()];
        let bound = quota::Quota::new(jobs, q).unwrap();
        let best = partition(&floor.jobs, q);
        assert!(bound.bound(0, &[0; LANES][..q]).unwrap() <= best);
        assert_eq!(solve(&floor, &|| false).unwrap().0.delay, best);
        let mut times = [0; LANES];
        times[q - 1] = jobs[..3].iter().map(|j| j.duration).sum();
        assert!(bound.bound(3, &times[..q]).is_none());
    }
}

#[test]
fn forward_and_reversed_start_bounds_allow_every_partial_optimum() {
    for seed in 0..96 {
        let mut floor = generated(seed, 6 + seed % 2);

        for (i, j) in floor.jobs.iter_mut().enumerate() {
            j.weight = 211 * i64::from(j.duration) + [7, -3, 0][(seed + i) % 3];
        }
        let count = Grid::build(&floor).unwrap().count;
        let mut list = by_rate(&floor);
        let jobs = &mut list[..floor.jobs.len()];
        prepare(jobs);
        let bounds = residual::Residual::new(jobs, count).unwrap();
        let mut times = [0; LANES];

        for (i, j) in jobs.iter().enumerate() {
            let lower = bounds.bound(i, times, count, jobs);
            assert!(
                lower <= exact(&jobs[i..], times, count),
                "seed {seed}, step {i}"
            );
            times[(seed + i * i) % count] += j.duration;
            times[..count].sort_unstable();
        }
    }
}

#[test]
fn transposition_keeps_lane_charges_and_restores_original_times() {
    for seed in 0..18 {
        let mut floor = generated(seed, 8);

        for (i, j) in floor.jobs.iter_mut().enumerate() {
            j.duration = (2000 + i * 6) as u16;
            j.weight = i64::from(j.duration) * if i < 6 { 481 } else { 17 };
        }

        let count = 2 + seed % 3;
        let mut reversed = by_rate(&floor);
        assert!(transpose(&mut reversed[..8], count));
        assert!(
            reversed[0].duration > u32::from(u16::MAX)
                || reversed[7].duration > u32::from(u16::MAX)
        );
        let best = partition(&floor.jobs, count);
        let (plan, _) = solve(&floor, &|| false).unwrap();
        assert_eq!(plan.delay, best);
        let restored = floor
            .jobs
            .iter()
            .zip(plan.starts)
            .map(|(j, start)| j.weight * i64::from(start))
            .sum::<i64>();
        assert_eq!(restored, best);
    }
}

#[test]
fn count_prices_expose_the_gap_between_two_and_three_jobs() {
    let mut floor = generated(0, 6);

    for (job, duration) in floor.jobs.iter_mut().zip([5, 100, 99, 98, 97, 96]) {
        job.duration = duration;
        job.weight = i64::from(duration);
    }
    floor.jobs[0].weight = 10;
    let list = by_rate(&floor);
    let jobs = &list[..6];
    let bounds = counts::Counts::new(jobs, 1).unwrap();
    // At least three more jobs share one lane. Its shortest possible
    // load is 96+97+98. Put the two longest on the lane released at 5.
    let squares = bounds.squares(1, &[0, 5]).unwrap();
    assert_eq!(squares, 291 * 291 + 204 * 204);
    let best = exact(&jobs[1..], [0, 5, 0, 0], 2);
    let tail = Balance::new(jobs, 2).unwrap();
    assert_eq!(tail.bound(1, &[0, 5]), best);
}

#[test]
fn attained_loads_bound_partial_schedules_with_equal_rate_suffixes() {
    for seed in 0..84 {
        let mut draw = crate::pdlp::milp::random_index(2318901 + seed as u64);
        let q = 2 + seed % 3;
        let mut floor = generated(seed, 7 + draw(5));
        let n = floor.jobs.len();
        let m = (4 + draw(4)).min(n - 1);
        let scale = (1 + draw(400)) as i64;

        for (i, j) in floor.jobs.iter_mut().enumerate() {
            if i >= n - m {
                j.duration = match seed / 3 % 3 {
                    0 => (901 + draw(105)) as u16,
                    1 => (16 * (1 + draw(127))) as u16,
                    _ => (1 + draw(2048)) as u16,
                };
                j.weight = scale * i64::from(j.duration);
            } else {
                j.weight = scale * i64::from(j.duration) + 1;
            }
        }
        let mut all = by_rate(&floor);
        let jobs = &mut all[..n];
        prepare(jobs);
        let rest = Balance::new(jobs, q);

        let mut times = [0; LANES];

        for (k, j) in jobs.iter().enumerate() {
            if k >= n - m {
                let free = &times[..q];
                let best = exact(&jobs[k..], times, q);

                if let Some(r) = &rest
                    && k >= r.start
                {
                    assert!(r.bound(k, free) <= best, "{seed} {k} rem {:?}", free);
                }
            }

            times[draw(q)] += j.duration;
            times[..q].sort_unstable();
        }
    }
}
