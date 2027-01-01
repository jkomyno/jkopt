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
        let mut prefix = 0;
        let mut balance = Balance::new(jobs, count);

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
                balance.update(prefix + optimum + 1);
                assert!(balance.possible(i, &free[..count]));
            }
            let k = (seed + i * i) % count;
            prefix += i64::from(free[k]) * j.weight;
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
    let mut bounds = Balance::new(&list[..22], 4);
    // Four loads of 11 would give a delay of 198. Splitting the work
    // into two tens and two twelves is the best even alternative.
    bounds.update(199);
    assert!(!bounds.possible(0, &[0; 4]));
    bounds.update(201);
    assert!(bounds.possible(0, &[0; 4]));
    assert_eq!(solve(&floor, &|| false).unwrap().0.delay, 200);
}
