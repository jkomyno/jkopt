use super::*;
use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

// Enumerate all absolute spatial placements and all launch orders.
// For each order a job waits for earlier intersecting jobs to finish.
fn exhaustive(f: &Floor) -> i64 {
    fn visit(f: &Floor, path: &mut Vec<(usize, [u8; 2], u16)>, cost: i64, best: &mut i64) {
        if cost >= *best {
            return;
        }

        if path.len() == f.jobs.len() {
            *best = cost;
            return;
        }

        for (i, a) in f.jobs.iter().enumerate() {
            if path.iter().any(|&(j, _, _)| i == j) {
                continue;
            }
            for x in 0..=f.size[0] - a.size[0] {
                for y in 0..=f.size[1] - a.size[1] {
                    let mut start = 0;

                    for &(j, [u, v], end) in path.iter() {
                        let b = f.jobs[j];

                        if x < u + b.size[0]
                            && u < x + a.size[0]
                            && y < v + b.size[1]
                            && v < y + a.size[1]
                        {
                            start = start.max(end);
                        }
                    }
                    path.push((i, [x, y], start + a.duration));
                    visit(f, path, cost + i64::from(start) * a.weight, best);
                    path.pop();
                }
            }
        }
    }

    let mut best = i64::MAX;
    visit(f, &mut vec![], 0, &mut best);
    best
}

fn example(seed: usize) -> Floor {
    let mut draw = super::super::random_index(seed as u64 + 230911);
    let size = [(2 + draw(3)) as u8, (2 + draw(3)) as u8];
    let jobs = (0..3 + seed % 2)
        .map(|_| Job {
            size: size.map(|s| (1 + draw(usize::from(s))) as u8),
            duration: (1 + draw(5)) as u16,
            weight: (1 + draw(9)) as i64,
        })
        .collect();
    Floor { size, jobs }
}

fn encode(f: &Floor, seed: usize, wrong: bool) -> (Problem, Vec<usize>, i64) {
    let mut draw = super::super::random_index(seed as u64 + 8131);
    let n = f.jobs.len();
    let m = 4 * n + 3 * n * (n - 1);
    let mut ids: Vec<_> = (4 * n..m).collect();

    let mut cost = vec![0.; m];

    let mut lower = vec![0.; m];

    let mut upper = vec![1.; m];
    let (mut lo, mut hi, mut matrix) = (vec![], vec![], vec![]);
    let mut add = |rhs: f64, terms: &[(usize, f64)]| {
        let s = if draw(2) == 0 { 1. } else { -1. };
        let row = lo.len();
        lo.push(if s > 0. { rhs } else { f64::NEG_INFINITY });
        hi.push(if s > 0. { f64::INFINITY } else { -rhs });
        matrix.extend(terms.iter().map(|&(j, a)| (row, j, s * a)));
    };

    let release = (seed % 3) as i64;
    let gap = (seed % 2) as i64;
    let mut base = 0;
    let mut offset = 0;

    for (i, a) in f.jobs.iter().enumerate() {
        let k = 4 * i;
        let span = i64::from(a.duration) - gap;
        base += a.weight * (span + release);
        let start = if seed >= 192 {
            ((i * 13 + seed) % 17) as i64 - 8
        } else {
            0
        };
        let finish = if seed >= 192 {
            ((i * 5 + seed) % 11) as i64 - 5
        } else {
            0
        };
        offset -= a.weight * finish;
        lower[k] = (release + start) as f64;
        lower[k + 1] = finish as f64;
        upper[k] = f64::INFINITY;
        upper[k + 1] = f64::INFINITY;
        cost[k + 1] = a.weight as f64;
        add((span + finish - start) as f64, &[(k, -1.), (k + 1, 1.)]);

        for r in 0..2 {
            let j = k + 2 + r;
            lower[j] = r as f64 - 1.
                + if seed < 128 {
                    0.
                } else {
                    ((7 * i + seed + 3 * r) % 11) as f64 - 5.
                };
            upper[j] = lower[j] + f64::from(f.size[r] - a.size[r]);

            if seed.is_multiple_of(3) {
                ids.push(j);
            }
        }
    }

    let mut z = 4 * n;

    for i in 0..n {
        for j in 0..i {
            let mut group = vec![];

            for (u, v) in [(i, j), (j, i)] {
                let k = 4 * u;
                let b = 4 * v;
                let [w, h] = f.jobs[u].size;
                let delta = if wrong && z == 4 * n { 1. } else { 0. };

                for (from, to, d) in [
                    (k + 1, b, gap as f64),
                    (k + 2, b + 2, f64::from(w) + delta),
                    (k + 3, b + 3, f64::from(h)),
                ] {
                    let mut shift = lower[to] - lower[from];

                    if from == k + 1 {
                        shift -= release as f64;
                    }

                    let zero = seed >= 320 && (seed * 7 + z * 3) % 11 < 6;
                    let sign = if zero { -1. } else { 1. };
                    let slack = if zero { 0. } else { 200. };
                    add(
                        d + shift - slack,
                        &[(from, -1.), (to, 1.), (z, -200. * sign)],
                    );
                    group.push((z, sign));
                    z += 1;
                }
            }

            let rhs = 1. - group.iter().filter(|(_, v)| *v < 0.).count() as f64;
            add(rhs, &group);

            if seed % 3 == 1 {
                add(rhs, &group);
            }
        }
    }

    let p = Problem::minimize(
        cost,
        Csr::from_triplets(lo.len(), m, matrix).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(lower, upper).unwrap(),
    )
    .unwrap()
    .with_offset(offset as f64)
    .unwrap();
    (p, ids, base)
}

#[test]
fn shared_schedule_search_agrees_with_absolute_placement() {
    for k in 0..512 {
        let f = example(k);
        let expected = exhaustive(&f);
        let (p, ids, base) = encode(&f, k, false);
        let answer = trial(&p, &ids, || false).unwrap_or_else(|| panic!("missing seed {k}"));
        assert_eq!(answer.violation, 0.);
        assert_eq!(answer.objective, (base + expected) as f64, "seed {k}");
    }
}

#[test]
fn common_cells_lift_through_shifted_columns_and_signed_switches() {
    let floor = Floor {
        size: [41, 47],
        jobs: (0..24)
            .map(|i| Job {
                size: [14 + i % 7, 16 + (i * 3) % 8],
                duration: 7,
                weight: i64::from(i + 1),
            })
            .collect(),
    };

    // At most four jobs run at once. There are exactly four starts
    // in each wave, with the largest weights getting the first slots.
    let delay: i64 = (0..24).map(|k| (24 - k) * 7 * (k / 4)).sum();

    for seed in [325, 360, 427] {
        let (p, ids, base) = encode(&floor, seed, false);
        let answer = trial(&p, &ids, || false).unwrap();
        assert_eq!(answer.violation, 0.);
        assert_eq!(answer.objective, (base + delay) as f64);
    }
}

#[test]
fn each_spatial_coordinate_can_run_in_either_direction() {
    let floor = Floor {
        size: [4, 5],
        jobs: (0..4)
            .map(|i| Job {
                size: [1 + (i * 3 + 2) % 4, 1 + (i * 2) % 4],
                duration: 2 + u16::from(i),
                weight: i64::from(i + 1),
            })
            .collect(),
    };
    let (p, ids, base) = encode(&floor, 333, false);
    let optimum = (base + exhaustive(&floor)) as f64;
    let vars = p.var_bounds();

    for mask in 0..256 {
        let mut a = p.constraints().clone();
        let mut lo = p.row_bounds().lower().to_vec();
        let mut hi = p.row_bounds().upper().to_vec();

        for r in 0..p.num_rows() {
            let (cols, values) = a.row_mut(r);

            for (&j, v) in cols.iter().zip(values) {
                let j = j as usize;

                if j < 16 && j % 4 >= 2 && mask & (1 << (j / 4 * 2 + j % 2)) != 0 {
                    let shift = *v * (vars.lower()[j] + vars.upper()[j]);
                    lo[r] -= shift;
                    hi[r] -= shift;
                    *v = -*v;
                }
            }
        }

        let q = p.with_linear_rows(a, Bounds::new(lo, hi).unwrap()).unwrap();
        let answer = trial(&q, &ids, || false).unwrap_or_else(|| panic!("missing mask {mask}"));
        assert_eq!(answer.violation, 0.);
        assert_eq!(answer.objective, optimum, "mask {mask}");
    }

    // Reversing just one occurrence makes the two directions disagree.
    let mut a = p.constraints().clone();
    let row = (0..p.num_rows())
        .find(|&r| a.row(r).0.contains(&2))
        .unwrap();
    let (cols, values) = a.row_mut(row);
    values[cols.iter().position(|&j| j == 2).unwrap()] *= -1.;
    let q = p.with_linear_rows(a, p.row_bounds().clone()).unwrap();
    assert!(read::Model::parse(&q, &ids).is_none());
}

#[test]
fn inconsistent_size_or_interruption_cannot_close_a_bound() {
    let f = example(7);
    let (p, ids, _) = encode(&f, 7, true);
    assert!(read::Model::parse(&p, &ids).is_none());
    let (p, ids, base) = encode(&f, 7, false);
    assert!(trial(&p, &ids, || true).is_none());
    let plans = calendar::generate(&f, &|| false).unwrap();
    assert!(orient::place(&f, &plans, &|| true).is_none());
    let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.best_bound, Some((base + exhaustive(&f)) as f64));
}

#[test]
fn a_reversed_clause_must_match_the_active_separation() {
    let (p, ids, _) = encode(&example(425), 425, false);
    assert!(read::Model::parse(&p, &ids).is_some());
    let mut a = p.constraints().clone();
    let r = (0..p.num_rows()).find(|&r| a.row(r).0.len() == 6).unwrap();
    // Swap two opposing signs to keep the threshold unchanged.
    let (_, v) = a.row_mut(r);
    let at = v.iter().position(|&x| x != v[0]).unwrap();
    v.swap(0, at);

    let q = p.with_linear_rows(a, p.row_bounds().clone()).unwrap();
    assert!(read::Model::parse(&q, &ids).is_none());
}

// A spatial conflict graph need not come from a particular launch
// order. Test every graph on four boxes, including batches where
// the cheapest graph is impossible and several jobs have to move.
#[test]
fn revisiting_moved_boxes_matches_absolute_placements() {
    fn enumerate(f: &Floor, at: &mut Vec<[u8; 2]>, mask: usize, possible: &mut [bool; 64]) {
        let i = at.len();

        if i == 4 {
            possible[mask] = true;
            return;
        }
        let a = f.jobs[i];

        for x in 0..=f.size[0] - a.size[0] {
            for y in 0..=f.size[1] - a.size[1] {
                let mut next = mask;

                for (j, &[u, v]) in at.iter().enumerate() {
                    let b = f.jobs[j];

                    if x + a.size[0] <= u
                        || u + b.size[0] <= x
                        || y + a.size[1] <= v
                        || v + b.size[1] <= y
                    {
                        next |= 1 << (i * (i - 1) / 2 + j);
                    }
                }
                at.push([x, y]);
                enumerate(f, at, next, possible);
                at.pop();
            }
        }
    }

    fn plan(mask: usize) -> Plan {
        let mut conflicts = [0; N];
        conflicts[1] = mask as u32 & 1;
        conflicts[2] = mask as u32 >> 1 & 3;
        conflicts[3] = mask as u32 >> 3 & 7;
        Plan {
            delay: (63 - mask) as i64,
            starts: [0; N],
            conflicts,
        }
    }

    for seed in 0..96 {
        let f = example(2 * seed + 1);
        let mut possible = [false; 64];
        enumerate(&f, &mut Vec::with_capacity(4), 0, &mut possible);

        for mask in (0..64).rev() {
            if possible[mask] {
                for bit in 0..6 {
                    possible[mask & !(1 << bit)] = true;
                }
            }
            assert_eq!(
                orient::place(&f, &[plan(mask)], &|| false).is_some(),
                possible[mask],
                "seed {seed}, mask {mask}"
            );
        }

        for half in [0, 32] {
            let plans: Vec<_> = (half..half + 32).rev().map(plan).collect();
            let found = orient::place(&f, &plans, &|| false);
            let want = (half..half + 32).rev().position(|k| possible[k]);
            assert_eq!(found.as_ref().map(|p| p.plan), want, "seed {seed}");

            if let Some(p) = found {
                for (i, a) in f.jobs.iter().enumerate() {
                    for (j, b) in f.jobs[..i].iter().enumerate() {
                        if plans[p.plan].conflicts[i] >> j & 1 != 0 {
                            assert!(
                                (0..2).any(|k| p.positions[k][i] + a.size[k] <= p.positions[k][j]
                                    || p.positions[k][j] + b.size[k] <= p.positions[k][i])
                            );
                        }
                    }
                }
            }
        }
    }
}
