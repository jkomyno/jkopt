use super::{Model, Search, trial};
use crate::{Bounds, Csr, Problem};
use std::cell::Cell;

fn fixture(seed: usize, noise: f64) -> (Problem, Vec<usize>, f64) {
    let jobs = 6;
    let parts = [1, 3, 4];
    let capacity = [2, 2 + seed % 2, 3];
    let switches = jobs * parts.len();
    let n = switches + 6;
    let mut entries = Vec::new();

    let mut lo = vec![1.; jobs];
    let mut hi = lo.clone();
    lo.extend([-f64::INFINITY; 3]);
    hi.extend(capacity.map(|c| c as f64));
    lo.extend([0.; 3]);
    hi.extend([0.; 3]);

    let mut a = seed as u32 + 42;
    let mut weights = Vec::new();

    for j in 0..jobs {
        for i in 0..3 {
            a = a.wrapping_mul(1664525).wrapping_add(1013904223);
            let weight = if seed.is_multiple_of(3) && i == 2 && j == 0 {
                0
            } else {
                (a >> 24) % 10 + 1
            };
            weights.push(weight);

            let col = j * 3 + i;
            entries.push((j, col, 1.));
            entries.push((jobs + i, col, 1.));

            for (g, &r) in parts.iter().enumerate() {
                if weight != 0 {
                    let delta = if col == switches - 1 && g == 0 {
                        noise
                    } else {
                        0.
                    };

                    let value =
                        (r as f64 - if g == i { 8. } else { 0. }) * weight as f64 / 64. + delta;
                    entries.push((jobs + 3 + g, col, value));
                }
            }
        }
    }
    for i in 0..3 {
        entries.push((jobs + 3 + i, switches + 2 * i, 1.));
        entries.push((jobs + 3 + i, switches + 2 * i + 1, -1.));
    }

    let mut cost = vec![0.; n];
    cost[switches..].fill(1.);
    let mut upper = vec![1.; n];
    upper[switches..].fill(f64::INFINITY);
    let p = Problem::minimize(
        cost,
        Csr::from_triplets(lo.len(), n, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; n], upper).unwrap(),
    )
    .unwrap();

    let mut optimum = f64::INFINITY;

    for mut key in 0..3usize.pow(jobs as u32) {
        let mut count = [0; 3];
        let mut load = [0u32; 3];
        let mut perturbed = false;

        for j in 0..jobs {
            let i = key % 3;
            key /= 3;
            count[i] += 1;
            load[i] += weights[3 * j + i];
            perturbed |= j == jobs - 1 && i == 2;
        }

        if (0..3).any(|i| count[i] > capacity[i]) {
            continue;
        }

        let total = load.iter().sum::<u32>();
        let value = (0..3)
            .map(|i| {
                let add = if perturbed && i == 0 { noise } else { 0. };
                ((parts[i] as f64 * total as f64 - 8. * load[i] as f64) / 64. + add).abs()
            })
            .sum::<f64>();
        optimum = optimum.min(value);
    }

    (p, (0..switches).rev().collect(), optimum)
}

#[test]
fn absolute_deviations_match_all_feasible_assignments() {
    let mut closed = 0;

    for seed in 0..48 {
        let (p, ids, expected) = fixture(seed, 0.);
        let mut first = 0;

        if let Some((point, Some(bound))) = trial(&p, &ids, 1e-8, || false, || first += 1) {
            assert_eq!(first, 1);
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, expected);
            assert!(bound <= expected && expected - bound < 1e-12);
            closed += 1;
        }
    }
    assert_eq!(closed, 48);
}

#[test]
fn shared_fees_and_signed_transfers_keep_the_exhaustive_optimum() {
    for seed in 0..24 {
        let (p, ids, expected) = fixture(seed, 0.);

        for rate in [0.125, 2., 7.] {
            let mut scaled = p.clone();
            scaled
                .set_objective(p.objective().iter().map(|&v| rate * v).collect())
                .unwrap();
            scaled.set_offset(-7.5).unwrap();
            let q = crate::pdlp::milp::units::reprice(&scaled, |i| [3., -4., 0.5, -1.][i % 4]);
            let (point, bound) = trial(&q, &ids, 1e-8, || false, || {}).unwrap();
            let value = expected * rate - 7.5;
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, value);
            assert_eq!(scaled.objective_value(&point.x), value);
            let lower = bound.unwrap();
            assert!(lower <= value && value - lower < 1e-12);
        }
    }
}

#[test]
fn different_fees_or_placement_charges_cannot_be_removed() {
    let (p, ids, _) = fixture(7, 0.);

    for column in [3, 18, 23] {
        let mut q = crate::pdlp::milp::units::reprice(&p, |i| i as f64 - 3.);
        let mut costs = q.objective().to_vec();
        costs[column] += 0.125;
        q.set_objective(costs).unwrap();
        assert!(Model::read(&q, &ids).is_none());
    }

    for fee in [0., -1.] {
        let mut q = p.clone();
        q.set_objective(p.objective().iter().map(|&c| fee * c).collect())
            .unwrap();
        assert!(Model::read(&q, &ids).is_none());
    }
}

#[test]
fn each_deviation_equation_can_be_reversed_independently() {
    for seed in 0..12 {
        let (p, ids, expected) = fixture(seed, 0.);

        for signs in 0..8 {
            let mut rows = Vec::new();

            for i in 0..p.num_rows() {
                let (cols, vs) = p.constraints().row(i);
                let sign = if i >= 9 && signs & (1 << (i - 9)) != 0 {
                    -1.
                } else {
                    1.
                };
                rows.extend(
                    cols.iter()
                        .zip(vs)
                        .map(|(&j, &v)| (i, j as usize, sign * v)),
                );
            }
            let other = p
                .with_linear_rows(
                    Csr::from_triplets(p.num_rows(), p.num_vars(), rows).unwrap(),
                    p.row_bounds().clone(),
                )
                .unwrap();
            let (point, bound) = trial(&other, &ids, 1e-8, || false, || {}).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, expected);
            assert!(bound.unwrap() <= expected && expected - bound.unwrap() < 1e-12);
        }
    }
}

#[test]
fn the_two_slack_columns_define_a_common_unit() {
    let (p, ids, expected) = fixture(19, 0.);

    for scale in [0.125, 7., 1024.] {
        for corrupt in [false, true] {
            let mut rows = Vec::new();

            for i in 0..p.num_rows() {
                let (cols, vs) = p.constraints().row(i);

                for (&j, &v) in cols.iter().zip(vs) {
                    let unit = if i < 9 {
                        1.
                    } else if corrupt && j == 18 {
                        scale * 2.
                    } else {
                        scale
                    };
                    rows.push((i, j as usize, unit * v));
                }
            }
            let other = p
                .with_linear_rows(
                    Csr::from_triplets(p.num_rows(), p.num_vars(), rows).unwrap(),
                    p.row_bounds().clone(),
                )
                .unwrap();
            let answer = trial(&other, &ids, 1e-8, || false, || {});

            if corrupt {
                assert!(answer.is_none());
            } else {
                let (point, bound) = answer.unwrap();
                assert_eq!(point.violation, 0.);
                assert_eq!(point.objective, expected);
                assert!(bound.unwrap() <= expected && expected - bound.unwrap() < 1e-12);
            }
        }
    }
}

#[test]
fn rounded_weights_include_the_discrepancy_in_the_bound() {
    for delta in [-1e-12, 1e-12] {
        let (p, ids, expected) = fixture(7, delta);
        let (point, Some(bound)) = trial(&p, &ids, 1e-8, || false, || {}).unwrap() else {
            panic!()
        };
        assert!(bound <= expected && expected - bound < 1e-10);
        assert!(point.objective + 1e-14 >= expected);
    }

    let (p, ids, _) = fixture(7, 0.125);
    assert!(Model::read(&p, &ids).is_none());
}

#[test]
fn ranking_totals_agrees_with_materialized_plans_after_reordering_bins() {
    for seed in 0..12 {
        let (p, ids, _) = fixture(seed, 0.);
        let model = Model::read(&p, &ids).unwrap();
        let mut left = super::MAX_PATTERNS;
        let patterns: Vec<_> = model
            .bins
            .iter()
            .map(|b| super::Patterns::new(b, 64, &mut left, &|| false).unwrap())
            .collect();

        let mut plan: Vec<_> = (0..patterns.len())
            .map(|index| super::Row {
                index,
                groups: Vec::new(),
                total: 0,
                suffix: [0; super::JOBS + 1],
            })
            .collect();

        let d = model.denominator;

        for target in 1..=64 {
            for limit in [1, d, 2 * d + 1, 8 * d + 1] {
                let ranked = super::rows::<false>(&model, &patterns, target, limit, &mut plan);
                let actual = super::rows::<true>(&model, &patterns, target, limit, &mut plan);
                assert_eq!(ranked, actual);

                if let Some(cost) = actual {
                    assert_eq!(plan[0].suffix[model.jobs], cost);
                    assert!(plan.is_sorted_by_key(|r| r.total));

                    for row in &plan {
                        assert_eq!(
                            row.total,
                            row.groups.iter().map(|g| g.1.len()).sum::<usize>()
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn the_load_range_contains_every_assignment_with_a_nonzero_origin() {
    let (p, ids, _) = fixture(13, 0.);
    let mut model = Model::read(&p, &ids).unwrap();
    let m = model.bins.len();

    for step in [0, 1, 3, 7, 32] {
        for (i, b) in model.bins.iter_mut().enumerate() {
            for (j, w) in b.weight.iter_mut().enumerate() {
                *w = 1 + j + step * ((i + j) % m);
            }
        }
        let (lo, hi, stride) = model.range();
        assert_eq!(stride, step.max(1));

        for mut assignment in 0..m.pow(model.jobs as u32) {
            let weight = (0..model.jobs)
                .map(|job| {
                    let bin = assignment % m;
                    assignment /= m;
                    model.bins[bin].weight[job]
                })
                .sum::<usize>();
            assert!((lo..=hi).contains(&weight));
            assert!((weight - lo).is_multiple_of(stride));
        }
    }
}

#[test]
fn a_partial_cover_cannot_charge_for_totals_it_has_not_excluded() {
    let (p, ids, expected) = fixture(11, 0.);
    let model = Model::read(&p, &ids).unwrap();

    for cutoff in 0..64 {
        let probes = Cell::new(0);
        let stop = || {
            probes.set(probes.get() + 1);
            probes.get() > cutoff
        };

        let mut search = Search {
            model: &model,
            gap: usize::MAX,
            target: 0,
            checked: 0,
            pick: vec![0; model.bins.len()],
            accept: |_: &[u32]| {},
        };
        let lower = search.by_total(&stop);
        assert!(lower as f64 / model.scale <= expected, "budget {cutoff}");
    }
}

#[test]
fn the_two_search_orders_agree_whenever_the_load_cover_closes() {
    let mut matched = 0;

    for seed in 0..48 {
        let (p, ids, expected) = fixture(seed, 0.);
        let model = Model::read(&p, &ids).unwrap();
        let mut witnessed = false;
        let mut search = Search {
            model: &model,
            gap: usize::MAX,
            target: 0,
            checked: 0,
            pick: vec![0; model.bins.len()],
            accept: |_: &[u32]| witnessed = true,
        };
        let bound = search.by_total(&|| false);
        assert!(bound as f64 / model.scale <= expected);

        if witnessed {
            assert_eq!(bound as f64 / model.scale, expected);
            matched += 1;
        }
    }
    assert!(matched >= 40);
}

#[test]
fn masks_by_weight_match_exhaustive_subsets_including_free_jobs() {
    for seed in 0..28 {
        let (p, ids, _) = fixture(seed, 0.);
        let model = Model::read(&p, &ids).unwrap();

        for bin in &model.bins {
            for top in [0, 1, 7, 14, 1000] {
                let mut left = super::MAX_PATTERNS;
                let table = super::Patterns::new(bin, top, &mut left, &|| false).unwrap();

                let mut groups = vec![Vec::<u32>::new(); top + 1];

                for mask in 0..1u32 << model.jobs {
                    let weight: usize = super::bits(mask).map(|j| bin.weight[j]).sum();

                    if mask.count_ones() as usize <= bin.capacity && weight <= top {
                        groups[weight].push(mask);
                    }
                }

                let size = groups.iter().map(Vec::len).sum::<usize>();
                assert_eq!(super::MAX_PATTERNS - left, size);
                let mut short = size - 1;
                assert!(super::Patterns::new(bin, top, &mut short, &|| false).is_none());

                for (q, group) in groups.into_iter().enumerate() {
                    if q >= table.counts.len() {
                        assert!(group.is_empty());
                        continue;
                    }
                    let mut masks = table.at(q).to_vec();
                    masks.sort_unstable();
                    assert_eq!(masks, group);
                    assert_eq!(
                        table.counts[q],
                        group.iter().fold(0, |bits, m| bits | 1 << m.count_ones())
                    );
                }
            }
        }
    }
}

#[test]
fn cancel_at_a_leaf_before_validating_the_full_matrix() {
    let (p, ids, _) = fixture(11, 0.);
    let model = Model::read(&p, &ids).unwrap();
    let mut search = Search {
        model: &model,
        gap: usize::MAX,
        target: 0,
        checked: 0,
        pick: vec![0; model.bins.len()],
        accept: |_: &[u32]| panic!("validation after cancellation"),
    };
    assert_eq!(search.solve(&|| true), 0);
    assert_eq!(search.gap, usize::MAX);
    assert!(search.checked < 1024);
}
