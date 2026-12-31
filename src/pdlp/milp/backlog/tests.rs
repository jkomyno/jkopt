use super::*;
use crate::{Bounds, Csr};

fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    super::solve(p, ids, 1e-8, stop)
}

fn evaluate(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> (Option<f64>, Option<Incumbent>, Option<Incumbent>) {
    super::evaluate(
        p,
        ids,
        &mut Budget {
            nodes: u64::MAX,
            tolerance: 1e-8,
            proof_only: false,
            iterations: u64::MAX,
            stop: &stop,
            start: Instant::now(),
            first: None,
        },
    )
}

fn lower(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<f64> {
    evaluate(p, ids, stop).0
}

fn model(seed: usize, paired: usize, repeat: bool) -> Problem {
    // At each date two streams can share a vehicle. Either, both
    // or neither date may forbid carrying both products at once.
    let mut entries = Vec::new();
    let mut low = Vec::new();
    let mut high = Vec::new();
    let mut row = |b: f64, eq: bool, terms: &[(usize, f64)]| {
        let i = low.len();
        let scale = if (seed + i).is_multiple_of(2) {
            1.
        } else {
            -1.
        };
        let lo = if eq { b } else { f64::NEG_INFINITY };
        low.push((scale * lo).min(scale * b));
        high.push((scale * lo).max(scale * b));

        for &(j, x) in terms {
            entries.push((i, j, scale * x));
        }
    };

    for t in 0..2 {
        let mut loads = vec![(if repeat { 8 } else { 8 + t }, -8.)];

        for k in 0..2 {
            let i = 2 * t + k;
            let mut terms = vec![(i, 1.), (4 + i, 1.)];

            if t == 1 {
                terms.push((2 + i, -1.));
            }
            row(1., true, &terms);

            loads.push((i, 1.));
            row(0., false, &[(i, 1.), (10 + i, -4.)]);
        }

        row(0., false, &loads);
        row(
            if paired & (1 << t) != 0 { 1. } else { 2. },
            false,
            &[(10 + 2 * t, 1.), (11 + 2 * t, 1.)],
        );
    }

    let mut cost = vec![0.; 14];

    for (j, p) in cost[4..10].iter_mut().enumerate() {
        *p = 1. + ((seed * (j + 1) + j * 7) % 13) as f64;
    }

    let build = if seed & 1 == 0 {
        Problem::minimize
    } else {
        for v in &mut cost {
            *v = -*v;
        }
        Problem::maximize
    };

    let mut upper = vec![f64::INFINITY; 14];
    upper[8..].fill(1.);

    build(
        cost,
        Csr::from_triplets(low.len(), 14, entries).unwrap(),
        Bounds::new(low, high).unwrap(),
        Bounds::new(vec![0.; 14], upper).unwrap(),
    )
    .unwrap()
    .with_offset(-3.25)
    .unwrap()
}

fn best(p: &Problem, paired: usize, repeat: bool) -> f64 {
    limited(p, paired, repeat, 4, 4)
}

fn limited(p: &Problem, paired: usize, repeat: bool, first_cap: i32, total_cap: i32) -> f64 {
    let c = p.objective();
    let mut best = f64::INFINITY;

    // Enumerate each feasible integral allocation on both dates.
    for a in 0..=1 {
        for b in 0..=1 {
            for x in 0..=2 - a {
                for y in 0..=2 - b {
                    if (paired & 1 != 0 && a * b > 0) || (paired & 2 != 0 && x * y > 0) {
                        continue;
                    }
                    if a + b > first_cap || a + b + x + y > total_cap {
                        continue;
                    }
                    let first = a + b > 0;
                    let last = x + y > 0;
                    let qty = [
                        1 - a,
                        1 - b,
                        2 - a - x,
                        2 - b - y,
                        i32::from(first || (repeat && last)),
                        i32::from(last && !repeat),
                    ];

                    if qty[..4]
                        .iter()
                        .zip(&p.var_bounds().upper()[4..8])
                        .any(|(&q, &cap)| f64::from(q) > cap)
                    {
                        continue;
                    }

                    let freight = [a, b, x, y]
                        .into_iter()
                        .zip(&c[..4])
                        .map(|(q, v)| f64::from(q) * v.abs())
                        .sum::<f64>();

                    let bill: f64 = qty
                        .into_iter()
                        .zip(&c[4..])
                        .map(|(q, v)| f64::from(q) * v.abs())
                        .sum();
                    best = best.min(bill + freight);
                }
            }
        }
    }

    best + p.offset() * p.sense().sign()
}

#[test]
fn one_fee_can_pay_for_multiple_dates_and_compatible_loads() {
    let ids = (8..14).collect::<Vec<_>>();
    let mut improved = 0;

    for seed in 0..96 {
        for repeat in [false, true] {
            let mut joint = None;

            for paired in 0..4 {
                let p = model(seed, paired, repeat);
                let bound = lower(&p, &ids, || false).unwrap();
                let exact = best(&p, paired, repeat);
                assert!(bound <= exact);

                if paired == 0 {
                    assert_eq!(bound, exact);
                    joint = Some(bound);
                } else if bound > joint.unwrap() {
                    improved += 1;
                }
            }
        }
    }
    assert!(improved > 100);
}

#[test]
fn no_charge_for_uncontrolled_or_fractional_servicing() {
    let p = model(17, 3, false);
    assert!(lower(&p, &[10, 11, 12, 13], || false).is_none());
    assert!(lower(&p, &[8, 9], || true).is_none());
    assert_eq!(lower(&p, &[8, 9], || false), Some(best(&p, 0, false)));
}

fn stock(p: &Problem, first: i32, second: i32, unlimited: bool) -> Problem {
    let n = p.num_vars();
    let m = p.num_rows();
    let mut entries = Vec::new();
    let mut lo = p.row_bounds().lower().to_vec();
    let mut hi = p.row_bounds().upper().to_vec();

    for i in 0..m {
        let (cols, a) = p.constraints().row(i);
        entries.extend(cols.iter().zip(a).map(|(&j, &v)| (i, j as usize, v)));
    }
    // A unit can move from the first to the second period but cannot
    // be used twice. If the first row omits stock it is an outside supply.
    entries.extend([
        (m, 0, 1.),
        (m, 1, 1.),
        (m + 1, 2, -1.),
        (m + 1, 3, -1.),
        (m + 1, n, 1.),
    ]);

    if !unlimited {
        entries.push((m, n, 1.));
    }

    lo.extend([f64::NEG_INFINITY, -f64::from(second)]);
    hi.extend([f64::from(first), f64::INFINITY]);

    let mut costs = p.objective().to_vec();
    costs.push(0.);

    let mut upper = p.var_bounds().upper().to_vec();
    upper.push(f64::INFINITY);

    let build = if p.sense() == crate::Sense::Minimize {
        Problem::minimize
    } else {
        Problem::maximize
    };

    build(
        costs,
        Csr::from_triplets(m + 2, n + 1, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; n + 1], upper).unwrap(),
    )
    .unwrap()
    .with_offset(p.offset())
    .unwrap()
}

#[test]
fn the_stock_price_counts_only_complete_supply_chains() {
    let ids = (8..14).collect::<Vec<_>>();
    let mut improved = 0;

    for seed in 0_usize..64 {
        let paired = seed % 4;
        let repeat = seed.is_multiple_of(3);
        let p = model(seed, paired, repeat);
        let before = lower(&p, &ids, || false).unwrap();

        for first in 0..=2 {
            for second in 0..=2 {
                for free in [false, true] {
                    let q = stock(&p, first, second, free);
                    let bound = lower(&q, &ids, || false).unwrap();
                    let exact = limited(
                        &q,
                        paired,
                        repeat,
                        first,
                        if free { 4 } else { first + second },
                    );
                    assert!(
                        before <= bound && bound <= exact,
                        "{seed} {first} {second} {free} {before} {bound} {exact}"
                    );
                    improved += usize::from(bound > before);
                }
            }
        }
    }
    assert!(improved > 300);
}

#[test]
fn interval_partition_matches_all_dispatch_subsets_and_tied_prices() {
    let mut draw = crate::pdlp::milp::random_index(148277);

    for seed in 0..256 {
        let n = 1 + draw(10);
        let fees = (0..n).map(|_| 1 + draw(90) as i64).collect::<Vec<_>>();
        let mut events = Vec::new();

        for _ in 0..1 + draw(4) {
            let charged = draw(2) == 1;
            let mut saved = 0;

            for i in 0..n {
                saved += 1 + draw(20) as i64;
                events.push(Event {
                    demand: draw(7) as i64,
                    saved,
                    dispatch: i as u8,
                    last: i == 0,
                    charged,
                });
            }
        }
        assert!(regular(&events, n));

        for price in [0, events[0].saved, draw(70) as i64, 300] {
            let expected = bill(&events, &fees, price, &|| false).unwrap();
            assert_eq!(intervals(&events, &fees, price), expected, "{seed} {price}");
        }

        if n > 1 {
            events[1].charged = !events[0].charged;
            assert!(!regular(&events, n));
            events[1].charged = events[0].charged;
            events.swap(0, 1);
            assert!(!regular(&events, n));
        }
    }
}

#[test]
fn integral_delivery_plan_matches_all_shared_and_incompatible_loads() {
    let ids = (8..14).collect::<Vec<_>>();

    for seed in 0..64 {
        for paired in 0..4 {
            let p = model(seed, paired, false);
            let opt = solve(&p, &ids, || false).unwrap();
            assert_eq!(opt.objective * p.sense().sign(), best(&p, paired, false));
            assert_eq!(opt.violation, 0.);

            for first in 0..=2 {
                for second in 0..=2 {
                    let q = stock(&p, first, second, false);
                    let opt = solve(&q, &ids, || false).unwrap();
                    assert_eq!(
                        opt.objective * q.sense().sign(),
                        limited(&q, paired, false, first, first + second)
                    );
                    assert_eq!(opt.violation, 0.);
                }
            }
        }
    }

    let repeated = model(3, 3, true);
    assert!(solve(&repeated, &ids, || false).is_none());
    assert!(solve(&model(3, 3, false), &ids, || true).is_none());
}

#[test]
fn an_offset_must_not_hide_the_price_of_an_extra_required_switch() {
    let ids = (8..14).collect::<Vec<_>>();
    let p = model(0, 0, false);
    let mut charges = p.objective().to_vec();
    charges[10..].fill(10.);
    let p = Problem::minimize(
        charges,
        p.constraints().clone(),
        p.row_bounds().clone(),
        p.var_bounds().clone(),
    )
    .unwrap();
    assert!(solve(&p, &ids, || false).is_none());
    let p = p.with_offset(1e30).unwrap();
    assert!(solve(&p, &ids, || false).is_none());
}

#[test]
fn positive_unit_rates_and_delivery_deadlines_match_all_shipments() {
    let ids = (8..14).collect::<Vec<_>>();
    let mut draw = crate::pdlp::milp::random_index(183779);

    for seed in 0..192 {
        for paired in 0..4 {
            let p = model(seed, paired, false);
            let mut prices = p.objective().to_vec();

            for c in &mut prices[..4] {
                *c = p.sense().sign() * draw(20) as f64;
            }

            let mut hi = p.var_bounds().upper().to_vec();

            if seed % 3 != 0 {
                hi[6] = 0.;
            }
            if paired & 2 == 0 {
                hi[7] = 0.;
            }

            let build = if seed % 2 == 0 {
                Problem::minimize
            } else {
                Problem::maximize
            };

            let q = build(
                prices,
                p.constraints().clone(),
                p.row_bounds().clone(),
                Bounds::new(vec![0.; 14], hi).unwrap(),
            )
            .unwrap()
            .with_offset(p.offset())
            .unwrap();
            let point = solve(&q, &ids, || false).unwrap();
            assert_eq!(q.sense().sign() * point.objective, best(&q, paired, false));
            assert_eq!(point.violation, 0.);
        }
    }
}

#[test]
fn one_of_several_offers_may_serve_both_streams() {
    let mut draw = crate::pdlp::milp::random_index(821107);

    for seed in 0..256 {
        let n = 2 + draw(5);
        let indirect = seed % 2 == 0;
        let gate = 2 + 2 * n;
        let choice = if indirect { gate + n } else { gate };
        let count = choice + n;
        let mut cost = vec![0.; count];
        cost[..2].copy_from_slice(&[13., 11.]);
        let mut triplets = vec![(0, 0, 1.), (1, 1, 1.)];
        let mut lo = vec![5., 6., f64::NEG_INFINITY];
        let mut hi = vec![5., 6., 1.];
        let mut best = 131.;

        for j in 0..n {
            let k = 2 + 2 * j;
            let cap = 1 + draw(8);
            let fee = 1. + draw(20) as f64;
            cost[k] = draw(17) as f64;
            cost[k + 1] = draw(17) as f64;
            cost[gate + j] = fee;
            let i = lo.len();
            triplets.extend([
                (0, k, 1.),
                (1, k + 1, 1.),
                (2, choice + j, 1.),
                (i, k, 1.),
                (i, k + 1, 1.),
                (i, gate + j, -(cap as f64)),
            ]);
            lo.push(f64::NEG_INFINITY);
            hi.push(0.);

            if indirect {
                triplets.extend([(i + 1, gate + j, 1.), (i + 1, choice + j, -1.)]);
                lo.push(f64::NEG_INFINITY);
                hi.push(0.);
            }

            for a in 0..=cap.min(5) {
                for b in 0..=(cap - a).min(6) {
                    let price =
                        131. + fee + (cost[k] - 13.) * a as f64 + (cost[k + 1] - 11.) * b as f64;
                    best = f64::min(best, price);
                }
            }
        }

        let mut upper = vec![f64::INFINITY; count];
        upper[gate..].fill(1.);
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(lo.len(), count, triplets).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; count], upper).unwrap(),
        )
        .unwrap();

        let ids = (gate..count).collect::<Vec<_>>();
        let point = solve(&p, &ids, || false).unwrap();
        assert_eq!(point.objective, best, "{seed}");
        assert_eq!(point.violation, 0.);
    }
}

#[test]
fn separate_delivery_limits_do_not_hide_the_stock_balance() {
    let ids = (8..14).collect::<Vec<_>>();

    for seed in 0..64 {
        let mask = seed % 4;
        let p = stock(&model(seed, mask, false), 1, 2, false);
        let mut rows = vec![(0, 0, 1.), (1, 1, 1.), (2, 0, 1.), (2, 1, 1.)];

        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);
            rows.extend(cols.iter().zip(a).map(|(&j, &v)| (i + 3, j as usize, v)));
        }

        let mut low = vec![f64::NEG_INFINITY; 3];
        let mut high = vec![1.; 3];
        low.extend_from_slice(p.row_bounds().lower());
        high.extend_from_slice(p.row_bounds().upper());
        let q = p
            .with_linear_rows(
                Csr::from_triplets(low.len(), p.num_vars(), rows).unwrap(),
                Bounds::new(low, high).unwrap(),
            )
            .unwrap();
        let point = solve(&q, &ids, || false).unwrap();
        assert_eq!(
            q.sense().sign() * point.objective,
            limited(&q, mask, false, 1, 3)
        );
    }
}

// Two carriers each day. Each can stop at several customers but
// cannot share its space across the two incompatible classes.
pub(super) fn vehicles(
    n: usize,
    seed: usize,
    fixed: bool,
    blocked: bool,
) -> (Problem, Vec<usize>, f64) {
    // With equal volumes a stop row can resemble an individual dispatch.
    let second = if seed >= 32 { 1. } else { 2. };
    weighted_vehicles(n, seed, fixed, blocked, second, 2)
}

fn weighted_vehicles(
    n: usize,
    seed: usize,
    fixed: bool,
    blocked: bool,
    second: f64,
    days: usize,
) -> (Problem, Vec<usize>, f64) {
    let first = days * (6 * n + 2);
    let count = first + days * 2 * (n + 3);
    let mut cost = vec![0.; count];

    let mut upper = vec![f64::INFINITY; count];
    upper[first..].fill(1.);

    let mut low = Vec::new();
    let mut high = Vec::new();
    let mut rows = Vec::new();
    let mut add = |rhs: usize, eq: bool, terms: Vec<(usize, f64)>| {
        let i = low.len();
        let b = rhs as f64;
        let l = if eq { b } else { f64::NEG_INFINITY };
        let sign = if (seed + i).is_multiple_of(2) {
            1.
        } else {
            -1.
        };
        low.push((sign * l).min(sign * b));
        high.push((sign * l).max(sign * b));
        rows.extend(terms.iter().map(|&(j, v)| (i, j, sign * v)));
    };

    let mut visits = Vec::new();
    let mut empty = 0.;

    let mut outstanding = vec![0; n * 2];
    let mut ids = Vec::new();

    for day in 0..days {
        let start = day * (6 * n + 2);
        let b = |j| start + 4 * n + j;
        let h = |k| start + 6 * n + k;
        let x = |v, j| start + 2 * n * v + j;

        for k in 0..2 {
            let supply = 1 + (seed + day + k) % 3;

            let mut stock = vec![(h(k), 1.)];

            if day > 0 {
                stock.push((h(k) - (6 * n + 2), -1.));
            }

            for c in 0..n {
                let j = k * n + c;
                let mut demand = vec![(b(j), 1.)];

                if day > 0 {
                    demand.push((b(j) - (6 * n + 2), -1.));
                }
                for v in 0..2 {
                    demand.push((x(v, j), 1.));
                    stock.push((x(v, j), 1.));
                }

                let amount = (seed * (j + 1) + j + day) % 2 + 1;
                cost[b(j)] = 7. + ((seed * 3 + j * 5 + day * 2) % 17) as f64;
                outstanding[j] += amount;
                empty += cost[b(j)] * outstanding[j] as f64;

                add(amount, true, demand);
            }

            if day == 0 {
                // Same width as a truck, but several carriers per order.
                add(supply, false, stock[1..].to_vec());
            }

            add(supply, true, stock);
        }

        for v in 0..2 {
            let base = first + (2 * day + v) * (n + 3);
            let cap = 2 * (1 + (seed + v + day) % 2);
            let mut space = Vec::new();

            if !fixed {
                ids.push(base);
                space.push((base, -(cap as f64)));
            }
            ids.extend(base + 1..base + n + 3);
            add(1, false, vec![(base + 1, 1.), (base + 2, 1.)]);

            for k in 0..2 {
                let mut mode = vec![(base + 1 + k, -(cap as f64))];

                for c in 0..n {
                    let term = (x(v, k * n + c), [1., second][k]);
                    space.push(term);
                    mode.push(term);
                }
                add(0, false, mode);
            }

            for c in 0..n {
                let gate = base + 3 + c;
                visits.push((gate, 1.));
                cost[gate] = 1. + ((seed + c + v * 3) % 6) as f64;
                add(
                    0,
                    false,
                    vec![(gate, -(cap as f64)), (x(v, c), 1.), (x(v, n + c), second)],
                );
            }

            add(if fixed { cap } else { 0 }, false, space.clone());
            add(if fixed { cap } else { 0 }, false, space);
        }
    }

    if blocked {
        add(0, false, visits);
    }

    if fixed {
        // Vehicle discovery may visit later dates first. The dynamic
        // program and its predecessor table still use calendar order.
        low.reverse();
        high.reverse();

        for (i, _, _) in &mut rows {
            *i = low.len() - 1 - *i;
        }
    }

    let build = if seed.is_multiple_of(2) {
        Problem::minimize
    } else {
        for c in &mut cost {
            *c = -*c;
        }
        Problem::maximize
    };

    let p = build(
        cost,
        Csr::from_triplets(low.len(), count, rows).unwrap(),
        Bounds::new(low, high).unwrap(),
        Bounds::new(vec![0.; count], upper).unwrap(),
    )
    .unwrap();

    (p, ids, empty)
}

#[test]
fn shared_capacity_survives_removal_of_the_unpriced_switch() {
    for seed in 0..32 {
        let mut previous = None;

        for fixed in [false, true] {
            let (p, ids, empty) = vehicles(5, seed, fixed, false);
            let (floor, point, _) = evaluate(&p, &ids, || false);
            let point = point.unwrap();
            assert_eq!(point.violation, 0.);
            let cost = p.sense().sign() * point.objective;
            assert!(cost < empty);
            assert!(floor.unwrap() <= cost);

            if let Some(other) = previous {
                assert_eq!(cost, other);
            }
            previous = Some(cost);
            assert!(evaluate(&p, &ids, || true).1.is_none());
            let (q, ids, _) = vehicles(5, seed, fixed, true);
            assert!(evaluate(&q, &ids, || false).1.is_none());
        }
    }
}

#[test]
fn shared_stop_subsets_charge_once_and_reject_unpaid_capacity() {
    for seed in 0..64 {
        let mut previous = None;

        for fixed in [false, true] {
            let (p, ids, empty) = vehicles(2, seed, fixed, false);
            let plan =
                solve(&p, &ids, || false).unwrap_or_else(|| panic!("seed {seed} fixed {fixed}"));
            assert_eq!(plan.violation, 0.);
            let cost = p.sense().sign() * plan.objective;
            assert!(cost < empty);

            if let Some(other) = previous {
                assert_eq!(cost, other);
            }
            previous = Some(cost);
            let (q, ids, _) = vehicles(2, seed, fixed, true);
            assert!(solve(&q, &ids, || false).is_none());
        }
    }
}

#[test]
fn retry_small_calendars_when_whole_loads_do_not_fit() {
    let mut fractional = false;

    for seed in 0..32 {
        let mut previous = None;

        for fixed in [false, true] {
            let (p, ids, empty) = weighted_vehicles(2, seed, fixed, false, 3., 2);
            let answer =
                solve(&p, &ids, || false).unwrap_or_else(|| panic!("seed {seed} fixed {fixed}"));
            assert!(answer.violation <= 1e-12);
            let cost = p.sense().sign() * answer.objective;
            assert!(cost < empty);
            fractional |= cost.fract().abs() > 0.1;

            if let Some(other) = previous {
                assert_eq!(cost, other);
            }
            previous = Some(cost);
            let (q, ids, _) = weighted_vehicles(2, seed, fixed, true, 3., 2);
            assert!(solve(&q, &ids, || false).is_none());
        }
    }
    assert!(fractional);
}

#[test]
fn the_last_supplier_can_win_across_the_trace_word_boundary() {
    // At 64 × 64 states the last predecessor fits in exactly 16
    // bits with sixteen choices. A seventeenth needs another word.
    for n in [16, 17] {
        let gate = 2 + 2 * n;
        let count = gate + n;
        let mut cost = vec![0.; count];
        cost[..2].copy_from_slice(&[13., 11.]);
        let mut rows = vec![(0, 0, 1.), (1, 1, 1.)];
        let mut lo = vec![63., 63., f64::NEG_INFINITY];
        let mut hi = vec![63., 63., 1.];

        for i in 0..n {
            let j = 2 + 2 * i;
            cost[gate + i] = if i == n - 1 { 1. } else { 20. };
            rows.extend([
                (0, j, 1.),
                (1, j + 1, 1.),
                (2, gate + i, 1.),
                (3 + i, j, 1.),
                (3 + i, j + 1, 1.),
                (3 + i, gate + i, -1.),
            ]);
            lo.push(f64::NEG_INFINITY);
            hi.push(0.);
        }

        let mut upper = vec![f64::INFINITY; count];
        upper[gate..].fill(1.);
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(n + 3, count, rows).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; count], upper).unwrap(),
        )
        .unwrap();
        let point = solve(&p, &(gate..count).collect::<Vec<_>>(), || false).unwrap();
        assert_eq!(point.objective, 62. * 13. + 63. * 11. + 1.);
        assert_eq!(point.x[count - 1], 1.);
    }
}

#[test]
fn the_original_tree_does_not_repeat_a_failed_pricing_attempt() {
    let settings = Settings::default();

    for seed in 0..16 {
        let (p, ids, _) = vehicles(5, seed, false, false);
        let mut result =
            MilpSolution::presolve(super::super::MilpStatus::NodeLimit, Duration::ZERO);

        let start = Instant::now();
        let limits = (&settings, 10000);
        let _ = run(&p, &ids, limits, start, &mut result, true);
        let used = (result.nodes, result.iterations);
        assert!(used.0 > 0 && used.1 > 0);
        let trial = run(&p, &ids, limits, start, &mut result, false);
        assert_eq!((result.nodes, result.iterations), used);
        assert!(trial.first.is_some() && trial.point.is_some());
        // Only a point accepted by the surrounding search should
        // change its reported time to the first incumbent.
        assert!(result.first_incumbent_time.is_none());
    }
}

#[test]
fn duplicate_balance_rows_can_hide_a_free_slack_column() {
    use super::super::{MilpStatus, units};
    for seed in 0..16 {
        let (p, ids, _) = vehicles(2, seed, false, false);
        let reference = solve(&p, &ids, || false).unwrap();
        let mut upper = p.var_bounds().upper().to_vec();
        let mut objective = p.objective().to_vec();
        let mut rhs = Vec::new();
        let mut entries = Vec::new();

        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);
            let lo = p.row_bounds().lower()[i];
            let hi = p.row_bounds().upper()[i];
            let b = if hi.is_finite() { hi } else { lo };
            let slack = if lo == hi {
                None
            } else {
                upper.push(f64::INFINITY);
                objective.push(0.);
                Some((objective.len() - 1, if hi.is_finite() { 1. } else { -1. }))
            };

            for scale in [1., -3.] {
                let row = rhs.len();
                rhs.push(scale * b);

                for (&j, &v) in cols.iter().zip(a) {
                    entries.push((row, j as usize, scale * v));
                }
                if let Some((j, v)) = slack {
                    entries.push((row, j, scale * v));
                }
            }
        }
        let n = objective.len();
        let build = if seed % 2 == 0 {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let q = build(
            objective,
            Csr::from_triplets(rhs.len(), n, entries).unwrap(),
            Bounds::new(rhs.clone(), rhs).unwrap(),
            Bounds::new(vec![0.; n], upper).unwrap(),
        )
        .unwrap();

        let mut result = MilpSolution::presolve(MilpStatus::NodeLimit, Duration::ZERO);
        let mut floor = f64::NEG_INFINITY;
        let ok = units::trial(
            &q,
            &ids,
            units::Retry {
                settings: &Settings::default(),
                node_limit: 1,
                start: Instant::now(),
                tree: units::Tree::Disabled,
            },
            &mut result,
            &mut floor,
            &|_| {},
        )
        .unwrap();
        assert!(ok, "seed {seed}");
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.nodes, 0);
        let witness = result.incumbent.unwrap();
        assert_eq!(witness.violation, 0.);
        assert_eq!(witness.objective, reference.objective);
    }
}

#[test]
fn product_history_handles_more_trucks_than_the_subset_table() {
    for days in 7..=8 {
        for seed in 0..8 {
            let mut bill = None;

            for fixed in [false, true] {
                let (p, ids, empty) = weighted_vehicles(2, seed, fixed, false, 2., days);
                let answer = solve(&p, &ids, || false)
                    .unwrap_or_else(|| panic!("days {days} seed {seed} fixed {fixed}"));
                assert_eq!(answer.violation, 0.);
                let cost = p.sense().sign() * answer.objective;
                assert!(cost < empty);

                if let Some(other) = bill {
                    assert_eq!(cost, other);
                }
                bill = Some(cost);
            }
        }
    }
}

#[test]
fn shifted_dispatch_prices_match_enumeration_with_and_without_conflicts() {
    let ids = (8..14).collect::<Vec<_>>();
    let mut draw = crate::pdlp::milp::random_index(53651);

    for seed in 0..64 {
        for paired in 0..4 {
            let p = model(seed, paired, false);
            let mut prices = p.objective().to_vec();

            for c in &mut prices[..4] {
                *c = p.sense().sign() * draw(20) as f64;
            }

            let mut base = p.clone();
            base.set_objective(prices).unwrap();
            let shifted =
                crate::pdlp::milp::units::reprice(&base, |_| [-6.125, -0.5, 0.25, 8.5][draw(4)]);

            let point =
                solve(&shifted, &ids, || false).unwrap_or_else(|| panic!("{seed} {paired}"));
            assert_eq!(point.violation, 0.);
            assert_eq!(base.objective_value(&point.x), point.objective);
            assert_eq!(
                point.objective * base.sense().sign(),
                best(&base, paired, false)
            );
            assert!(solve(&shifted, &ids, || true).is_none());
        }
    }
}

#[test]
fn both_sides_of_a_delivery_recover_the_same_stock_and_demand_cost() {
    let mut draw = crate::pdlp::milp::random_index(89731);

    for seed in 0..40 {
        for fixed in [false, true] {
            let (p, ids, _) = vehicles(2, seed, fixed, false);
            let expected = solve(&p, &ids, || false).unwrap().objective;
            let shifted =
                crate::pdlp::milp::units::reprice(&p, |_| [-8., -3.5, 0.125, 4.25][draw(4)]);

            let point = solve(&shifted, &ids, || false).unwrap_or_else(|| panic!("{seed} {fixed}"));
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, expected);
            assert_eq!(p.objective_value(&point.x), expected);
            let (blocked, ids, _) = vehicles(2, seed, fixed, true);
            let blocked = crate::pdlp::milp::units::reprice(&blocked, |i| i as f64 * 0.25 - 2.125);
            assert!(solve(&blocked, &ids, || false).is_none());
        }
    }
}

#[test]
fn no_shifted_solution_if_a_charge_is_lost_to_rounding() {
    let ids = (8..14).collect::<Vec<_>>();
    let p = model(2, 1, false);
    let shifted = crate::pdlp::milp::units::reprice(&p, |_| -1.25);

    for cost in [f64::from_bits(1), 0.125_f64.next_up(), -1.] {
        let mut trial = shifted.clone();
        let mut prices = trial.objective().to_vec();
        prices[8] = cost;
        trial.set_objective(prices).unwrap();
        assert!(solve(&trial, &ids, || false).is_none());
    }

    let trial = shifted.with_offset(1e30).unwrap();
    assert!(solve(&trial, &ids, || false).is_none());
}
