use super::*;
use crate::pdlp::milp::{
    Instant,
    backlog::{read::orders, tests::vehicles},
};

fn fleet(seed: usize) -> Fleet {
    let (p, ids, _) = vehicles(5, seed, false, false);
    let o = orders(&p, &ids, false, &|| false).unwrap();
    Fleet::read(&p, &o).unwrap()
}

pub(super) fn budget() -> Budget<'static> {
    Budget {
        nodes: u64::MAX,
        tolerance: 1e-8,
        proof_only: false,
        iterations: u64::MAX,
        start: Instant::now(),
        first: None,
        stop: &|| false,
    }
}

#[test]
fn fees_and_classes_must_describe_the_same_carriers() {
    for seed in 0..64 {
        let mut f = fleet(seed);
        let x = Trucks::read(&f).unwrap();
        assert_eq!(x.days, 2);
        assert!(x.classes.iter().all(|c| c.customers.len() == 5));
        let j = f.groups[0].first;
        let gate = f.stops[j].gate;
        f.stops[j].gate = f.stops[j + 1].gate;
        assert!(Trucks::read(&f).is_none());
        f.stops[j].gate = gate;
        let k = f.groups[1].first;
        f.stops[k].mode = -f.stops[k].mode;
        assert!(Trucks::read(&f).is_none());
        f.stops[k].mode = 0;
        assert!(Trucks::read(&f).is_none());
    }
}

#[test]
fn pricing_never_spends_a_short_tree_or_reports_a_partial_partition() {
    let f = fleet(3);
    let mut b = budget();
    b.nodes = 1;
    assert!(Trucks::prepare(&f, &b).is_none());
    b.nodes = 10000;
    b.iterations = 0;
    assert!(Trucks::prepare(&f, &b).is_none());
    b.iterations = 1;
    assert!(price(&Trucks::read(&f).unwrap(), &f, &mut b, 256).is_none());
    assert_eq!(b.iterations, 0);
    let mut b = budget();
    b.stop = &|| true;
    assert!(price(&Trucks::read(&f).unwrap(), &f, &mut b, 256).is_none());
    let mut b = budget();
    assert!(
        price(&Trucks::read(&f).unwrap(), &f, &mut b, 256)
            .unwrap()
            .0
            > 0.
    );
    assert!(b.nodes < u64::MAX && b.iterations < u64::MAX);
}

// Price every demand independently by trying each service date.
// This also checks the profit and load sent to the restricted LP.
#[test]
fn all_profiles_match_independent_delivery_dates() {
    for seed in 0..128 {
        let days = 1 + seed % 6;
        let allow = (seed * 37 + 51) as u16 & ((1 << days) - 1);
        let mut c = Customer {
            count: 1 + seed % 4,
            ..Default::default()
        };

        let mut p = Prices::default();

        for t in 0..days {
            c.fee[0][t] = (1 + (t + seed) % 7) as i64;
            c.fee[1][t] = (1 + (2 * t + seed) % 11) as i64;
            p.truck[t] = ((t * 233 + seed * 3) % 591) as i64;
        }
        for (i, u) in c.items.iter_mut().take(c.count).enumerate() {
            u.stock = (seed + i) % 3;
            u.weight = (seed % 7 + i + 1) as i64;
            p.stock[u.stock] = ((i * 401 + seed * 7) % 1673) as i64;

            for t in 0..days {
                u.demand[t] = ((i * 2 + t * 3 + seed) % 5) as i64;
                u.saved[t] = ((days - t) * (1 + (seed + i) % 7)) as i64;
            }
        }

        let mut seen = std::collections::BTreeSet::new();
        let mut all = Vec::new();
        c.profiles(days, allow, p, i64::MAX, |plan, gain| {
            all.push((plan, gain));
            assert_eq!(plan.cheap & !allow, 0);
            assert_eq!(plan.cheap & plan.full, 0);
            assert!(seen.insert((plan.cheap, plan.full)));
            let mut exact = 0;

            for t in 0..days {
                if plan.visits(t) {
                    exact -= c.fee[usize::from(!plan.small(t))][t] * UNIT;
                }

                for u in c.products() {
                    let profit = (t..days)
                        .filter(|&j| plan.visits(j))
                        .map(|j| {
                            let toll = if plan.small(j) {
                                p.truck[j] * u.weight
                            } else {
                                0
                            };
                            u.saved[j] * UNIT - p.stock[u.stock] - toll
                        })
                        .max()
                        .unwrap_or(0)
                        .max(0);
                    exact += u.demand[t] * profit;
                }
            }
            assert_eq!(gain, exact);
            let d = c.usage(days, plan, p);
            let paid = d
                .goods
                .iter()
                .zip(p.stock)
                .chain(d.volume.iter().zip(p.truck))
                .map(|(q, r)| q * r)
                .sum::<i64>();
            assert_eq!(d.profit * UNIT - paid, exact);
        });
        assert_eq!(
            seen.len(),
            3usize.pow(allow.count_ones()) << (days - allow.count_ones() as usize)
        );
        let top = all.iter().map(|(_, v)| *v).max().unwrap();

        for room in [1, UNIT - 1, UNIT, UNIT + 1, 21 * UNIT] {
            let mut kept = Vec::new();
            c.profiles(days, allow, p, room, |plan, gain| {
                if top - gain < room {
                    kept.push((plan, gain));
                }
            });
            assert!(
                kept.iter()
                    .copied()
                    .eq(all.iter().copied().filter(|(_, v)| top - v < room))
            );
        }
    }
}

#[test]
fn transport_cost_matches_all_two_by_two_allocations() {
    let mut f = flow::Flow::default();

    for seed in 0i64..512 {
        f.clear();

        let caps = [seed % 4, (seed / 4) % 4, (seed / 16) % 4, (seed / 64) % 4];
        let costs = [
            (seed * 3) % 19 - 12,
            (seed * 7) % 13 - 10,
            (seed * 11) % 23 - 17,
            (seed * 17) % 11 - 6,
        ];

        for i in 0..2 {
            f.arc(0, 2 + i, caps[i], 0);
            f.arc(4 + i, 1, caps[2 + i], 0);
        }

        let mut arcs = [0; 4];

        for (i, &cost) in costs.iter().enumerate() {
            arcs[i] = f.arc(2 + i / 2, 4 + i % 2, 3, cost);
        }

        let mut best = 0;

        for a in 0..=caps[0].min(caps[2]) {
            for b in 0..=(caps[0] - a).min(caps[3]) {
                for c in 0..=caps[1].min(caps[2] - a) {
                    for d in 0..=(caps[1] - c).min(caps[3] - b) {
                        best = best.min(a * costs[0] + b * costs[1] + c * costs[2] + d * costs[3]);
                    }
                }
            }
        }

        let base = 1000;
        assert_eq!(f.cost(base, &mut budget()), Some(base + best));
        assert_eq!(
            arcs.iter()
                .zip(costs)
                .map(|(&edge, rate)| f.amount(edge) * rate)
                .sum::<i64>(),
            best
        );
    }

    let mut b = budget();
    b.iterations = 0;
    f.clear();
    f.arc(0, 1, 1, -1);
    assert!(f.cost(0, &mut b).is_none());
    assert_eq!(b.nodes, u64::MAX - 1);
}

pub(super) fn single_date(seed: i64) -> Trucks {
    let mut data = Trucks {
        days: 1,
        classes: Default::default(),
        scale: 6,
        capacity: [[1 + seed % 5; 3]; PERIODS],
        large: [2 + seed / 5 % 5; PERIODS],
        regular: [1 + seed % 2; PERIODS],
    };

    for (i, g) in data.classes.iter_mut().enumerate() {
        let mut c = Customer {
            count: 1,
            ..Default::default()
        };

        let k = i as i64;
        c.fee[0][0] = 1 + (seed * 7 + 3 * k) % 11;
        c.fee[1][0] = 1 + (seed * 11 + 5 * k) % 13;
        let item = &mut c.items[0];
        item.stock = i;
        item.weight = 2 + k;
        item.demand[0] = 1 + (seed / 7 + k) % 4;
        item.saved[0] = 1 + (3 * seed + 11 * k) % 23;
        g.weight[i] = item.weight;
        g.demand[i] = item.demand[0];
        g.supply[i] = 1 + (seed / 11 + 3 * k) % 5;
        g.base = item.demand[0] * item.saved[0];
        g.customers.push(c);
    }
    data
}

#[test]
fn incompatible_cargo_bounds_allow_split_loads_and_fractional_units() {
    let mut w = search::Workspace::default();

    for seed in 0..768 {
        let data = single_date(seed);
        // Give every available vehicle to either customer or neither.
        // Several stops on the same date can split a delivery.
        let mut best = i64::MAX;

        for mut choice in 0..3u32.pow(1 + data.regular[0] as u32) {
            let mut space = [0; 2];
            let mut bill = 0;

            for k in 0..=data.regular[0] {
                let id = (choice % 3) as usize;
                choice /= 3;

                if id == 2 {
                    continue;
                }
                let c = &data.classes[id].customers[0];
                space[id] += if k == 0 {
                    data.capacity[0][0]
                } else {
                    data.large[0]
                };

                bill += c.fee[usize::from(k != 0)][0] * data.scale;
            }
            for (i, g) in data.classes.iter().enumerate() {
                let item = g.customers[0].items[0];
                let delivered = space[i].min(g.supply[i].min(g.demand[i]) * item.weight);
                bill +=
                    g.base * data.scale - delivered * item.saved[0] * (data.scale / item.weight);
            }
            best = best.min(bill);
        }
        let offers = data.offers(&mut budget()).unwrap();
        let (value, _) = data.search(&offers, &mut w, &mut budget());
        assert!(offers.floor() * data.scale <= best * UNIT);
        // With only one customer on each side and a single date,
        // there are no other inventory or packing relaxations.
        let mut cutoff = best;
        let floor = offers.floor() * data.scale / UNIT;

        for g in &data.classes {
            let c = &g.customers[0];
            let p = &c.items[0];

            if p.weight * p.demand[0].min(g.supply[p.stock]) > data.large[0] {
                cutoff = cutoff.min(floor + c.fee[0][0].min(c.fee[1][0]) * data.scale);
            }
        }
        assert_eq!(value, cutoff, "seed {seed}");

        if seed < 100 {
            for nodes in 0..=5 {
                let mut b = budget();
                b.nodes = nodes;
                let mut scratch = search::Workspace::default();
                let (partial, witness) = data.search(&offers, &mut scratch, &mut b);
                assert!(
                    partial <= value,
                    "{partial} > {value} at seed {seed}, limit {nodes}"
                );
                assert!(b.nodes <= nodes);

                if let Some([a, c]) = witness {
                    assert!(partial <= a.bill + c.bill);
                }
            }
        }
    }
}

#[test]
fn interrupted_scans_keep_the_loads_of_the_last_complete_pair() {
    let mut partial = 0;

    // Tight vehicles and higher stop charges create competing
    // schedules. Interrupt between finding a pair and proving it.
    for seed in 0..64 {
        let f = fleet(seed);
        let mut data = Trucks::read(&f).unwrap();
        data.regular = [2; PERIODS];

        for g in &mut data.classes {
            for c in &mut g.customers {
                for t in 0..data.days {
                    c.fee[0][t] += 13;
                    c.fee[1][t] += 21;
                }
            }
        }

        for t in 0..data.days {
            data.capacity[t] = [1 + (seed + t) as i64 % 2, 3, 3];
            data.large[t] = 3;
        }
        let all = data.offers(&mut budget()).unwrap();
        let (best, _) = data.search(&all, &mut search::Workspace::default(), &mut budget());

        for cap in 1..=8 {
            let mut w = search::Workspace::default();
            let mut b = budget();
            b.nodes = cap;
            let (bound, answer) = data.search(&all, &mut w, &mut b);
            let Some([a, c]) = answer else { continue };

            if a.direct {
                continue;
            }

            partial += usize::from(bound < best);
            let class = &data.classes[0];
            let trip = assign::Trip {
                trucks: &data,
                class,
                reserved: c.regular(),
                plan: a,
                fixed: 0,
            };
            let mut cost = trip.base();

            for (j, customer) in class.customers.iter().enumerate() {
                for (k, item) in customer.products().iter().enumerate() {
                    let mut due = 0;

                    for t in 0..data.days {
                        due += item.demand[t] * item.weight;

                        if a.stops[j].visits(t) {
                            let q = i64::from(w.loads[j * PRODUCTS + k][t]);
                            due -= q;
                            assert!(due >= 0);
                            cost -= q * item.saved[t] * (data.scale / item.weight);
                        }
                    }
                }
            }
            assert_eq!(cost, a.bill, "seed {seed}, cap {cap}");
        }
    }
    assert!(partial > 0);
}

#[test]
fn an_unreserved_schedule_reuses_only_completed_flows_and_rechecks_the_limit() {
    let mut flow = flow::Flow::default();
    let mut history = dual::History::default();
    let mut fast = 0;

    for seed in 0..192 {
        let data = single_date(seed);
        let mut first = assign::Unreserved::new(&data);

        for cheap in [true, false] {
            let mut plan = assign::Assignment::default();

            if cheap {
                plan.stops[0].cheap = 1;
            } else {
                plan.stops[0].full = 1;
            }
            let mut full = assign::Trip {
                trucks: &data,
                class: &data.classes[1],
                reserved: 0,
                plan,
                fixed: 0,
            };
            let reference = full
                .fit(&mut flow, &mut history, i64::MAX, &mut budget())
                .unwrap()
                .unwrap();

            let mut b = budget();
            let hit = first
                .fit(plan, &mut flow, &mut history, reference.bill + 1, &mut b)
                .unwrap()
                .unwrap();
            assert_eq!(hit.bill, reference.bill);
            assert_eq!(hit.direct, b.nodes == u64::MAX);
            fast += usize::from(b.nodes == u64::MAX);
            b.nodes = 0;
            b.iterations = 0;
            assert!(
                first
                    .fit(plan, &mut flow, &mut history, hit.bill, &mut b)
                    .unwrap()
                    .is_none()
            );
            let again = first
                .fit(plan, &mut flow, &mut history, hit.bill + 1, &mut b)
                .unwrap()
                .unwrap();
            assert_eq!(again.bill, hit.bill);
            assert_eq!(again.direct, hit.direct);
        }
    }
    assert!(fast > 0 && fast < 384);
}

#[test]
fn independent_shipments_replay_without_lp_credit_and_recheck_the_cost() {
    let mut positive = 0;

    for seed in 0..32 {
        let mut f = fleet(seed);

        for vehicle in &mut f.vehicles {
            vehicle.free = 1024;
        }
        let data = Trucks::read(&f).unwrap();
        let mut pair = [assign::Assignment::default(); 2];

        for (i, plan) in pair.iter_mut().enumerate() {
            for p in &mut plan.stops[..data.classes[i].customers.len()] {
                // Both classes visit on the last day, on different trucks.
                if i == 0 {
                    p.cheap = 2;
                } else {
                    p.full = 2;
                }
            }
            let trip = assign::Trip {
                trucks: &data,
                class: &data.classes[i],
                reserved: 0,
                plan: *plan,
                fixed: 0,
            };
            *plan = trip.independent(|_, _, _| {}).unwrap().0;
            assert!(plan.direct);
        }

        let mut b = budget();
        b.nodes = 0;
        let mut w = search::Workspace::default();
        let x = data.lift(&f, &pair, &mut w, &mut b, 256).unwrap();
        positive += usize::from(f.stops.iter().any(|s| x[s.columns[0] as usize] > 0.));
        assert_eq!(b.nodes, 0);
        pair[0].bill += 1;
        assert!(data.lift(&f, &pair, &mut w, &mut b, 256).is_none());
    }
    assert!(positive > 0);
}

#[test]
fn a_regular_vehicle_cannot_split_a_single_stop() {
    let mut data = single_date(1);
    data.large[0] = 5;
    let g = &mut data.classes[0];
    g.weight[0] = 2;
    g.supply[0] = 6;
    g.base = 0;
    g.customers.clear();

    let mut plan = assign::Assignment::default();

    for stop in plan.stops.iter_mut().take(3) {
        let mut c = Customer {
            count: 1,
            ..Default::default()
        };
        c.fee[1][0] = 1;
        c.items[0].weight = 2;
        c.items[0].demand[0] = 2;
        c.items[0].saved[0] = 6;
        g.base += 12;
        g.customers.push(c);
        stop.full = 1;
    }
    let mut trip = assign::Trip {
        trucks: &data,
        class: &data.classes[0],
        reserved: 0,
        plan,
        fixed: 0,
    };

    let mut f = flow::Flow::default();
    let mut b = budget();
    // Two trucks can take volumes 4 and 5. The aggregated bill
    // would fit 10 by splitting a stop across the two trucks.
    let mut h = dual::History::default();
    let mut loads = assign::Loads::default();
    let answer = trip
        .fit_into(&mut f, &mut h, i64::MAX, &mut b, Some(&mut loads))
        .unwrap()
        .unwrap();
    assert_eq!(answer.bill, (3 + 3 * 3) * 6);
    assert!(!answer.direct);
    let mut used = [0; 2];

    for j in 0..3 {
        let q = loads[j * PRODUCTS][0];
        assert!(q <= 4);
        used[usize::from(answer.second[0] & (1 << j) != 0)] += q;
    }

    used.sort_unstable();
    assert_eq!(used, [4, 5]);
    assert_ne!(answer.second[0], 0);

    // All partitions cost at least this much, even though the
    // pooled truck capacity would permit a lower bill. This check
    // must work with a cold price history and no flow LP left.
    b.nodes = 0;
    let mut cold = dual::History::default();
    assert!(matches!(
        trip.fit(&mut f, &mut cold, answer.bill, &mut b),
        Some(None)
    ));
    assert!(
        trip.fit(&mut f, &mut cold, answer.bill + 1, &mut b)
            .is_none()
    );
    assert_eq!(b.nodes, 0);
    b.nodes = 1;
    assert!(trip.fit(&mut f, &mut h, i64::MAX, &mut b).is_none());
}

#[test]
fn split_prices_keep_every_partition_that_can_beat_the_cutoff() {
    let mut history = dual::History::default();
    let mut flow = flow::Flow::default();
    let mut budget = budget();
    let mut rejected = 0;

    for seed in 0..96 {
        let f = fleet(seed);
        let mut data = Trucks::read(&f).unwrap();
        let day = seed % 2;
        data.regular[day] = 2;

        for g in &data.classes {
            let mut plan = assign::Assignment::default();
            let mask = (1u16 << g.customers.len()) - 1;

            for (j, p) in plan.stops.iter_mut().take(g.customers.len()).enumerate() {
                p.full = 1 << day;

                match (seed + j) % 3 {
                    0 => p.full |= 1 << (1 - day),
                    1 => p.cheap |= 1 << (1 - day),
                    _ => (),
                }
            }
            let mut trip = assign::Trip {
                trucks: &data,
                class: g,
                reserved: ((seed % 2) as u16) << (1 - day),
                plan,
                fixed: 1 << day,
            };

            let mut best = i64::MAX;
            let mut costs = Vec::new();

            for part in 0..=mask {
                trip.plan.second[day] = part as u8;
                let x = trip
                    .fit(&mut flow, &mut history, i64::MAX, &mut budget)
                    .unwrap()
                    .unwrap();
                best = best.min(x.bill);
                costs.push(x.bill);
            }
            trip.fixed = 0;
            trip.plan.second[day] = 0;
            let unrestricted = trip
                .fit(&mut flow, &mut history, i64::MAX, &mut budget)
                .unwrap()
                .unwrap();
            assert_eq!(unrestricted.bill, best);
            assert_eq!(history.excludes(&trip, best + 1, &mut budget), Some(false));

            for cutoff in [best, best + 1, trip.base()] {
                if history.excludes(&trip, cutoff, &mut budget).unwrap() {
                    assert!(best >= cutoff);
                }
                let allowed = history
                    .splits(&trip, cutoff, day, mask, &mut budget)
                    .unwrap();

                for part in assign::partitions(mask) {
                    if !allowed[usize::from(part)] {
                        assert!(costs[usize::from(part)] >= cutoff);
                        rejected += 1;
                    }
                }
            }
        }
    }
    assert!(rejected > 0);
}

#[test]
fn proportional_rows_can_use_independent_space_units() {
    for seed in 0..32 {
        let mut f = fleet(seed);
        let before = Trucks::read(&f).unwrap();
        let factor = |i: usize| [2, 3, 5, 7][i % 4];

        for (i, v) in f.vehicles.iter_mut().enumerate() {
            v.free *= factor(i);
        }

        for s in &mut f.stops {
            for w in &mut s.weight {
                *w *= factor(s.vehicle);
            }
        }
        let after = Trucks::read(&f).unwrap();

        for (a, b) in before.classes.iter().zip(&after.classes) {
            for (x, y) in a.customers.iter().zip(&b.customers) {
                for (p, q) in x.products().iter().zip(y.products()) {
                    for t in 0..before.days {
                        for j in 0..=before.regular[t] as usize {
                            assert_eq!(
                                before.capacity[t][j] * q.weight,
                                after.capacity[t][j] * p.weight
                            );
                        }
                    }
                }
            }
        }

        let j = f.groups[1].first;
        f.stops[j].weight[0] += 1;
        assert!(Trucks::read(&f).is_none());
    }
}

#[test]
fn reserve_an_initial_price_and_reconstruction_for_both_classes() {
    let f = fleet(3);
    let mut b = budget();
    b.nodes = 4;
    assert!(Trucks::prepare(&f, &b).is_some());
    b.nodes -= 1;
    assert!(Trucks::prepare(&f, &b).is_none());
    let mut data = Trucks::read(&f).unwrap();
    data.capacity = [[1 << 20; 3]; PERIODS];
    data.regular = [2; PERIODS];

    for c in &mut data.classes {
        c.supply = [0; PRODUCTS];
        c.demand = [0; PRODUCTS];
        c.demand[0] = 1;
    }
    assert!(data.independent(&f));
    data.classes[0].demand[1] = 1;
    assert!(!data.independent(&f));
}

#[test]
fn shared_tariffs_recover_every_restricted_profit() {
    for seed in 0..96 {
        let mut data = single_date(seed);
        data.days = 1 + seed as usize % 6;
        let mut p = Prices::default();

        for (i, side) in data.classes.iter_mut().enumerate() {
            for j in 0..3 {
                let mut c = Customer {
                    count: 1 + (seed as usize + j) % PRODUCTS,
                    ..Default::default()
                };

                for t in 0..data.days {
                    let k = seed + (j * 73 + i * 275 + t * 11) as i64;
                    c.fee[0][t] = 3 + k % 16;
                    c.fee[1][t] = 1 + 3 * k % 13;
                    p.truck[t] = 73 * k % 900;

                    for (id, item) in c.items.iter_mut().enumerate().take(c.count) {
                        let amount = k + (id * 17) as i64;
                        item.stock = i;
                        item.weight = 2 + i as i64;
                        item.demand[t] = amount % 4;
                        item.saved[t] = (12 + k % 18) * (data.days - t) as i64;
                        side.base += item.demand[t] * item.saved[t];
                        p.stock[i] = 13 * amount % 875;
                    }
                }
                side.customers.push(c);
            }
        }

        for side in &data.classes {
            let mut values = vec![0; 1 << data.days];
            side.reprice(&data, p, &mut values, &mut budget()).unwrap();

            for (mask, &v) in values.iter().enumerate() {
                let allow = mask as u16;
                let mut exact = side.base * UNIT - p.rebate(side, &data, allow);

                for c in &side.customers {
                    let mut top = 0;
                    c.profiles(data.days, allow, p, i64::MAX, |_, cost| top = top.max(cost));
                    exact -= top;
                }
                assert_eq!(v, exact, "seed {seed}, mask {mask}");
            }

            let mut b = budget();
            b.iterations = 0;
            assert!(side.reprice(&data, p, &mut values, &mut b).is_none());
        }
    }
}

#[test]
fn one_vehicle_clears_at_the_first_displaced_unit() {
    let mut flow = flow::Flow::default();
    let mut b = budget();
    let mut scarce = 0;

    for seed in 0..192 {
        let mut data = single_date(seed);
        data.regular[0] = 1;

        for g in &mut data.classes {
            g.supply = g.demand;
        }

        for g in &data.classes {
            for cheap in [false, true] {
                let mut history = dual::History::default();
                let mut trip = assign::Trip {
                    trucks: &data,
                    class: g,
                    plan: assign::Assignment::default(),
                    reserved: 0,
                    fixed: 0,
                };
                // Learn zero prices from a schedule without visits.
                trip.fit(&mut flow, &mut history, i64::MAX, &mut b)
                    .unwrap()
                    .unwrap();
                let cap = if cheap {
                    trip.plan.stops[0].cheap = 1;
                    data.capacity[0][0]
                } else {
                    trip.plan.stops[0].full = 1;
                    data.large[0]
                };

                let p = g.customers[0].items[0];
                let demand = p.demand[0] * p.weight;
                let best = trip.base() - demand.min(cap) * p.saved[0] * (data.scale / p.weight);

                if demand > cap {
                    // One iteration can test the existing prices.
                    // Deriving an alternate tariff needs another step.
                    let mut short = budget();
                    short.iterations = 1;
                    assert_eq!(history.excludes(&trip, best, &mut short), None);
                    scarce += 1;
                }
                assert_eq!(history.excludes(&trip, best, &mut b), Some(true));
                assert_eq!(history.excludes(&trip, best + 1, &mut b), Some(false));
            }
        }
    }
    assert!(scarce > 0);
}

#[test]
fn transferred_prices_never_exclude_a_better_fractional_load() {
    let mut history = dual::History::default();
    let mut flow = flow::Flow::default();
    let mut b = budget();

    for seed in 0..256 {
        let d = single_date(seed);

        for g in &d.classes {
            let item = g.customers[0].items[0];
            let qty = g.supply[item.stock].min(g.demand[item.stock]);

            for cheap in [true, false] {
                for reserve in [0, 1] {
                    let mut trip = assign::Trip {
                        trucks: &d,
                        class: g,
                        reserved: reserve,
                        fixed: 0,
                        plan: assign::Assignment::default(),
                    };

                    if cheap {
                        trip.plan.stops[0].cheap = 1;
                    } else {
                        trip.plan.stops[0].full = 1;
                    }
                    // A single paid stop can use only one regular truck.
                    let available = if cheap {
                        d.capacity[0][0]
                    } else if d.regular[0] > i64::from(reserve) {
                        d.large[0]
                    } else {
                        0
                    };

                    let volume = available.min(qty * item.weight);
                    let exact = trip.base() - volume * item.saved[0] * (d.scale / item.weight);

                    assert_eq!(history.excludes(&trip, exact + 1, &mut b), Some(false));
                    let found = trip
                        .fit(&mut flow, &mut history, exact + 1, &mut b)
                        .unwrap()
                        .unwrap();
                    assert_eq!(found.bill, exact);

                    if cheap || d.regular[0] - i64::from(reserve) <= 1 {
                        assert_eq!(history.excludes(&trip, exact, &mut b), Some(true));
                    }
                }
            }
        }
    }
}

#[test]
fn later_shipments_can_replace_a_stop_after_prices_change() {
    let mut history = dual::History::default();
    let mut flow = flow::Flow::default();
    let mut b = budget();

    for seed in 0..32 {
        let d = Trucks::read(&fleet(seed)).unwrap();

        for g in &d.classes {
            for s in 0..16 {
                let mut trip = assign::Trip {
                    trucks: &d,
                    class: g,
                    reserved: (s % 4) as u16,
                    fixed: 0,
                    plan: assign::Assignment::default(),
                };

                for (j, p) in trip
                    .plan
                    .stops
                    .iter_mut()
                    .take(g.customers.len())
                    .enumerate()
                {
                    let code = (s * 5 + j * 7 + seed * 3) % 9;

                    for (t, choice) in [code / 3, code % 3].into_iter().enumerate() {
                        match choice {
                            1 => p.cheap |= 1 << t,
                            2 => p.full |= 1 << t,
                            _ => (),
                        }
                    }
                }
                let a = trip
                    .fit(&mut flow, &mut history, i64::MAX, &mut b)
                    .unwrap()
                    .unwrap();
                assert_eq!(history.excludes(&trip, a.bill + 1, &mut b), Some(false));
                assert_eq!(history.excludes(&trip, a.bill, &mut b), Some(true));
                let mut limited = budget();
                limited.iterations = 0;
                assert_eq!(history.excludes(&trip, a.bill, &mut limited), None);
            }
        }
    }
}

#[test]
fn every_free_truck_has_one_class_assignment() {
    let mut data = single_date(13);
    data.days = 3;
    // Keep each capacity contested so neither kind of visit
    // dominates another on these freely chosen calendars.
    data.capacity = [[1; 3]; PERIODS];
    let group = &mut data.classes[1];
    let mut added = Customer {
        count: 1,
        ..Default::default()
    };
    added.items[0].weight = 1;
    added.items[0].demand[1] = 3;
    added.items[0].saved = [19, 13, 5, 0, 0, 0, 0, 0];
    group.base += 39;
    group.customers.push(added);

    let mut screen = screen::Screen::default();
    let mut choices = Vec::new();
    let mut seen = std::collections::BTreeSet::new();

    for mask in 0..8 {
        screen
            .list(
                &data,
                1,
                mask,
                Prices::default(),
                i64::MAX / 4,
                &mut choices,
                &mut budget(),
            )
            .unwrap();

        for candidate in &choices {
            let [a, b, ..] = candidate.stops;
            assert_eq!(a.cheap | b.cheap, mask);
            assert!(seen.insert((a.cheap, a.full, b.cheap, b.full)));
        }
    }
    // Both clients independently choose no service, a regular truck
    // or the designated truck on each day, even for zero demand.
    assert_eq!(seen.len(), 3usize.pow(6));
}

#[test]
fn a_class_that_fits_everywhere_skips_the_master_lp() {
    let mut data = single_date(14);

    for side in &mut data.classes {
        side.supply = side.demand;
    }
    let cap = data.classes.iter().map(Class::volume).max().unwrap();
    data.capacity[0][0] = cap;
    let mut b = budget();
    let offers = data.offers(&mut b).unwrap();
    assert_eq!(b.nodes, u64::MAX);
    assert_eq!(offers.rows.len(), 2);
    // Each zero tariff is tested against every mask just once.
    assert_eq!(u64::MAX - b.iterations, 2);

    for row in &offers.rows {
        for (j, side) in data.classes.iter().enumerate() {
            let c = &side.customers[0];
            let bill = if j == usize::from(row.mask == 0) {
                c.fee[0][0].min(c.fee[1][0])
            } else {
                c.fee[1][0]
            };
            assert_eq!(row.bound[j], side.base.min(bill) * UNIT);
        }
    }

    // One contested resource takes scalar prices. A competing
    // stock limit and vehicle capacity still need a joint master.
    data.capacity[0][0] -= 1;
    data.offers(&mut b).unwrap();
    assert_eq!(b.nodes, u64::MAX);
    data.capacity[0][0] = 1;
    data.classes[1].supply[1] -= 1;
    data.offers(&mut b).unwrap();
    assert!(b.nodes < u64::MAX);
}

#[test]
fn the_first_overload_can_be_priced_without_a_flow() {
    let mut data = single_date(14);
    data.capacity[0][0] = 3;
    data.classes[0].supply = data.classes[0].demand;
    let p = data.classes[0].customers[0].items[0];
    let mut trip = assign::Trip {
        trucks: &data,
        class: &data.classes[0],
        reserved: 0,
        plan: assign::Assignment::default(),
        fixed: 0,
    };
    trip.plan.stops[0].cheap = 1;
    let bound = trip.base() - 3 * p.saved[0] * (data.scale / p.weight);
    let mut b = budget();
    b.nodes = 0;
    let mut history = dual::History::default();
    let mut flow = flow::Flow::default();
    assert!(matches!(
        trip.fit(&mut flow, &mut history, bound, &mut b),
        Some(None)
    ));
    assert!(
        trip.fit(&mut flow, &mut history, bound + 1, &mut b)
            .is_none()
    );
    b.nodes = 1;
    assert_eq!(
        trip.fit(&mut flow, &mut history, bound + 1, &mut b)
            .unwrap()
            .unwrap()
            .bill,
        bound
    );
}

#[test]
fn dated_volume_tracks_demand_until_stock_runs_out() {
    let mut data = single_date(14);
    data.days = 4;
    let group = &mut data.classes[0];
    group.supply[0] = 4;
    group.demand[0] = 7;
    group.customers[0].items[0].demand = [1, 0, 2, 4, 0, 0, 0, 0];
    assert_eq!(group.volumes(data.days), [2, 2, 6, 8, 0, 0, 0, 0]);
    assert_eq!(group.volume(), 8);
}

#[test]
fn future_orders_cannot_crowd_an_earlier_stop() {
    let mut data = single_date(14);
    data.days = 2;
    data.capacity[0][0] = 2;
    data.capacity[1][0] = 1;
    let group = &mut data.classes[0];
    group.supply = group.demand;
    group.base = 28;
    let p = &mut group.customers[0].items[0];
    p.demand = [1, 2, 0, 0, 0, 0, 0, 0];
    p.saved = [10, 9, 0, 0, 0, 0, 0, 0];
    let mut trip = assign::Trip {
        trucks: &data,
        class: &data.classes[0],
        reserved: 0,
        plan: assign::Assignment::default(),
        fixed: 0,
    };
    trip.plan.stops[0].cheap = 3;
    // One unit on the first date and half a unit on the second.
    let bill = trip.base() - (2 * 10 + 9) * (data.scale / 2);
    let mut b = budget();
    b.iterations = 2;
    let mut history = dual::History::default();
    assert_eq!(history.excludes(&trip, bill, &mut b), Some(true));
    assert_eq!(b.iterations, 0);
    assert_eq!(
        history.excludes(&trip, bill + 1, &mut budget()),
        Some(false)
    );
}

#[test]
fn one_resource_prices_match_all_two_date_profiles() {
    let mut work = master::Work::default();

    for seed in 0..96 {
        for stock in [false, true] {
            let mut data = single_date(seed);
            data.days = 2;
            let g = &mut data.classes[0];
            g.base = 0;
            g.customers.push(Customer {
                count: 1,
                ..Default::default()
            });
            g.demand[0] = 0;

            for (j, c) in g.customers.iter_mut().enumerate() {
                let k = seed + 3 * j as i64;
                let p = &mut c.items[0];
                p.weight = 2;
                p.demand = [1 + k % 5, 1 + (k * 3) % 4, 0, 0, 0, 0, 0, 0];
                p.saved = [13 + k % 9, 1 + (k * 5) % 9, 0, 0, 0, 0, 0, 0];

                for t in 0..2 {
                    g.demand[0] += p.demand[t];
                    g.base += p.demand[t] * p.saved[t];
                    c.fee[0][t] = 1 + (k + 7 * t as i64) % 11;
                    c.fee[1][t] = c.fee[0][t] + 5 + (k * 3) % 12;
                }
            }
            g.supply[0] = if stock {
                1 + seed % (g.demand[0] - 1)
            } else {
                g.demand[0]
            };

            data.capacity[0][0] = if stock { 128 } else { 1 };
            data.capacity[1][0] = 128;
            let g = &data.classes[0];
            let mut b = budget();
            b.nodes = 0;
            let best = g
                .price(&data, 3, Prices::default(), &mut work, &mut b)
                .unwrap();

            let tick = if stock { best.stock[0] } else { best.truck[0] };

            // The lower envelope is concave. Test both neighboring
            // ticks by independently enumerating all nine calendars.
            for x in (tick - 1).max(0)..=tick + 1 {
                let mut price = Prices::default();

                if stock {
                    price.stock[0] = x;
                } else {
                    price.truck[0] = x;
                }
                let mut value = g.base * UNIT - price.rebate(g, &data, 3);

                for c in &g.customers {
                    let mut top = 0;

                    for cheap in 0..4 {
                        for full in 0..4 {
                            if cheap & full == 0 {
                                top = top.max(c.evaluate(2, Plan { cheap, full }, price));
                            }
                        }
                    }
                    value -= top;
                }
                assert!(best.bound >= value, "{seed} {stock} {tick} {x}");

                if x == tick {
                    assert_eq!(best.bound, value);
                }
            }

            b.iterations = 0;
            assert!(
                g.price(&data, 3, Prices::default(), &mut work, &mut b)
                    .is_none()
            );
        }
    }
}

#[test]
fn stock_intervals_reproduce_best_calendar_and_quantity() {
    for seed in 0..384 {
        let days = 1 + seed % PERIODS;
        let allow = (seed * 177 + 93) as u16 & ((1 << days) - 1);
        let mut c = Customer {
            count: 1 + seed / 8 % PRODUCTS,
            ..Default::default()
        };

        let mut p = Prices::default();
        p.stock[1] = [0, UNIT, 3 * UNIT, 7 * UNIT - 5, 13 * UNIT, 1 << 31][seed / 5 % 6];

        for t in 0..days {
            c.fee[0][t] = ((seed + 7 * t) % 13) as i64;
            c.fee[1][t] = ((3 * seed + t) % 17) as i64;
        }
        for (i, u) in c.items.iter_mut().take(c.count).enumerate() {
            u.stock = (i + 1) % 2;
            u.weight = 1 + i as i64;
            let mut saved = 0;

            for t in (0..days).rev() {
                saved += ((seed * 7 + t * 23 + 3 * i) % 5) as i64;
                u.saved[t] = saved;
                u.demand[t] = ((seed + 5 * i + 2 * t) % 4) as i64;
            }
        }

        let mut top = (0, Plan::default());
        c.profiles(days, allow, p, 1, |plan, gain| {
            if gain > top.0 {
                top = (gain, plan);
            }
        });
        let used = c.usage(days, top.1, p).goods[1];
        assert_eq!(
            c.stock(days, allow, 1, p.stock[1]),
            (top.0, used),
            "seed {seed}"
        );
    }
}

#[test]
fn priced_visits_can_close_the_gap_before_listing_alternatives() {
    let mut data = single_date(14);

    for side in &mut data.classes {
        side.supply = side.demand;
    }

    data.capacity = [[128; 3]; PERIODS];
    data.large = [128; PERIODS];
    data.regular = [2; PERIODS];

    for fee in [1, 0] {
        data.classes[0].customers[0].fee[0][0] = fee;
        let offers = data.offers(&mut budget()).unwrap();
        let mut b = budget();
        b.nodes = 0;
        b.iterations = 2;
        let (bill, answer) = data.search(&offers, &mut search::Workspace::default(), &mut b);
        assert_eq!(bill * UNIT, offers.floor() * data.scale);
        assert_eq!(bill, answer.unwrap().iter().map(|p| p.bill).sum::<i64>());
        assert_eq!(b.iterations, 0);
        let mut short = budget();
        short.iterations = 1;
        let (_, incomplete) = data.search(&offers, &mut search::Workspace::default(), &mut short);
        assert!(incomplete.is_none());
    }
}

#[test]
fn free_stops_still_leave_room_for_a_proof_when_loads_fit() {
    let mut data = single_date(14);
    data.classes[0].customers[0].fee[0][0] = 0;
    data.capacity = [[128; 3]; PERIODS];
    data.large = [128; PERIODS];
    data.regular = [1; PERIODS];

    for side in &mut data.classes {
        side.supply = side.demand;
    }
    assert!(!data.roomy());
    let offers = data.offers(&mut budget()).unwrap();
    let (bill, answer) = data.search(&offers, &mut search::Workspace::default(), &mut budget());
    assert_eq!(bill * UNIT, offers.floor() * data.scale);
    assert_eq!(bill, answer.unwrap().iter().map(|p| p.bill).sum::<i64>());
}
