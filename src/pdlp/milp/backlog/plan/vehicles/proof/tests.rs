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

fn budget() -> Budget<'static> {
    Budget {
        nodes: u64::MAX,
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
    assert!(!ready(f.days, &b));
    b.nodes = 10000;
    b.iterations = 0;
    assert!(!ready(f.days, &b));
    b.iterations = 1;
    assert!(price(&f, &mut b).is_none());
    assert_eq!(b.iterations, 0);
    let mut b = budget();
    b.stop = &|| true;
    assert!(price(&f, &mut b).is_none());
    let mut b = budget();
    assert!(price(&f, &mut b).unwrap() > 0.);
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
        c.profiles(days, allow, p, |plan, gain| {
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
    }
}
