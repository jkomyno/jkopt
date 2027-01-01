use super::super::{Fleet, K, N, NONE, Order, Path, Plan};
use super::Reach;
use crate::pdlp::milp::random_index;

fn order(source: usize, target: usize) -> Order {
    Order {
        source,
        target,
        size: 1,
        protected: 0,
        flow: [NONE; N * N],
    }
}

#[test]
fn compare_required_stops_with_all_simple_paths_on_four_vertices() {
    for mask in 0u32..1 << 12 {
        let mut o = order(0, 3);
        let mut bit = 1;

        for i in 0..4 {
            for j in 0..4 {
                if i != j {
                    if mask & bit != 0 {
                        o.flow[i * N + j] = 0;
                    }
                    bit <<= 1;
                }
            }
        }

        let mut common = 0xf;
        let mut sample = None;

        for mid in [&[][..], &[1], &[2], &[1, 2], &[2, 1]] {
            let seq = [&[0], mid, &[3]].concat();

            if seq.windows(2).all(|p| o.flow[N * p[0] + p[1]] != NONE) {
                common &= seq.iter().fold(0, |bits, &v| bits | 1u32 << v);
                sample = Some(seq);
            }
        }

        if let Some(seq) = sample {
            let stops: Vec<_> = seq.into_iter().filter(|v| common >> v & 1 != 0).collect();
            let arcs = stops
                .windows(2)
                .fold(0, |bits, p| bits | 1u64 << (N * p[0] + p[1]));
            assert_eq!(o.stages(), arcs, "graph {mask}");
        }
    }
}

// Independent shortest distances on a separate stop layer per carrier.
// Only the unprotected stops have zero-cost edges between layers.
fn distance(plan: &Plan, order: &Order, n: usize) -> Option<usize> {
    let vertices = n * plan.count;
    let mut d = vec![100; vertices];

    for k in 0..plan.count {
        d[k * n + order.source] = 0;
    }
    for _ in 0..vertices {
        let mut changed = false;

        for (k, path) in plan.paths[..plan.count].iter().enumerate() {
            for v in 0..n {
                let base = d[k * n + v];

                for u in 0..n {
                    let e = v * N + u;

                    if path.links >> e & 1 != 0 && order.flow[e] != NONE && d[k * n + u] > base + 1
                    {
                        d[k * n + u] = base + 1;
                        changed = true;
                    }
                }
                if order.protected >> v & 1 == 0 {
                    for l in 0..plan.count {
                        if d[l * n + v] > base {
                            d[l * n + v] = base;
                            changed = true;
                        }
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }

    (0..plan.count)
        .map(|k| d[k * n + order.target])
        .min()
        .filter(|&v| v < 100)
}

#[test]
fn propagate_different_transfer_and_link_permissions_together() {
    let mut draw = random_index(57192);
    let mut found = 0;

    for _ in 0..256 {
        let n = 2 + draw(N - 1);
        let k = 1 + draw(K);
        let mut plan = Plan {
            paths: [Path::default(); K],
            count: k,
        };

        let mut all = 0;

        for p in &mut plan.paths[..k] {
            let mut stops: [_; N] = std::array::from_fn(|i| i);

            for j in 1..n {
                stops.swap(j, draw(j + 1));
            }
            p.start = stops[0] as u8;
            p.len = n as u8;

            for step in stops[..n].windows(2) {
                p.links |= 1 << (step[0] * N + step[1]);
            }
            all |= p.links;
        }

        let mut f = Fleet {
            orders: Vec::new(),
            capacity: 4,
            n,
            vehicles: vec![],
            limits: vec![],
            split: vec![],
            transfers: 0,
        };

        let mut total = 0;

        for _ in 0..32 {
            let u = draw(n);
            let v = (1 + u + draw(n - 1)) % n;
            let mut o = order(u, v);
            o.protected = draw(256) as u8;

            for (e, x) in o.flow.iter_mut().enumerate() {
                if all >> e & 1 != 0 && draw(6) != 0 {
                    *x = 0;
                }
            }

            if let Some(len) = distance(&plan, &o, n) {
                total += len;
                f.orders.push(o);
            }
        }

        if f.orders.is_empty() {
            continue;
        }
        let r = Reach::new(&f);
        assert_eq!(r.minimum(&plan, total as u64), Some(total));
        assert_eq!(r.minimum(&plan, total as u64 - 1), None);
        f.orders[0].flow.fill(NONE);
        assert_eq!(Reach::new(&f).minimum(&plan, u64::MAX), None);
        found += 1;
    }
    assert!(found >= 240);
}
