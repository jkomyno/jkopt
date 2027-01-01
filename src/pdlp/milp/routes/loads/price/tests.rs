use super::super::{N, NONE, Order};
use super::{Budget, Fleet, Outcome, Paths};
use crate::pdlp::milp::random_index;

fn det([a, b, c]: [[i64; 3]; 3]) -> i64 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

// Three orders with two alternatives each. Let x_i be the cargo on
// the second alternative. The other amount is size_i - x_i. Enumerate
// every vertex of this bounded three-dimensional polytope, retaining
// the common determinant for exact feasibility and price comparisons.
fn vertices(paths: &Paths, f: &Fleet) -> Option<(i64, i64)> {
    let size: [_; 3] = std::array::from_fn(|i| i64::from(f.orders[i].size));
    let mut rows = Vec::new();

    for i in 0..3 {
        let mut unit = [0; 3];
        unit[i] = 1;
        rows.push((unit, size[i]));
        unit[i] = -1;
        rows.push((unit, 0));
    }

    for k in 0..paths.count {
        let mut room = i64::from(f.capacity);
        let row = std::array::from_fn(|i| {
            let x = paths.options(i);
            let start = i64::from(x[0] >> k & 1);
            room -= size[i] * start;
            i64::from(x[1] >> k & 1) - start
        });
        rows.push((row, room));
    }

    let mut best = None;

    for i in 0..rows.len() {
        for j in 0..i {
            for k in 0..j {
                let active = [rows[i], rows[j], rows[k]];
                let a = active.map(|r| r.0);
                let d = det(a);

                if d == 0 {
                    continue;
                }

                let num: [_; 3] = std::array::from_fn(|col| {
                    let mut b = a;

                    for row in 0..3 {
                        b[row][col] = active[row].1;
                    }
                    d.signum() * det(b)
                });

                let d = d.abs();

                if rows
                    .iter()
                    .any(|&(r, h)| r.into_iter().zip(num).map(|(x, y)| x * y).sum::<i64>() > h * d)
                {
                    continue;
                }

                let volume = size.iter().product::<i64>();
                let value = (0..3)
                    .map(|i| {
                        let x = paths.options(i);
                        let base = i64::from(x[0].count_ones());
                        let extra = i64::from(x[1].count_ones()) - base;
                        base * d * volume + extra * num[i] * (volume / size[i])
                    })
                    .sum::<i64>();

                let den = volume * d;

                if best.is_none_or(|(p, q)| value * q < p * den) {
                    best = Some((value, den));
                }
            }
        }
    }

    best
}

#[test]
fn check_capacity_contradictions_and_fractional_bounds_against_all_vertices() {
    let mut draw = random_index(194112);
    let mut counts = [0; 4];

    for _ in 0..1024 {
        let orders = (0..3)
            .map(|_| Order {
                size: 1 + draw(9) as u32,
                source: 0,
                target: 1,
                protected: 0,
                flow: [NONE; N * N],
            })
            .collect();

        let f = Fleet {
            orders,
            capacity: 3 + draw(12) as u32,
            n: 2,
            vehicles: vec![],
            limits: vec![],
            split: vec![],
            transfers: 0,
        };
        let mut paths = Paths::new(&f);
        paths.count = 5;

        for i in 0..3 {
            let mut alternatives = [1 + draw(31) as u32, 1 + draw(31) as u32];
            alternatives.sort_by_key(|p| p.count_ones());
            paths.paths.extend(alternatives);
            paths.offsets[i + 1] = paths.paths.len();
        }

        let best = vertices(&paths, &f);
        let b = &mut Budget {
            nodes: u64::MAX,
            pivots: u64::MAX,
            left: 1 << 24,
            stop: &|| false,
        };

        // Exercise the residual LP independently even on the
        // small problems already closed by a capacity check.
        let mut work = Budget {
            nodes: 1,
            pivots: 1000,
            left: 1 << 24,
            stop: &|| false,
        };
        let answer = paths.split(&f, &mut work).expect("small residual LP");
        assert_eq!(work.nodes, 0);

        match (answer, best) {
            (None, None) => {}
            (Some(load), Some((num, den))) => assert_eq!(load.cost.num * den, load.cost.den * num),
            _ => panic!("inconsistent feasibility"),
        }

        let used = 1000 - work.pivots;
        assert!(paths.split(&f, &mut work).is_none());

        if used != 0 {
            work.nodes = 1;
            work.pivots = used - 1;
            assert!(paths.split(&f, &mut work).is_none());
            assert_eq!(work.pivots, 0);
        }

        match paths.price(&f, None, true, b).unwrap() {
            Outcome::Impossible => {
                assert_eq!(best, None);
                counts[0] += 1;
            }
            Outcome::Bound(cost) => {
                if let Some((num, den)) = best {
                    assert!(cost.num * den <= cost.den * num);
                }

                counts[1] += 1;
            }
            Outcome::Exact(flow) => {
                let flow = flow.clone();
                let (num, den) = best.unwrap();
                assert_eq!(flow.cost.num * den, flow.cost.den * num);
                counts[2 + usize::from(flow.cost.den > 1)] += 1;
                let mut loads = [0; 5];
                let mut volumes = [0; 3];

                for part in &flow.parts[..flow.count] {
                    assert!(paths.options(part.order).contains(&part.path));
                    volumes[part.order] += part.amount;

                    for (k, v) in loads.iter_mut().enumerate() {
                        *v += part.amount * (part.path >> k & 1);
                    }
                }
                assert!(loads.into_iter().all(|v| v <= f.capacity * flow.scale));
                assert!(
                    volumes
                        .into_iter()
                        .eq(f.orders.iter().map(|o| o.size * flow.scale))
                );
            }
        }
    }
    assert_eq!(counts[1], 0, "{counts:?}");
    assert!(counts[0] > 0 && counts[2] > 0 && counts[3] > 0);
}
