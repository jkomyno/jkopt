use super::*;
use crate::pdlp::milp::random_index;
use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

fn example(seed: usize) -> Layout {
    let n = 4 + seed % 2;
    let mut draw = random_index(seed as u64 + 14137);
    let mut axes: [Axis; 2] = Default::default();

    for axis in &mut axes {
        axis.width[0] = 3 + draw(3) as i32;

        for i in 1..n {
            axis.width[i] = 1 + draw(3) as i32;

            for j in 0..i {
                let w = if seed.is_multiple_of(9) && j == 0 {
                    0
                } else {
                    draw(10) as i64
                };
                axis.weight[i][j] = w;
                axis.weight[j][i] = w;
            }
        }
    }
    Layout { n, axes }
}

fn exhaustive(layout: &Layout) -> Option<i64> {
    fn visit(g: &Layout, pos: &mut [[i32; K]; 2], i: usize, total: i64, best: &mut i64) {
        if total >= *best {
            return;
        }

        if i == g.n {
            *best = total;
            return;
        }

        let [a, b] = &g.axes;

        for x in 0..=a.width[0] - a.width[i] {
            pos[0][i] = x;

            'next: for y in 0..=b.width[0] - b.width[i] {
                pos[1][i] = y;
                let mut value = total;

                for j in 0..i {
                    if j != 0
                        && (0..2).all(|k| {
                            let w = &g.axes[k].width;
                            pos[k][i] < pos[k][j] + w[j] && pos[k][j] < pos[k][i] + w[i]
                        })
                    {
                        continue 'next;
                    }
                    for (axis, z) in g.axes.iter().zip(pos.iter()) {
                        let delta = 2 * (z[i] - z[j]) + axis.width[i] - axis.width[j];
                        value += axis.weight[i][j] * i64::from(delta.abs());
                    }
                }
                visit(g, pos, i + 1, value, best);
            }
        }
    }

    let mut best = i64::MAX;
    visit(layout, &mut [[0; K]; 2], 1, 0, &mut best);
    (best != i64::MAX).then_some(best)
}

#[test]
fn odd_and_even_sides_and_directional_costs_agree_with_enumeration() {
    let mut feasible = 0;

    for seed in 0..256 {
        let layout = example(seed);
        let exact = exhaustive(&layout);
        feasible += usize::from(exact.is_some());
        let answer = layout.solve(&|| false).map(|p| p.0);
        assert_eq!(answer, exact, "seed {seed}");
    }
    assert!(feasible > 100 && feasible < 256);
}

fn encode(g: &Layout, seed: usize, wrong: bool) -> (Problem, Vec<usize>) {
    let mut draw = random_index(387203 + seed as u64);
    let mut cost = vec![];
    let mut lower = vec![];
    let mut upper = vec![];
    let mut add_col = |c: f64, l: f64, h: f64| {
        lower.push(l);
        upper.push(h);
        cost.push(c);
        cost.len() - 1
    };

    let mut q = [[None; K]; 2];
    let origin = |k: usize, i: usize| {
        if i == 0 {
            0
        } else if seed < 32 {
            [-3, 6][k]
        } else {
            ((17 * i + seed + 5 * k) % 13) as i32 - 6
        }
    };

    for (k, a) in g.axes.iter().enumerate() {
        for i in 1..g.n {
            q[k][i] = Some(add_col(
                0.,
                f64::from(origin(k, i)),
                f64::from(origin(k, i) + a.width[0] - a.width[i]),
            ));
        }
    }

    let (mut lo, mut hi, mut matrix) = (vec![], vec![], vec![]);
    let mut row = |rhs: f64, terms: &[(usize, f64)]| {
        let i = lo.len();
        let s = if draw(2) == 0 { -1. } else { 1. };
        lo.push(if s > 0. { rhs } else { f64::NEG_INFINITY });
        hi.push(if s < 0. { -rhs } else { f64::INFINITY });
        matrix.extend(terms.iter().map(|&(j, a)| (i, j, s * a)));
    };

    for i in 1..g.n {
        for j in 1..i {
            let mut group = vec![];

            for (k, axis) in g.axes.iter().enumerate() {
                for (u, v) in [(i, j), (j, i)] {
                    let z = add_col(0., 0., 1.);
                    let zero = seed >= 96 && (z + seed) % 3 == 1;
                    let sign = if zero { -1. } else { 1. };
                    let slack = if zero { 0. } else { 50. };

                    group.push((z, sign));
                    row(
                        f64::from(axis.width[u] + origin(k, v) - origin(k, u)) - slack,
                        &[
                            (q[k][u].unwrap(), -1.),
                            (q[k][v].unwrap(), 1.),
                            (z, -50. * sign),
                        ],
                    );
                }
            }

            let rhs = 1. - group.iter().filter(|(_, v)| *v < 0.).count() as f64;
            row(rhs, &group);
        }
    }

    let mut corrupt = wrong;

    for (k, a) in g.axes.iter().enumerate() {
        for i in 1..g.n {
            for j in 0..i {
                if a.weight[i][j] == 0 {
                    continue;
                }
                let d = add_col(a.weight[i][j] as f64, 0., f64::INFINITY);
                let rhs = f64::from(a.width[i] - a.width[j]) / 2.
                    + f64::from(origin(k, j) - origin(k, i));

                for s in [-1., 1.] {
                    let mut terms = vec![(d, 1.), (q[k][i].unwrap(), -s)];

                    if let Some(t) = q[k][j] {
                        terms.push((t, s));
                    }
                    row(rhs * s + if corrupt { 0.25 } else { 0. }, &terms);
                    corrupt = false;
                }
            }
        }
    }

    let ids = (0..2 * (g.n - 1) * (g.n - 1)).collect();
    let n = cost.len();
    let p = Problem::minimize(
        cost,
        Csr::from_triplets(lo.len(), n, matrix).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(lower, upper).unwrap(),
    )
    .unwrap();
    (p, ids)
}

#[test]
fn both_distance_signs_and_a_valid_lift_are_required() {
    for seed in 0..192 {
        let layout = example(seed);
        let Some(expected) = exhaustive(&layout) else {
            continue;
        };

        let (p, ids) = encode(&layout, seed, false);
        assert!(trial(&p, &ids, &|| true).is_none());
        let point = trial(&p, &ids, &|| false).unwrap_or_else(|| panic!("seed {seed}"));
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, expected as f64 / 2.);
        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal, "seed {seed}");
        assert_eq!(result.nodes, 0);
        assert_eq!(result.best_bound, Some(point.objective));
        let (p, ids) = encode(&layout, seed, true);
        assert!(read::Model::parse(&p, &ids).is_none());
    }
}
