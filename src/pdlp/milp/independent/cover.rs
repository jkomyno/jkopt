//! A clique covers at most one selected vertex. Round proposed clique
//! weights to nonnegative integers and pay for any uncovered residual
//! with singleton cliques. Only that integer sum enters the proof.

fn extend(
    edges: &[u64],
    vertices: &[usize],
    prefix: &mut Vec<usize>,
    mut allowed: u64,
    mut excluded: u64,
    rows: &mut Vec<Vec<usize>>,
    work: &mut usize,
) {
    if *work == 0 || rows.len() >= 4096 {
        return;
    }

    *work -= 1;

    if allowed == 0 {
        if excluded == 0 {
            rows.push(prefix.clone());
        }

        return;
    }

    let pivot = (allowed | excluded).trailing_zeros() as usize;
    let mut candidates = allowed & !edges[pivot];

    while candidates != 0 {
        let k = candidates.trailing_zeros() as usize;
        let bit = 1 << k;
        candidates ^= bit;
        prefix.push(vertices[k]);
        extend(
            edges,
            vertices,
            prefix,
            allowed & edges[k],
            excluded & edges[k],
            rows,
            work,
        );
        prefix.pop();
        allowed ^= bit;
        excluded |= bit;
    }
}

fn maximal(g: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut rows = Vec::new();
    let mut work = 65536;

    for (i, vertices) in g.iter().enumerate() {
        let mut allowed = 0;
        let mut excluded = 0;
        let mut edges = [0u64; 64];

        for (k, &j) in vertices.iter().enumerate() {
            if j > i {
                allowed |= 1 << k;
            } else {
                excluded |= 1 << k;
            }
            for (l, &u) in vertices.iter().enumerate() {
                if g[j].binary_search(&u).is_ok() {
                    edges[k] |= 1 << l;
                }
            }
        }

        extend(
            &edges,
            vertices,
            &mut vec![i],
            allowed,
            excluded,
            &mut rows,
            &mut work,
        );

        if work == 0 || rows.len() >= 4096 {
            break;
        }
    }

    rows
}

fn certify(rows: &[Vec<usize>], prices: &[f64], n: usize) -> usize {
    const UNIT: i64 = 1 << 24;
    let mut deficit = vec![UNIT; n];
    let mut cost = 0;

    for (row, &v) in rows.iter().zip(prices) {
        let weight = (v.clamp(0., 1.) * UNIT as f64).round() as i64;
        cost += weight;

        for &j in row {
            deficit[j] -= weight;
        }
    }

    cost += deficit.iter().map(|&d| d.max(0)).sum::<i64>();
    (cost / UNIT) as usize
}

pub(super) fn bound(g: &[Vec<usize>], lower: usize, step: &mut impl FnMut() -> bool) -> usize {
    let n = g.len();

    if n == lower {
        return n;
    }

    let rows = maximal(g);

    let mut count = vec![0; n];

    for row in &rows {
        for &j in row {
            count[j] += 1;
        }
    }

    let Some(lips) = rows
        .iter()
        .map(|r| r.iter().map(|&j| count[j]).sum::<i32>())
        .max()
    else {
        return n;
    };

    let mut y = vec![0.; rows.len()];
    let mut prices = y.clone();

    let mut slack = vec![0.; n];
    let mut best = n;

    // Accelerated projected gradient on the sum of clique prices
    // plus smoothed positive parts of the singleton deficits.
    for t in 0..2000 {
        if !step() {
            break;
        }

        let mu = 0.4 / (1. + (t / 100) as f64).powi(2);

        slack.fill(1.);

        for (r, &v) in rows.iter().zip(&y) {
            for &j in r {
                slack[j] -= v;
            }
        }

        for v in &mut slack {
            *v = (*v / mu).clamp(0., 1.);
        }

        for ((r, v), q) in rows.iter().zip(&mut y).zip(&mut prices) {
            let b = (*v + mu / f64::from(lips) * (r.iter().map(|&i| slack[i]).sum::<f64>() - 1.))
                .max(0.);
            *v = b + (b - *q) * (t as f64 / (t + 3) as f64);
            *q = b;
        }

        if t % 50 == 49 {
            best = best.min(certify(&rows, &prices, n));

            if best <= lower {
                break;
            }
        }
    }

    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_five_vertex_graphs_bracket_the_exhaustive_solution() {
        for edges in 0..1024 {
            let mut g = vec![Vec::new(); 5];
            let mut bit = 1;

            for i in 0..5 {
                for j in i + 1..5 {
                    if edges & bit != 0 {
                        g[i].push(j);
                        g[j].push(i);
                    }
                    bit <<= 1;
                }
            }

            let independent = |mask: u32| {
                g.iter().enumerate().all(|(i, row)| {
                    mask & (1 << i) == 0 || row.iter().all(|&j| mask & (1 << j) == 0)
                })
            };

            let optimum = (0..32u32)
                .filter(|&m| independent(m))
                .map(u32::count_ones)
                .max()
                .unwrap() as usize;

            let rows = maximal(&g);
            assert!(rows.iter().all(|r| {
                r.iter()
                    .all(|&i| r.iter().all(|&j| i == j || g[i].contains(&j)))
            }));
            let mut steps = 0;
            let upper = bound(&g, 0, &mut || {
                steps += 1;
                steps <= 100
            });
            assert!(upper >= optimum, "graph {edges}");
            let mut chosen = [false; 5];
            super::super::walk::improve(&g, &mut chosen, upper, 64, &|| false);
            let mask = chosen
                .iter()
                .enumerate()
                .fold(0, |m, (i, &v)| m | (u32::from(v) << i));
            assert!(independent(mask));
            assert_eq!(mask.count_ones() as usize, optimum);
        }
    }

    #[test]
    fn singleton_residuals_complete_partial_and_rounded_covers() {
        let rows = vec![vec![0, 1], vec![1, 2], vec![0, 2]];
        assert_eq!(certify(&rows, &[0.5; 3], 3), 1);
        assert_eq!(certify(&rows, &[f64::NAN, -1., 0.], 3), 3);
        assert_eq!(certify(&rows, &[1., 0., 0.], 4), 3);
    }
}
