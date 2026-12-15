//! Each edge forbids selecting both endpoints. Summing around an odd
//! cycle counts every choice twice, so at most floor(length / 2) can hold.

use super::mir::Cut;

// Bound both the adjacency lists and the number of attempted tree walks.
pub(super) const MAX_EDGES: usize = 65_536;

// Vertex j denotes x[j], vertex n+j denotes 1-x[j].
pub(super) fn separate(x: &[f64], edges: &[(usize, usize)], stop: &dyn Fn() -> bool) -> Vec<Cut> {
    let mut cuts = Vec::new();

    if edges.len() < 3 || stop() {
        return cuts;
    }

    let mut neighbors = vec![Vec::new(); 2 * x.len()];

    for &(a, b) in edges {
        neighbors[a].push(b);
        neighbors[b].push(a);
    }

    let cliques = cliques(x, &mut neighbors, stop);

    if !cliques.is_empty() {
        return cliques;
    }

    let mut depth = vec![usize::MAX; neighbors.len()];

    let mut parent = vec![0; neighbors.len()];
    let mut queue = Vec::new();
    let mut cycle = Vec::new();

    for root in 0..neighbors.len() {
        if neighbors[root].is_empty() || depth[root] != usize::MAX {
            continue;
        }
        depth[root] = 0;
        queue.clear();
        queue.push(root);

        let mut head = 0;

        while head < queue.len() {
            if stop() {
                return cuts;
            }

            let u = queue[head];
            head += 1;

            for &v in &neighbors[u] {
                if depth[v] == usize::MAX {
                    depth[v] = depth[u] + 1;
                    parent[v] = u;
                    queue.push(v);
                } else if u < v && depth[u] == depth[v] {
                    // Equal-depth paths meet after the same number of steps.
                    // Omit their common prefix and keep the ancestor once.
                    let (mut a, mut b) = (u, v);

                    cycle.clear();

                    while a != b && cycle.len() < 30 {
                        cycle.extend([a, b]);
                        a = parent[a];
                        b = parent[b];
                    }
                    if a != b {
                        continue;
                    }
                    cycle.push(a);

                    let limit = (cycle.len() / 2) as f64;

                    if let Some(cut) = inequality(&mut cycle, x, limit)
                        && !cuts.contains(&cut)
                    {
                        cuts.push(cut);

                        if cuts.len() == 32 {
                            return cuts;
                        }
                    }
                }
            }
        }
    }

    cuts
}

// A set of mutually conflicting literals contributes at most one.
// Try high-valued literals first and leave triangles to the cycle walk.
fn cliques(x: &[f64], neighbors: &mut [Vec<usize>], stop: &dyn Fn() -> bool) -> Vec<Cut> {
    let n = x.len();
    let value = |j: usize| if j < n { x[j] } else { 1. - x[j - n] };
    let mut roots = Vec::new();

    for (j, row) in neighbors.iter_mut().enumerate() {
        row.sort_unstable();
        row.dedup();

        if row.len() >= 3 {
            roots.push(j);
        }
    }

    let priority = |a: &usize, b: &usize| value(*b).total_cmp(&value(*a));
    roots.sort_unstable_by(priority);

    let mut cuts = Vec::new();
    let mut work = 1usize << 18;
    let mut clique = Vec::new();

    for j in roots {
        if stop() {
            break;
        }

        let mut candidates = neighbors[j].clone();
        candidates.sort_unstable_by(priority);
        clique.clear();
        clique.push(j);

        for k in candidates {
            if work < clique.len() {
                return cuts;
            }
            work -= clique.len();

            if clique
                .iter()
                .all(|&i| i % n != k % n && neighbors[i].binary_search(&k).is_ok())
            {
                clique.push(k);
            }
        }

        if clique.len() > 3
            && let Some(cut) = inequality(&mut clique, x, 1.)
            && !cuts.contains(&cut)
        {
            cuts.push(cut);

            if cuts.len() == 32 {
                break;
            }
        }
    }

    cuts
}

fn inequality(cycle: &mut [usize], x: &[f64], mut rhs: f64) -> Option<Cut> {
    let n = x.len();

    let mut activity = 0.;
    cycle.sort_unstable_by_key(|&v| v % n);

    if cycle.windows(2).any(|pair| pair[0] % n == pair[1] % n) {
        return None;
    }
    for &v in cycle.iter() {
        if v < n {
            activity += x[v];
        } else {
            activity -= x[v - n];
            rhs -= 1.;
        }
    }
    if activity <= rhs + 1e-6 {
        return None;
    }

    let row = cycle
        .iter()
        .map(|&v| ((v % n) as u32, if v < n { 1. } else { -1. }))
        .unzip();

    Some((row, rhs))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_cliques_require_every_edge() {
        let n = 6;

        for signs in 0..1usize << n {
            let literal = |j: usize| j + n * ((signs >> j) & 1);

            for missing in [false, true] {
                let mut edges = Vec::new();

                for j in 0..n {
                    for i in 0..j {
                        if !missing || (i, j) != (0, 1) {
                            edges.push((literal(i), literal(j)));
                        }
                    }
                }

                let cuts = separate(&vec![0.5; n], &edges, &|| false);
                assert!(
                    cuts.iter()
                        .any(|((cols, _), _)| cols.len() == n - usize::from(missing))
                );

                for bits in 0..1usize << n {
                    let selected = bits ^ signs;

                    if selected.count_ones() > 1 && !(missing && selected == 3) {
                        continue;
                    }

                    for ((cols, weights), rhs) in &cuts {
                        let value = cols
                            .iter()
                            .zip(weights)
                            .filter(|(j, _)| bits >> **j & 1 == 1)
                            .map(|(_, w)| w)
                            .sum::<f64>();
                        assert!(value <= *rhs);
                    }
                }
            }
        }
    }
}
