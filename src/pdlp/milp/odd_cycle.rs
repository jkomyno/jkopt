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

                    if let Some(cut) = inequality(&mut cycle, x)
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

fn inequality(cycle: &mut [usize], x: &[f64]) -> Option<Cut> {
    let n = x.len();
    let mut rhs = (cycle.len() / 2) as f64;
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
