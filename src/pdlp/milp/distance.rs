//! A Plotkin bound for uniform set packings. Column labels are a
//! heuristic. The proof checks every short pair against an actual row.

use super::{Incumbent, Problem, binary, candidate};

/// Look for the even subsets of a set of coordinates. In the graph
/// joining labels two bits apart, neighbors of the origin represent
/// pairs. Two such pairs are adjacent when they share one coordinate.
fn labels(graph: &[usize], bits: usize) -> Option<Vec<usize>> {
    let degree = bits * (bits - 1) / 2;
    let near = |j: usize| &graph[j * degree..(j + 1) * degree];
    let first = near(0);
    let adjacent = |i: usize, j: usize| near(i).binary_search(&j).is_ok();
    let &a = first.first()?;
    let &b = first.iter().find(|&&j| adjacent(a, j))?;

    // The common neighbors of two intersecting pairs in this layer
    // are the rest of their star and one isolated opposite edge.
    let mut star = vec![a, b];

    for &j in first {
        if adjacent(a, j)
            && adjacent(b, j)
            && first
                .iter()
                .any(|&k| adjacent(a, k) && adjacent(b, k) && adjacent(j, k))
        {
            star.push(j);
        }
    }

    if star.len() != bits - 1 {
        return None;
    }

    let mut words = vec![0_usize; graph.len() / degree];

    for (i, &j) in star.iter().enumerate() {
        words[j] = 1 | (2 << i);
    }
    for &j in first {
        if words[j] == 0 {
            for &k in &star {
                if adjacent(j, k) {
                    words[j] |= words[k] & !1;
                }
            }
        }
        if words[j].count_ones() != 2 {
            return None;
        }
    }

    // A larger subset is the union of its immediate predecessors.
    for size in (4..=bits).step_by(2) {
        for j in 1..words.len() {
            if words[j] == 0 {
                let union = near(j)
                    .iter()
                    .map(|&k| words[k])
                    .filter(|v| v.count_ones() as usize == size - 2)
                    .fold(0, |a, b| a | b);

                if union != 0 && union.count_ones() as usize != size {
                    return None;
                }
                words[j] = union;
            }
        }
    }

    Some(words)
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();
    let a = p.constraints();

    if !n.is_power_of_two() || !(32..=2048).contains(&n) || a.nrows() != n || ids.len() != n {
        return None;
    }
    let bits = n.ilog2() as usize + 1;
    let distance = bits.div_ceil(2);
    let cost = p.objective()[0];
    let width = a.row(0).0.len();

    if !(bits + 1).is_multiple_of(4)
        || !(2..=64).contains(&width)
        || cost * p.sense().sign() >= 0.
        || !p.objective().iter().all(|&v| v == cost)
        || !p.row_bounds().upper().iter().all(|&v| v == 1.)
        || !(0..n).all(|i| a.row(i).0.len() == width)
        || !a.values().iter().all(|&v| v == 1.)
        || !binary(p, ids)
    {
        return None;
    }

    let columns = a.transpose();
    let count = |j: usize, counts: &mut [usize]| {
        counts.fill(0);

        for &r in columns.row(j).0 {
            for &k in a.row(r as usize).0 {
                counts[k as usize] += 1;
            }
        }
        counts[j] = 0;
    };

    let mut counts = vec![0; n];
    let degree = bits * (bits - 1) / 2;
    let mut graph = Vec::with_capacity(n * degree);

    for j in 0..n {
        if stop() || columns.row(j).0.len() != width {
            return None;
        }
        count(j, &mut counts);
        let peak = *counts.iter().max()?;
        let begin = graph.len();
        graph.extend((0..n).filter(|&k| counts[k] == peak));

        if peak == 0 || graph.len() - begin != degree {
            return None;
        }
    }

    let words = labels(&graph, bits)?;
    drop(graph);

    // For s selected columns each bit separates at most s²/4 pairs.
    // If every compatible pair differs in at least d bits, then
    // d*s*(s-1)/2 <= bits*s²/4, hence s <= 2d when bits = 2d-1.
    let mut index = vec![None; 1 << bits];

    for (j, &word) in words.iter().enumerate() {
        if stop() || index[word].replace(j).is_some() {
            return None;
        }
        count(j, &mut counts);

        for (k, &other) in words[..j].iter().enumerate() {
            if counts[k] == 0 && ((word ^ other).count_ones() as usize) < distance {
                return None;
            }
        }
    }

    // Try the origin and a cyclic orbit of distinct constant-weight
    // words. Only the original constraints decide feasibility.
    let rotate = |word: usize| (word >> 1) | ((word & 1) << (bits - 1));

    let mut chosen = vec![0.; n];

    for seed in 1_usize..1 << bits {
        if seed.count_ones() as usize != distance {
            continue;
        }
        // Equality requires every pair to attain the minimum distance.
        // By rotation it suffices to compare each shift with the seed.
        let mut word = seed;

        if !(1..bits).all(|_| {
            word = rotate(word);
            (seed ^ word).count_ones() as usize == distance
        }) {
            continue;
        }

        chosen.fill(0.);
        chosen[0] = 1.;

        for _ in 0..bits {
            chosen[index[word]?] = 1.;
            word = rotate(word);
        }
        if let Some(point) = candidate(p, chosen.clone(), ids, 0.) {
            return Some(point);
        }

        if stop() {
            break;
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn balls(bits: u32) -> Problem {
        let n = 1_usize << bits;
        let radius = bits / 4;
        let entries = (0..n).flat_map(|i| {
            (0..n)
                .filter(move |&j| (i ^ j).count_ones() <= radius)
                .map(move |j| ((17 * i + 7) % n, (31 * j + 9) % n, 1.))
        });
        Problem::maximize(
            vec![1.; n],
            Csr::from_triplets(n, n, entries).unwrap(),
            Bounds::at_most(vec![1.; n]).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn permuted_packings_reach_the_pair_counting_bound() {
        for bits in [6, 10] {
            let p = balls(bits);
            let ids: Vec<_> = (0..p.num_vars()).rev().collect();
            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(point.objective, f64::from(bits + 2));
            assert_eq!(point.violation, 0.);
            assert!(solve(&p, &ids, || true).is_none());
        }
    }

    #[test]
    fn even_label_length_cannot_use_the_odd_length_bound() {
        let p = balls(7);
        let ids: Vec<_> = (0..p.num_vars()).collect();
        assert!(solve(&p, &ids, || false).is_none());
    }

    #[test]
    fn the_orbit_must_respect_all_original_rows() {
        let mut p = balls(6);
        let ids: Vec<_> = (0..64).collect();
        p.set_row_bounds(Bounds::new(vec![1.; 64], vec![1.; 64]).unwrap())
            .unwrap();
        // Eight columns can cover only 56 rows.
        assert!(solve(&p, &ids, || false).is_none());
        p.set_row_bounds(Bounds::at_most(vec![2.; 64]).unwrap())
            .unwrap();
        assert!(solve(&p, &ids, || false).is_none());
    }
}
