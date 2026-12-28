//! Recover a complete directed graph from two unlabelled partitions
//! of the link columns. Parallel links between vertices are allowed.

use super::{Problem, integral::Signs};

/// Each link appears in one outgoing and one incoming row. The only
/// incoming row disjoint from an outgoing row belongs to the same
/// vertex (there are no loops). The orientation is arbitrary.
pub(super) fn pairs(p: &Problem, rows: &[usize]) -> Option<Vec<[usize; 2]>> {
    let n = rows.len() / 2;

    if !(3..=32).contains(&n) || rows.len() != 2 * n {
        return None;
    }
    let mut signs = Signs::new(rows.len());

    let mut first = vec![usize::MAX; p.num_vars()];
    let mut adjacent = [0u64; 64];

    for (r, &i) in rows.iter().enumerate() {
        for &j in p.constraints().row(i).0 {
            let at = &mut first[j as usize];

            if *at == usize::MAX {
                *at = r;
            } else {
                let k = *at;

                if k == rows.len() || !signs.join(k, r, true) {
                    return None;
                }
                adjacent[k] |= 1 << r;
                adjacent[r] |= 1 << k;
                *at = rows.len();
            }
        }
    }

    if first.iter().any(|&i| i < rows.len()) {
        return None;
    }

    let right = (0..rows.len()).fold(0u64, |set, i| set | (u64::from(signs.root(i).1) << i));

    if right.count_ones() as usize != n {
        return None;
    }

    let mut pairs = Vec::with_capacity(n);
    let mut used = 0;

    for (r, &i) in rows.iter().enumerate() {
        if right & (1 << r) == 0 {
            let missing = right & !adjacent[r];

            if !missing.is_power_of_two() || used & missing != 0 {
                return None;
            }
            used |= missing;
            pairs.push([i, rows[missing.trailing_zeros() as usize]]);
        }
    }
    Some(pairs)
}
