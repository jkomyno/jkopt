//! Bounded primal search for wide, short set partitioning models.

use super::Column;

#[derive(Clone, Copy)]
struct State {
    left: u128,
    cost: i128,
    score: i128,
    pivot: u128,
    parent: usize,
    col: u32,
}

// Distribute the price of a column over its rows. Estimate the cost of
// finishing a partial cover by the cheapest compatible share at each row.
// Expand a row with the highest minimum share first.
fn estimate(left: u128, columns: &[(u128, i128)]) -> Option<(i128, u128)> {
    let mut remaining = left;
    let mut score = 0;

    for &(mask, share) in columns {
        if mask & !left != 0 {
            continue;
        }
        let new = mask & remaining;
        score += share * i128::from(new.count_ones());
        remaining ^= new;

        if remaining == 0 {
            return Some((score, new.isolate_lowest_one()));
        }
    }
    None
}

// The truncated column list and beam are heuristic. Only a complete cover
// can leave this function and it is checked against the original problem.
pub(super) fn cover<const N: usize>(
    columns: &[Column<N>],
    all: u128,
    stop: &impl Fn() -> bool,
) -> Option<Vec<u32>> {
    const WIDTH: usize = 256;
    let m = all.count_ones() as usize;
    let mut rows = vec![Vec::new(); m];
    let mut shares = Vec::new();

    for (k, col) in columns.iter().enumerate() {
        let mask = col.mask[0];

        if k >= m * 12 && mask.count_ones() != 1 {
            continue;
        }
        shares.push((mask, col.price / i128::from(mask.count_ones())));
        let mut bits = mask;

        while bits != 0 {
            rows[bits.trailing_zeros() as usize].push(col);
            bits &= bits - 1;
        }
    }

    shares.sort_unstable_by_key(|&(_, price)| price);
    let (_, pivot) = estimate(all, &shares)?;
    let mut beam = vec![State {
        left: all,
        cost: 0,
        score: 0,
        pivot,
        parent: 0,
        col: 0,
    }];

    let mut next = Vec::new();
    let mut path = Vec::new();
    let mut best = i128::MAX;
    let mut winner = None;
    let mut work = 0;

    while !beam.is_empty() {
        for state in beam.drain(..) {
            if stop() || work >= 150_000 {
                return winner;
            }

            let parent = path.len();
            path.push((state.parent, state.col));

            for col in rows[state.pivot.trailing_zeros() as usize]
                .iter()
                .filter(|c| c.mask[0] & !state.left == 0)
                .take(32)
            {
                let cost = state.cost + col.price;

                if cost >= best {
                    break;
                }

                let left = state.left ^ col.mask[0];

                if left == 0 {
                    let mut point = vec![col.index];
                    let mut j = parent;

                    while j != 0 {
                        point.push(path[j].1);
                        j = path[j].0;
                    }
                    winner = Some(point);
                    best = cost;
                    continue;
                }

                work += 1;

                if let Some((extra, pivot)) = estimate(left, &shares) {
                    next.push(State {
                        left,
                        cost,
                        score: cost + extra,
                        pivot,
                        parent,
                        col: col.index,
                    });
                }
            }
        }

        next.sort_unstable_by_key(|s| (s.left, s.cost, s.col, s.parent));
        next.dedup_by_key(|s| s.left);
        next.sort_unstable_by_key(|s| (s.score, s.left));
        next.truncate(WIDTH);
        std::mem::swap(&mut next, &mut beam);
    }

    winner
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reconstructs_disjoint_cover_and_obeys_deadline() {
        let columns = [(3, 0), (5, 1), (10, 2), (12, 6)].map(|(mask, price)| Column {
            mask: [mask],
            price,
            index: mask as u32,
        });
        let mut best = cover(&columns, 15, &|| false).unwrap();
        best.sort_unstable();
        assert_eq!(best, [5, 10]);
        assert_eq!(cover(&columns, 15, &|| true), None);
        assert_eq!(cover(&columns, 31, &|| false), None);
    }
}
