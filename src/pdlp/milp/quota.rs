//! Price a fixed number of selections across independent value rows.
//! Saturated assignment links can split that count into two quotas.

mod design;

use super::{Incumbent, Problem};
use std::collections::BTreeSet;

struct Partition {
    charge: i64,
    quota: usize,
    inside: Vec<bool>,
}

fn cheapest(mut losses: Vec<i64>, need: usize) -> Option<i64> {
    losses.sort_unstable();
    Some(losses.get(..need)?.iter().sum())
}

// If sum x_j <= z_j for each disjoint block, and the two totals are
// equal, every link is tight. Any union of complete blocks with a
// known assignment count then has the same count of selected z's.
fn split(
    selected: &[u32],
    need: usize,
    links: &[Vec<usize>],
    counts: &[(&[u32], usize)],
    loss: &[i64],
) -> Option<Partition> {
    let mut active = vec![false; loss.len()];
    let mut size = 0;

    for &j in selected {
        let block = &links[j as usize];

        if block.is_empty() {
            return None;
        }
        for &x in block {
            if std::mem::replace(&mut active[x], true) {
                return None;
            }

            size += 1;
        }
    }

    if !counts.iter().any(|&(cols, k)| {
        k == need && cols.len() == size && cols.iter().all(|&j| active[j as usize])
    }) {
        return None;
    }

    let mut used = vec![false; loss.len()];
    let mut quota = 0;

    for &(cols, k) in counts {
        if cols.len() == size
            || !cols
                .iter()
                .all(|&j| active[j as usize] && !used[j as usize])
        {
            continue;
        }

        quota += k;

        for &j in cols {
            used[j as usize] = true;
        }
    }

    let mut inside = Vec::new();
    let mut outside = Vec::new();

    for &j in selected {
        let j = j as usize;
        let block = &links[j];
        let included = used[block[0]];

        if block.iter().any(|&x| used[x] != included) {
            return None;
        }

        if included {
            inside.push(loss[j]);
        } else {
            outside.push(loss[j]);
        }
    }

    Some(Partition {
        charge: cheapest(inside, quota)? + cheapest(outside, need.checked_sub(quota)?)?,
        quota,
        inside: used,
    })
}

pub(super) fn evaluate(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<(f64, Option<Incumbent>)> {
    let n = p.num_vars();
    let c = p.objective();
    let rows = p.row_bounds();

    if n > 100_000
        || p.num_rows() > 100_000
        || p.constraints().nnz() > 500_000
        || ids.len() >= n
        || p.offset() != 0.
        || !c.iter().any(|&v| v != 0.)
        || c.iter().any(|v| v.abs() > 1000. || v.fract() != 0.)
        || stop()
    {
        return None;
    }
    let mut binary = vec![false; n];

    for &j in ids {
        if c[j] != 0. || p.var_bounds().lower()[j] != 0. || p.var_bounds().upper()[j] != 1. {
            return None;
        }
        binary[j] = true;
    }

    let mut counts = Vec::new();

    let mut links = vec![Vec::new(); n];

    let mut definitions = vec![None; n];
    let mut units = BTreeSet::new();

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, v) = p.constraints().row(i);
        let (l, u) = (rows.lower()[i], rows.upper()[i]);

        if cols.len() < 2 || !u.is_finite() {
            continue;
        }

        if l == u
            && u >= 1.
            && u <= cols.len() as f64
            && u.fract() == 0.
            && v.iter().all(|&x| x == 1.)
            && cols.iter().all(|&j| binary[j as usize])
        {
            counts.push((cols, u as usize));

            if u == 1. {
                units.insert(cols);
            }
        } else if u == 0.
            && l == 0.
            && v.iter().all(|x| x.fract() == 0. && x.abs() <= 1e6)
            && let Some(k) = cols.iter().position(|&j| c[j as usize] != 0.)
            && v[k].abs() == 1.
            && cols
                .iter()
                .enumerate()
                .all(|(t, &j)| t == k || binary[j as usize])
        {
            definitions[cols[k] as usize] = Some((i, k));
        }

        if u == 0.
            && cols.iter().all(|&j| binary[j as usize])
            && let Some(k) = v.iter().position(|&x| x == -1.)
            && v.iter().enumerate().all(|(t, &x)| t == k || x == 1.)
        {
            let j = cols[k] as usize;

            if cols.len() > links[j].len() + 1 {
                links[j] = cols
                    .iter()
                    .map(|&x| x as usize)
                    .filter(|&x| x != j)
                    .collect();
            }
        }
    }

    // Substitute each priced column, then subtract the minimum
    // cost of its exactly-one row. The remaining losses are additive,
    // even if several definitions use the same selector. At most
    // 500,000 terms contribute at most 2e9 each, below 2^53.
    let mut base = 0;

    let mut loss = vec![0; n];

    for (j, &price) in c.iter().enumerate() {
        if price == 0. {
            continue;
        }

        let (i, k) = definitions[j]?;
        let (cols, v) = p.constraints().row(i);
        let mut keys = cols.to_vec();
        keys.remove(k);

        if !units.contains(keys.as_slice()) {
            return None;
        }

        let weight = -(p.sense().sign() * price * v[k]) as i64;
        let terms = cols
            .iter()
            .zip(v)
            .filter(|&(&x, _)| x as usize != j)
            .map(|(&x, &a)| (x as usize, weight * a as i64));
        let min = terms.clone().map(|(_, v)| v).min()?;
        base += min;

        for (x, value) in terms {
            loss[x] += value - min;
        }
    }

    if stop() {
        return None;
    }

    let mut best = 0;
    let mut candidate = None;

    for &(cols, k) in &counts {
        if !cols.iter().any(|&j| loss[j as usize] > 0) {
            continue;
        }

        let charge = cheapest(cols.iter().map(|&j| loss[j as usize]).collect(), k)?;

        if charge > best {
            best = charge;
            candidate = Some((cols, k));
        }
    }

    let mut point = None;

    if let Some((cols, k)) = candidate
        && let Some(partition) = split(cols, k, &links, &counts, &loss)
    {
        best = best.max(partition.charge);
        let data = design::Data {
            selected: cols,
            need: k,
            links: &links,
            definitions: &definitions,
            partition,
        };
        point = design::trial(p, ids, data, &stop);
    }
    Some(((base + best) as f64, point))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn bound(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<f64> {
        evaluate(p, ids, stop).map(|r| r.0)
    }

    fn selection(total: f64, loss: [i32; 4]) -> Problem {
        let mut entries = Vec::new();
        let mut rhs = Vec::new();

        for (j, delta) in loss.into_iter().enumerate() {
            entries.extend([
                (2 * j, j, 1.),
                (2 * j, j + 4, 1.),
                (2 * j + 1, j + 12, 1.),
                (2 * j + 1, j + 4, -1.),
                (2 * j + 1, j, -1. - f64::from(delta)),
            ]);
            rhs.extend([1., 0.]);
        }
        for j in 0..4 {
            entries.extend([
                (8, j, 1.),
                (9, j + 8, 1.),
                (11 + j, j + 8, 1.),
                (11 + j, j, -1.),
            ]);
        }
        entries.extend([(10, 8, 1.), (10, 9, 1.)]);
        rhs.extend([2., total, 1., 0., 0., 0., 0.]);
        let mut lower = rhs.clone();
        lower[11..].fill(f64::NEG_INFINITY);
        let mut cost = vec![0.; 16];
        cost[12..].fill(1.);
        let mut hi = vec![1.; 16];
        hi[12..].fill(100.);

        Problem::minimize(
            cost,
            Csr::from_triplets(15, 16, entries).unwrap(),
            Bounds::new(lower, rhs).unwrap(),
            Bounds::new(vec![0.; 16], hi).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn only_saturated_blocks_transfer_an_assignment_quota() {
        let ids = (0..12).collect::<Vec<_>>();
        let loss = [1, 2, 6, 9];
        let tight = selection(2., loss);
        assert_eq!(bound(&tight, &ids, || false), Some(11.));
        assert!(bound(&tight, &ids, || true).is_none());
        let loose = selection(1., loss);
        assert_eq!(bound(&loose, &ids, || false), Some(7.));
    }

    #[test]
    fn compare_selection_costs_with_every_assignment() {
        let ids = (0..12).collect::<Vec<_>>();

        for mask in 0..81 {
            let loss = std::array::from_fn(|j| [0, 3, 7][(mask / 3usize.pow(j as u32)) % 3]);

            for total in [1., 2.] {
                let p = selection(total, loss);
                let lower = bound(&p, &ids, || false).unwrap();

                for selected in 0_u32..16 {
                    if selected.count_ones() != 2 {
                        continue;
                    }

                    for assigned in 0_u32..16 {
                        if assigned.count_ones() != total as u32
                            || assigned & !selected != 0
                            || (assigned & 3).count_ones() != 1
                        {
                            continue;
                        }

                        let value = 4 + loss
                            .iter()
                            .enumerate()
                            .filter(|&(j, _)| selected & (1 << j) != 0)
                            .map(|(_, x)| x)
                            .sum::<i32>();
                        assert!(lower <= f64::from(value));
                    }
                }
            }
        }
    }
}
