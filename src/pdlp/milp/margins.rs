//! Fixed-cost binary groups. If disjoint cardinality equalities cover
//! every column and costs are constant within each group, every feasible
//! point has the same objective, including in the LP relaxation.

use super::{Incumbent, Problem, candidate};

fn groups(p: &Problem, used: &mut [bool], stop: &impl Fn() -> bool) -> Option<Vec<(usize, usize)>> {
    let mut covered = vec![false; p.num_vars()];
    let mut groups = Vec::new();
    let bounds = p.row_bounds();

    for (i, taken) in used.iter_mut().enumerate() {
        if i % 128 == 0 && stop() {
            return None;
        }
        if *taken || bounds.lower()[i] != bounds.upper()[i] {
            continue;
        }
        let (cols, values) = p.constraints().row(i);

        let Some(&first) = cols.first() else { continue };
        let sign = values[0];
        let count = sign * bounds.lower()[i];
        let cost = p.objective()[first as usize];

        if sign.abs() != 1.
            || count.fract() != 0.
            || !(0.0..=cols.len() as f64).contains(&count)
            || values.iter().any(|&v| v != sign)
            || cols
                .iter()
                .any(|&j| covered[j as usize] || p.objective()[j as usize] != cost)
        {
            continue;
        }
        for &j in cols {
            covered[j as usize] = true;
        }

        *taken = true;
        groups.push((i, count as usize));
    }

    covered.iter().all(|&v| v).then_some(groups)
}

pub(super) fn solve(p: &Problem, integers: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints();
    let vars = p.var_bounds();

    if integers.len() != n
        || n == 0
        || !(a.nnz() == n.checked_mul(2)? || a.nnz() == n.checked_mul(3)?)
        || vars.lower().iter().any(|&v| v != 0.)
        || vars.upper().iter().any(|&v| v != 1.)
    {
        return None;
    }

    let mut seen = vec![false; n];

    if integers
        .iter()
        .any(|&j| std::mem::replace(&mut seen[j], true))
    {
        return None;
    }

    let mut used = vec![false; m];
    let groups = groups(p, &mut used, &stop)?;

    if a.nnz() / n == 3 {
        return candidate(p, table(p, groups, used, stop)?, integers, 0.);
    }
    let mut x = vec![0.; n];

    // Assign each item to the most underfilled eligible quota.
    let mut quota = vec![None; n];
    let mut deficit = p.row_bounds().lower().to_vec();

    for (i, taken) in used.into_iter().enumerate() {
        if taken {
            continue;
        }

        let (cols, values) = a.row(i);

        for (&j, &v) in cols.iter().zip(values) {
            if v <= 0. || quota[j as usize].replace((i, v)).is_some() {
                return None;
            }
        }
    }

    for (i, count) in groups {
        if count != 1 || stop() {
            return None;
        }

        let &j = a.row(i).0.iter().max_by(|&&j, &&k| {
            let score =
                |col: u32| quota[col as usize].map_or(f64::NEG_INFINITY, |(row, _)| deficit[row]);
            score(j).total_cmp(&score(k))
        })?;

        let (row, weight) = quota[j as usize]?;
        deficit[row] -= weight;
        x[j as usize] = 1.;
    }

    // Failure only discards a heuristic. Check every original row,
    // including upper bounds, before using the fixed objective as a bound.
    candidate(p, x, integers, 0.)
}

// Intersect two partitions to form a binary table. For a third
// partition, each cell carries the index of one more required sum.
fn table(
    p: &Problem,
    mut rows: Vec<(usize, usize)>,
    mut used: Vec<bool>,
    stop: impl Fn() -> bool,
) -> Option<Vec<f64>> {
    let cols = groups(p, &mut used, &stop)?;
    let width = cols.len();
    let n = p.num_vars();

    if rows.len().checked_mul(width)? != n || width > 512 || rows.len() > 512 {
        return None;
    }

    let a = p.constraints();

    let mut tag = vec![usize::MAX; n];

    let mut deficit = vec![0_i32; used.len()];

    for (i, &taken) in used.iter().enumerate() {
        if taken {
            continue;
        }

        let (js, values) = a.row(i);
        let b = p.row_bounds().lower()[i];

        if b != p.row_bounds().upper()[i]
            || b.fract() != 0.
            || !(0.0..=js.len() as f64).contains(&b)
            || values.iter().any(|&v| v != 1.)
        {
            return None;
        }
        deficit[i] = b as i32;

        for &j in js {
            if std::mem::replace(&mut tag[j as usize], i) != usize::MAX {
                return None;
            }
        }
    }

    if tag.contains(&usize::MAX) {
        return None;
    }

    let mut axis = vec![0; n];
    let mut left = Vec::with_capacity(width);

    for (j, &(col, count)) in cols.iter().enumerate() {
        left.push(count);

        for &k in a.row(col).0 {
            axis[k as usize] = j;
        }
    }

    // Realize the first two margins by connecting high-degree rows
    // to columns with the largest remaining counts (Gale–Ryser).
    rows.sort_by_key(|&(_, count)| std::cmp::Reverse(count));
    let mut cells = vec![usize::MAX; n];

    let mut x = vec![0.; n];
    let mut order: Vec<_> = (0..width).collect();

    for (&(i, count), row) in rows.iter().zip(cells.chunks_exact_mut(width)) {
        if stop() || a.row(i).0.len() != width {
            return None;
        }
        for &k in a.row(i).0 {
            let k = k as usize;

            if std::mem::replace(&mut row[axis[k]], k) != usize::MAX {
                return None;
            }
        }

        order.sort_unstable_by_key(|&j| (std::cmp::Reverse(left[j]), -deficit[tag[row[j]]], j));

        for &j in &order[..count] {
            left[j] = left[j].checked_sub(1)?;
            x[row[j]] = 1.;
            deficit[tag[row[j]]] -= 1;
        }
    }

    if left.iter().any(|&v| v != 0) || deficit.iter().sum::<i32>() != 0 {
        return None;
    }

    // Flip rectangles with two occupied opposite corners. Each exchange
    // preserves both margins. Prefer a strict decrease of the squared
    // third-margin residual, allowing sideways moves to escape ties.
    repair(&cells, width, &tag, &mut deficit, &mut x, stop)?;
    Some(x)
}

fn repair(
    cells: &[usize],
    width: usize,
    tag: &[usize],
    deficit: &mut [i32],
    x: &mut [f64],
    stop: impl Fn() -> bool,
) -> Option<()> {
    let n = cells.len();
    let mut work = 1024 * n;
    let mut start = 0;
    let mut poll = work;
    let mut interrupted = |remaining| {
        if poll - remaining < 8192 {
            return false;
        }
        poll = remaining;
        stop()
    };

    for _ in 0..=n {
        work = work.checked_sub(deficit.len())?;

        if deficit.iter().all(|&d| d == 0) {
            return Some(());
        }

        if stop() {
            return None;
        }

        let mut next = None;

        'scan: for pos in (start..n).chain(0..start) {
            if interrupted(work) {
                return None;
            }
            work = work.checked_sub(1)?;
            let a = cells[pos];

            if x[a] == 0. || deficit[tag[a]] >= 0 {
                continue;
            }

            let j = pos % width;
            let offset = pos - j;
            work = work.checked_sub(width)?;

            for l in 0..width {
                let c = cells[offset + l];

                if x[c] != 0. || deficit[tag[c]] <= 0 {
                    continue;
                }

                if interrupted(work) {
                    return None;
                }
                work = work.checked_sub(n / width)?;

                for row in cells.chunks_exact(width) {
                    let b = row[l];
                    let d = row[j];

                    if x[b] == 0. || x[d] != 0. {
                        continue;
                    }
                    // Half the decrease, correcting repeated tags on
                    // either side. Cross-cancellations can only help.
                    let gain = deficit[tag[c]] + deficit[tag[d]]
                        - deficit[tag[a]]
                        - deficit[tag[b]]
                        - 2
                        - i32::from(tag[a] == tag[b])
                        - i32::from(tag[c] == tag[d]);

                    if gain > 0 || (gain == 0 && next.is_none()) {
                        next = Some(([a, b, c, d], pos));

                        if gain > 0 {
                            break 'scan;
                        }
                    }
                }
            }
        }
        let ([a, b, c, d], pos) = next?;

        for j in [a, b] {
            x[j] = 0.;
            deficit[tag[j]] += 1;
        }
        for j in [c, d] {
            x[j] = 1.;
            deficit[tag[j]] -= 1;
        }

        start = (pos + 1) % n;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn assignment_needs_constant_group_costs_and_feasible_quotas() {
        let mut p = Problem::maximize(
            vec![2., 2., -3., -3.],
            Csr::from_triplets(
                4,
                4,
                [
                    (0, 0, -1.),
                    (0, 1, -1.),
                    (1, 2, 1.),
                    (1, 3, 1.),
                    (2, 0, 3.),
                    (2, 2, 3.),
                    (3, 1, 2.),
                    (3, 3, 2.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![-1., 1., 3., 2.], vec![-1., 1., 4., 4.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap()
        .with_offset(7.)
        .unwrap();

        let integers = [3, 1, 0, 2];
        let point = solve(&p, &integers, || false).unwrap();
        assert_eq!(point.objective, 6.);
        assert_eq!(point.violation, 0.);
        assert!(solve(&p, &integers, || true).is_none());
        assert!(solve(&p, &[0, 1, 2, 2], || false).is_none());
        p.set_objective(vec![2., 3., -3., -3.]).unwrap();
        assert!(solve(&p, &integers, || false).is_none());
        p.set_objective(vec![2., 2., -3., -3.]).unwrap();
        p.set_row_bounds(Bounds::new(vec![-1., 1., 4., 2.], vec![-1., 1., 4., 4.]).unwrap())
            .unwrap();
        assert!(solve(&p, &integers, || false).is_none());
    }

    #[test]
    fn binary_table_preserves_all_three_margins() {
        let entries = (0..9).flat_map(|j| {
            [
                (j / 3, j, 1.),
                (3 + j % 3, j, 1.),
                (6 + (j / 3 + j % 3) % 3, j, 1.),
            ]
        });

        let mut p = Problem::minimize(
            vec![-1.; 9],
            Csr::from_triplets(9, 9, entries).unwrap(),
            Bounds::equal_to(vec![1.; 9]).unwrap(),
            Bounds::new(vec![0.; 9], vec![1.; 9]).unwrap(),
        )
        .unwrap();

        let integers: Vec<_> = (0..9).collect();
        let point = solve(&p, &integers, || false).unwrap();
        assert_eq!((point.objective, point.violation), (-3., 0.));
        let mut rhs = vec![1.; 9];
        rhs[8] = 2.;
        p.set_row_bounds(Bounds::equal_to(rhs).unwrap()).unwrap();
        assert!(solve(&p, &integers, || false).is_none());
    }

    #[test]
    fn a_rectangle_repairs_repeated_tags_without_changing_margins() {
        let mut x = [1., 0., 0., 1.];
        let mut residual = [-2, 2];
        repair(
            &[0, 1, 2, 3],
            2,
            &[0, 1, 1, 0],
            &mut residual,
            &mut x,
            || false,
        )
        .unwrap();
        assert_eq!(x, [0., 1., 1., 0.]);
        assert_eq!(residual, [0, 0]);
    }
}
