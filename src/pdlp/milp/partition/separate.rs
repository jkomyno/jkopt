//! Three- and five-row subset inequalities for binary unit partitions.

mod five;

use super::{Problem, Simplex};
use crate::pdlp::{Backend, Solver};
use crate::{Bounds, Csr, Sense};

const BATCH: usize = 16;
const MAX_CANDIDATES: usize = 1024;

// Sorted columns and their coefficients.
type Cut = (Vec<u32>, Vec<f64>);

// For rows i,j,k let w be the mass of columns covering a given set.
// Their cut activity is w(ij) + w(ik) + w(jk) - 2w(ijk). A violation
// needs positive mass on each pair. Accumulate the first two terms
// once per i, then scatter the signed correction once per neighbor j.
fn triples(
    p: &Problem,
    simplex: &Simplex,
    m: usize,
    x: &[f64],
    stop: &impl Fn() -> bool,
) -> Option<Vec<(f64, [usize; 3])>> {
    let mut candidates = Vec::new();

    let mut pair = vec![0.; m];

    let mut correction = vec![0.; m];
    let mut neighbors = Vec::new();
    let mut work = p.constraints().nnz().saturating_mul(64);
    let mut scatter = |row: usize, subtract: Option<usize>, sums: &mut [f64]| {
        let cols = p.constraints().row(row).0;
        work = work.checked_sub(cols.len() + m)?;

        for &col in cols {
            let mass = x[col as usize];

            if mass <= 1e-8 || mass >= 1. - 1e-8 {
                continue;
            }

            let rows = simplex.column_rows(col as usize);
            work = work.checked_sub(rows.len())?;
            let delta = if subtract.is_some_and(|r| rows.contains(&(r as u32))) {
                -mass
            } else {
                mass
            };

            for &r in rows {
                let k = r as usize;

                if k > row && k < m {
                    sums[k] += delta;
                }
            }
        }
        Some(())
    };

    'rows: for i in 0..m {
        if stop() {
            return None;
        }

        pair.fill(0.);

        if scatter(i, None, &mut pair).is_none() {
            break;
        }

        neighbors.clear();
        neighbors.extend((i + 1..m).filter(|&j| pair[j] > 0.));

        for (index, &j) in neighbors.iter().enumerate() {
            let rest = &neighbors[index + 1..];

            if rest.is_empty() {
                break;
            }

            correction.fill(0.);

            if scatter(j, Some(i), &mut correction).is_none() {
                break 'rows;
            }

            for &k in rest {
                let activity = pair[j] + pair[k] + correction[k];

                if activity > 1. + 1e-6 {
                    candidates.push((activity, [i, j, k]));

                    if candidates.len() == MAX_CANDIDATES {
                        break 'rows;
                    }
                }
            }
        }
    }

    candidates.sort_by(|a, b| b.0.total_cmp(&a.0));

    Some(candidates)
}

// Halve the sum of N unit equalities, N odd, and round down both the
// coefficients and the right-hand side. Every binary cover satisfies the
// result. Construct it from all columns, including those with zero mass
// at the current vertex.
fn select<const N: usize>(
    p: &Problem,
    m: usize,
    candidates: Vec<(f64, [usize; N])>,
    stop: &impl Fn() -> bool,
) -> Option<(Vec<Cut>, f64)> {
    let a = p.constraints();
    let upper = p.row_bounds().upper();
    let rhs = (N / 2) as f64;
    let mut cuts = Vec::new();

    if candidates.is_empty() {
        return Some((cuts, rhs));
    }

    let mut counts = vec![0_u8; p.num_vars()];
    // The added rows together may use at most the original number of entries.
    let original = a.row_ptr()[m] as usize;
    let mut space = original.checked_sub(a.nnz() - original)?;

    for (_, set) in candidates {
        if stop() {
            return None;
        }

        let mut cols = Vec::new();

        for i in set {
            for &col in a.row(i).0 {
                counts[col as usize] += 1;

                if counts[col as usize] == 2 {
                    cols.push(col);
                }
            }
        }

        cols.sort_unstable();
        let values: Vec<_> = cols
            .iter()
            .map(|&col| f64::from(counts[col as usize] / 2))
            .collect();

        for i in set {
            for &col in a.row(i).0 {
                counts[col as usize] = 0;
            }
        }

        let cut = (cols, values);

        if cut.0.len() <= space
            && !cuts.contains(&cut)
            && !(m..p.num_rows()).any(|r| upper[r] == rhs && a.row(r) == (&cut.0[..], &cut.1[..]))
        {
            space -= cut.0.len();
            cuts.push(cut);

            if cuts.len() == BATCH {
                break;
            }
        }
    }

    Some((cuts, rhs))
}

// Append violated cuts and keep the basis for dual reoptimization. Five-row
// cuts are only tried when no three-row cut can be added.
pub(in crate::pdlp::milp) fn strengthen(
    solver: &Solver,
    m: usize,
    original_rows: usize,
    x: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Solver> {
    let Backend::Simplex(simplex) = &solver.backend else {
        return None;
    };

    let p = solver.problem();
    let (mut cuts, mut rhs) = select(p, original_rows, triples(p, simplex, m, x, &stop)?, &stop)?;

    if cuts.is_empty() {
        (cuts, rhs) = select(
            p,
            original_rows,
            five::candidates(p, simplex, m, x, &stop)?,
            &stop,
        )?;
    }

    append(solver, cuts, rhs)
}

pub(in crate::pdlp::milp) fn append(solver: &Solver, cuts: Vec<Cut>, rhs: f64) -> Option<Solver> {
    append_many(solver, cuts.into_iter().map(|c| (c, rhs)).collect())
}

// Most batches add very few entries relative to the parent matrix.
// Reserve the final length before copying so the first push does
// not double the storage while the old basis is still live.
fn prefix<T: Copy>(values: &[T], length: usize) -> Vec<T> {
    let mut buffer = Vec::with_capacity(length);
    buffer.extend_from_slice(values);
    buffer
}

pub(in crate::pdlp::milp) fn append_many(solver: &Solver, cuts: Vec<(Cut, f64)>) -> Option<Solver> {
    if cuts.is_empty() {
        return None;
    }

    let Backend::Simplex(simplex) = &solver.backend else {
        return None;
    };

    let p = solver.problem();
    let a = p.constraints();
    let height = p.num_rows() + cuts.len();
    let entries = cuts
        .iter()
        .try_fold(a.nnz(), |n, ((cols, _), _)| n.checked_add(cols.len()))?;
    u32::try_from(entries).ok()?;

    let mut ptr = prefix(a.row_ptr(), height + 1);
    let mut indices = prefix(a.col_idx(), entries);
    let mut values = prefix(a.values(), entries);
    let mut upper = prefix(p.row_bounds().upper(), height);

    for ((cols, coefficients), rhs) in cuts {
        upper.push(rhs);
        indices.extend(cols);
        values.extend(coefficients);
        ptr.push(u32::try_from(indices.len()).ok()?);
    }

    let matrix = Csr::from_raw_parts(height, p.num_vars(), ptr, indices, values).ok()?;

    let mut lower = prefix(p.row_bounds().lower(), height);
    lower.resize(height, f64::NEG_INFINITY);

    let rows = Bounds::new(lower, upper).ok()?;
    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };
    let problem = build(p.objective().to_vec(), matrix, rows, p.var_bounds().clone())
        .ok()?
        .with_offset(p.offset())
        .ok()?;
    let mut next = Solver::new_simplex(&problem, solver.settings.clone()).ok()?;

    if let Backend::Simplex(new) = &mut next.backend {
        new.extend_basis(&problem, simplex);
    }
    Some(next)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Settings, Status};

    #[test]
    fn cut_preserves_every_cover_including_a_column_touching_all_three_rows() {
        // A fractional triangle, one triple and three singletons.
        let entries = (0..3).flat_map(|i| [i, (i + 1) % 3, 3, i + 4].map(|j| (i, j, 1.)));
        let p = Problem::maximize(
            vec![0., 0., 0., -1., -2., -3., -4.],
            Csr::from_triplets(3, 7, entries).unwrap(),
            Bounds::equal_to(vec![1.; 3]).unwrap(),
            Bounds::nonnegative(7),
        )
        .unwrap()
        .with_offset(10.)
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert_eq!(root.objective, 10.);
        assert!(strengthen(&solver, 3, 3, &root.x, || true).is_none());
        let mut next = strengthen(&solver, 3, 3, &root.x, || false).unwrap();
        let a = next.problem().constraints();
        assert_eq!(a.row(3).0, [0, 1, 2, 3]);
        assert_eq!(a.row_dot(3, &root.x), 1.5);

        for mask in 0..128 {
            let x: Vec<_> = (0..7).map(|j| f64::from(mask & (1 << j) != 0)).collect();

            if (0..3).all(|i| a.row_dot(i, &x) == 1.) {
                assert!(a.row_dot(3, &x) <= 1., "lost cover {mask}");
            }
        }

        let reoptimized = next.solve();
        assert_eq!(reoptimized.status, Status::Optimal);
        assert_eq!(reoptimized.objective, 9.);
        assert!(strengthen(&next, 3, 3, &root.x, || false).is_none());
    }

    #[test]
    fn five_row_cuts_keep_coefficients_of_two_across_rounds() {
        // Two blocks, each a fractional five-cycle, columns touching four,
        // five and three rows, and five singletons.
        const MASKS: [usize; 13] = [3, 6, 12, 24, 17, 15, 31, 13, 1, 2, 4, 8, 16];
        let entries = (0..26).flat_map(|j| {
            (0..5)
                .filter(move |&i| (MASKS[j % 13] >> i) & 1 == 1)
                .map(move |i| (j / 13 * 5 + i, j, 1.))
        });

        let costs = [0., 0., 0., 0., 0., -3., -3., -2., -1., -1., -1., -1., -1.];
        let p = Problem::maximize(
            costs.repeat(2),
            Csr::from_triplets(10, 26, entries).unwrap(),
            Bounds::equal_to(vec![1.; 10]).unwrap(),
            Bounds::nonnegative(26),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert!(root.objective.abs() < 1e-9);
        assert!(strengthen(&solver, 10, 10, &root.x, || true).is_none());

        // Hide the second block from the first round.
        let mut x = root.x.clone();
        x[13..].fill(0.);
        let first = strengthen(&solver, 10, 10, &x, || false).unwrap();
        let mut second = strengthen(&first, 10, 10, &root.x, || false).unwrap();
        let a = second.problem().constraints();
        let values = [1., 1., 1., 1., 1., 2., 2., 1.];
        assert_eq!(first.problem().num_rows(), 11);
        assert_eq!(second.problem().num_rows(), 12);
        assert_eq!(a.row(10), (&[0, 1, 2, 3, 4, 5, 6, 7][..], &values[..]));
        assert_eq!(
            a.row(11),
            (&[13, 14, 15, 16, 17, 18, 19, 20][..], &values[..])
        );
        assert_eq!(second.problem().row_bounds().upper()[9..], [1., 2., 2.]);
        assert!((a.row_dot(10, &root.x) - 2.5).abs() < 1e-9);

        for mask in 0..1 << 13 {
            let x: Vec<_> = (0..26).map(|j| f64::from(mask & (1 << j) != 0)).collect();

            if (0..5).all(|i| a.row_dot(i, &x) == 1.) {
                assert!(a.row_dot(10, &x) <= 2., "lost cover {mask}");
            }
        }

        let reoptimized = second.solve();
        assert_eq!(reoptimized.status, Status::Optimal);
        assert!((reoptimized.objective + 2.).abs() < 1e-9);
        assert!(strengthen(&second, 10, 10, &root.x, || false).is_none());
    }
}
