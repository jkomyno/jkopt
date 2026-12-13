//! Three-row subset inequalities for binary unit partitions.

use super::{Problem, Simplex};
use crate::pdlp::{Backend, Solver};
use crate::{Bounds, Csr, Sense};

const BATCH: usize = 16;
const MAX_CANDIDATES: usize = 1024;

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

// Any two columns touching at least two of these three rows intersect,
// hence at most one can be selected. Construct the inequality from all
// columns, including those with zero mass at the current vertex.
pub(in crate::pdlp::milp) fn strengthen(
    solver: &Solver,
    m: usize,
    x: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Solver> {
    let Backend::Simplex(simplex) = &solver.backend else {
        return None;
    };

    let p = solver.problem();
    let candidates = triples(p, simplex, m, x, &stop)?;

    if candidates.is_empty() {
        return None;
    }

    let a = p.constraints();
    let mut cuts = Vec::new();

    let mut counts = vec![0_u8; p.num_vars()];
    // The added rows together may use at most the original number of entries.
    let original = a.row_ptr()[m] as usize;
    let mut space = original.checked_sub(a.nnz() - original)?;

    for (_, triple) in candidates {
        if stop() {
            return None;
        }

        let mut cut = Vec::new();

        for i in triple {
            for &col in a.row(i).0 {
                counts[col as usize] += 1;

                if counts[col as usize] == 2 {
                    cut.push(col);
                }
            }
        }
        for i in triple {
            for &col in a.row(i).0 {
                counts[col as usize] = 0;
            }
        }

        cut.sort_unstable();

        if cut.len() <= space
            && !cuts.contains(&cut)
            && !(m..p.num_rows()).any(|r| a.row(r).0 == cut)
        {
            space -= cut.len();
            cuts.push(cut);

            if cuts.len() == BATCH {
                break;
            }
        }
    }

    if cuts.is_empty() {
        return None;
    }

    let mut ptr = a.row_ptr().to_vec();
    let mut indices = a.col_idx().to_vec();

    for cut in cuts {
        indices.extend(cut);
        ptr.push(u32::try_from(indices.len()).ok()?);
    }

    let height = ptr.len() - 1;

    let values = vec![1.; indices.len()];
    let matrix = Csr::from_raw_parts(height, p.num_vars(), ptr, indices, values).ok()?;

    let mut lower = vec![1.; m];
    lower.resize(height, f64::NEG_INFINITY);
    let rows = Bounds::new(lower, vec![1.; height]).ok()?;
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
        new.restore_partition(&problem, &simplex.partition_basis());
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
        assert!(strengthen(&solver, 3, &root.x, || true).is_none());
        let mut next = strengthen(&solver, 3, &root.x, || false).unwrap();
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
        assert!(strengthen(&next, 3, &root.x, || false).is_none());
    }
}
