//! Keep disjoint unit equalities satisfied during feasibility repair.
//! A continuous variable private to a row can absorb any residual in
//! its interval. Score only the violation left after that adjustment.

use super::{Incumbent, Row, Walk, candidate};

struct Group {
    row: usize,
    selected: usize,
}

fn score(w: &Walk<'_>, rows: &[Row], j: usize, delta: f64) -> f64 {
    let (indices, values) = w.columns.row(j);
    let mut change = 0.;

    for (&i, &v) in indices.iter().zip(values) {
        let r = &rows[i as usize];
        let before = r.error(r.activity);
        let after = r.error(r.activity + delta * v);
        change += r.weight * (after * after - before * before);
    }
    change
}

fn shift(w: &Walk<'_>, rows: &mut [Row], j: usize, delta: f64) {
    let (indices, values) = w.columns.row(j);

    for (&i, &v) in indices.iter().zip(values) {
        rows[i as usize].activity += delta * v;
    }
}

pub(super) fn trial(w: &Walk<'_>, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Incumbent> {
    let p = w.p;
    let a = p.constraints();

    if ids.iter().any(|&j| w.lo[j] != 0. || w.hi[j] > 1.) || a.nnz() > 50_000 {
        return None;
    }

    let mut covered = vec![false; p.num_vars()];
    let mut rows = Vec::with_capacity(p.num_rows());
    let mut groups = Vec::new();
    let mut private = Vec::new();

    for (i, r) in w.rows.iter().enumerate() {
        let (cols, values) = a.row(i);
        let (mut lo, mut hi) = (r.lo, r.hi);

        if lo == 1.
            && hi == 1.
            && values.iter().all(|&v| v == 1.)
            && cols
                .iter()
                .all(|&j| w.integer[j as usize] && !covered[j as usize])
        {
            for &j in cols {
                covered[j as usize] = true;
            }

            groups.push(Group {
                row: i,
                selected: 0,
            });
        } else {
            let mut projected = false;

            for (&j, &v) in cols.iter().zip(values) {
                let j = j as usize;

                if !w.integer[j] {
                    if projected || w.columns.row(j).0.len() != 1 || v == 0. {
                        return None;
                    }
                    projected = true;
                    let endpoints = (v * w.lo[j], v * w.hi[j]);
                    lo -= endpoints.0.max(endpoints.1);
                    hi -= endpoints.0.min(endpoints.1);

                    if lo.is_nan() || hi.is_nan() || lo > hi {
                        return None;
                    }

                    private.push((i, j, v));
                }
            }
        }
        rows.push(Row {
            activity: 0.,
            weight: 1.,
            lo,
            hi,
        });
    }

    if groups.is_empty() || ids.iter().any(|&j| !covered[j]) {
        return None;
    }

    // Change the greedy order on restart. Bound total work by the
    // number of sparse entries and rows inspected per full scan.
    let scans = (1_000_000 / (a.nnz() + rows.len())).min(1000);

    for _ in 0..3 {
        if stop() {
            return None;
        }
        if repair(w, &mut rows, &mut groups, scans, stop) {
            let mut x = w.x.clone();

            for g in groups {
                x[g.selected] = 1.;
            }
            for (i, j, v) in private {
                x[j] = (w.rows[i].error(rows[i].activity) / v).clamp(w.lo[j], w.hi[j]);
            }
            return candidate(p, x, ids, 0.);
        }
        let offset = groups.len() / 3 + 1;
        groups.rotate_left(offset);

        for r in &mut rows {
            r.weight = 1.;
            r.activity = 0.;
        }
    }
    None
}

fn repair(
    w: &Walk<'_>,
    rows: &mut [Row],
    groups: &mut [Group],
    scans: usize,
    stop: &impl Fn() -> bool,
) -> bool {
    let a = w.p.constraints();
    let choices = |i| {
        a.row(i)
            .0
            .iter()
            .map(|&j| j as usize)
            .filter(|&j| w.hi[j] >= 1.)
    };

    for g in groups.iter_mut() {
        let Some((j, _)) = choices(g.row)
            .map(|j| (j, score(w, rows, j, 1.)))
            .min_by(|a, b| a.1.total_cmp(&b.1))
        else {
            return false;
        };
        g.selected = j;
        shift(w, rows, g.selected, 1.);
    }

    let mut tabu = vec![0; w.p.num_vars()];

    for step in 0..scans {
        if stop() {
            return false;
        }

        if rows.iter().all(|r| r.error(r.activity) == 0.) {
            return true;
        }

        let mut best = f64::INFINITY;
        let mut swap = None;

        for (index, g) in groups.iter().enumerate() {
            let old = g.selected;
            let removal = score(w, rows, old, -1.);
            // Temporarily remove the old choice so shared rows are scored once.
            shift(w, rows, old, -1.);

            for j in choices(g.row) {
                if j == old || tabu[j] > step {
                    continue;
                }
                let cost = removal + score(w, rows, j, 1.);

                if cost < best {
                    best = cost;
                    swap = Some((index, j));
                }
            }

            shift(w, rows, old, 1.);
        }
        if best >= 0. {
            for r in rows.iter_mut() {
                if r.error(r.activity) != 0. {
                    r.weight += 1.;
                }
            }
        }

        let Some((index, j)) = swap else {
            return false;
        };
        let g = &mut groups[index];
        tabu[g.selected] = step + 6;
        shift(w, rows, g.selected, -1.);
        shift(w, rows, j, 1.);
        g.selected = j;
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Problem};

    #[test]
    fn exchange_choices_before_recovering_a_signed_private_load() {
        // Greedy picks the first option of each group (load 6). Only
        // exchanging the first group can bring the load back to 3.
        let a = Csr::from_triplets(
            3,
            5,
            [
                (0, 0, 1.),
                (0, 1, 1.),
                (1, 2, 1.),
                (1, 3, 1.),
                (2, 0, 3.),
                (2, 2, 3.),
                (2, 3, 4.),
                (2, 4, -2.),
            ],
        )
        .unwrap();

        let lo = [0., 0., 0., 0., 1.];
        let hi = [1., 1., 1., 1., 1.75];
        let p = Problem::minimize(
            vec![0.; 5],
            a,
            Bounds::equal_to(vec![1., 1., 0.]).unwrap(),
            Bounds::new(lo.to_vec(), hi.to_vec()).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2, 3];
        let w = super::super::start(&p, &ids, &lo, &hi, None, &|| false).unwrap();
        assert!(trial(&w, &ids, &|| true).is_none());
        let point = trial(&w, &ids, &|| false).unwrap();
        assert_eq!(point.x, [0., 1., 1., 0., 1.5]);
        assert_eq!(point.violation, 0.);
        let fixed = [1., 0., 1., 1., 1.75];
        let w = super::super::start(&p, &ids, &lo, &fixed, None, &|| false).unwrap();
        assert!(trial(&w, &ids, &|| false).is_none());
    }
}
