use super::{Problem, Simplex};

// If the active support of one equality contains another, all
// additional variables in the larger support must be zero.
pub(in crate::pdlp::milp) fn reduce(
    p: &Problem,
    simplex: &Simplex,
    upper: &mut [f64],
    stop: impl Fn() -> bool,
) -> Option<(Problem, Vec<usize>)> {
    let m = p.num_rows();
    let mut keep = vec![true; m];
    let mut active = upper.to_vec();

    let mut marks = vec![0; upper.len()];
    let mut stamp = 0;
    let mut work = p.constraints().nnz().saturating_mul(64);

    'reduce: for _ in 0..8 {
        let mut changed = false;

        for i in 0..m {
            if !keep[i] {
                continue;
            }

            if stop() {
                return None;
            }

            let mut count = 0;
            let mut pivot = None;
            stamp += 1;

            for &j in p.constraints().row(i).0 {
                if active[j as usize] != 0. {
                    count += 1;
                    marks[j as usize] = stamp;
                    pivot.get_or_insert(j);
                }
            }

            for &k in simplex.column_rows(pivot? as usize) {
                let k = k as usize;

                if i == k || !keep[k] {
                    continue;
                }
                let cols = p.constraints().row(k).0;

                if work < cols.len() {
                    break 'reduce;
                }
                work -= cols.len();

                if cols.iter().filter(|&&j| marks[j as usize] == stamp).count() == count {
                    for &j in cols {
                        if marks[j as usize] != stamp {
                            active[j as usize] = 0.;
                        }
                    }

                    keep[k] = false;
                    changed = true;
                }
            }
        }

        if !changed {
            break;
        }
    }

    let kept: Vec<_> = (0..m).filter(|&i| keep[i]).collect();

    if kept.len() == m {
        return None;
    }

    let mut ptr = vec![0];
    let mut indices = Vec::new();

    for &i in &kept {
        indices.extend(
            p.constraints()
                .row(i)
                .0
                .iter()
                .copied()
                .filter(|&j| active[j as usize] != 0.),
        );
        ptr.push(indices.len() as u32);
    }
    let values = vec![1.; indices.len()];
    let matrix = crate::Csr::from_raw_parts(kept.len(), upper.len(), ptr, indices, values).ok()?;
    let rows = crate::Bounds::equal_to(vec![1.; kept.len()]).ok()?;
    let build = match p.sense() {
        crate::Sense::Minimize => Problem::minimize,
        crate::Sense::Maximize => Problem::maximize,
    };

    let vars = crate::Bounds::new(p.var_bounds().lower().to_vec(), active.clone()).ok()?;
    let reduced = build(p.objective().to_vec(), matrix, rows, vars)
        .ok()?
        .with_offset(p.offset())
        .ok()?;

    upper.copy_from_slice(&active);

    Some((reduced, kept))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn nested_rows_preserve_every_partition_and_round_trip_row_prices() {
        // The first row forces x2 to zero through the second, which
        // exposes another containment between the third and fourth.
        let rows = [&[0, 1][..], &[0, 1, 2], &[2, 3, 4], &[3, 4, 5], &[3, 4]];
        let entries = rows
            .iter()
            .enumerate()
            .flat_map(|(i, row)| row.iter().map(move |&j| (i, j, 1.)));

        let p = Problem::minimize(
            vec![1.; 6],
            Csr::from_triplets(5, 6, entries).unwrap(),
            Bounds::equal_to(vec![1.; 5]).unwrap(),
            Bounds::new(vec![0.; 6], vec![1.; 6]).unwrap(),
        )
        .unwrap();
        let simplex = Simplex::new(&p).unwrap();
        let mut hi = vec![1.; 6];
        assert!(reduce(&p, &simplex, &mut hi, || true).is_none());
        assert_eq!(hi, [1.; 6]);
        let (q, kept) = reduce(&p, &simplex, &mut hi, || false).unwrap();
        assert_eq!(hi, [1., 1., 0., 1., 1., 0.]);
        assert_eq!(kept, [0, 2]);

        for mask in 0..64 {
            let x: Vec<_> = (0..6).map(|j| f64::from(mask & (1 << j) != 0)).collect();
            let valid = |model: &Problem| {
                x.iter()
                    .zip(model.var_bounds().upper())
                    .all(|(v, u)| v <= u)
                    && (0..model.num_rows()).all(|i| model.constraints().row_dot(i, &x) == 1.)
            };
            assert_eq!(valid(&p), valid(&q), "mask {mask}");

            for (i, &r) in kept.iter().enumerate() {
                if x[2] == 0. && x[5] == 0. {
                    assert_eq!(
                        q.constraints().row_dot(i, &x),
                        p.constraints().row_dot(r, &x)
                    );
                }
            }
        }
    }
}
