//! Rule out nonzero bounded integer solutions to homogeneous equations.
//! Opposite columns can share one signed coordinate when their positive
//! parts require mutually exclusive switches.

use super::Problem;

const PRIME: i64 = 65537;
const WIDTH: i64 = 128;

fn inverse(x: i64) -> i64 {
    // Fermat's little theorem, x^(65536 - 1).
    let mut y = 1;

    for _ in 0..16 {
        y = y * y % PRIME * x % PRIME;
    }
    y
}

// Every integer solution reduces to a solution over the prime field.
// With at most one free coordinate we can check every bounded lift of
// that coordinate. No nonzero coordinate in the box reduces to zero.
fn trivial(mut rows: Vec<Vec<i64>>, n: usize, limit: i64, stop: impl Fn() -> bool) -> bool {
    let mut rank = 0;
    let mut free = None;

    for j in 0..n {
        if stop() {
            return false;
        }

        let Some(k) = (rank..rows.len()).find(|&i| rows[i][j] != 0) else {
            if free.replace(j).is_some() {
                return false;
            }

            continue;
        };
        rows.swap(rank, k);
        let pivot = &mut rows[rank];
        let scale = inverse(pivot[j]);

        for x in pivot.iter_mut() {
            *x = *x * scale % PRIME;
        }

        let (before, tail) = rows.split_at_mut(rank);
        let (pivot, after) = tail.split_first_mut().unwrap();

        for row in before.iter_mut().chain(after) {
            let a = row[j];

            if a != 0 {
                for (x, &b) in row.iter_mut().zip(pivot.iter()) {
                    *x = (*x - a * b) % PRIME;
                }
            }
        }

        rank += 1;
    }

    // The box is symmetric, so the negative lifts give the same test.
    free.is_none_or(|j| {
        (1..=limit).all(|t| {
            rows[..rank].iter().any(|r| {
                let v = (r[j] * t % PRIME).abs();
                v.min(PRIME - v) > limit
            })
        })
    })
}

pub(super) fn conflict(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> bool {
    let n = p.num_vars();

    // The caller has already checked and deduplicated the integer indices.
    if n != ids.len() || n > 256 || p.num_rows() > 512 || stop() {
        return false;
    }
    let b = p.row_bounds();
    let vars = p.var_bounds();
    let a = p.constraints();

    let mut gates = vec![None; n];
    let mut conflicts = Vec::new();
    let mut equations = Vec::new();

    for i in 0..p.num_rows() {
        let (cols, values) = a.row(i);

        if b.lower()[i] == 0. && b.upper()[i] == 0. {
            equations.push(i);
        } else if let ([j, k], [u, v]) = (cols, values) {
            let (j, k) = (*j as usize, *k as usize);

            if b.upper()[i] == 1. && (*u, *v) == (1., 1.) {
                conflicts.push((j, k));
            } else if b.upper()[i] == 0. {
                if *u > 0. && *v < 0. {
                    gates[j] = Some(k);
                } else if *v > 0. && *u < 0. {
                    gates[k] = Some(j);
                }
            }
        }
    }

    if conflicts.is_empty() || equations.is_empty() {
        return false;
    }

    // Every nonzero column must have its own gate. Most unrelated
    // models fail this test, so check the sparse rows before allocating
    // a dense table with one column per decision.
    for &i in &equations {
        let (cols, values) = a.row(i);

        if cols.iter().zip(values).any(|(&j, &v)| {
            v.fract() != 0. || v.abs() >= PRIME as f64 || (v != 0. && gates[j as usize].is_none())
        }) {
            return false;
        }
    }

    let mut columns = vec![vec![0i64; equations.len()]; n];

    for (r, &i) in equations.iter().enumerate() {
        let (cols, values) = a.row(i);

        for (&j, &v) in cols.iter().zip(values) {
            columns[j as usize][r] = v as i64;
        }
    }

    let mut limit = 0;

    let mut paired = vec![false; n];

    let mut rows = vec![Vec::new(); equations.len()];

    for j in 0..n {
        if paired[j] || columns[j].iter().all(|&x| x == 0) {
            continue;
        }
        let Some(g) = gates[j] else { return false };
        let Some(k) = (j + 1..n).find(|&k| {
            !paired[k]
                && gates[k]
                    .is_some_and(|h| conflicts.contains(&(g, h)) || conflicts.contains(&(h, g)))
                && columns[j].iter().zip(&columns[k]).all(|(&x, &y)| x == -y)
        }) else {
            return false;
        };

        if [j, k]
            .iter()
            .any(|&v| vars.lower()[v] < 0. || vars.upper()[v] > WIDTH as f64)
        {
            return false;
        }
        limit = limit.max(vars.upper()[j].max(vars.upper()[k]) as i64);
        paired[j] = true;
        paired[k] = true;

        for (row, &x) in rows.iter_mut().zip(&columns[j]) {
            row.push(x);
        }
    }

    // If all differences vanish, exclusivity forces both parts to zero.
    // Require a separate original row that forbids this assignment.
    let width = rows[0].len();

    width > 0
        && width <= rows.len() + 1
        && (0..p.num_rows()).any(|i| {
            (b.lower()[i] > 0. || b.upper()[i] < 0.)
                && a.row(i).0.iter().all(|&j| paired[j as usize])
        })
        && trivial(rows, width, limit, stop)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn model(ratio: f64, exclusive: f64) -> Problem {
        // d0 = ratio * d1, d_i = x_i - y_i, |d_i| <= 2.
        let mut entries = vec![(0, 0, 1.), (0, 1, -1.), (0, 2, -ratio), (0, 3, ratio)];

        for j in 0..4 {
            entries.extend([
                (j + 1, j, 1.),
                (j + 1, j + 4, -2.),
                (5 + j / 2, j + 4, 1.),
                (7, j, -1.),
            ]);
        }

        let mut lower = vec![f64::NEG_INFINITY; 8];
        lower[0] = 0.;

        Problem::minimize(
            vec![0.; 8],
            Csr::from_triplets(8, 8, entries).unwrap(),
            Bounds::new(lower, vec![0., 0., 0., 0., 0., exclusive, 1., -1.]).unwrap(),
            Bounds::new(vec![0.; 8], vec![2., 2., 2., 2., 1., 1., 1., 1.]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn exclusivity_and_integrality_are_required_for_the_zero_lift() {
        let ids = [0, 1, 2, 3, 4, 5, 6, 7];
        let p = model(3., 1.);
        assert!(conflict(&p, &ids, || false));
        assert!(!conflict(&p, &ids[..7], || false));
        assert!(!conflict(&p, &ids, || true));
        assert!(!conflict(&model(3., 2.), &ids, || false));
        assert!(!conflict(&model(2., 1.), &ids, || false));
        assert!(!conflict(&model(0.5, 1.), &ids, || false));

        // Dropping one gate leaves the same equality and conflict
        // rows but no justification for pairing that column.
        let mut ungated = p;
        let mut hi = ungated.row_bounds().upper().to_vec();
        hi[1] = 0.5;
        ungated
            .set_row_bounds(Bounds::new(ungated.row_bounds().lower().to_vec(), hi).unwrap())
            .unwrap();
        assert!(!conflict(&ungated, &ids, || false));
    }

    #[test]
    fn modular_exclusion_never_discards_a_bounded_solution() {
        for a in -6..=6 {
            for b in -6..=6 {
                let feasible =
                    (-3..=3).any(|x| (-3..=3).any(|y| (x, y) != (0, 0) && a * x + b * y == 0));

                if feasible {
                    assert!(!trivial(vec![vec![a, b]], 2, 3, || false));
                }
            }
        }

        assert!(trivial(vec![vec![0, 1], vec![2, -1]], 2, 3, || false));
        assert!(!trivial(vec![vec![1, 0, 0]], 3, 3, || false));
    }
}
