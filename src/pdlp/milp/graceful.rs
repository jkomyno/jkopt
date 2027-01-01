//! A feasibility heuristic for graceful graph labeling. Permute vertex
//! labels to make all absolute edge differences distinct. Reconstruct
//! the auxiliary columns and require zero violation in the original MILP.

use super::{Incumbent, Problem, candidate};

struct Edge {
    from: usize,
    to: usize,
    column: usize,
}

struct Labeling {
    labels: Vec<usize>,
    pinned: Option<usize>,
    edges: Vec<Edge>,
    opposites: Vec<(usize, usize)>,
}

impl Labeling {
    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        if p.num_vars() != ids.len() || p.objective().iter().any(|&c| c != 0.) {
            return None;
        }
        let bounds = p.var_bounds();
        let mut labels = Vec::new();

        let mut index = vec![None; p.num_vars()];

        let mut free = vec![false; p.num_vars()];
        let mut n = 0;

        for j in 0..p.num_vars() {
            let (lo, hi) = (bounds.lower()[j], bounds.upper()[j]);

            let width = hi - lo;

            if (2.0..=62.).contains(&width)
                && lo.fract() == 0.
                && hi.fract() == 0.
                && lo.abs() <= (1_u64 << 52) as f64
            {
                let size = width as usize + 1;

                if n != 0 && n != size {
                    return None;
                }
                n = size;
                index[j] = Some(labels.len());
                labels.push(j);
            } else if lo == f64::NEG_INFINITY && hi == f64::INFINITY {
                free[j] = true;
            } else if lo != 0. || hi != 1. {
                return None;
            }
        }
        if n < 3 || !(n - 1..=n).contains(&labels.len()) {
            return None;
        }

        let rows = p.row_bounds();
        let mut pinned = None;
        let mut edges = Vec::new();
        let mut opposites = Vec::new();

        for i in 0..p.num_rows() {
            let (cols, values) = p.constraints().row(i);
            let mut rhs = rows.lower()[i];

            if rhs != rows.upper()[i]
                || !(2..=3).contains(&cols.len())
                || values.iter().any(|a| a.abs() != 1.)
            {
                continue;
            }

            if cols.len() == 2
                && rhs == 0.
                && values[0] == values[1]
                && cols.iter().all(|&j| free[j as usize])
            {
                opposites.push((cols[0] as usize, cols[1] as usize));
                continue;
            }

            let Some(k) = cols.iter().position(|&j| free[j as usize]) else {
                continue;
            };

            let mut from = None;
            let mut to = None;

            for (l, &j) in cols.iter().enumerate() {
                if l == k {
                    continue;
                }
                let slot = if values[l] == values[k] {
                    &mut to
                } else {
                    &mut from
                };

                let j = j as usize;

                if slot.replace(index[j]?).is_some() {
                    return None;
                }
                // Restore one-based labels before reading a fixed
                // endpoint or checking an ordinary difference.
                rhs = super::reduce::shift(rhs, values[l] * (bounds.lower()[j] - 1.))?;
            }

            if rhs != 0. {
                let value = rhs.abs() as usize;

                if rhs.fract() != 0.
                    || value > n
                    || labels.len() != n - 1
                    || pinned.replace(value).is_some_and(|v| v != value)
                {
                    return None;
                }
                let slot = if rhs * values[k] > 0. {
                    &mut from
                } else {
                    &mut to
                };

                if slot.replace(n - 1).is_some() {
                    return None;
                }
            }

            edges.push(Edge {
                from: from?,
                to: to?,
                column: cols[k] as usize,
            });
        }

        if edges.len() != n - 1 || labels.len() + usize::from(pinned.is_some()) != n {
            return None;
        }

        Some(Self {
            labels,
            pinned,
            edges,
            opposites,
        })
    }

    // Reward distinct differences, with a bonus for large differences
    // since fewer label pairs can realize them.
    fn score(&self, labels: &[usize]) -> usize {
        let mut used = 0u64;
        let mut value = 0;

        for edge in &self.edges {
            let d = labels[edge.from].abs_diff(labels[edge.to]);

            if d != 0 && used & (1 << d) == 0 {
                used |= 1 << d;
                value += labels.len() + d;
            }
        }
        value
    }

    fn permute(&self, stop: &impl Fn() -> bool) -> Option<Vec<usize>> {
        let n = self.edges.len() + 1;
        let m = self.labels.len();
        let mut labels: Vec<_> = (1..=n).collect();

        if let Some(pin) = self.pinned {
            labels.swap(n - 1, pin - 1);
        }

        let goal = n * (n - 1) / 2 + n * (n - 1);
        let mut state = 1u64;
        let mut random = |k: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state as usize % k
        };

        let mut tabu = vec![0; m * m];
        let mut best = 0;

        for t in 0..100_000.min(2_000_000_000 / (m * m * n)) {
            if stop() {
                return None;
            }

            if t % 1000 == 0 {
                for i in 0..m {
                    labels.swap(i, random(m));
                }
            }
            if self.score(&labels) == goal {
                return Some(labels);
            }

            let mut score = 0;
            let mut ties = 0;
            let mut pair = None;

            for i in 0..m {
                for j in 0..i {
                    labels.swap(i, j);
                    let value = self.score(&labels);
                    labels.swap(i, j);

                    if value <= best && tabu[i * m + j] > t {
                        continue;
                    }
                    if value > score {
                        score = value;
                        ties = 0;
                    }
                    if value == score {
                        ties += 1;

                        if ties == 1 || random(ties) == 0 {
                            pair = Some((i, j));
                        }
                    }
                }
            }
            let Some((i, j)) = pair else {
                tabu.fill(0);
                continue;
            };
            labels.swap(i, j);

            if score == goal {
                return Some(labels);
            }
            best = best.max(score);
            tabu[i * m + j] = t + 5 + random(12);
        }
        None
    }

    fn expand(&self, p: &Problem, labels: &[usize]) -> Vec<f64> {
        let mut x = vec![0.; p.num_vars()];

        for (&j, &v) in self.labels.iter().zip(labels) {
            x[j] = p.var_bounds().lower()[j] + (v - 1) as f64;
        }
        for edge in &self.edges {
            x[edge.column] = labels[edge.from] as f64 - labels[edge.to] as f64;
        }
        for &(i, j) in &self.opposites {
            if x[i] != 0. {
                x[j] = -x[i];
            } else {
                x[i] = -x[j];
            }
        }

        let vars = p.var_bounds();
        let binary = |j: usize| vars.lower()[j] == 0. && vars.upper()[j] == 1.;

        // Weighted one-hot equalities encode either a label or a signed difference.
        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);
            let rhs = p.row_bounds().lower()[i];

            if rhs != p.row_bounds().upper()[i] || !a.iter().any(|v| v.abs() > 1.) {
                continue;
            }

            let target = cols
                .iter()
                .zip(a)
                .filter(|&(&j, _)| !binary(j as usize))
                .fold(rhs, |v, (&j, &w)| v - x[j as usize] * w);

            if let Some((&j, _)) = cols
                .iter()
                .zip(a)
                .find(|&(&j, &w)| binary(j as usize) && w == target)
            {
                x[j as usize] = 1.;
            }
        }

        x
    }
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let model = Labeling::read(p, ids)?;
    let labels = model.permute(&stop)?;
    candidate(p, model.expand(p, &labels), ids, 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    fn star(conflict: bool) -> Problem {
        // The center has label 1. Encode each leaf, its signed
        // difference from the center and the opposite direction.
        let mut entries = Vec::new();
        let mut rhs = Vec::new();

        for j in 0..3 {
            let r = rhs.len();
            entries.extend([
                (r, j, -1.),
                (r, 3 + j, -1.),
                (r + 1, 3 + j, 1.),
                (r + 1, 6 + j, 1.),
                (r + 2, j, 1.),
            ]);

            for k in 0..4 {
                let col = 9 + 4 * j + k;
                entries.extend([(r + 2, col, -((k + 1) as f64)), (r + 3, col, 1.)]);
            }

            rhs.extend([-1., 0., 0., 1.]);
        }
        if conflict {
            entries.push((rhs.len(), 6, 1.));
            rhs.push(0.);
        }

        let mut lo = vec![0.; 21];
        let mut hi = vec![1.; 21];
        lo[..3].fill(1.);
        hi[..3].fill(4.);
        lo[3..9].fill(f64::NEG_INFINITY);
        hi[3..9].fill(f64::INFINITY);

        Problem::minimize(
            vec![0.; 21],
            Csr::from_triplets(rhs.len(), 21, entries).unwrap(),
            Bounds::new(rhs.clone(), rhs).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap()
        .with_offset(-5.)
        .unwrap()
    }

    #[test]
    fn pinned_labels_rebuild_both_orientations_and_one_hot_columns() {
        let ids: Vec<_> = (0..21).rev().collect();
        let p = star(false);
        let solution = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(solution.status, MilpStatus::Optimal);
        assert_eq!(solution.best_bound, Some(-5.));
        let x = solution.incumbent.unwrap().x;
        let mut leaves = x[..3].to_vec();
        leaves.sort_by(f64::total_cmp);
        assert_eq!(leaves, [2., 3., 4.]);

        for j in 0..3 {
            assert_eq!(x[j + 3], 1. - x[j]);
            assert_eq!(x[j + 6], x[j] - 1.);
            assert_eq!(x[9 + 4 * j + x[j] as usize - 1], 1.);
        }

        assert!(solve(&p, &ids, || true).is_none());
        assert!(solve(&star(true), &ids, || false).is_none());
    }

    #[test]
    fn unrelated_integer_origins_preserve_the_fixed_center() {
        let mut p = star(false);
        let ids = (0..p.num_vars()).collect::<Vec<_>>();
        let mut lo = p.var_bounds().lower().to_vec();
        let mut hi = p.var_bounds().upper().to_vec();
        let mut rhs = p.row_bounds().lower().to_vec();

        for (j, delta) in [-17., 7., -1.].into_iter().enumerate() {
            lo[j] += delta;
            hi[j] += delta;
            rhs[4 * j] -= delta;
            rhs[4 * j + 2] += delta;
        }
        p.set_var_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
        p.set_row_bounds(Bounds::equal_to(rhs).unwrap()).unwrap();
        let point = solve(&p, &ids, || false).unwrap();
        assert_eq!(point.violation, 0.);
        let mut labels: Vec<_> = (0..3)
            .map(|j| point.x[j] - p.var_bounds().lower()[j] + 1.)
            .collect();
        labels.sort_by(f64::total_cmp);
        assert_eq!(labels, [2., 3., 4.]);
    }

    #[test]
    fn paths_cover_every_difference_without_a_pinned_vertex() {
        for n in 3..=10 {
            let path = Labeling {
                labels: (0..n).collect(),
                pinned: None,
                edges: (1..n)
                    .map(|j| Edge {
                        from: j - 1,
                        to: j,
                        column: n + j - 1,
                    })
                    .collect(),
                opposites: Vec::new(),
            };
            let labels = path.permute(&|| false).unwrap();
            let mut differences: Vec<_> = labels.windows(2).map(|p| p[0].abs_diff(p[1])).collect();
            differences.sort_unstable();
            assert_eq!(differences, (1..n).collect::<Vec<_>>());
        }
    }
}
