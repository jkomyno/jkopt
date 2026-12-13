//! Large neighborhood search on a restricted list of columns. Only
//! complete covers are useful here. This search never changes a bound.

use super::{Incumbent, Problem, Simplex};

struct Cover<'a> {
    simplex: &'a Simplex,
    prices: Vec<f64>,
    rows: Vec<Vec<u32>>,
    degree: Vec<usize>,
    blocked: Vec<bool>,
    undo: Vec<u32>,
    covered: Vec<bool>,
    path: Vec<u32>,
    best: Vec<u32>,
    limit: f64,
    remaining: usize,
}

impl Cover<'_> {
    // Removing a column on its first conflict keeps the live incidence
    // counts exact even if it conflicts in several rows.
    fn select(&mut self, j: u32) {
        self.path.push(j);

        for &i in self.simplex.column_rows(j as usize) {
            self.covered[i as usize] = true;

            for &k in &self.rows[i as usize] {
                if !self.blocked[k as usize] {
                    self.blocked[k as usize] = true;
                    self.undo.push(k);

                    for &r in self.simplex.column_rows(k as usize) {
                        self.degree[r as usize] -= 1;
                    }
                }
            }
        }
    }

    fn restore(&mut self, j: u32, mark: usize) {
        self.path.pop();

        for &i in self.simplex.column_rows(j as usize) {
            self.covered[i as usize] = false;
        }
        for k in self.undo.drain(mark..) {
            self.blocked[k as usize] = false;

            for &i in self.simplex.column_rows(k as usize) {
                self.degree[i as usize] += 1;
            }
        }
    }

    fn visit(&mut self, spent: f64, depth: usize, stop: &impl Fn() -> bool) {
        if spent >= self.limit - 1e-7 || self.remaining == 0 || depth > 128 {
            return;
        }
        self.remaining -= 1;

        if stop() {
            self.remaining = 0;
            return;
        }

        let mut smallest = usize::MAX;
        let mut row = None;

        for (i, &d) in self.degree.iter().enumerate() {
            if !self.covered[i] && d < smallest {
                if d == 0 {
                    return;
                }

                row = Some(i);
                smallest = d;
            }
        }
        let Some(row) = row else {
            self.best.clone_from(&self.path);
            self.limit = spent;
            return;
        };
        let mark = self.undo.len();

        for k in 0..self.rows[row].len() {
            let j = self.rows[row][k];
            let next = spent + self.prices[j as usize];

            if self.blocked[j as usize] || next >= self.limit - 1e-7 {
                continue;
            }
            self.select(j);
            self.visit(next, depth + 1, stop);
            self.restore(j, mark);

            if self.remaining == 0 {
                return;
            }
        }
    }
}

// The retained LP can contain fewer equalities than the original model.
// Column numbering is unchanged. LP values rank which columns to keep,
// reduced costs rank replacements. Both scores are heuristic only.
pub(in crate::pdlp::milp) fn improve(
    model: &Problem,
    simplex: &Simplex,
    lp: &crate::Solution,
    point: &Incumbent,
    stop: impl Fn() -> bool,
) -> Option<Vec<f64>> {
    if stop() {
        return None;
    }

    let n = model.num_vars();
    let m = model.num_rows();
    let mut order = Vec::new();

    let mut prices = vec![0.; n];
    let mut best = Vec::new();

    for (j, price) in prices.iter_mut().enumerate() {
        let rows = simplex.column_rows(j);

        if rows.is_empty() {
            if point.x[j] != 0. {
                return None;
            }

            continue;
        }

        let dual = rows.iter().map(|&i| lp.y[i as usize]).sum::<f64>();
        *price = (model.sense().sign() * model.objective()[j] - dual).max(0.);
        order.push(j as u32);

        if point.x[j] == 1. {
            best.push(j as u32);
        }
    }

    order.sort_unstable_by(|&a, &b| {
        let (j, k) = (a as usize, b as usize);
        lp.x[k]
            .total_cmp(&lp.x[j])
            .then(prices[j].total_cmp(&prices[k]))
            .then(j.cmp(&k))
    });
    let limit = best.iter().map(|&j| prices[j as usize]).sum();
    let mut search = Cover {
        simplex,
        prices,
        rows: vec![Vec::new(); m],
        degree: vec![0; m],
        blocked: vec![false; n],
        undo: Vec::new(),
        covered: vec![false; m],
        path: Vec::new(),
        limit,
        best: Vec::new(),
        remaining: 0,
    };

    // Restart from the original partition with a different deterministic
    // sequence. A short run leaves more work for the second attempt.
    let mut winner = Vec::new();
    let mut lowest = limit;

    for (mut seed, rounds) in [(1u32, 256), (2, 512)] {
        search.best.clone_from(&best);
        search.limit = limit;
        search.explore(&order, &lp.x, &mut seed, rounds, &stop);

        if search.limit < lowest {
            lowest = search.limit;
            winner.clone_from(&search.best);
        }

        if stop() {
            break;
        }
    }
    if winner.is_empty() {
        return None;
    }

    let mut x = vec![0.; n];

    for j in winner {
        x[j as usize] = 1.;
    }
    Some(x)
}

impl Cover<'_> {
    // Favor retaining columns with LP support. Vary both the fixed
    // fraction and candidate pool to allow larger exchanges.
    fn explore(
        &mut self,
        order: &[u32],
        primal: &[f64],
        seed: &mut u32,
        rounds: usize,
        stop: &impl Fn() -> bool,
    ) {
        let mut seen = vec![0; self.prices.len()];

        for step in 0..rounds {
            if stop() {
                break;
            }

            let (width, fraction) = if step < 128 {
                (3, 0.5)
            } else {
                (3 + step % 4, 0.2 + 0.1 * ((step / 4) % 5) as f64)
            };

            self.remaining = 400;
            self.covered.fill(false);
            self.path.clear();

            let mut spent = 0.;

            for row in &mut self.rows {
                row.clear();
            }

            for &j in &self.best {
                *seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                let sample = f64::from(*seed) / 4294967296.;

                if sample < fraction * (0.55 + 0.8 * primal[j as usize]) {
                    self.path.push(j);
                    spent += self.prices[j as usize];

                    for &i in self.simplex.column_rows(j as usize) {
                        self.covered[i as usize] = true;
                    }
                }
            }

            for &j in order.iter().take(width * self.rows.len()).chain(&self.best) {
                if seen[j as usize] == step + 1 {
                    continue;
                }
                seen[j as usize] = step + 1;
                let rows = self.simplex.column_rows(j as usize);

                if !rows.iter().any(|&i| self.covered[i as usize]) {
                    for &i in rows {
                        self.rows[i as usize].push(j);
                    }
                }
            }
            for (i, row) in self.rows.iter().enumerate() {
                self.degree[i] = row.len();
            }
            self.visit(spent, 0, stop);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Settings, Solver};

    #[test]
    fn replace_overlapping_columns_and_leave_an_interrupted_cover_alone() {
        // The four cheap even/odd pairs cross two different interval
        // covers. Selecting a four-row block disables several alternatives.
        let masks = [3_u8, 12, 48, 192, 15, 240, 5, 10, 80, 160];
        let entries = masks.iter().enumerate().flat_map(|(j, &bits)| {
            (0..8)
                .filter(move |&i| bits & (1 << i) != 0)
                .map(move |i| (i, j, 1.))
        });

        let p = Problem::minimize(
            vec![5., 5., 5., 5., 9., 9., 1., 1., 1., 1.],
            Csr::from_triplets(8, 10, entries).unwrap(),
            Bounds::equal_to(vec![1.; 8]).unwrap(),
            Bounds::new(vec![0.; 10], vec![1.; 10]).unwrap(),
        )
        .unwrap();
        let simplex = Simplex::new(&p).unwrap();
        let lp = Solver::new_simplex(&p, Settings::default())
            .unwrap()
            .solve();

        let point = Incumbent {
            x: vec![0., 0., 0., 0., 1., 1., 0., 0., 0., 0.],
            objective: 18.,
            violation: 0.,
        };
        assert!(improve(&p, &simplex, &lp, &point, || true).is_none());
        let x = improve(&p, &simplex, &lp, &point, || false).unwrap();
        assert_eq!(x, [0., 0., 0., 0., 0., 0., 1., 1., 1., 1.]);
    }
}
