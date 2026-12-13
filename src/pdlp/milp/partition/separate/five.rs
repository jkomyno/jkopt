//! Greedy search for violated five-row subset inequalities.

use super::{MAX_CANDIDATES, Problem, Simplex};

// Among rows cancelling equal odd mass, prefer the one sharing less mass
// with columns already paired. It avoids rows repeated on the support.
const OVERLAP: f64 = 1e-3;

struct Growth<'a> {
    simplex: &'a Simplex,
    x: &'a [f64],
    // Fractional columns of each equality row.
    support: Vec<Vec<u32>>,
    // Selected rows touching each column.
    counts: Vec<u8>,
    // Odd mass cancelled by adding each row, less the overlap penalty.
    gain: Vec<f64>,
    touched: Vec<usize>,
    work: usize,
}

impl Growth<'_> {
    // Select a row and return the increase in cut activity, or None once
    // the work limit is exhausted.
    fn add(&mut self, row: usize) -> Option<f64> {
        let m = self.gain.len();
        let mut activity = 0.;

        self.touched.push(row);
        self.gain[row] = f64::NEG_INFINITY;

        for &col in &self.support[row] {
            let j = col as usize;
            let rows = self.simplex.column_rows(j);
            self.work = self.work.checked_sub(rows.len())?;
            self.counts[j] += 1;

            let mass = self.x[j];
            let delta = match self.counts[j] {
                1 => mass,
                3 | 5 => mass * (1. + OVERLAP),
                _ => {
                    activity += mass;
                    -mass * (1. + OVERLAP)
                }
            };

            for k in rows.iter().map(|&r| r as usize).filter(|&k| k < m) {
                if self.gain[k] == 0. {
                    self.touched.push(k);
                }

                self.gain[k] += delta;
            }
        }

        Some(activity)
    }

    fn best(&self) -> Option<usize> {
        self.touched
            .iter()
            .copied()
            .filter(|&k| self.gain[k] > 1e-8)
            .max_by(|&a, &b| self.gain[a].total_cmp(&self.gain[b]))
    }

    fn clear(&mut self, rows: &[usize]) {
        for &row in rows {
            for &j in &self.support[row] {
                self.counts[j as usize] = 0;
            }
        }

        for k in self.touched.drain(..) {
            self.gain[k] = 0.;
        }
    }
}

// The selected equalities sum to five, so twice the cut activity is five
// minus the mass of columns touching an odd number of rows. A violation
// needs odd mass below one. Start from each pair sharing a fractional
// column and repeatedly add the row that cancels the most odd mass.
pub(super) fn candidates(
    p: &Problem,
    simplex: &Simplex,
    m: usize,
    x: &[f64],
    stop: &impl Fn() -> bool,
) -> Option<Vec<(f64, [usize; 5])>> {
    if m < 5 {
        return Some(Vec::new());
    }
    let mut support = vec![Vec::new(); m];

    for (j, &mass) in x.iter().enumerate() {
        if j % 256 == 0 && stop() {
            return None;
        }
        if mass > 1e-8 && mass < 1. - 1e-8 {
            for &r in simplex.column_rows(j) {
                if let Some(cols) = support.get_mut(r as usize) {
                    cols.push(j as u32);
                }
            }
        }
    }

    let mut growth = Growth {
        simplex,
        x,
        support,
        counts: vec![0; x.len()],
        gain: vec![0.; m],
        touched: Vec::new(),
        work: p.constraints().nnz().saturating_mul(64),
    };

    let mut found: Vec<(f64, [usize; 5])> = Vec::new();
    let mut neighbors = Vec::new();

    'rows: for i in 0..m {
        if stop() {
            return None;
        }

        if growth.add(i).is_none() {
            break;
        }

        neighbors.clear();
        neighbors.extend(growth.touched.iter().copied().filter(|&j| j > i));
        growth.clear(&[i]);

        for &j in &neighbors {
            if stop() {
                return None;
            }

            let mut set = [i, j, 0, 0, 0];
            let mut size = 0;
            let mut activity = 0.;

            while size < set.len() {
                if size >= 2 {
                    let Some(row) = growth.best() else {
                        break;
                    };
                    set[size] = row;
                }

                let Some(mass) = growth.add(set[size]) else {
                    break 'rows;
                };
                activity += mass;
                size += 1;
            }

            growth.clear(&set[..size]);

            if size < set.len() || activity <= 2. + 1e-6 {
                continue;
            }

            // Several pairs can grow into the same set.
            set.sort_unstable();
            growth.work = growth.work.saturating_sub(found.len());

            if found.iter().all(|(_, other)| *other != set) {
                found.push((activity, set));

                if found.len() == MAX_CANDIDATES {
                    break 'rows;
                }
            }
        }
    }

    found.sort_by(|a, b| b.0.total_cmp(&a.0));

    Some(found)
}
