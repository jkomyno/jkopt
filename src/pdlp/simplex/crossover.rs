//! Find a nonsingular structural submatrix on the estimated optimal face.
//! All omitted rows retain their identity columns. No pivot, bound or
//! optimality conclusion is accepted from the incoming point.

use super::{Basic, Interval, Simplex, intervals};
use crate::pdlp::{Point, Problem};

const MAX_ORDER: usize = 256;
const MAX_WORK: usize = 16_000_000;

impl Simplex {
    // Called only on a fresh identity basis. The echelon rows are disposable
    // rank tests. Actual solves use a fresh factorization of the scaled input.
    pub(in crate::pdlp) fn crossover(
        &mut self,
        p: &Problem,
        point: &Point,
        expired: impl Fn() -> bool,
    ) {
        let n = p.num_vars();
        let x = &point.x;
        let mut cols = Vec::new();
        let mut pos = vec![usize::MAX; n];

        for (j, b) in intervals(p).take(n).enumerate() {
            let margin = 1e-7 * (1. + x[j].abs());
            if x[j] - b.lo > margin && b.hi - x[j] > margin {
                if cols.len() == MAX_ORDER {
                    return;
                }
                pos[j] = cols.len();
                cols.push(j);
            }
        }
        let order = cols.len();
        if expired() {
            return;
        }
        self.warm_start(p, x);
        if order == 0 {
            return;
        }

        let rows = p.row_bounds();
        let mut active = Vec::new();
        for i in 0..p.num_rows() {
            if i % 512 == 0 && expired() {
                return;
            }
            if !self
                .rows
                .row(i)
                .0
                .iter()
                .any(|&j| pos[j as usize] != usize::MAX)
            {
                continue;
            }
            let v = p.constraints().row_dot(i, x);
            let d = (v - rows.lower()[i]).abs().min((v - rows.upper()[i]).abs());
            if v.is_finite() && d <= 1e-6 * (1. + v.abs()) {
                active.push(i);
            }
        }
        // Prefer complementary constraints. Multipliers only break ties
        // in which independent rows we keep, never determine prices.
        active.sort_unstable_by(|&i, &j| {
            point.y[j]
                .abs()
                .total_cmp(&point.y[i].abs())
                .then(i.cmp(&j))
        });
        let mut pivots = Vec::<(usize, usize, Vec<f64>)>::new();
        let mut work = 0;
        let mut row = vec![0.; order];
        'rows: for i in active {
            if expired() {
                return;
            }
            row.fill(0.);
            let (ids, a) = self.rows.row(i);
            for (&j, &v) in ids.iter().zip(a) {
                let k = pos[j as usize];
                if k != usize::MAX {
                    row[k] = v;
                }
            }
            for (_, k, basis) in &pivots {
                work += 1;
                if row[*k] != 0. {
                    let t = row[*k];
                    for (v, &u) in row.iter_mut().zip(basis) {
                        *v -= t * u;
                    }
                    row[*k] = 0.;
                    work += order;
                }
                if work > MAX_WORK {
                    break 'rows;
                }
            }
            let k = (0..order)
                .max_by(|&u, &v| row[u].abs().total_cmp(&row[v].abs()))
                .unwrap();
            let d = row[k];
            if !d.is_finite() || d.abs() < 1e-7 {
                continue;
            }
            for v in &mut row {
                *v /= d;
            }
            pivots.push((i, k, row.clone()));
            if pivots.len() == order {
                break;
            }
        }
        if pivots.is_empty() || expired() {
            return;
        }
        for (i, k, _) in pivots {
            let j = cols[k];
            self.basic[i] = j;
            self.status[j] = Basic;
            self.status[n + i] = Interval {
                lo: rows.lower()[i],
                hi: rows.upper()[i],
            }
            .nearest(p.constraints().row_dot(i, x));
        }
        if !self
            .factor
            .rebuild(&self.columns, &mut self.basic, &mut self.weights)
        {
            self.reset(p);
            self.cold = true;
        }
    }
}
