//! Small dual simplex for duration bounds. A basis is a square
//! collection of tight inequalities B x >= b. Each column of its
//! inverse is the change in all durations when we relax one equality.
//! Undo nested pivots by saving just the rows that change.

use super::{Budget, MAX, Model, Point, Row, Violation};

const SCALE: i128 = 1 << 20;
const BLOCK_ROWS: usize = MAX;

// Save scalar data at a fork. Keep a log of inverse rows in the
// order they are first overwritten below this fork. Descending again
// starts an independent log, even if a row is already in this one.
struct Parent {
    z: f64,
    stride: [u8; MAX],
    x: Point,
    price: Point,
    tight: [u16; MAX],
    marked: [bool; MAX],
    changed: [u8; MAX],
    len: usize,
}

// Fixed-size blocks keep the live log in one stack across all depths.
// Reuse a block after popping it. Extending the stack does not copy
// the earlier snapshots.
#[derive(Default)]
struct History {
    parents: Vec<Parent>,
    blocks: Vec<Vec<f64>>,
    count: usize,
}

// Keep the dense update vector aligned and reuse it across pivots.
// Only the padded row width participates in a direction or ratio.
#[repr(align(128))]
pub(super) struct Direction(pub(super) Point);

impl Direction {
    pub(super) fn new() -> Self {
        Self([0.; MAX])
    }
}

pub(super) struct Basis {
    history: History,
    pub(super) z: f64,
    stride: [u8; MAX],
    pub(super) x: Point,
    pub(super) price: Point,
    tight: [u16; MAX],
    n: usize,
    inverse: Vec<f64>,
    // Immutable across every branch and rollback.
    widths: Point,
    pitch: usize,
}

impl Basis {
    pub(super) fn new(model: &Model) -> Self {
        let n = model.edges.len();
        let pitch = n.next_multiple_of(8);
        let mut inverse = vec![0.; n * pitch];
        let mut price = [0.; MAX];
        let mut widths = [0.; MAX];

        for (i, e) in model.edges.iter().enumerate() {
            inverse[i * pitch + i] = 1.;
            price[i] = f64::from(e.price);
            widths[i] = f64::from(e.width);
        }

        Self {
            z: 0.,
            history: History::default(),
            stride: [1; MAX],
            x: [0.; MAX],
            price,
            tight: std::array::from_fn(|i| (2 * i) as u16),
            n,
            widths,
            inverse,
            pitch,
        }
    }

    pub(super) fn tight(&self, i: usize) -> usize {
        self.tight[i] as usize
    }

    pub(super) fn save(&mut self) {
        self.history.parents.push(Parent {
            z: self.z,
            stride: self.stride,
            x: self.x,
            price: self.price,
            tight: self.tight,
            marked: [false; MAX],
            changed: [0; MAX],
            len: 0,
        });
    }

    pub(super) fn restore(&mut self) {
        let history = &mut self.history;
        let saved = history.parents.pop().expect("saved basis");
        self.z = saved.z;
        self.stride = saved.stride;
        self.x = saved.x;
        self.price = saved.price;
        self.tight = saved.tight;

        for &i in saved.changed[..saved.len].iter().rev() {
            history.count -= 1;
            let block = &mut history.blocks[history.count / BLOCK_ROWS];
            let j = block.len() - self.n;
            let begin = i as usize * self.pitch;
            self.inverse[begin..begin + self.n].copy_from_slice(&block[j..]);
            block.truncate(j);
        }
    }

    // A row that skips this pivot needs no backup. The update below
    // uses this same list and can skip the row again in later pivots.
    fn preserve(&mut self, list: &[u8]) {
        let history = &mut self.history;
        let Some(saved) = history.parents.last_mut() else {
            return;
        };

        if saved.len == self.n {
            return;
        }
        for &u in list {
            let i = u as usize;

            if saved.marked[i] {
                continue;
            }
            saved.marked[i] = true;
            saved.changed[saved.len] = u;
            saved.len += 1;
            let b = history.count / BLOCK_ROWS;

            if b == history.blocks.len() {
                history.blocks.push(Vec::with_capacity(BLOCK_ROWS * self.n));
            }

            // The working rows have vector padding. Rollback only
            // needs the actual inverse columns.
            let begin = i * self.pitch;
            history.blocks[b].extend_from_slice(&self.inverse[begin..begin + self.n]);
            history.count += 1;
        }
    }

    // Round the multipliers, then pay every residual at its worst box
    // endpoint. Only integer arithmetic determines the resulting bound.
    // With a proposed infeasibility ray, use objective zero and give
    // the violated row multiplier one. A positive result contradicts
    // feasibility. Fixed rows are equalities and allow signed prices.
    fn combination(
        &self,
        model: &Model,
        rows: &[Row],
        objective: bool,
        price: impl Fn(usize) -> f64,
        additional: Option<(&Row, f64)>,
    ) -> i128 {
        let mut cost = [0_i128; MAX];

        if objective {
            for (i, e) in model.edges.iter().enumerate() {
                cost[i] = SCALE * i128::from(e.price);
            }
        }

        let mut bound = 0_i128;
        let mut add = |r: &Row, y: i128| {
            bound += y * i128::from(r.rhs);

            for t in r.entries() {
                cost[t.col as usize] -= y * i128::from(t.coeff);
            }
        };

        let round = |v: f64| (v * SCALE as f64).round() as i64;

        if let Some((r, y)) = additional {
            add(r, i128::from(round(y).max(0)));
        }

        for i in 0..model.edges.len() {
            let y = round(price(i));

            if y > 0 || (y < 0 && self.stride[i] == 0) {
                add(&rows[self.tight(i)], i128::from(y));
            }
        }
        for (&c, e) in cost.iter().zip(&model.edges) {
            bound += c.min(0) * i128::from(e.width);
        }
        bound
    }

    fn bound(&self, model: &Model, rows: &[Row]) -> i128 {
        self.combination(model, rows, true, |i| self.price[i], None)
    }

    fn integral(bound: i128) -> i64 {
        // Every admissible integral schedule has integral scaled cost.
        ((bound.max(0) + SCALE - 1) / SCALE).min(i128::from(i64::MAX)) as i64
    }

    pub(super) fn certify(&self, model: &Model, rows: &[Row]) -> i64 {
        Self::integral(self.bound(model, rows))
    }

    pub(super) fn contradicts(&self, model: &Model, rows: &[Row], a: &Point, r: &Row) -> bool {
        self.combination(model, rows, false, |i| -a[i], Some((r, 1.))) > 0
    }

    // Price the unvisited side of a split without pivoting. If a
    // expresses r in the basis, adding r at price y and subtracting
    // y*a from the old prices preserves their column combination.
    // The ratio only proposes y. Check every coefficient as usual.
    pub(super) fn alternative(&self, model: &Model, rows: &[Row], r: &Row, target: i64) -> i64 {
        let mut a = [0.; MAX];
        self.direction(r, &mut a);
        let Some(k) = self.leaving(&a[..self.n]) else {
            return if self.contradicts(model, rows, &a, r) {
                target
            } else {
                0
            };
        };
        let y = (self.price[k] / a[k]).max(0.);
        let bound = self.combination(
            model,
            rows,
            true,
            |i| self.price[i] - y * a[i],
            Some((r, y)),
        );

        Self::integral(bound).min(target)
    }

    // If even one step of slack rules out all costs strictly better
    // than target, keep this row tight throughout the subtree. Test
    // the exact same rounded multiplier as in the certificate.
    pub(super) fn fix(&mut self, model: &Model, rows: &[Row], target: i64) {
        let gap = target as f64 - self.z;
        let mut threshold = None;

        for i in 0..model.edges.len() {
            let g = self.stride[i];

            if g == 0 || self.price[i] * f64::from(g) <= gap {
                continue;
            }

            let need = *threshold
                .get_or_insert_with(|| i128::from(target - 1) * SCALE - self.bound(model, rows));

            let y = (self.price[i] * SCALE as f64).round() as i64;

            if y > 0 && i128::from(y) * i128::from(g) > need {
                self.stride[i] = 0;
            }
        }
    }

    pub(super) fn direction(&self, r: &Row, a: &mut Point) {
        let a = &mut a[..self.pitch];
        a.fill(0.);

        for t in r.entries() {
            let i = t.col as usize * self.pitch;
            let row = &self.inverse[i..i + self.pitch];

            for (v, &b) in a.iter_mut().zip(row) {
                *v += b * f64::from(t.coeff);
            }
        }
    }

    // Two-pass ratio test. Prefer a larger pivot among the steps
    // compatible with dual feasibility up to numerical tolerances.
    pub(super) fn leaving(&self, a: &[f64]) -> Option<usize> {
        let mut ratio = f64::INFINITY;

        // For positive q, ratio * q can only decrease. If w already
        // exceeds it, this column can neither tighten the ratio nor
        // pass the second test. Keep possible ties in their input order.
        let mut candidates = [0u8; MAX];
        let mut count = 0;

        for (j, &q) in a.iter().enumerate() {
            let w = self.price[j];

            if w <= q * ratio && q > 1e-6 && self.stride[j] != 0 {
                candidates[count] = j as u8;
                count += 1;
                ratio = ratio.min((w.max(0.) + 1e-7) / q);
            }
        }

        let mut best = None;
        let mut largest = 1e-6;

        for &u in &candidates[..count] {
            let j = u as usize;
            let q = a[j];

            if q > largest && self.price[j] <= ratio * q {
                best = Some(j);
                largest = q;
            }
        }
        best
    }

    // A numerical cutoff only triggers the integer certificate.
    pub(super) fn at_cutoff(&self, target: i64) -> bool {
        self.z >= target as f64 - 0.5
    }

    pub(super) fn violated_bound(&self) -> Violation {
        let mut worst = Violation::NONE;

        for i in 0..self.n {
            worst.duration(i, self.x[i], self.widths[i]);
        }
        worst
    }

    pub(super) fn replace(
        &mut self,
        a: &mut Point,
        delta: f64,
        row: usize,
        stride: u8,
        k: usize,
        target: Option<i64>,
    ) -> Violation {
        let cost = self.price[k];
        let scale = 1. / a[k];
        let dx = delta * scale;
        self.z += cost * dx;
        // The root holds at most 512 bounds, 2048 seeds and 39*128
        // new cuts. Projection stops at 8192 cuts plus a final batch
        // of at most 3*LIMIT, the box and at most 256 branch rows.
        self.tight[k] = row.try_into().expect("bounded cut pool");
        self.stride[k] = stride;

        for v in &mut a[..self.pitch] {
            *v *= -scale;
        }
        a[k] = scale - 1.;

        for (w, &v) in self.price.iter_mut().zip(&a[..self.pitch]) {
            *w += cost * v;
        }

        // A terminal dual step requires just the new prices and rows.
        // The caller must certify and then restore or discard this basis
        // before reading the primal point or pivoting again.
        if target.is_some_and(|t| self.at_cutoff(t)) {
            return Violation::NONE;
        }

        // Separate the scan down the pivot column from the contiguous
        // row updates. Most durations are unchanged by a sparse pivot.
        let mut list = [0_u8; MAX];
        let mut count = 0;

        // Price both bounds as each new duration becomes available.
        // Consume this result at the next pivot, never across a rollback.
        let mut worst = Violation::NONE;

        for (i, r) in self.inverse.chunks_exact(self.pitch).enumerate() {
            let q = r[k];
            self.x[i] += q * dx;
            worst.duration(i, self.x[i], self.widths[i]);
            list[count] = i as u8;
            count += usize::from(q.abs() >= 1e-12);
        }

        self.preserve(&list[..count]);

        for &i in &list[..count] {
            let begin = i as usize * self.pitch;
            let r = &mut self.inverse[begin..begin + self.pitch];
            let q = r[k];

            for (v, &s) in r.iter_mut().zip(&a[..self.pitch]) {
                *v += s * q;
            }
        }

        worst
    }

    pub(super) fn solve(
        &mut self,
        model: &Model,
        rows: &[Row],
        cuts: impl Iterator<Item = usize> + Clone,
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        budget.begin()?;

        let n = model.edges.len();

        let mut work = Direction::new();
        let a = &mut work.0;

        let mut worst = self.violated_bound();

        for _ in 0..4096 {
            for j in cuts.clone() {
                worst.consider(j, rows[j].violation(&self.x));
            }
            let Some(j) = worst.row else {
                return Some(());
            };

            budget.pivot()?;

            self.direction(&rows[j], a);
            let k = self.leaving(&a[..n])?;
            worst = self.replace(a, worst.distance / rows[j].norm, j, rows[j].stride, k, None);
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::super::Edge;
    use super::*;

    fn basis_with_size(n: usize) -> Basis {
        let model = Model {
            n: 2,
            period: 10,
            edges: (0..n)
                .map(|column| Edge {
                    column,
                    a: 0,
                    b: 1,
                    origin: 0,
                    width: 9,
                    price: 3,
                })
                .collect(),
        };
        Basis::new(&model)
    }

    #[test]
    fn ratio_screen_preserves_ties_locked_slacks_and_pivot_order() {
        let mut basis = basis_with_size(MAX);
        let mut draw = crate::pdlp::milp::random_index(51397);
        let mut a = [0.; MAX];

        for trial in 0..2048 {
            let n = if trial == 0 { MAX } else { 1 + draw(MAX) };

            for (j, q) in a[..n].iter_mut().enumerate() {
                *q = match draw(7) {
                    0 => 1e-6,
                    1 => 1e-6_f64.next_up(),
                    2 => 0.,
                    _ => (draw(512) as f64 - 128.) * 2f64.powi(draw(40) as i32 - 20),
                };

                basis.price[j] = match draw(6) {
                    0 => 0.,
                    1 => -1e-7,
                    2 => *q * 100.,
                    3 => *q * 100. - 1.0e-7,
                    _ => draw(1000) as f64 * 2f64.powi(draw(40) as i32 - 20),
                };

                basis.stride[j] = u8::from(draw(6) > 0);
            }

            let eligible = |&j: &usize| a[j] > 1e-6 && basis.stride[j] != 0;
            let ratio = (0..n)
                .filter(eligible)
                .map(|j| (basis.price[j].max(0.) + 1e-7) / a[j])
                .fold(f64::INFINITY, f64::min);

            let expected = (0..n)
                .rev()
                .filter(eligible)
                .filter(|&j| basis.price[j] <= ratio * a[j])
                .max_by(|&i, &j| a[i].total_cmp(&a[j]));
            assert_eq!(basis.leaving(&a[..n]), expected, "trial {trial}");
        }
    }

    #[test]
    fn bound_pricing_matches_a_fresh_scan_after_pivots_and_rollback() {
        let mut draw = crate::pdlp::milp::random_index(7093);

        for n in 1..=MAX {
            let mut basis = basis_with_size(n);
            let mut a = [0.; MAX];

            for i in 0..n {
                basis.x[i] = draw(91) as f64 / 8. - 3.;
                basis.widths[i] = draw(10) as f64;
            }
            let before = basis.violated_bound();
            basis.save();

            for step in 0..5 {
                let k = draw(n);

                for q in &mut a[..n] {
                    *q = draw(5) as f64 - 2.;
                }
                a[k] = 1.;
                let found = basis.replace(&mut a, 1.5, 2 * n + step, 1, k, None);
                assert_eq!(found, basis.violated_bound());
            }

            basis.restore();
            assert_eq!(basis.violated_bound(), before);
        }
    }

    #[test]
    fn padded_rows_save_only_the_duration_columns() {
        for n in 1..=MAX {
            let mut basis = basis_with_size(n);
            let before = basis.inverse.clone();
            let mut a = [f64::NAN; MAX];

            basis.save();

            for k in 0..n {
                let mut row = Row::new(1);
                row.push(k, 2).unwrap();
                basis.direction(&row, &mut a);

                for (j, &v) in a[..basis.pitch].iter().enumerate() {
                    assert_eq!(v, if j == k { 2. } else { 0. });
                }
                assert!(a[basis.pitch..].iter().all(|v| v.is_nan()));
                basis.replace(&mut a, 1., 9000 + k, 1, k, None);
                assert_eq!(basis.tight(k), 9000 + k);
            }
            assert_eq!(basis.history.blocks[0].len(), n * n);
            basis.restore();
            assert_eq!(basis.inverse, before);

            for k in 0..n {
                assert_eq!(basis.tight(k), 2 * k);
            }
        }
    }

    #[test]
    fn nested_pivots_restore_each_row_once_per_level_across_blocks() {
        let mut basis = basis_with_size(MAX);
        let pivot = |b: &mut Basis, k: usize| {
            let mut r = Row::new(1);
            r.push(k, 2).unwrap();

            let mut a = [0.; MAX];
            b.direction(&r, &mut a);
            b.replace(&mut a, 1., 2 * MAX + k, 2, k, None);
        };

        let state = |b: &Basis| (b.z, b.x, b.price, b.stride, b.tight, b.inverse.clone());
        let initial = state(&basis);

        for _ in 0..2 {
            basis.save();

            for i in 0..MAX - 1 {
                pivot(&mut basis, i);
            }
            let mid = state(&basis);
            basis.save();
            pivot(&mut basis, 0);
            pivot(&mut basis, 0);
            pivot(&mut basis, MAX - 1);
            assert_eq!(basis.history.count, MAX + 1);
            assert_eq!(basis.history.blocks.len(), 2);
            basis.restore();
            assert_eq!(state(&basis), mid);
            pivot(&mut basis, MAX - 1);
            pivot(&mut basis, 1);
            assert_eq!(basis.history.count, MAX);
            basis.restore();
            assert_eq!(state(&basis), initial);
            assert_eq!(basis.history.count, 0);
            assert!(basis.history.blocks.iter().all(Vec::is_empty));
        }
    }
}
