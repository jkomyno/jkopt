//! Small dual simplex for duration bounds. A basis is a square
//! collection of tight inequalities B x >= b. Each column of its
//! inverse is the change in all durations when we relax one equality.
//! Undo nested pivots by saving just the rows that change.

use super::{Budget, MAX, Model, Point, Row, Term, Violation};

const SCALE: i128 = 1 << 20;
const BLOCK_ROWS: usize = MAX;

// One per live column at each fork. Pack the records so that saving a
// full-width basis needs no more space than the original parallel arrays.
// Copy the numeric fields by value since they may be unaligned.
#[repr(C, packed)]
struct Snapshot {
    x: f64,
    price: f64,
    tight: u16,
    stride: u8,
    marked: bool,
    // The first slots also list the inverse rows in first-write order.
    changed: u8,
}

// Kept with the unexplored sibling. Its parent may already have
// backed up some rows before we start the next independent log.
#[must_use]
pub(super) struct Checkpoint {
    z: f64,
    parent: usize,
}

// Fixed-size blocks keep the live log in one stack across all depths.
// Reuse a block after popping it. Extending the stack does not copy
// the earlier snapshots.
struct History {
    // Marks on the current path level are tested on every update.
    current: [bool; MAX],
    columns: Vec<Snapshot>,
    start: usize,
    blocks: Vec<Vec<f64>>,
    count: usize,
}

impl Default for History {
    fn default() -> Self {
        Self {
            current: [false; MAX],
            start: 0,
            columns: Vec::new(),
            blocks: Vec::new(),
            count: 0,
        }
    }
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

// A pivot adds a column times a row to the inverse. While pricing
// another constraint, rebuild only the rows it reads. Write back
// up to three updates in one visit to each modified inverse row.
#[repr(align(128))]
struct Update {
    row: Point,
    column: Point,
}

impl Update {
    fn new() -> Self {
        Self {
            row: [0.; MAX],
            column: [0.; MAX],
        }
    }
}

pub(super) struct Pending {
    first: Update,
    second: Update,
    // The third pivot can publish the whole batch. Its direction is
    // already available from the caller, so only its column needs space.
    column: Direction,
    indices: [u8; MAX],
    len: usize,
}

impl Pending {
    pub(super) fn new() -> Self {
        Self {
            first: Update::new(),
            second: Update::new(),
            column: Direction::new(),
            indices: [0; MAX],
            len: 0,
        }
    }

    fn updates(&self) -> (Option<&Update>, Option<&Update>) {
        (
            (self.len != 0).then_some(&self.first),
            (self.len == 2).then_some(&self.second),
        )
    }

    pub(super) fn direction(&self, basis: &Basis, r: &Row, a: &mut Point) {
        let (first, second) = self.updates();
        basis.project(r, a, first, second);
    }

    pub(super) fn reset(&mut self) {
        // Only the first len updates can contribute. A pivot overwrites
        // every live column entry and the full padded row before reuse.
        self.len = 0;
    }

    pub(super) fn finish(&mut self, basis: &mut Basis) {
        if self.len == 0 {
            return;
        }

        let list = &mut self.indices;
        let mut count = 0;
        let paired = self.len == 2;

        for (i, &q) in self.first.column[..basis.n].iter().enumerate() {
            list[count] = i as u8;
            count += usize::from(q != 0. || paired && self.second.column[i] != 0.);
        }
        let (prior, last) = if paired {
            (Some(&self.first), &self.second)
        } else {
            (None, &self.first)
        };
        basis.apply(&list[..count], &last.row, &last.column, prior, None);
        self.len = 0;
    }
}

fn add_two(r: &mut [f64], a: f64, x: &[f64], b: f64, y: &[f64]) {
    if a == 0. {
        add_scaled(r, y, b);
    } else if b == 0. {
        add_scaled(r, x, a);
    } else {
        for ((v, &u), &w) in r.iter_mut().zip(x).zip(y) {
            *v += a * u;
            *v += b * w;
        }
    }
}

fn add_scaled(row: &mut [f64], v: &[f64], c: f64) {
    for (x, &u) in row.iter_mut().zip(v) {
        *x += u * c;
    }
}

pub(super) enum Step {
    Cutoff,
    Blocked,
    Exchange(usize),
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

// Before branching, both the root and projected LP must fit.
// Projection can add at most three cuts per event on its last pass.
const WORDS: usize = super::closure::MAX_ROWS.div_ceil(64);
const _: () = assert!(2 * MAX + super::project::ROW_LIMIT + 3 * super::LIMIT <= WORDS * 64);

pub(super) struct Active([u64; WORDS]);

impl FromIterator<usize> for Active {
    fn from_iter<I: IntoIterator<Item = usize>>(iter: I) -> Self {
        let mut active = Self([0; WORDS]);

        for j in iter {
            active.insert(j);
        }
        active
    }
}

impl Active {
    fn insert(&mut self, j: usize) {
        self.0[j / 64] |= 1 << (j % 64);
    }

    fn take(&mut self, j: usize) -> bool {
        let word = &mut self.0[j / 64];
        let bit = 1 << (j % 64);
        let present = *word & bit != 0;
        *word &= !bit;

        present
    }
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
            // Projection can leave a cut with a slot in the padding.
            // Those entries must never name an inequality.
            tight: std::array::from_fn(|i| if i < n { (2 * i) as u16 } else { u16::MAX }),
            n,
            widths,
            inverse,
            pitch,
        }
    }

    pub(super) fn tight(&self, i: usize) -> usize {
        self.tight[i] as usize
    }

    // Only the current basis can confirm that a cut is tight. After
    // rollback a stale slot at worst costs another dot product.
    #[inline]
    pub(super) fn price_cut(&self, worst: &mut Violation, j: usize, row: &Row) {
        if self.tight(usize::from(row.slot)) != j {
            worst.consider(j, row.violation(&self.x));
        }
    }

    pub(super) fn save(&mut self) -> Checkpoint {
        let history = &mut self.history;

        // Fit whole checkpoints in the space of one maximum-width
        // basis. Start with a power of two to keep that property when
        // the stack doubles.
        if history.columns.capacity() == 0 {
            let levels = MAX / self.n.next_power_of_two();
            history.columns.reserve(levels * self.n);
        }

        let parent = std::mem::replace(&mut history.start, history.count);
        history.columns.extend((0..self.n).map(|i| Snapshot {
            x: self.x[i],
            price: self.price[i],
            tight: self.tight[i],
            stride: self.stride[i],
            marked: history.current[i],
            changed: 0,
        }));
        history.current.fill(false);

        Checkpoint { z: self.z, parent }
    }

    pub(super) fn restore(&mut self, checkpoint: Checkpoint) {
        let history = &mut self.history;
        self.z = checkpoint.z;
        let pos = history.columns.len() - self.n;
        let saved = &history.columns[pos..];

        for (i, u) in saved.iter().enumerate() {
            history.current[i] = u.marked;
            self.x[i] = u.x;
            self.price[i] = u.price;
            self.stride[i] = u.stride;
            self.tight[i] = u.tight;
        }
        for u in saved[..history.count - history.start].iter().rev() {
            let i = u.changed;
            history.count -= 1;
            let block = &mut history.blocks[history.count / BLOCK_ROWS];
            let j = block.len() - self.n;
            let begin = i as usize * self.pitch;
            self.inverse[begin..begin + self.n].copy_from_slice(&block[j..]);
            block.truncate(j);
        }

        history.columns.truncate(pos);
        history.start = checkpoint.parent;
    }

    // A row that skips this pivot needs no backup. The update below
    // uses this same list and can skip the row again in later pivots.
    fn preserve(&mut self, list: &[u8]) {
        let history = &mut self.history;

        if history.columns.is_empty() || history.count - history.start == self.n {
            return;
        }
        let pos = history.columns.len() - self.n;
        let saved = &mut history.columns[pos..];

        for &u in list {
            let i = u as usize;

            if history.current[i] {
                continue;
            }
            history.current[i] = true;
            saved[history.count - history.start].changed = u;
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
    fn combination<const N: usize>(
        &self,
        model: &Model,
        rows: &[Row],
        objective: bool,
        price: impl Fn(usize) -> f64,
        additional: [(&Row, f64); N],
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

        for (r, y) in additional {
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
        self.combination(model, rows, true, |i| self.price[i], [])
    }

    fn integral(bound: i128) -> i64 {
        // Every admissible integral schedule has integral scaled cost.
        ((bound.max(0) + SCALE - 1) / SCALE).min(i128::from(i64::MAX)) as i64
    }

    pub(super) fn certify(&self, model: &Model, rows: &[Row]) -> i64 {
        Self::integral(self.bound(model, rows))
    }

    pub(super) fn contradicts(&self, model: &Model, rows: &[Row], a: &Point, r: &Row) -> bool {
        self.combination(model, rows, false, |i| -a[i], [(r, 1.)]) > 0
    }

    // The branch rows have opposite left hand sides. A price y
    // on the first changes the old prices by -y*a, with a = r B^-1.
    // Negating y prices the opposite row using the same direction.
    // A quick ratio check screens proposals. Only the integer
    // combination, including box corrections, can close a child.
    pub(super) fn screen(
        &self,
        model: &Model,
        rows: &[Row],
        first: &Row,
        second: &Row,
        target: i64,
        a: &Point,
    ) -> [bool; 2] {
        let gap = (target as f64 - self.z).max(0.);
        let need = f64::from(first.rhs) - first.activity(&self.x);
        let other = f64::from(first.rhs) + f64::from(second.rhs) - need;
        let price = |row: &Row, delta: f64, sign: f64| {
            if delta < 1e-6 {
                return false;
            }
            let rate = gap / delta;
            let y = sign * rate;

            if (0..self.n).any(|j| self.price[j] + 1e-6 < y * a[j] && self.stride[j] != 0) {
                return false;
            }

            let bound = self.combination(
                model,
                rows,
                true,
                |j| self.price[j] - y * a[j],
                [(row, rate)],
            );

            Self::integral(bound) >= target
        };

        [price(first, need, 1.), price(second, other, -1.)]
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
        let initial = self.priced(model, rows, r, &a, y).min(target);

        if initial >= target {
            return initial;
        }

        // At that price the kth multiplier vanishes. Check which
        // other inequalities the implied primal step would cross.
        // This calculation changes neither the basis nor its history.
        let step = (f64::from(r.rhs) - r.activity(&self.x)) / a[k];
        let mut x = self.x;

        for (v, p) in x.iter_mut().zip(self.inverse.chunks_exact(self.pitch)) {
            *v += p[k] * step;
        }

        let mut gain = 0.;
        let mut best = None;
        let mut d = Direction::new();

        for (index, cut) in rows.iter().enumerate() {
            if self.tight(usize::from(cut.slot)) == index {
                continue;
            }

            let violation = f64::from(cut.rhs) - cut.activity(&x);

            if violation <= 1e-6 {
                continue;
            }

            self.direction(cut, &mut d.0);
            let shift = d.0[k] / a[k];

            if shift >= 0. {
                continue;
            }

            // Give the crossed row price h and raise the branch price
            // by -h * shift. This keeps the kth multiplier at zero.
            // Other unfixed prices limit h in the usual ratio test.
            let mut h = ((target - initial) as f64 + 1.) / violation;

            for (j, (&p, &q)) in d.0.iter().zip(&a).take(self.n).enumerate() {
                let rate = p - shift * q;

                if rate > 1e-6 && self.stride[j] != 0 && j != k {
                    h = h.min((self.price[j] - y * q).max(0.) / rate);

                    if h * violation <= gain {
                        break;
                    }
                }
            }

            if h * violation > gain {
                gain = h * violation;
                best = Some((cut, h, y - shift * h));
            }
        }

        let Some((cut, h, price)) = best else {
            return initial;
        };

        // Pay for only one extra integer check. The estimated gain
        // alone cannot raise a bound or close a branch.
        self.direction(cut, &mut d.0);
        let corrected = self.combination(
            model,
            rows,
            true,
            |i| self.price[i] - price * a[i] - h * d.0[i],
            [(r, price), (cut, h)],
        );

        initial.max(Self::integral(corrected).min(target))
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
        self.project(r, a, None, None);
    }

    fn project(&self, r: &Row, a: &mut Point, first: Option<&Update>, second: Option<&Update>) {
        let a = &mut a[..self.pitch];
        let Some((head, tail)) = r.entries().split_first() else {
            a.fill(0.);
            return;
        };
        // A bound has only one term. Seed the direction directly
        // and accumulate the remaining terms in their original order.
        self.term(head, a, first, second, |v, y| *v = y);

        for t in tail {
            self.term(t, a, first, second, |v, y| *v += y);
        }
    }

    #[inline]
    fn term(
        &self,
        t: &Term,
        a: &mut [f64],
        first: Option<&Update>,
        second: Option<&Update>,
        put: impl Fn(&mut f64, f64),
    ) {
        let n = self.pitch;
        let i = t.col as usize;
        let row = &self.inverse[i * n..(i + 1) * n];
        let c = f64::from(t.coeff);
        let one = first.filter(|u| u.column[i] != 0.);
        let two = second.filter(|u| u.column[i] != 0.);

        match (one, two) {
            (Some(x), Some(y)) => {
                let p = x.column[i];
                let q = y.column[i];

                for (((v, &b), &u), &w) in a.iter_mut().zip(row).zip(&x.row[..n]).zip(&y.row[..n]) {
                    put(v, (b + u * p + w * q) * c);
                }
            }
            (Some(x), None) | (None, Some(x)) => {
                let p = x.column[i];

                for ((v, &b), &u) in a.iter_mut().zip(row).zip(&x.row[..n]) {
                    put(v, (b + u * p) * c);
                }
            }
            (None, None) => {
                for (v, &b) in a.iter_mut().zip(row) {
                    put(v, b * c);
                }
            }
        }
    }

    fn leaving(&self, a: &[f64]) -> Option<usize> {
        match self.pricing(a, |_| false) {
            Step::Exchange(j) => Some(j),
            _ => None,
        }
    }

    // Give the incoming row price y and offset its contribution using
    // the old basis. Rounding and the residual correction are the same
    // as for a bound obtained after changing the basis.
    pub(super) fn priced(&self, model: &Model, rows: &[Row], r: &Row, a: &Point, y: f64) -> i64 {
        Self::integral(self.combination(model, rows, true, |j| self.price[j] - y * a[j], [(r, y)]))
    }

    // Two-pass ratio test. Prefer a larger pivot among the steps
    // compatible with dual feasibility up to numerical tolerances.
    pub(super) fn pricing(&self, a: &[f64], close: impl FnOnce(f64) -> bool) -> Step {
        let mut ratio = f64::INFINITY;

        // For positive q, ratio * q can only decrease. If w already
        // exceeds it, this column can neither tighten the ratio nor
        // pass the second test. Keep possible ties in their input order.
        let mut candidates = [0u8; MAX];
        let mut count = 0;

        for (j, (&q, &w)) in a.iter().zip(&self.price).enumerate() {
            if w <= q * ratio && q > 1e-6 && self.stride[j] != 0 {
                candidates[count] = j as u8;
                count += 1;
                ratio = ratio.min((w.max(0.) + 1e-7) / q);
            }
        }

        // The first pass already proposes a price for the incoming
        // row. A checked bound may make the exchange unnecessary.
        if count > 0 && close(ratio) {
            return Step::Cutoff;
        }

        let mut best = Step::Blocked;
        let mut largest = 1e-6;

        for &u in &candidates[..count] {
            let j = u as usize;
            let q = a[j];

            if q > largest && self.price[j] <= ratio * q {
                best = Step::Exchange(j);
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
        pending: &mut Pending,
    ) -> Violation {
        let cost = self.price[k];
        let scale = 1. / a[k];
        let dx = delta * scale;
        self.z += cost * dx;
        // Only the branch LP can append a path after projection.
        const _: () = assert!(WORDS * 64 + 256 <= u16::MAX as usize);
        self.tight[k] = row.try_into().expect("bounded cut pool");
        self.stride[k] = stride;

        // Scale the direction and update the prices in one pass. The
        // pivot column uses a different multiplier, so recompute that
        // price from the saved cost after the uniform loop.
        for (w, v) in self.price.iter_mut().zip(&mut a[..self.pitch]) {
            *v *= -scale;
            *w += *v * cost;
        }
        a[k] = scale - 1.;
        self.price[k] = cost + cost * a[k];

        let mut worst = Violation::NONE;

        // Update the primal immediately, even for entries below the
        // inverse threshold. A later column sees every prior pivot.
        if pending.len < 2 {
            let (prior, next) = if pending.len == 0 {
                (None, &mut pending.first)
            } else {
                (Some(&pending.first), &mut pending.second)
            };

            for (i, r) in self.inverse.chunks_exact(self.pitch).enumerate() {
                let mut q = r[k];

                if let Some(p) = prior {
                    q += p.column[i] * p.row[k];
                }
                self.x[i] += q * dx;
                worst.duration(i, self.x[i], self.widths[i]);
                next.column[i] = if q.abs() >= 1e-12 { q } else { 0. };
            }
            next.row[..self.pitch].copy_from_slice(&a[..self.pitch]);
            pending.len += 1;

            return worst;
        }

        let list = &mut pending.indices;
        let mut count = 0;
        let column = &mut pending.column;

        for (i, r) in self.inverse.chunks_exact(self.pitch).enumerate() {
            let mut q = r[k];
            q += pending.first.column[i] * pending.first.row[k];
            q += pending.second.column[i] * pending.second.row[k];
            let prior = (pending.first.column[i] != 0.) | (pending.second.column[i] != 0.);
            self.x[i] += q * dx;
            worst.duration(i, self.x[i], self.widths[i]);
            column.0[i] = if q.abs() >= 1e-12 { q } else { 0. };
            list[count] = i as u8;
            count += usize::from(prior || q.abs() >= 1e-12);
        }

        pending.len = 0;
        self.apply(
            &list[..count],
            a,
            &column.0,
            Some(&pending.first),
            Some(&pending.second),
        );

        worst
    }

    fn apply(
        &mut self,
        list: &[u8],
        row: &Point,
        column: &Point,
        first: Option<&Update>,
        second: Option<&Update>,
    ) {
        self.preserve(list);
        let n = self.pitch;
        let z = &row[..n];

        for &i in list {
            let i = i as usize;
            let r = &mut self.inverse[i * n..(i + 1) * n];
            let c = column[i];

            let Some(x) = first else {
                add_scaled(r, z, c);
                continue;
            };
            let a = x.column[i];
            let x = &x.row[..n];

            let Some(y) = second else {
                add_two(r, a, x, c, z);
                continue;
            };
            let b = y.column[i];
            let y = &y.row[..n];

            if a == 0. {
                add_two(r, b, y, c, z);
            } else if b == 0. {
                add_two(r, a, x, c, z);
            } else if c == 0. {
                add_two(r, a, x, b, y);
            } else {
                for (((v, &u), &w), &t) in r.iter_mut().zip(x).zip(y).zip(z) {
                    *v += a * u;
                    *v += b * w;
                    *v += c * t;
                }
            }
        }
    }

    pub(super) fn solve(
        &mut self,
        model: &Model,
        rows: &mut [Row],
        mut cuts: Active,
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        budget.begin()?;

        let n = model.edges.len();

        let mut work = Direction::new();
        let mut pending = Pending::new();
        let a = &mut work.0;

        let mut worst = self.violated_bound();

        // The root may omit old cuts. Remember which tight rows
        // belonged to this LP so only those return after a pivot.
        let mut held = [false; MAX];

        for (v, &j) in held.iter_mut().zip(&self.tight[..n]) {
            *v = cuts.take(usize::from(j));
        }

        let len = rows.len().div_ceil(64);

        for _ in 0..4096 {
            // Increasing row order preserves ties with earlier cuts.
            for (i, &word) in cuts.0[..len].iter().enumerate() {
                let mut m = word;

                while m != 0 {
                    let j = 64 * i + m.trailing_zeros() as usize;
                    worst.consider(j, rows[j].violation(&self.x));
                    m &= m - 1;
                }
            }
            let Some(j) = worst.row else {
                pending.finish(self);
                return Some(());
            };

            budget.pivot()?;

            pending.direction(self, &rows[j], a);
            let k = self.leaving(&a[..n])?;

            if held[k] {
                cuts.insert(self.tight(k));
            }
            held[k] = cuts.take(j);
            rows[j].slot = k as u8;
            worst = self.replace(
                a,
                worst.distance / rows[j].norm,
                j,
                rows[j].stride,
                k,
                &mut pending,
            );
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::super::Edge;
    use super::*;

    impl Basis {
        fn immediate(
            &mut self,
            a: &mut Point,
            delta: f64,
            row: usize,
            stride: u8,
            k: usize,
        ) -> Violation {
            let mut pending = Pending::new();
            let worst = self.replace(a, delta, row, stride, k, &mut pending);
            pending.finish(self);
            worst
        }
    }

    fn parallel(n: usize) -> Model {
        Model {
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
        }
    }

    fn basis_with_size(n: usize) -> Basis {
        Basis::new(&parallel(n))
    }

    #[test]
    fn root_cut_positions_expire_after_rollback_or_projection() {
        let model = parallel(2);
        let mut basis = Basis::new(&model);
        let mut rows = model.bounds(1);
        let j = rows.len();
        let mut cut = Row::new(4);
        cut.push(1, 1).unwrap();
        // Extending the box numbering into padding would skip this cut.
        cut.slot = 2;
        rows.push(cut.finish().unwrap());
        let mut budget = Budget {
            nodes: 2,
            steps: 2,
            stop: &|| false,
        };

        let cp = basis.save();
        basis
            .solve(&model, &mut rows, (j..j + 1).collect(), &mut budget)
            .unwrap();
        assert_eq!(basis.x[1], 4.);
        assert_eq!(rows[j].slot, 1);
        assert_eq!(basis.tight(1), j);

        basis.restore(cp);
        assert_eq!(basis.x[1], 0.);
        basis
            .solve(&model, &mut rows, (j..j + 1).collect(), &mut budget)
            .unwrap();
        assert_eq!(basis.x[1], 4.);
        assert_eq!(basis.certify(&model, &rows), 12);
        assert_eq!((budget.nodes, budget.steps), (0, 0));
    }

    #[test]
    fn pricing_bits_do_not_alias_across_word_and_pool_boundaries() {
        let indices = [
            0,
            63,
            64,
            127,
            128,
            8191,
            8192,
            super::super::closure::MAX_ROWS - 1,
        ];
        let mut cuts: Active = indices.into_iter().collect();

        for j in indices {
            assert!(cuts.take(j));
            assert!(!cuts.take(j));
            cuts.insert(j);
            assert!(cuts.take(j));
        }
        assert!(cuts.0.iter().all(|&w| w == 0));
    }

    #[test]
    fn a_leaving_cut_returns_only_when_selected_for_this_lp() {
        let mut model = parallel(2);
        model.edges[0].price = 1;
        model.edges[1].price = 2;

        for include in [false, true] {
            let mut rows = model.bounds(3);
            let mut basis = Basis::new(&model);
            let mut budget = Budget {
                nodes: 2,
                steps: 8,
                stop: &|| false,
            };

            let first = rows.len();

            for (rhs, a, b) in [(4, 1, 0), (6, 1, 1), (0, -1, 1)] {
                let mut cut = Row::new(rhs);
                cut.push(0, a).unwrap();
                cut.push(1, b).unwrap();
                rows.push(cut.finish().unwrap());
            }
            // Give the sum priority over the comparison at (4,0).
            rows[first + 1].norm = 2.;

            // x >= 4 is tight on entry. The cheaper x supplies all of
            // x + y >= 6, displacing that cut. Once y >= x enters, the
            // missing cut determines whether x = y = 3 is acceptable.
            basis
                .solve(
                    &model,
                    &mut rows,
                    [first].into_iter().collect(),
                    &mut budget,
                )
                .unwrap();
            assert_eq!(basis.x[..2], [4., 0.]);
            let begin = first + usize::from(!include);
            let cuts = (begin..rows.len()).collect();
            basis.solve(&model, &mut rows, cuts, &mut budget).unwrap();
            assert_eq!(basis.x[..2], if include { [4., 4.] } else { [3., 3.] });
        }
    }

    #[test]
    fn projections_overwrite_scratch_and_keep_the_term_order() {
        let mut basis = basis_with_size(11);
        let mut row = Row::new(0);
        let mut work = [f64::NAN; MAX];
        basis.direction(&row, &mut work);
        assert!(work[..basis.pitch].iter().all(|&v| v == 0.));

        // Reordering the first and last terms would lose the final unit.
        basis.inverse[0] = 1e20;
        basis.inverse[basis.pitch] = 1e20;
        basis.inverse[2 * basis.pitch] = 1.;

        for (i, c, expected) in [(0, 1, 1e20), (1, -1, 0.), (2, 1, 1.)] {
            row.push(i, c).unwrap();
            work.fill(f64::NAN);
            basis.direction(&row, &mut work);
            assert_eq!(work[0], expected);
            assert!(work[..basis.pitch].iter().all(|v| v.is_finite()));
            assert!(work[basis.pitch..].iter().all(|v| v.is_nan()));
        }
    }

    #[test]
    fn sibling_bound_charges_both_ends_of_a_duration_without_pivoting() {
        let mut model = parallel(2);
        model.edges[0].width = 2;
        model.edges[0].price = 1;
        model.edges[1].price = 7;
        let mut rows = model.bounds(0);
        let mut basis = Basis::new(&model);
        let mut branch = Row::new(5);
        branch.push(0, 1).unwrap();
        branch.push(1, 1).unwrap();
        let branch = branch.finish().unwrap();

        // The first price gives only 5. At most two units can come
        // from the cheap link. The other three cost seven each.
        assert_eq!(basis.alternative(&model, &rows, &branch, 30), 23);
        assert_eq!(basis.alternative(&model, &rows, &branch, 19), 19);
        assert_eq!(basis.z, 0.);
        assert_eq!(basis.x[..2], [0., 0.]);

        // With x + 2y >= 2 tight, requiring y >= 3 would take
        // x below zero. Charging its lower bound raises 17 to 21.
        let mut turn = Row::new(2);
        turn.push(0, 1).unwrap();
        turn.push(1, 2).unwrap();

        let mut a = [0.; MAX];
        basis.direction(&turn, &mut a);
        basis.immediate(&mut a, 2., rows.len(), 1, 0);
        rows.push(turn);

        let mut lower = Row::new(3);
        lower.push(1, 1).unwrap();
        assert_eq!(basis.alternative(&model, &rows, &lower, 99), 21);
    }

    #[test]
    fn sibling_bound_can_pair_a_branch_with_a_nonbasic_cut() {
        let mut model = parallel(2);
        model.edges[0].price = 2;
        model.edges[1].price = 8;
        let mut rows = model.bounds(1);
        let basis = Basis::new(&model);
        let mut branch = Row::new(8);
        branch.push(0, 1).unwrap();
        branch.push(1, 1).unwrap();
        let branch = branch.finish().unwrap();
        assert_eq!(basis.alternative(&model, &rows, &branch, 80), 16);

        // x + y >= 8 and y >= x require at least four expensive
        // units. Pricing only the box cannot see this restriction.
        let mut cut = Row::new(0);
        cut.push(1, 1).unwrap();
        cut.push(0, -1).unwrap();
        rows.push(cut.finish().unwrap());
        assert_eq!(basis.alternative(&model, &rows, &branch, 80), 40);
        assert_eq!(basis.x[..2], [0., 0.]);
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
    fn prices_use_the_final_multiplier_even_at_the_pivot() {
        for n in [1, 7, 8, 9, MAX] {
            for k in [0, n / 2, n - 1] {
                let mut basis = basis_with_size(n);
                let mut a = [0.; MAX];

                for (i, c) in a[..n].iter_mut().enumerate() {
                    *c = (i as f64 + 1.) / 3.;
                    basis.price[i] = i as f64 - 7.;
                }

                let mut expected = basis.price;
                let scale = 1. / a[k];

                for i in 0..n {
                    let multiplier = if i == k { scale - 1. } else { a[i] * -scale };
                    expected[i] += basis.price[k] * multiplier;
                }
                basis.immediate(&mut a, 1., 2 * n, 1, k);
                assert_eq!(basis.price, expected);
                assert_eq!(a[k], scale - 1.);
            }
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
            let cp = basis.save();

            for step in 0..5 {
                let k = draw(n);

                for q in &mut a[..n] {
                    *q = draw(5) as f64 - 2.;
                }
                a[k] = 1.;
                let found = basis.immediate(&mut a, 1.5, 2 * n + step, 1, k);
                assert_eq!(found, basis.violated_bound());
            }

            basis.restore(cp);
            assert_eq!(basis.violated_bound(), before);
        }
    }

    #[test]
    fn batched_directions_match_immediate_pivots_and_nested_rollback() {
        let mut draw = crate::pdlp::milp::random_index(11753);
        let same = |a: &Basis, b: &Basis| {
            assert_eq!(a.x, b.x);
            assert_eq!(a.price, b.price);
            assert_eq!(a.z, b.z);
            assert_eq!(a.tight, b.tight);
            assert_eq!(a.stride, b.stride);
            assert_eq!(a.inverse, b.inverse);
            assert_eq!(a.history.count, b.history.count);
        };

        // The last batch leaves an unpublished pair. Even the next
        // dimension must start from a clean basis with the same storage.
        let mut pending = Pending::new();

        for n in 1..=MAX {
            let mut a = basis_with_size(n);
            let mut b = basis_with_size(n);

            // Exercise the cutoff in both directions. The primal
            // always consumes the raw column, even on a skipped row.
            for i in 1..n {
                let v = [1e-12_f64.next_down(), 1e-12, -1e-12, 0., 0.4][i % 5];
                a.inverse[i * a.pitch] = v;
                b.inverse[i * b.pitch] = v;
            }

            let mut left = [0.; MAX];
            let mut right = [0.; MAX];

            let batches = [4, 5, 6, 8];
            let mut parents = Vec::new();

            for pivots in batches {
                parents.push((a.save(), b.save()));

                pending.reset();

                for step in 0..pivots {
                    let k = if step == 0 { 0 } else { draw(n) };
                    let mut row = Row::new(1);
                    row.push(k, 3).unwrap();

                    for j in 0..n.min(8) {
                        if j != k {
                            row.push(j, draw(7) as i32 - 3).unwrap();
                        }
                    }
                    a.direction(&row, &mut left);
                    pending.direction(&b, &row, &mut right);
                    assert_eq!(left, right);

                    // Choose the same nonzero divisor even for a
                    // synthetic singular row.
                    if left[k].abs() < 0.125 {
                        left[k] = 1.;
                        right[k] = 1.;
                    }

                    let delta = (draw(37) as f64 - 18.) / 13.;
                    let j = 2 * n + step;
                    let first = a.immediate(&mut left, delta, j, 1, k);
                    let second = b.replace(&mut right, delta, j, 1, k, &mut pending);
                    assert_eq!(first, second);
                    assert_eq!(a.x, b.x);
                    assert_eq!(a.price, b.price);

                    if pending.len == 0 {
                        same(&a, &b);
                    }
                }

                // A cutoff discards the last deferred updates, while
                // a feasible basis must publish it before descending.
                if pivots != 8 {
                    pending.finish(&mut b);
                    same(&a, &b);
                }
            }

            for (left, right) in parents.into_iter().rev() {
                a.restore(left);
                b.restore(right);
                same(&a, &b);
            }
        }
    }

    #[test]
    fn padded_rows_save_only_the_duration_columns() {
        for n in 1..=MAX {
            let mut basis = basis_with_size(n);
            let before = basis.inverse.clone();
            let mut a = [f64::NAN; MAX];

            let cp = basis.save();

            for k in 0..n {
                let mut row = Row::new(1);
                row.push(k, 2).unwrap();
                basis.direction(&row, &mut a);

                for (j, &v) in a[..basis.pitch].iter().enumerate() {
                    assert_eq!(v, if j == k { 2. } else { 0. });
                }
                assert!(a[basis.pitch..].iter().all(|v| v.is_nan()));
                basis.immediate(&mut a, 1., 9000 + k, 1, k);
                assert_eq!(basis.tight(k), 9000 + k);
            }
            assert_eq!(basis.history.blocks[0].len(), n * n);
            assert_eq!(basis.history.columns.len(), n);
            assert!(basis.history.columns.capacity() <= MAX);
            basis.restore(cp);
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
            b.immediate(&mut a, 1., 2 * MAX + k, 2, k);
        };

        let state = |b: &Basis| (b.z, b.x, b.price, b.stride, b.tight, b.inverse.clone());
        let initial = state(&basis);

        for _ in 0..2 {
            let cp = basis.save();

            for i in 0..MAX - 1 {
                pivot(&mut basis, i);
            }
            let mid = state(&basis);
            let nested = basis.save();
            pivot(&mut basis, 0);
            pivot(&mut basis, 0);
            pivot(&mut basis, MAX - 1);
            assert_eq!(basis.history.count, MAX + 1);
            assert_eq!(basis.history.blocks.len(), 2);
            basis.restore(nested);
            assert_eq!(state(&basis), mid);
            pivot(&mut basis, MAX - 1);
            pivot(&mut basis, 1);
            assert_eq!(basis.history.count, MAX);
            basis.restore(cp);
            assert_eq!(state(&basis), initial);
            assert_eq!(basis.history.count, 0);
            assert_eq!(basis.history.start, 0);
            assert!(basis.history.columns.is_empty());
            assert!(basis.history.current.iter().all(|&m| !m));
            assert!(basis.history.blocks.iter().all(Vec::is_empty));
        }
    }
}
