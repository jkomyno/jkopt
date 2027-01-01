//! A directed walk can express the duration of a link from either
//! end of its interval. If the resulting sum of forward slacks minus
//! backward slacks is r modulo P, either the former sum is at least r
//! or the latter is at least P-r. Their weighted sum is a valid cut.

use super::{Basis, Budget, LIMIT, MAX, Model, Point, Row};

// At most 64 events and 256 columns, with four steps per column.
#[derive(Clone, Copy)]
struct Step {
    from: u8,
    to: u8,
    column: u8,
    side: i32,
    forward: bool,
    offset: i32,
}

#[derive(Clone, Copy)]
struct Label {
    pos: f64,
    neg: f64,
    shift: i32,
    first: u16,
}

const ZERO: Label = Label {
    pos: 0.,
    neg: 0.,
    shift: 0,
    first: u16::MAX,
};

// Each column has four choices in walk order. Bit 1 reverses
// the link, bit 0 chooses its upper endpoint. Reconstruct them
// from the original link so the distance array needs no extra
// allocation beyond the two vectors used for separation.
fn endpoint(model: &Model, k: usize) -> Step {
    let edge = &model.edges[k / 4];
    let (a, b, sign) = if k & 2 == 0 {
        (edge.a, edge.b, 1)
    } else {
        (edge.b, edge.a, -1)
    };
    let (base, side) = if k & 1 == 0 {
        (edge.origin, 1)
    } else {
        (edge.origin + edge.width, -1)
    };
    Step {
        from: a as u8,
        to: b as u8,
        column: (k / 4) as u8,
        side,
        offset: sign * base,
        forward: side == sign,
    }
}

fn steps(model: &Model) -> impl DoubleEndedIterator<Item = Step> + ExactSizeIterator + '_ {
    (0..4 * model.edges.len()).map(|k| endpoint(model, k))
}

struct Paths {
    n: usize,
    labels: Vec<Label>,
    lengths: Vec<f64>,
}

impl Paths {
    fn new(model: &Model) -> Self {
        let n = model.n;
        Self {
            n,
            labels: vec![ZERO; n * n],
            lengths: vec![0.; n * n],
        }
    }

    // The first LP normally has only two- and three-link walks.
    // With very few LPs we may never get to ask it for another walk.
    // Probe the same three prices early, allowing cheaper links
    // to move further from their lower bounds. A trial slack is
    // used only for path selection. Each cut still has to come from
    // a reconstructed walk and exclude the all-zero starting point.
    fn initial(
        &mut self,
        model: &Model,
        rows: &mut Vec<Row>,
        prices: [i32; 3],
        stop: &dyn Fn() -> bool,
    ) -> Option<()> {
        let edges = &model.edges;
        let total = edges.iter().map(|e| f64::from(e.price)).sum::<f64>();

        if total == 0. {
            return Some(());
        }
        let mean = total / edges.len() as f64;
        let zero = [0.; MAX];
        let mut x = zero;
        let mut batch = Batch::append(rows, &zero);

        for (k, price) in prices.into_iter().enumerate() {
            if stop() {
                return None;
            }

            for (v, e) in x.iter_mut().zip(edges) {
                let w = f64::from(e.width);
                // Balance a pull toward the middle or the first
                // quarter of the box against the price of moving.
                // min mean * (x - target)^2 + price * x^2
                *v = match k {
                    0 => 0.25 * w,
                    1 => w * (0.5 * mean) / (mean + f64::from(e.price)),
                    _ => w * (0.25 * mean) / (mean + f64::from(e.price)),
                };
            }
            self.shortest(model, &x, price);
            self.candidates(model, &mut batch);
        }

        // At zero only positive terms can repair a violated row.
        // Favor violations without much cheap slack. The floor keeps
        // free links finite. These weights only affect pivot order.
        let weight = &mut x;

        for (v, e) in weight.iter_mut().zip(edges) {
            *v = (mean / (f64::from(e.price) + mean / 8.)).sqrt();
        }

        for r in &mut rows[2 * edges.len()..] {
            let mut norm = 0.;

            for t in r.entries() {
                if t.coeff > 0 {
                    let a = f64::from(t.coeff) * weight[t.col as usize];
                    norm += a * a;
                }
            }
            if norm > 0. {
                r.norm = norm.sqrt().recip();
            }
        }
        Some(())
    }

    fn seed(&self, model: &Model, rows: &mut Vec<Row>) {
        // A two- or three-edge walk needs no prices. Start from the
        // lower endpoint in its direction of travel. The total slack
        // must be at least the residue that closes the walk.
        let room = rows.len() + SHORT_WALKS;
        let mut add = |links: &[Step]| {
            if rows.len() >= room {
                return;
            }

            let r = (-links.iter().map(|e| e.offset).sum::<i32>()).rem_euclid(model.period);

            if r == 0 {
                return;
            }
            let mut row = Row::new(r);

            for e in links {
                row.push(usize::from(e.column), e.side).expect("short walk");

                if e.side < 0 {
                    row.rhs -= model.edges[usize::from(e.column)].width;
                }
            }
            rows.push(row.finish().expect("nonempty walk"));
        };

        // Two forward steps per link, one in each direction. Fill
        // their contiguous ranges backwards to preserve input order.
        let mut start = [0; LIMIT + 1];
        let mut links = [0_u16; 2 * MAX];

        for e in steps(model) {
            start[usize::from(e.from)] += usize::from(e.forward);
        }
        for i in 1..=self.n {
            start[i] += start[i - 1];
        }
        for (j, e) in steps(model).enumerate().rev() {
            if e.forward {
                start[usize::from(e.from)] -= 1;
                links[start[usize::from(e.from)]] = j as u16;
            }
        }

        let out = |i: usize| {
            links[start[i]..start[i + 1]]
                .iter()
                .map(|&j| endpoint(model, j as usize))
        };

        for i in 0..self.n {
            for a in out(i) {
                if usize::from(a.to) <= i {
                    continue;
                }
                for b in out(usize::from(a.to)) {
                    if usize::from(b.to) == i && usize::from(b.column) != usize::from(a.column) {
                        add(&[a, b]);
                    } else if usize::from(b.to) > i {
                        for c in out(usize::from(b.to)) {
                            if usize::from(c.to) == i {
                                add(&[a, b, c]);
                            }
                        }
                    }
                }
            }
        }
    }

    fn shortest(&mut self, model: &Model, x: &Point, price: i32) {
        let n = self.n;
        let labels = &mut self.labels;
        let lengths = &mut self.lengths;
        lengths.fill(f64::INFINITY);
        labels.fill(ZERO);

        for i in 0..n {
            lengths[i * n + i] = 0.;
        }

        for (k, e) in steps(model).enumerate() {
            let v = if e.side > 0 {
                x[usize::from(e.column)]
            } else {
                f64::from(model.edges[usize::from(e.column)].width) - x[usize::from(e.column)]
            }
            .max(0.);

            let (pos, neg) = if e.forward { (v, 0.) } else { (0., v) };
            let length = pos * f64::from(model.period - price) + neg * f64::from(price);
            let index = usize::from(e.from) * n + usize::from(e.to);

            if length < lengths[index] {
                lengths[index] = length;
                labels[index] = Label {
                    pos,
                    neg,
                    shift: e.offset,
                    first: k as u16,
                };
            }
        }

        for k in 0..n {
            // The pivot row stays fixed. Traverse only the other
            // rows so ties retain the original first step.
            let (before, tail) = lengths.split_at_mut(k * n);
            let (center, after) = tail.split_at_mut(n);
            let (left, tail) = labels.split_at_mut(k * n);
            let (via, right) = tail.split_at_mut(n);
            let paths = left.chunks_exact_mut(n).chain(right.chunks_exact_mut(n));

            for (row, line) in before
                .chunks_exact_mut(n)
                .chain(after.chunks_exact_mut(n))
                .zip(paths)
            {
                let a = row[k];

                if !a.is_finite() {
                    continue;
                }

                let first = line[k];
                let mut update = |i: usize| {
                    let b = via[i];
                    line[i] = Label {
                        pos: first.pos + b.pos,
                        neg: first.neg + b.neg,
                        shift: first.shift + b.shift,
                        first: first.first,
                    };
                };

                let mut start = 0;
                // Distances are contiguous. Compare eight candidates
                // together and touch the walk data only on improvements.
                const LANES: usize = 8;
                let (whole, _) = row.as_chunks_mut::<LANES>();

                for (u, w) in whole.iter_mut().zip(center.as_chunks::<LANES>().0) {
                    let mut mask = 0u32;

                    for i in 0..LANES {
                        let weight = a + w[i];
                        let win = weight < u[i] - 1e-8;
                        mask |= u32::from(win) << i;
                    }
                    while mask != 0 {
                        let pos = mask.trailing_zeros() as usize;
                        u[pos] = a + w[pos];
                        update(start + pos);

                        mask &= mask - 1;
                    }

                    start += LANES;
                }

                for (i, (dst, b)) in row[start..].iter_mut().zip(&center[start..]).enumerate() {
                    let v = a + *b;

                    if v < *dst - 1e-8 {
                        *dst = v;
                        update(start + i);
                    }
                }
            }
        }
    }

    // Reconstruct the actual closed walk before deriving its inequality.
    // The path lengths only rank proposals and carry no proof obligation.
    fn cut(&self, model: &Model, close: usize, via: usize) -> Option<Row> {
        let edge = endpoint(model, close);
        let mut walk = [0; 2 * LIMIT + 1];
        walk[0] = close;
        let mut len = 1;
        let mut shift = edge.offset;
        let mut i = usize::from(edge.to);

        for end in [via, usize::from(edge.from)] {
            while i != end {
                let k = usize::from(self.labels[i * self.n + end].first);

                if k >= 4 * model.edges.len() {
                    return None;
                }
                let step = endpoint(model, k);
                *walk.get_mut(len)? = k;
                len += 1;
                shift += step.offset;
                i = usize::from(step.to);
            }
        }

        let r = (-shift).rem_euclid(model.period);

        if r == 0 {
            return None;
        }
        let mut rhs = r * (model.period - r);
        let mut coeff = [0; MAX];
        let mut touched = [0_u64; MAX / 64];

        for &k in &walk[..len] {
            let e = endpoint(model, k);
            let w = if e.forward { model.period - r } else { r };
            let j = usize::from(e.column);
            touched[j / 64] |= 1 << (j % 64);
            coeff[j] += e.side * w;

            if e.side < 0 {
                rhs -= w * model.edges[j].width;
            }
        }
        let mut row = Row::new(rhs);

        // Visit only the columns of the walk in ascending order.
        // Repeated visits can cancel. Row::push drops those zeros.
        for (k, mut word) in touched.into_iter().enumerate() {
            while word != 0 {
                let j = 64 * k + word.trailing_zeros() as usize;
                row.push(j, coeff[j])?;
                word &= word - 1;
            }
        }
        row.finish()
    }

    fn candidates(&self, model: &Model, batch: &mut Batch<'_>) {
        let p = model.period;

        // The two endpoint choices have the same directed path back.
        // Price both with one walk through the labels. Winning ties
        // still go to the first intermediate vertex in each scan.
        for pair in 0..2 * model.edges.len() {
            let e = endpoint(model, 2 * pair);
            let other = endpoint(model, 2 * pair + 1);
            let j = usize::from(e.column);
            let u = batch.x[j].max(0.);
            let v = (f64::from(model.edges[j].width) - batch.x[j]).max(0.);
            let (left, right) = if e.forward {
                ((u, 0.), (0., v))
            } else {
                ((0., u), (v, 0.))
            };

            let delta = (e.offset - other.offset).rem_euclid(p);
            let start = usize::from(e.to) * self.n;
            let mut first = (1e-5, 0);
            let mut second = (1e-5, 0);

            for (k, a) in self.labels[start..start + self.n].iter().enumerate() {
                let b = &self.labels[k * self.n + usize::from(e.from)];
                let r = (-e.offset - a.shift - b.shift).rem_euclid(p);
                let next = if r + delta >= p {
                    r + delta - p
                } else {
                    r + delta
                };

                let gap = |r: i32, (pos, neg): (f64, f64)| {
                    f64::from(p - r) * (f64::from(r) - pos - a.pos - b.pos)
                        - f64::from(r) * (neg + a.neg + b.neg)
                };
                let lo = gap(r, left);
                let hi = gap(next, right);

                if lo > first.0 {
                    first = (lo, k);
                }

                if hi > second.0 {
                    second = (hi, k);
                }
            }

            for (j, (gain, via)) in [first, second].into_iter().enumerate() {
                if gain > 1e-5
                    && let Some(row) = self.cut(model, 2 * pair + j, via)
                {
                    batch.insert(row);
                }
            }
        }
    }
}

// One round has three prices and at most four proposals per edge
// per price. Slots contain indices plus one. The table therefore
// always has space, even with no duplicates.
const SLOTS: usize = (3 * 4 * MAX + 1).next_power_of_two();

struct Batch<'a> {
    rows: &'a mut Vec<Row>,
    x: &'a Point,
    slots: [u16; SLOTS],
}

impl<'a> Batch<'a> {
    fn new(rows: &'a mut Vec<Row>, x: &'a Point) -> Self {
        rows.clear();
        Self::append(rows, x)
    }

    // A seed batch appends directly to the box and short-walk
    // rows. Only rows of this batch participate in its hash table.
    fn append(rows: &'a mut Vec<Row>, x: &'a Point) -> Self {
        Self {
            rows,
            x,
            slots: [0; SLOTS],
        }
    }

    fn insert(&mut self, row: Row) {
        let key = row.entries().iter().fold(0usize, |v, t| {
            v.wrapping_mul(31)
                .wrapping_add(usize::from(t.col) * 7)
                .wrapping_add(t.coeff as usize)
        });

        let mut i = key % SLOTS;

        while self.slots[i] != 0 {
            let prior = &mut self.rows[usize::from(self.slots[i]) - 1];

            // Compare every term. An already violated row remains
            // violated if the same left hand side has a larger RHS.
            if prior.entries() == row.entries() {
                prior.rhs = prior.rhs.max(row.rhs);
                return;
            }

            i = (i + 1) % SLOTS;
        }
        if row.violation(self.x) > 1e-5 {
            self.slots[i] = (self.rows.len() + 1) as u16;
            self.rows.push(row);
        }
    }
}

const SHORT_WALKS: usize = 2048;
const ROUNDS: usize = 40;
const KEEP: usize = 128;
// Two box rows per duration, the short walks, up to three prices
// at four endpoints in the initial batch, then the kept batches.
pub(super) const MAX_ROWS: usize = 2 * MAX + SHORT_WALKS + 3 * 4 * MAX + (ROUNDS - 1) * KEEP;

// These are new proposals, all with Euclidean normalization.
// Cache the signed distances in the norm slots for the sort, then
// rebuild the norms of the survivors before the LP sees them. This
// avoids a dot product per comparison and a parallel score array.
fn shortlist(rows: &mut Vec<Row>, x: &Point) {
    // Preserve the existing order for equally violated cuts.
    rows.sort_unstable_by(|a, b| a.entries().cmp(b.entries()));

    for row in &mut *rows {
        row.norm = row.violation(x);
    }

    rows.sort_unstable_by(|a, b| b.norm.total_cmp(&a.norm));
    rows.truncate(KEEP);

    for row in rows {
        *row = row.finish().expect("nonempty walk cut");
    }
}

pub(super) fn generate(
    model: &Model,
    budget: &mut Budget<'_>,
    lower: &mut i64,
) -> Option<(Vec<Row>, Basis)> {
    if budget.nodes == 0 || (budget.stop)() {
        return None;
    }

    let mut basis = Basis::new(model);
    // Dense event graphs start with many two- and three-link walks.
    // Leave room for three of each link's two orientations. Sparse
    // graphs can start with just the duration bounds.
    let links = model.edges.len();
    let extra = if links >= 2 * model.n { 6 * links } else { 0 };
    let mut rows = model.bounds(extra);
    let mut paths = Paths::new(model);
    paths.seed(model, &mut rows);

    let mut more = Vec::new();
    let mut prices = [0; 3];
    let first = 2 * model.edges.len();

    for (i, w) in prices.iter_mut().enumerate() {
        *w = ((i as i32 + 1) * model.period / 6).max(1);
    }

    // On a connected graph each link outside a spanning tree adds
    // an independent circuit. Count four endpoint choices at each
    // price per circuit as an estimate of the proposals to explore.
    // If even a full batch per LP would barely cover them, separate
    // longer walks immediately. This only changes cut selection.
    let circuits = (links + 1).saturating_sub(model.n);
    let initial = (4 * prices.len() * circuits / KEEP).max(8);

    if budget.nodes <= initial as u64 && budget.steps > 0 {
        paths.initial(model, &mut rows, prices, budget.stop)?;
    }

    let mut active = (first..rows.len()).collect();

    for round in 0..ROUNDS {
        let solved = basis.solve(model, &mut rows, active, budget);
        // Even an interrupted solve supplies candidate multipliers.
        // Recompute the bound from integer combinations and box
        // endpoints before discarding the partial basis.
        *lower = (*lower).max(basis.certify(model, &rows));
        solved?;

        if round + 1 == ROUNDS || budget.nodes == 0 {
            break;
        }

        // A one-LP search never needs a second batch.
        if round == 0 {
            more.reserve(links.next_power_of_two());
        }

        let mut batch = Batch::new(&mut more, &basis.x);

        for (i, &price) in prices.iter().enumerate() {
            if i > 0 && price == prices[i - 1] {
                continue;
            }

            if (budget.stop)() {
                return None;
            }

            paths.shortest(model, &basis.x, price);
            paths.candidates(model, &mut batch);
        }

        if more.is_empty() {
            break;
        }

        shortlist(&mut more, &basis.x);

        // Retain the defining rows for dual checks. Scan only close
        // inequalities and the latest proposals at the next solve.
        let limit = -f64::from(model.period) / 10.;
        let start = rows.len();
        active = (first..start)
            .filter(|&j| rows[j].violation(&basis.x) > limit)
            .chain(start..start + more.len())
            .collect();

        // Each later LP can admit at most KEEP rows. If geometric
        // growth would exceed the remaining budget, this is the last
        // time the cut pool needs to grow.
        let rounds = budget.nodes.min((ROUNDS - round - 1) as u64) as usize;
        let remaining = KEEP * rounds;
        let capacity = rows.capacity();

        if start + more.len() > capacity && start + remaining < 2 * capacity {
            rows.reserve_exact(remaining);
        }
        rows.append(&mut more);
    }

    Some((rows, basis))
}

#[cfg(test)]
mod tests {
    use super::super::Edge;
    use super::*;

    #[test]
    fn shortlists_preserve_ties_and_restore_the_original_norms() {
        let mut draw = crate::pdlp::milp::random_index(9212);

        for size in [0, 1, KEEP - 1, KEEP, KEEP + 1, 3 * KEEP] {
            for ties in [true, false] {
                let mut x = [0.; MAX];
                let mut rows = Vec::with_capacity(size);

                for i in 0..size {
                    let k = draw(MAX);
                    let mut row = Row::new(if ties { 5 } else { draw(100) as i32 - 25 });
                    row.push(k, if ties { 3 } else { draw(31) as i32 + 1 })
                        .unwrap();
                    row.push((k + 1 + i % 9) % MAX, -4).unwrap();

                    if !ties {
                        x[k] = draw(47) as f64 / 4.;
                    }

                    rows.push(row.finish().unwrap());
                }
                let mut expected = rows.clone();
                expected.sort_unstable_by(|a, b| a.entries().cmp(b.entries()));
                expected.sort_unstable_by(|a, b| b.violation(&x).total_cmp(&a.violation(&x)));
                expected.truncate(KEEP);
                shortlist(&mut rows, &x);
                assert_eq!(rows.len(), expected.len());

                for (a, b) in rows.iter().zip(&expected) {
                    assert!(a.entries() == b.entries());
                    assert_eq!((a.rhs, a.norm), (b.rhs, b.norm));
                }
            }
        }
    }

    #[test]
    fn proposals_compare_colliding_rows_and_keep_the_strongest_rhs() {
        let make = |col, coeff, rhs| {
            let mut r = Row::new(rhs);
            r.push(col, coeff).unwrap();
            r.finish().unwrap()
        };

        let mut rows = Vec::new();
        let x = [0.; MAX];
        let mut batch = Batch::new(&mut rows, &x);
        // Both keys start at 8. The lookup must pass the other row.
        batch.insert(make(0, 8, 2));
        batch.insert(make(1, 1, 3));
        batch.insert(make(1, 1, 6));
        batch.insert(make(0, 8, 1));
        batch.insert(make(2, 1, -1));
        assert_eq!(rows.len(), 2);
        assert_eq!((rows[0].rhs, rows[1].rhs), (2, 6));
        assert_eq!(rows[1].entries()[0].col, 1);
        Batch::new(&mut rows, &x).insert(make(0, 8, 1));
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].rhs, 1);
    }

    #[test]
    fn batched_walks_match_scalar_relaxations_at_every_event_count() {
        let mut draw = crate::pdlp::milp::random_index(34981);

        for n in 2..=LIMIT {
            let period = 2 + draw(LIMIT - 1) as i32;
            let mut x = [0.; MAX];
            let model = Model {
                n,
                period,
                edges: (0..4 * n)
                    .map(|column| {
                        let a = draw(n);
                        let width = draw(period as usize) as i32;
                        x[column] = f64::from(width) * draw(257) as f64 / 256.;
                        Edge {
                            column,
                            a,
                            b: (a + 1 + draw(n - 1)) % n,
                            origin: draw(period as usize) as i32,
                            width,
                            price: 0,
                        }
                    })
                    .collect(),
            };
            let mut paths = Paths::new(&model);

            let mut distance = vec![f64::INFINITY; n * n];
            let price = 1 + draw(period as usize - 1) as i32;

            for k in 0..n {
                distance[k * n + k] = 0.;
            }
            for e in &model.edges {
                let u = x[e.column];
                let v = f64::from(e.width) - u;
                let forward = f64::from(period - price);
                let back = f64::from(price);
                let ab = e.a * n + e.b;
                let ba = e.b * n + e.a;
                distance[ab] = distance[ab].min(u * forward).min(v * back);
                distance[ba] = distance[ba].min(u * back).min(v * forward);
            }
            for k in 0..n {
                for i in 0..n {
                    for j in 0..n {
                        let length = distance[i * n + k] + distance[k * n + j];

                        if length < distance[i * n + j] - 1e-8 {
                            distance[i * n + j] = length;
                        }
                    }
                }
            }

            paths.shortest(&model, &x, price);
            assert_eq!(paths.lengths, distance, "{n} events");
        }
    }

    #[test]
    fn paired_endpoints_match_independent_walks_across_prices() {
        let mut draw = crate::pdlp::milp::random_index(11753);
        let mut compared = 0;

        for trial in 0..96 {
            let n = 3 + draw(7);
            let period = 2 + draw(LIMIT - 1) as i32;
            let mut x = [0.; MAX];
            let model = Model {
                n,
                period,
                edges: (0..n * 4)
                    .map(|column| {
                        let a = draw(n);
                        let width = draw(period as usize) as i32;
                        x[column] = f64::from(width) * draw(9) as f64 / 8.;
                        Edge {
                            column,
                            a,
                            b: (a + 1 + draw(n - 1)) % n,
                            origin: draw(period as usize) as i32,
                            width,
                            price: 1,
                        }
                    })
                    .collect(),
            };
            let mut paths = Paths::new(&model);
            let mut actual = Vec::new();
            let mut batch = Batch::new(&mut actual, &x);
            let mut expected = Vec::new();

            for price in [1, (period / 2).max(1), period - 1] {
                paths.shortest(&model, &x, price);
                paths.candidates(&model, &mut batch);

                for (idx, e) in steps(&model).enumerate() {
                    let j = usize::from(e.column);
                    let slack = if e.side > 0 {
                        x[j]
                    } else {
                        f64::from(model.edges[j].width) - x[j]
                    };
                    let (pos, neg) = if e.forward { (slack, 0.) } else { (0., slack) };
                    let mut most = 1e-5;
                    let mut via = 0;

                    for k in 0..n {
                        let a = paths.labels[usize::from(e.to) * n + k];
                        let b = paths.labels[k * n + usize::from(e.from)];
                        let r = (-e.offset - a.shift - b.shift).rem_euclid(period);
                        let gap = f64::from(period - r) * (f64::from(r) - pos - a.pos - b.pos)
                            - f64::from(r) * (neg + a.neg + b.neg);

                        if gap > most {
                            via = k;
                            most = gap;
                        }
                    }
                    if most > 1e-5
                        && let Some(r) = paths.cut(&model, idx, via)
                        && r.violation(&x) > 1e-5
                    {
                        expected.push(r);
                    }
                }
            }

            let order =
                |a: &Row, b: &Row| a.entries().cmp(b.entries()).then_with(|| b.rhs.cmp(&a.rhs));
            expected.sort_unstable_by(order);
            expected.dedup_by(|a, b| a.entries() == b.entries());
            actual.sort_unstable_by(order);
            assert_eq!(actual.len(), expected.len(), "trial {trial}");

            for (a, b) in actual.iter().zip(&expected) {
                assert!(a.entries() == b.entries());
                assert_eq!(a.rhs, b.rhs);
            }
            compared += actual.len();
        }
        assert!(compared > 100);
    }

    #[test]
    fn paths_keep_ties_and_rebuild_the_first_step_and_signed_label() {
        let model = Model {
            n: 5,
            period: 10,
            edges: [(2, 1), (0, 1), (0, 3), (2, 3)]
                .into_iter()
                .enumerate()
                .map(|(column, (a, b))| Edge {
                    column,
                    a,
                    b,
                    origin: column as i32 + 1,
                    width: 8,
                    price: 1,
                })
                .collect(),
        };
        let mut paths = Paths::new(&model);
        let mut x = [0.; MAX];
        x[..4].copy_from_slice(&[0.5, 0.25, 0.25, 1.]);

        for direct in [1., 3., 1.] {
            x[3] = direct;
            paths.shortest(&model, &x, 5);
            let d = paths.labels[2 * model.n + 3];
            assert_eq!(paths.lengths[2 * model.n + 3], 5.);
            assert_eq!(paths.lengths[2 * model.n + 4], f64::INFINITY);
            assert_eq!(paths.lengths[2 * model.n + 2], 0.);
            let first = endpoint(&model, usize::from(d.first));

            if direct == 1. {
                assert_eq!((first.to, d.shift, d.pos, d.neg), (3, 4, 1., 0.));
            } else {
                assert_eq!((first.to, d.shift, d.pos, d.neg), (1, 2, 0.75, 0.25));
                let rev = paths.labels[3 * model.n + 2];
                assert_eq!((rev.shift, rev.pos, rev.neg), (-2, 0.25, 0.75));
            }
        }
    }

    #[test]
    fn parallel_links_preserve_walk_order_at_the_event_and_link_limits() {
        let model = Model {
            n: LIMIT,
            period: 10,
            edges: (0..MAX)
                .map(|column| Edge {
                    column,
                    a: column % LIMIT,
                    b: (column + 1) % LIMIT,
                    origin: 1,
                    width: 3,
                    price: 1,
                })
                .collect(),
        };

        let mut rows = Vec::new();
        Paths::new(&model).seed(&model, &mut rows);

        // Only pairs of distinct parallel links can close in <=3 steps.
        // The last group runs back to the first event.
        let copies = MAX / LIMIT;
        assert_eq!(rows.len(), MAX * (copies - 1));

        for row in &rows {
            let [a, b] = row.entries() else {
                panic!("expected pair")
            };
            assert_ne!(a.col, b.col);
            assert_eq!(a.col as usize % LIMIT, b.col as usize % LIMIT);
            assert_eq!(a.coeff, -b.coeff);
            assert_eq!(row.rhs, 0);
        }

        let first = rows[..copies - 1]
            .iter()
            .map(|r| r.entries()[1].col)
            .collect::<Vec<_>>();
        assert_eq!(
            first,
            (1..copies).map(|i| (i * LIMIT) as u8).collect::<Vec<_>>()
        );
    }
}
