//! A directed walk can express the duration of a link from either
//! end of its interval. If the resulting sum of forward slacks minus
//! backward slacks is r modulo P, either the former sum is at least r
//! or the latter is at least P-r. Their weighted sum is a valid cut.

use super::{Basis, Budget, LIMIT, MAX, Model, Point, Row};

#[derive(Clone, Copy)]
struct Step {
    from: usize,
    to: usize,
    column: usize,
    side: i32,
    forward: bool,
    offset: i32,
}

#[derive(Clone, Copy)]
struct Label {
    length: f64,
    pos: f64,
    neg: f64,
    shift: i32,
    first: usize,
}

const ZERO: Label = Label {
    length: 0.,
    pos: 0.,
    neg: 0.,
    shift: 0,
    first: usize::MAX,
};

struct Paths {
    n: usize,
    edges: Vec<Step>,
    labels: Vec<Label>,
}

impl Paths {
    fn new(model: &Model) -> Self {
        let mut edges = Vec::with_capacity(4 * model.edges.len());

        for (column, e) in model.edges.iter().enumerate() {
            for (from, to, sign) in [(e.a, e.b, 1), (e.b, e.a, -1)] {
                for (offset, side) in [(e.origin, 1), (e.origin + e.width, -1)] {
                    edges.push(Step {
                        from,
                        to,
                        column,
                        side,
                        forward: side == sign,
                        offset: sign * offset,
                    });
                }
            }
        }

        let n = model.n;
        Self {
            n,
            edges,
            labels: vec![ZERO; n * n],
        }
    }

    fn seed(&self, model: &Model, rows: &mut Vec<Row>) {
        // A two- or three-edge walk needs no prices. Start from the
        // lower endpoint in its direction of travel. The total slack
        // must be at least the residue that closes the walk.
        let room = rows.len() + 2048;
        let mut add = |links: &[&Step]| {
            if rows.len() >= room {
                return;
            }

            let r = (-links.iter().map(|e| e.offset).sum::<i32>()).rem_euclid(model.period);

            if r == 0 {
                return;
            }
            let mut row = Row::new(r);

            for e in links {
                row.push(e.column, e.side).expect("short walk");

                if e.side < 0 {
                    row.rhs -= model.edges[e.column].width;
                }
            }
            rows.push(row.finish().expect("nonempty walk"));
        };

        // Two forward steps per link, one in each direction. Fill
        // their contiguous ranges backwards to preserve input order.
        let mut start = [0; LIMIT + 1];
        let mut links = [0_u16; 2 * MAX];

        for e in &self.edges {
            start[e.from] += usize::from(e.forward);
        }
        for i in 1..=self.n {
            start[i] += start[i - 1];
        }
        for (j, e) in self.edges.iter().enumerate().rev() {
            if e.forward {
                start[e.from] -= 1;
                links[start[e.from]] = j as u16;
            }
        }

        let out = |i: usize| {
            links[start[i]..start[i + 1]]
                .iter()
                .map(|&j| &self.edges[j as usize])
        };

        for i in 0..self.n {
            for a in out(i) {
                if a.to <= i {
                    continue;
                }
                for b in out(a.to) {
                    if b.to == i && b.column != a.column {
                        add(&[a, b]);
                    } else if b.to > i {
                        for c in out(b.to) {
                            if c.to == i {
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
        let d = &mut self.labels;
        d.fill(Label {
            length: f64::INFINITY,
            ..ZERO
        });

        for i in 0..n {
            d[i * n + i] = ZERO;
        }

        for (k, e) in self.edges.iter().enumerate() {
            let v = if e.side > 0 {
                x[e.column]
            } else {
                f64::from(model.edges[e.column].width) - x[e.column]
            }
            .max(0.);

            let (pos, neg) = if e.forward { (v, 0.) } else { (0., v) };
            let length = pos * f64::from(model.period - price) + neg * f64::from(price);
            let dst = &mut d[e.from * n + e.to];

            if length < dst.length {
                *dst = Label {
                    length,
                    pos,
                    neg,
                    shift: e.offset,
                    first: k,
                };
            }
        }

        for k in 0..n {
            // The pivot row stays fixed. Traverse only the other rows in
            // their original order so equal-length walks keep their first step.
            let (before, tail) = d.split_at_mut(k * n);
            let (center, after) = tail.split_at_mut(n);

            for row in before.chunks_exact_mut(n).chain(after.chunks_exact_mut(n)) {
                let a = row[k];

                if !a.length.is_finite() {
                    continue;
                }

                for (dst, b) in row.iter_mut().zip(center.iter()) {
                    let length = a.length + b.length;

                    if length < dst.length - 1e-8 {
                        *dst = Label {
                            length,
                            pos: a.pos + b.pos,
                            neg: a.neg + b.neg,
                            shift: a.shift + b.shift,
                            first: a.first,
                        };
                    }
                }
            }
        }
    }

    // Reconstruct the actual closed walk before deriving its inequality.
    // The path lengths only rank proposals and carry no proof obligation.
    fn cut(&self, model: &Model, close: usize, via: usize) -> Option<Row> {
        let edge = self.edges[close];
        let mut walk = [0; 2 * LIMIT + 1];
        walk[0] = close;
        let mut len = 1;
        let mut shift = edge.offset;
        let mut i = edge.to;

        for end in [via, edge.from] {
            while i != end {
                let k = self.labels[i * self.n + end].first;
                let step = self.edges.get(k)?;
                *walk.get_mut(len)? = k;
                len += 1;
                shift += step.offset;
                i = step.to;
            }
        }

        let r = (-shift).rem_euclid(model.period);

        if r == 0 {
            return None;
        }
        let mut rhs = r * (model.period - r);
        let mut coeff = [0; MAX];

        for &k in &walk[..len] {
            let e = self.edges[k];
            let w = if e.forward { model.period - r } else { r };
            coeff[e.column] += e.side * w;

            if e.side < 0 {
                rhs -= w * model.edges[e.column].width;
            }
        }
        let mut row = Row::new(rhs);

        for (i, &v) in coeff[..model.edges.len()].iter().enumerate() {
            row.push(i, v)?;
        }
        row.finish()
    }

    fn candidates(&self, model: &Model, x: &Point, out: &mut Vec<Row>) {
        let p = model.period;

        for (idx, e) in self.edges.iter().enumerate() {
            let v = if e.side > 0 {
                x[e.column]
            } else {
                f64::from(model.edges[e.column].width) - x[e.column]
            }
            .max(0.);

            let (pos, neg) = if e.forward { (v, 0.) } else { (0., v) };
            let mut most = 1e-5;
            let mut via = 0;

            for k in 0..self.n {
                let a = self.labels[e.to * self.n + k];
                let b = self.labels[k * self.n + e.from];
                let r = (-e.offset - a.shift - b.shift).rem_euclid(p);
                let gap = f64::from(p - r) * (f64::from(r) - pos - a.pos - b.pos)
                    - f64::from(r) * (neg + a.neg + b.neg);

                if gap > most {
                    via = k;
                    most = gap;
                }
            }
            if most > 1e-5
                && let Some(row) = self.cut(model, idx, via)
                && row.violation(x) > 1e-5
            {
                out.push(row);
            }
        }
    }
}

pub(super) fn generate(
    model: &Model,
    budget: &mut Budget<'_>,
    lower: &mut i64,
) -> Option<(Vec<Row>, Basis)> {
    let mut basis = Basis::new(model);
    let mut rows = model.bounds(0);
    let mut paths = Paths::new(model);
    paths.seed(model, &mut rows);

    let mut more = Vec::new();
    let mut prices = [0; 3];
    let first = 2 * model.edges.len();
    let mut active: Vec<usize> = (first..rows.len()).collect();

    for (i, w) in prices.iter_mut().enumerate() {
        *w = ((i as i32 + 1) * model.period / 6).max(1);
    }

    for round in 0..40 {
        basis.solve(model, &rows, active.iter().copied(), budget)?;
        *lower = (*lower).max(basis.certify(model, &rows));

        if round == 39 || budget.nodes == 0 {
            break;
        }

        more.clear();

        for (i, &price) in prices.iter().enumerate() {
            if i > 0 && price == prices[i - 1] {
                continue;
            }

            if (budget.stop)() {
                return None;
            }

            paths.shortest(model, &basis.x, price);
            paths.candidates(model, &basis.x, &mut more);
        }
        if more.is_empty() {
            break;
        }

        more.sort_unstable_by(|a, b| a.entries().cmp(b.entries()).then_with(|| b.rhs.cmp(&a.rhs)));
        more.dedup_by(|a, b| a.entries() == b.entries());
        more.sort_unstable_by(|a, b| b.violation(&basis.x).total_cmp(&a.violation(&basis.x)));
        // Retain the defining rows for dual checks. Scan only close
        // inequalities and the latest proposals at the next solve.
        active.clear();

        let limit = -f64::from(model.period) / 10.;
        active.extend((first..rows.len()).filter(|&j| rows[j].violation(&basis.x) > limit));
        let start = rows.len();
        rows.extend(more.iter().take(128).copied());
        active.extend(start..rows.len());
    }

    Some((rows, basis))
}

#[cfg(test)]
mod tests {
    use super::super::Edge;
    use super::*;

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
            assert_eq!(d.length, 5.);
            assert_eq!(paths.labels[2 * model.n + 4].length, f64::INFINITY);
            assert_eq!(paths.labels[2 * model.n + 2].length, 0.);
            let first = paths.edges[d.first];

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
