//! Eliminate unpriced links outside a spanning tree. Removing a link
//! leaves an interval of possible residues on its tree path. Combine
//! selected bounds on that link before dropping it, to keep interactions
//! between different paths without growing the relaxation too much.

use super::{Basis, Budget, LIMIT, MAX, Model, Phases, Point, Row, gcd};

pub(super) struct Projection {
    pub(super) model: Model,
    pub(super) rows: Vec<Row>,
    pub(super) tree: [bool; MAX],
    pub(super) index: [Option<usize>; MAX],
}

impl Projection {
    // Visit each tree link from the endpoint whose phase is already
    // known. Use the same signed path for winding splits and recovery.
    pub(super) fn walk(
        &self,
        model: &Model,
        mut visit: impl FnMut(usize, usize, usize, i8),
    ) -> [bool; LIMIT] {
        let mut seen = [false; LIMIT];
        seen[0] = true;

        for _ in 1..model.n {
            let mut changed = false;

            for (i, e) in model.edges.iter().enumerate() {
                if self.tree[i] && seen[e.a] != seen[e.b] {
                    let (u, v, s) = if seen[e.a] {
                        (e.a, e.b, 1)
                    } else {
                        (e.b, e.a, -1)
                    };
                    visit(u, v, i, s);
                    seen[v] = true;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        seen
    }

    // Tree links always survive projection. Rounding their accumulated
    // phases with one common shift proposes an integral timetable.
    // The caller must still check every original link and constraint.
    pub(super) fn phases(&self, model: &Model, x: &Point) -> Option<Phases> {
        let mut time = [0.; LIMIT];
        let seen = self.walk(model, |u, v, i, sign| {
            let duration = x[self.index[i].expect("retained tree edge")];
            let d = f64::from(model.edges[i].origin) + duration;
            time[v] = time[u] + f64::from(sign) * d;
        });

        let mut phases = [0; LIMIT];

        for i in 0..model.n {
            if !seen[i] || !time[i].is_finite() {
                return None;
            }
            phases[i] = (time[i] + 0.5).floor().rem_euclid(f64::from(model.period)) as i32;
        }
        Some(phases)
    }
}

// Short, expensive tree paths make changes of winding more costly.
// Prefer priced links so that unpriced ones can be eliminated.
fn spanning(model: &Model) -> [bool; MAX] {
    let peak = model.edges.iter().map(|e| e.price).max().unwrap_or(0);
    let mut links = std::array::from_fn::<_, MAX, _>(|i| i);
    let order = &mut links[..model.edges.len()];
    order.sort_unstable_by(|&i, &j| {
        let a = &model.edges[i];
        let b = &model.edges[j];
        let floor = (peak / 30).max(1);
        (a.price == 0, (a.width + 1) * (b.price + floor))
            .cmp(&(b.price == 0, (b.width + 1) * (a.price + floor)))
            .then(i.cmp(&j))
    });
    let mut group = std::array::from_fn::<_, LIMIT, _>(|i| i);
    let mut tree = [false; MAX];

    for &i in order.iter() {
        let e = &model.edges[i];
        let (a, b) = (group[e.a], group[e.b]);

        if a != b {
            tree[i] = true;

            for k in &mut group[..model.n] {
                if *k == b {
                    *k = a;
                }
            }
        }
    }

    tree
}

fn unique(rows: &mut Vec<Row>) {
    rows.sort_unstable_by(|a, b| a.entries().cmp(b.entries()).then_with(|| b.rhs.cmp(&a.rhs)));
    rows.dedup_by(|a, b| a.entries() == b.entries());
}

// Normalize a positive linear combination of two inequalities. All
// inputs have i16 coefficients and i32 right hand sides. If the result
// does not fit, we can always omit this particular implied inequality.
fn combine(model: &Model, a: &Row, b: &Row, u: i64, v: i64) -> Option<Row> {
    let rhs = u * i64::from(a.rhs) + v * i64::from(b.rhs);
    let mut coeff = [0_i64; MAX];

    for (row, multiplier) in [(a, u), (b, v)] {
        for t in row.entries() {
            coeff[t.col as usize] += multiplier * i64::from(t.coeff);
        }
    }

    let mut divisor = rhs.abs();
    let mut low = 0;

    for (&c, e) in coeff.iter().zip(&model.edges) {
        if c != 0 {
            divisor = gcd(divisor, c.abs());
            low += c.min(0) * i64::from(e.width);
        }
    }
    if low >= rhs {
        return None;
    }
    let mut out = Row::new((rhs / divisor).try_into().ok()?);

    for (i, &c) in coeff[..model.edges.len()].iter().enumerate() {
        if c != 0 {
            out.push(i, (c / divisor).try_into().ok()?)?;
        }
    }
    out.finish()
}

fn closest(model: &Model, rows: Vec<Row>, basis: &Basis) -> Vec<Row> {
    let n = model.edges.len();
    let first = n * 2;

    // Keep the priced rows even if the last solve was ill conditioned.
    let mut active = Vec::with_capacity(n);

    for (i, &price) in basis.price[..n].iter().enumerate() {
        let j = basis.tight(i);

        if j >= first && price > 1e-6 {
            active.push(rows[j]);
        }
    }

    // After saving the active cuts, compact the remaining candidates
    // in the original allocation. The initial box rows are redundant.
    let mut selected: Vec<_> = rows
        .into_iter()
        .skip(first)
        .filter_map(|r| combine(model, &r, &r, 1, 0))
        .collect();
    unique(&mut selected);

    let limit = 4 * n;

    if selected.len() > limit {
        selected.select_nth_unstable_by(limit, |a, b| {
            b.violation(&basis.x).total_cmp(&a.violation(&basis.x))
        });
        selected.truncate(limit);
    }
    selected.extend(active);
    unique(&mut selected);
    selected
}

pub(super) const ROW_LIMIT: usize = 8192;

fn eliminate(
    model: &Model,
    rows: &mut Vec<Row>,
    tree: &[bool; MAX],
    budget: &Budget<'_>,
) -> Option<[bool; MAX]> {
    let mut removed = [false; MAX];
    let mut links = [[(0u16, 0i16); 3 * LIMIT]; 2];

    while rows.len() < ROW_LIMIT {
        if (budget.stop)() {
            return None;
        }

        let mut count = [[0_usize; 2]; MAX];

        for row in rows.iter() {
            for t in row.entries() {
                count[t.col as usize][usize::from(t.coeff < 0)] += 1;
            }
        }

        let pairs = |i: usize| count[i][0] * count[i][1];
        let Some(j) = (0..model.edges.len())
            .filter(|&j| !tree[j] && !removed[j] && model.edges[j].price == 0)
            .min_by_key(|&j| pairs(j))
        else {
            break;
        };

        if pairs(j) > 3 * model.n {
            break;
        }
        removed[j] = true;

        // A one-sided variable only needs its box. Otherwise each
        // list fits the product limit and all row indices are below 8192.
        if pairs(j) > 0 {
            let mut used = [0; 2];

            for (i, row) in rows.iter().enumerate() {
                if let Some(t) = row.entries().iter().find(|t| usize::from(t.col) == j) {
                    let sign = usize::from(t.coeff < 0);
                    links[sign][used[sign]] = (i as u16, t.coeff);
                    used[sign] += 1;
                }
            }
            for &(i, u) in &links[0][..used[0]] {
                for &(k, v) in &links[1][..used[1]] {
                    if let Some(q) = combine(
                        model,
                        &rows[usize::from(i)],
                        &rows[usize::from(k)],
                        -i64::from(v),
                        i64::from(u),
                    ) {
                        rows.push(q);
                    }
                }
            }
        }

        // Eliminate against the box as well, including one-sided links.
        rows.retain_mut(|r| {
            let Some(k) = r.entries().iter().position(|t| t.col as usize == j) else {
                return true;
            };
            let gain = i32::from(r.terms[k].coeff.max(0)) * model.edges[j].width;
            let Some(rhs) = r.rhs.checked_sub(gain) else {
                return false;
            };
            r.rhs = rhs;
            r.terms.copy_within(k + 1..r.len as usize, k);
            r.len -= 1;
            let low: i64 = r
                .entries()
                .iter()
                .map(|t| i64::from(t.coeff.min(0)) * i64::from(model.edges[t.col as usize].width))
                .sum();

            low < i64::from(rhs) && r.len > 0
        });
    }

    Some(removed)
}

pub(super) fn reduce(
    model: &Model,
    root: (Vec<Row>, Basis),
    budget: &Budget<'_>,
) -> Option<Projection> {
    let tree = spanning(model);
    let mut cuts = closest(model, root.0, &root.1);
    drop(root.1);

    let removed = eliminate(model, &mut cuts, &tree, budget)?;
    let mut index = [None; MAX];
    let mut edges = Vec::with_capacity(model.edges.len());

    for (i, e) in model.edges.iter().enumerate() {
        if !removed[i] {
            index[i] = Some(edges.len());
            edges.push(e.clone());
        }
    }
    let reduced = Model {
        n: model.n,
        period: model.period,
        edges,
    };
    cuts.retain_mut(|r| {
        let Some(mut q) = combine(model, r, r, 1, 0) else {
            return false;
        };

        for t in &mut q.terms[..q.len as usize] {
            t.col = index[t.col as usize].expect("only retained terms") as u8;
        }

        *r = q;
        true
    });
    unique(&mut cuts);

    // Append every branch to this same pool. Allow room for the
    // path without doubling the entire cut allocation on descent.
    let mut rows = reduced.bounds(cuts.len() + (2 * reduced.edges.len()).min(MAX));
    rows.extend(cuts);
    Some(Projection {
        model: reduced,
        rows,
        tree,
        index,
    })
}

#[test]
fn projecting_a_one_sided_column_ignores_the_pair_limit() {
    let model = Model {
        n: 2,
        period: 10,
        edges: (0..2)
            .map(|column| super::Edge {
                a: 0,
                b: 1,
                width: 4,
                price: column as i32,
                origin: 0,
                column,
            })
            .collect(),
    };

    let budget = Budget {
        nodes: 1,
        steps: 1,
        stop: &|| false,
    };

    let tree = spanning(&model);

    for sign in [-1, 1] {
        let mut row = Row::new(if sign > 0 { 5 } else { 1 });
        row.push(0, sign).unwrap();
        row.push(1, 1).unwrap();
        let mut rows = vec![row.finish().unwrap(); 3 * LIMIT + 1];
        let removed = eliminate(&model, &mut rows, &tree, &budget).unwrap();
        assert!(removed[0] && !removed[1]);
        assert_eq!(rows.len(), 3 * LIMIT + 1);
        assert!(
            rows.iter()
                .all(|r| r.len == 1 && r.terms[0].col == 1 && r.rhs == 1)
        );
    }
}
