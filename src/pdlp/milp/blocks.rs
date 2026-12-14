//! Connected components of the row-column incidence graph after removing
//! shared constraints. A column belongs to exactly one local problem.

use super::Problem;
use crate::Csr;

#[derive(Default)]
pub(super) struct Block {
    pub cols: Vec<usize>,
    pub rows: Vec<usize>,
}

// Walk the two sparse orientations directly. Materializing the column
// intersection graph would take quadratic space for a dense local row.
pub(super) fn split(
    p: &Problem,
    columns: &Csr<f64>,
    shared: &[usize],
    limit: usize,
    stop: &impl Fn() -> bool,
) -> Option<Vec<Block>> {
    let mut visited = vec![false; p.num_rows()];

    for &i in shared {
        visited[i] = true;
    }

    let mut seen = vec![false; p.num_vars()];
    let mut blocks = Vec::new();

    for j in 0..p.num_vars() {
        if std::mem::replace(&mut seen[j], true) {
            continue;
        }

        if blocks.len() == limit || stop() {
            return None;
        }

        let mut block = Block::default();
        block.cols.push(j);

        let mut k = 0;

        while k < block.cols.len() {
            if k % 256 == 255 && stop() {
                return None;
            }
            for &i in columns.row(block.cols[k]).0 {
                let i = i as usize;

                if std::mem::replace(&mut visited[i], true) {
                    continue;
                }
                block.rows.push(i);

                for &c in p.constraints().row(i).0 {
                    if !std::mem::replace(&mut seen[c as usize], true) {
                        block.cols.push(c as usize);
                    }
                }
            }
            k += 1;
        }
        blocks.push(block);
    }
    // Empty rows have no incident column. Callers check every original
    // constraint before accepting a solution.
    Some(blocks)
}

// The coupling rows are the only interface between blocks. Rank wider
// rows first, trying successively larger separators (including none).
const LINKS: usize = 3;
const LOCAL: usize = 4096;
const STATES: usize = 65536;
const INF: i64 = i64::MAX / 2;

#[derive(Clone, Copy)]
struct Plan {
    usage: [i64; LINKS],
    cost: i64,
    code: usize,
}

impl Block {
    fn assignments(&self, widths: &[usize]) -> Option<usize> {
        let mut count = 1;

        for &j in &self.cols {
            count *= widths[j];

            if count > LOCAL {
                return None;
            }
        }
        Some(count)
    }

    fn decode(&self, p: &Problem, widths: &[usize], mut code: usize, x: &mut [f64]) {
        for &j in &self.cols {
            x[j] = p.var_bounds().lower()[j] + (code % widths[j]) as f64;
            code /= widths[j];
        }
    }
}

struct Model<'a> {
    p: &'a Problem,
    widths: Vec<usize>,
    weights: Vec<[i64; LINKS]>,
    shared: Vec<usize>,
    blocks: Vec<Block>,
}

impl<'a> Model<'a> {
    fn discover(p: &'a Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let a = p.constraints();

        // Bound every integer dot product by 4096 * 256 * 2^20.
        // This also leaves room for the objective offset in binary64.
        if ids.len() != n
            || !(12..=4096).contains(&n)
            || p.num_rows() > 8192
            || a.nnz() > 32768
            || p.offset().abs() > (1u64 << 50) as f64
            || p.offset().fract() != 0.
            || p.objective()
                .iter()
                .chain(a.values())
                .any(|v| v.fract() != 0. || v.abs() > 1048576.)
            || stop()
        {
            return None;
        }
        let mut widths = vec![0; n];

        for &j in ids {
            let lo = p.var_bounds().lower()[j];
            let hi = p.var_bounds().upper()[j];

            if widths[j] != 0
                || lo.abs() > 256.
                || hi.abs() > 256.
                || lo.fract() != 0.
                || hi.fract() != 0.
            {
                return None;
            }
            widths[j] = (hi - lo) as usize + 1;
        }

        let mut rows = (0..p.num_rows())
            .filter(|&i| a.row(i).0.len() >= 2)
            .collect::<Vec<_>>();
        rows.sort_by_key(|&i| std::cmp::Reverse(a.row(i).0.len()));
        let columns = a.transpose();

        for count in 0..=LINKS.min(rows.len()) {
            let shared = &rows[..count];
            let blocks = split(p, &columns, shared, 512, stop)?;

            if blocks.len() < 2 || blocks.iter().all(|b| b.rows.is_empty()) {
                continue;
            }

            let mut work = 0;

            for b in &blocks {
                let weight = b.cols.len() + b.rows.iter().map(|&i| a.row(i).0.len()).sum::<usize>();
                let Some(size) = b.assignments(&widths) else {
                    work = usize::MAX;
                    break;
                };
                work += weight * size;

                if work > 2_000_000 {
                    break;
                }
            }

            if work > 2_000_000 {
                continue;
            }

            let mut weights = vec![[0; LINKS]; n];

            for (r, &i) in shared.iter().enumerate() {
                let (js, vs) = a.row(i);

                for (&j, &v) in js.iter().zip(vs) {
                    weights[j as usize][r] = v as i64;
                }
            }
            return Some(Self {
                p,
                widths,
                weights,
                shared: shared.to_vec(),
                blocks,
            });
        }
        None
    }

    // Local plans depend only on their own columns. Equal resource
    // vectors are interchangeable in every completion of the master.
    fn plans(&self, b: &Block, x: &mut [f64], stop: &impl Fn() -> bool) -> Option<Vec<Plan>> {
        let mut plans = Vec::new();
        let p = self.p;
        let rows = p.row_bounds();

        for code in 0..b.assignments(&self.widths)? {
            if code % 128 == 0 && stop() {
                return None;
            }
            b.decode(p, &self.widths, code, x);

            if !b.rows.iter().all(|&i| {
                let (js, vs) = p.constraints().row(i);
                let value = js
                    .iter()
                    .zip(vs)
                    .map(|(&j, &a)| a * x[j as usize])
                    .sum::<f64>();
                rows.lower()[i] <= value && value <= rows.upper()[i]
            }) {
                continue;
            }

            let mut usage = [0; LINKS];
            let mut cost = 0;

            for &j in &b.cols {
                let v = x[j] as i64;
                cost += v * p.objective()[j] as i64;

                for (t, a) in usage.iter_mut().zip(self.weights[j]) {
                    *t += v * a;
                }
            }

            plans.push(Plan {
                usage,
                cost: cost * p.sense().sign() as i64,
                code,
            });
        }

        plans.sort_unstable_by_key(|p| (p.usage, p.cost, p.code));
        plans.dedup_by_key(|p| p.usage);

        (!plans.is_empty()).then_some(plans)
    }
}

// Shift by each block's coordinate minima so that transitions never
// decrease a usage. This permits signed coefficients and ranged rows.
fn dimensions(
    model: &Model<'_>,
    plans: &mut [Vec<Plan>],
) -> Option<([usize; LINKS], [usize; LINKS])> {
    let rows = model.p.row_bounds();
    let mut shape = [1; LINKS];
    let mut lower = [0; LINKS];

    for (r, &i) in model.shared.iter().enumerate() {
        let mut shift = 0;
        let mut span = 0;

        for list in plans.iter_mut() {
            let start = list.iter().map(|p| p.usage[r]).min()?;
            shift += start;
            let mut width = 0;

            for p in list {
                p.usage[r] -= start;
                width = width.max(p.usage[r]);
            }
            span += width;
        }

        let lo = (rows.lower()[i].ceil() - shift as f64).max(0.);
        let hi = (rows.upper()[i].floor() - shift as f64).min(span as f64);

        if hi < lo || hi >= STATES as f64 {
            return None;
        }
        lower[r] = lo as usize;
        shape[r] = hi as usize + 1;
    }

    Some((shape, lower))
}

fn index([x, y, z]: [usize; LINKS], [width, height, _]: [usize; LINKS]) -> usize {
    (z * height + y) * width + x
}

pub(super) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<super::Incumbent> {
    let model = Model::discover(p, ids, &stop)?;

    let mut x = vec![0.; p.num_vars()];
    let mut plans = model
        .blocks
        .iter()
        .map(|b| model.plans(b, &mut x, &stop))
        .collect::<Option<Vec<_>>>()?;
    let (shape, lower) = dimensions(&model, &mut plans)?;
    let [width, height, depth] = shape;
    let size = width.checked_mul(height)?.checked_mul(depth)?;

    if size > STATES
        || size * plans.len() > 1_000_000
        || size as u64 * plans.iter().map(|list| list.len() as u64).sum::<u64>() > 12_000_000
    {
        return None;
    }

    let mut cost = vec![INF; size];
    cost[0] = 0;

    let mut next = vec![INF; size];

    let mut trace = vec![0u16; size * plans.len()];

    for (list, choice) in plans.iter().zip(trace.chunks_mut(size)) {
        next.fill(INF);

        for (id, plan) in list.iter().enumerate() {
            if stop() {
                return None;
            }

            if plan.usage.iter().zip(shape).any(|(&v, d)| v >= d as i64) {
                continue;
            }

            let delta = plan.usage.map(|v| v as usize);
            let offset = index(delta, shape);

            for z in 0..depth - delta[2] {
                for y in 0..height - delta[1] {
                    let begin = index([0, y, z], shape);
                    // Each run reads and writes contiguous costs. Clipping
                    // the axes separately prevents carries between rows.
                    let stripe = &cost[begin..begin + width - delta[0]];

                    for (i, &old) in stripe.iter().enumerate() {
                        let value = old + plan.cost;
                        let out = begin + i + offset;

                        if old != INF && value < next[out] {
                            next[out] = value;
                            choice[out] = id as u16;
                        }
                    }
                }
            }
        }

        std::mem::swap(&mut cost, &mut next);
    }

    let mut best = INF;
    let mut state = 0;

    for z in lower[2]..depth {
        for y in lower[1]..height {
            for a in lower[0]..width {
                let i = index([a, y, z], shape);

                if cost[i] < best {
                    best = cost[i];
                    state = i;
                }
            }
        }
    }
    if best == INF || stop() {
        return None;
    }

    for k in (0..plans.len()).rev() {
        let plan = plans[k][trace[k * size + state] as usize];
        model.blocks[k].decode(p, &model.widths, plan.code, &mut x);
        state -= index(plan.usage.map(|v| v as usize), shape);
    }

    let point = super::candidate(p, x, ids, 0.)?;
    (point.objective == p.offset() + p.sense().sign() * best as f64).then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, MilpStatus, Settings, solve_milp};

    fn example(seed: usize, links: usize) -> Problem {
        let mut state = seed as u32 + 1;
        let mut draw = |n: u32| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            (state >> 8) % n
        };

        let mut entries = Vec::new();
        let mut cost = Vec::new();

        for j in 0..12 {
            entries.push((j % 4, j, 1.));
            cost.push(draw(23) as f64 - 11.);

            for r in 0..links {
                let coeff = 1. + draw(3) as f64;
                entries.push((4 + r, j, if draw(2) == 0 { coeff } else { -coeff }));
            }
        }

        let mut lo = vec![f64::NEG_INFINITY; 4];
        let mut hi = vec![1.; 4];

        for r in 0..links {
            lo.push(if r == 0 { 0. } else { -2.5 });
            hi.push(if r == 0 { 0. } else { 1.75 });
        }
        let a = Csr::from_triplets(4 + links, 12, entries).unwrap();
        let mut vars = vec![0.; 12];
        vars[0] = -1.;
        let vars = Bounds::new(vars, vec![1.; 12]).unwrap();
        let rows = Bounds::new(lo, hi).unwrap();
        let make = if seed.is_multiple_of(2) {
            Problem::minimize
        } else {
            Problem::maximize
        };
        make(cost, a, rows, vars).unwrap().with_offset(11.).unwrap()
    }

    #[test]
    fn signed_linking_rows_match_exhaustive_integer_search() {
        let ids = (0..12).rev().collect::<Vec<_>>();

        for links in 0..=LINKS {
            for seed in 0..10 {
                let p = example(seed, links);
                let model = Model::discover(&p, &ids, &|| false).unwrap();
                assert_eq!(model.shared.len(), links);
                assert_eq!(model.blocks.len(), 4);
                let mut best = f64::INFINITY;
                let sign = p.sense().sign();

                for bits in 0..2048 {
                    let mut x = vec![0.; 12];

                    for (j, v) in x[1..].iter_mut().enumerate() {
                        *v = ((bits >> j) & 1) as f64;
                    }
                    for v in [-1., 0., 1.] {
                        x[0] = v;

                        if let Some(point) = super::super::candidate(&p, x.clone(), &ids, 0.) {
                            best = best.min(sign * point.objective);
                        }
                    }
                }

                let point = solve(&p, &ids, || false).unwrap();
                assert_eq!(sign * point.objective, best);
                let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
                assert_eq!(result.status, MilpStatus::Optimal);
                assert_eq!(result.nodes, 0);
                assert_eq!(result.best_bound, Some(sign * best));
            }
        }
    }

    #[test]
    fn partial_or_oversized_tables_cannot_certify_optimality() {
        let p = example(1, 3);
        let mut ids = (0..12).collect::<Vec<_>>();
        let calls = std::cell::Cell::new(0);
        assert!(
            solve(&p, &ids, || {
                calls.set(calls.get() + 1);
                calls.get() > 15
            })
            .is_none()
        );
        assert!(calls.get() > 15);
        ids[0] = 1;
        assert!(solve(&p, &ids, || false).is_none());
        ids[0] = 0;
        let mut model = Model::discover(&p, &ids, &|| false).unwrap();
        model.widths.fill(20);
        assert!(model.blocks[0].assignments(&model.widths).is_none());
    }
}
