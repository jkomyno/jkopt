//! Connected components of the row-column incidence graph after removing
//! shared constraints. A column belongs to exactly one local problem.

use super::Problem;
use crate::Csr;

mod suffix;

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

// The coupling rows are the only interface between blocks.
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

fn assignments(widths: impl Iterator<Item = usize>) -> Option<usize> {
    let mut count = 1;

    for width in widths {
        count *= width;

        if count > LOCAL {
            return None;
        }
    }
    Some(count)
}

impl Block {
    fn assignments(&self, widths: &[usize]) -> Option<usize> {
        assignments(self.cols.iter().map(|&j| widths[j]))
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
    costs: Vec<i64>,
    scale: f64,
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
            || a.values()
                .iter()
                .any(|v| v.fract() != 0. || v.abs() > 1048576.)
            || stop()
        {
            return None;
        }

        // A shared power of two preserves every cost and the offset exactly.
        // Keep the scaled sum within the same integer bounds as the matrix.
        let mut scale = 1.;

        for &v in p.objective().iter().chain([&p.offset()]) {
            while (v * scale).fract() != 0. {
                if scale >= 1048576. {
                    return None;
                }
                scale *= 2.;
            }
        }

        if p.offset().abs() * scale > (1u64 << 50) as f64
            || p.objective().iter().any(|v| v.abs() * scale > 1048576.)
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

        // An unshared row places all its variables in the same block.
        // If that row alone exceeds the local table limit, it must be
        // shared. Discard impossible splits before transposing. Fill
        // the remaining places with the widest rows in input order.
        let mut rows = [0; LINKS];
        let mut scores = [0; LINKS];
        let mut required = 0;

        for i in 0..p.num_rows() {
            let ids = a.row(i).0;

            if ids.len() < 2 {
                continue;
            }
            let mut score = ids.len();

            if assignments(ids.iter().map(|&j| widths[j as usize])).is_none() {
                required += 1;

                if required > LINKS {
                    return None;
                }

                score = usize::MAX;
            }

            if score > scores[LINKS - 1] {
                let k = scores.partition_point(|&v| v >= score);
                scores.copy_within(k..LINKS - 1, k + 1);
                rows.copy_within(k..LINKS - 1, k + 1);
                scores[k] = score;
                rows[k] = i;
            }
        }

        let choices = scores.partition_point(|&v| v > 0);
        let columns = a.transpose();

        for count in required..=choices {
            let shared = &rows[..count];
            let mut blocks = split(p, &columns, shared, n, stop)?;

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

            // The first columns vary fastest in the local code. Put
            // decisions that consume no shared resources first, so
            // all completions of one shared assignment are adjacent.
            for b in &mut blocks {
                b.cols.sort_unstable_by_key(|&j| weights[j] != [0; LINKS]);
            }

            return Some(Self {
                p,
                widths,
                costs: p.objective().iter().map(|&v| (v * scale) as i64).collect(),
                scale,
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
        let p = self.p;
        let rows = p.row_bounds();
        let size = b.assignments(&self.widths)?;
        let local = b.cols.partition_point(|&j| self.weights[j] == [0; LINKS]);
        let stride = b.cols[..local]
            .iter()
            .map(|&j| self.widths[j])
            .product::<usize>();
        let mut plans = Vec::with_capacity((size / stride).min(16));

        let vars = p.var_bounds();
        let sign = p.sense().sign() as i64;
        let mut raw = 0;

        for &j in &b.cols {
            x[j] = vars.lower()[j];
            raw += x[j] as i64 * self.costs[j];
        }

        for base in (0..size).step_by(stride) {
            let mut best = None;

            for code in base..base + stride {
                if code % 128 == 0 && stop() {
                    return None;
                }
                // Increment the mixed-radix code in place. Only the
                // columns up to the last carry need a price update.
                if code != 0 {
                    for &j in &b.cols {
                        let old = x[j];
                        let carry = old == vars.upper()[j];
                        x[j] = if carry { vars.lower()[j] } else { old + 1. };
                        raw += (x[j] - old) as i64 * self.costs[j];

                        if !carry {
                            break;
                        }
                    }
                }
                let cost = sign * raw;

                if best.is_some_and(|(v, _)| cost >= v) {
                    continue;
                }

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

                best = Some((cost, code));
            }

            let Some((cost, code)) = best else {
                continue;
            };

            let mut usage = [0; LINKS];

            for &j in &b.cols[local..] {
                for (t, a) in usage.iter_mut().zip(self.weights[j]) {
                    *t += x[j] as i64 * a;
                }
            }

            plans.push(Plan { usage, cost, code });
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
        let mut step = 0;

        for list in plans.iter_mut() {
            let start = list.iter().map(|p| p.usage[r]).min()?;
            shift += start;
            let mut width = 0;

            for p in list {
                p.usage[r] -= start;
                width = width.max(p.usage[r]);

                if step != 1 {
                    step = super::integral::gcd(step, p.usage[r]);
                }
            }
            span += width;
        }

        let lo = (rows.lower()[i].ceil() - shift as f64).max(0.);
        let hi = (rows.upper()[i].floor() - shift as f64).min(span as f64);

        if hi < lo {
            return None;
        }

        // Every shifted total is a multiple of this step. Divide after
        // clipping to the attainable span to keep all rounding integral.
        let step = step.max(1);
        let lo = (lo as i64 + step - 1) / step;
        let hi = hi as i64 / step;

        if hi < lo || hi >= STATES as i64 {
            return None;
        }

        if step > 1 {
            for plan in plans.iter_mut().flatten() {
                plan.usage[r] /= step;
            }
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

    if stop() {
        return None;
    }

    let (shape, lower) = dimensions(&model, &mut plans)?;

    // With only upper limits, a cheaper plan using no more of any
    // resource can replace its competitor in every feasible combination.
    if lower == [0; LINKS] {
        for list in &mut plans {
            if list.len() > 64 {
                continue;
            }

            list.sort_unstable_by_key(|p| (p.cost, p.usage));
            let mut count = 0;

            for i in 0..list.len() {
                let usage = list[i].usage;

                if !list[..count]
                    .iter()
                    .any(|plan| plan.usage.iter().zip(usage).all(|(&a, b)| a <= b))
                {
                    list[count] = list[i];
                    count += 1;
                }
            }
            list.truncate(count);
        }
    }

    let [width, height, depth] = shape;
    // Limit both approaches relative to the original model. The
    // independent tables need space proportional to the sum of
    // capacities, even when the joint volume cannot be indexed.
    let budget = (16384 * p.num_vars()).min(12_000_000);

    if let Some((best, picks)) = suffix::best(&plans, shape, lower, budget, &stop) {
        for ((block, list), slot) in model.blocks.iter().zip(&plans).zip(picks) {
            block.decode(p, &model.widths, list[usize::from(slot)].code, &mut x);
        }
        return checked(&model, x, ids, best);
    }

    let size = width.checked_mul(height)?.checked_mul(depth)?;

    if stop()
        || size > STATES
        || size * plans.len() > 1_000_000
        || plans.iter().map(Vec::len).sum::<usize>() > budget / size
    {
        return None;
    }

    // Retain the cost layers and recover a minimizing plan on replay.
    // Unreachable states start at INF. Adding any partial cost (at
    // most 2^40 in magnitude) keeps them above INF/2 without branching.
    let mut layers = vec![INF; size * (plans.len() + 1)];
    layers[0] = 0;
    let mut reachable = [1; LINKS];

    for (k, list) in plans.iter().enumerate() {
        let (past, rest) = layers.split_at_mut((k + 1) * size);
        let cost = &past[k * size..];
        let next = &mut rest[..size];
        let mut extent = reachable;

        for plan in list {
            if stop() {
                return None;
            }

            if plan.usage.iter().zip(shape).any(|(&v, d)| v >= d as i64) {
                continue;
            }

            let delta = plan.usage.map(|v| v as usize);
            let offset = index(delta, shape);

            for r in 0..LINKS {
                extent[r] = extent[r].max((reachable[r] + delta[r]).min(shape[r]));
            }

            let len = reachable[0].min(width - delta[0]);

            for z in 0..reachable[2].min(depth - delta[2]) {
                for y in 0..reachable[1].min(height - delta[1]) {
                    let begin = index([0, y, z], shape);
                    let input = &cost[begin..begin + len];
                    let out = &mut next[begin + offset..begin + offset + len];

                    for (to, &from) in out.iter_mut().zip(input) {
                        *to = (*to).min(from + plan.cost);
                    }
                }
            }
        }

        reachable = extent;
    }
    let cost = &layers[size * plans.len()..];
    let mut best = INF / 2;
    let mut state = [0; LINKS];

    for z in lower[2]..depth {
        for y in lower[1]..height {
            for a in lower[0]..width {
                let here = [a, y, z];
                let value = cost[index(here, shape)];

                if value < best {
                    best = value;
                    state = here;
                }
            }
        }
    }
    if best == INF / 2 || stop() {
        return None;
    }

    for k in (0..plans.len()).rev() {
        let target = layers[(k + 1) * size + index(state, shape)];
        let (plan, prev) = plans[k].iter().find_map(|plan| {
            if plan.usage.iter().zip(state).any(|(&v, s)| v > s as i64) {
                return None;
            }

            let prev = std::array::from_fn(|r| state[r] - plan.usage[r] as usize);
            (layers[k * size + index(prev, shape)] + plan.cost == target).then_some((plan, prev))
        })?;
        model.blocks[k].decode(p, &model.widths, plan.code, &mut x);
        state = prev;
    }

    checked(&model, x, ids, best)
}

fn checked(model: &Model<'_>, x: Vec<f64>, ids: &[usize], best: i64) -> Option<super::Incumbent> {
    let p = model.p;
    let point = super::candidate(p, x, ids, 0.)?;
    (point.objective == p.offset() + p.sense().sign() * best as f64 / model.scale).then_some(point)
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

    fn factories(weights: &[[i32; 4]], limits: &[i32]) -> Problem {
        let mut entries = Vec::new();
        let mut cost = vec![0.; 20];
        let mut upper = vec![1.; 20];

        for i in 0..4 {
            let j = 5 * i;
            cost[j] = -((i + 1) as f64);
            upper[j] = 9.;
            entries.push((i, j, 1.));
            entries.extend((1..=4).map(|k| (i, j + k, -1.)));

            for (r, w) in weights.iter().enumerate() {
                entries.push((4 + r, j, f64::from(w[i])));
            }
        }

        let mut hi = vec![0.; 4];
        hi.extend(limits.iter().copied().map(f64::from));

        Problem::minimize(
            cost,
            Csr::from_triplets(hi.len(), 20, entries).unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY; hi.len()], hi).unwrap(),
            Bounds::new(vec![0.; 20], upper).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn a_narrow_row_can_require_more_assignments_than_any_local_table() {
        // Four independent sites. The short shared capacity row
        // admits 10^4 values before filtering. The longer site rows
        // need only 10 * 2^4 assignments each.
        let ids = (0..20).collect::<Vec<_>>();

        for capacity in 0..=16 {
            let p = factories(&[[1; 4]], &[capacity]);
            let expected = (0..capacity).map(|k| 4 - k / 4).sum::<i32>();
            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(point.objective, -f64::from(expected));
            assert_eq!(point.violation, 0.);
        }
    }

    #[test]
    fn large_joint_volume_can_fit_separate_resource_tables() {
        let weights = [[3, 5, 7, 9], [7, 4, 8, 2], [9, 9, 4, 1]];
        let limits = [55, 51, 53];
        let p = factories(&weights, &limits);
        let ids = (0..20).collect::<Vec<_>>();
        let mut expected = 0;

        for mut word in 0..625 {
            let x: [i32; 4] = std::array::from_fn(|_| {
                let v = word % 5;
                word /= 5;
                v
            });

            let dot = |c: [i32; 4]| c.into_iter().zip(x).map(|(v, q)| v * q).sum::<i32>();

            if weights.into_iter().zip(limits).all(|(w, h)| dot(w) <= h) {
                expected = expected.max(dot([1, 2, 3, 4]));
            }
        }

        let point = solve(&p, &ids, || false).unwrap();
        assert_eq!(point.objective, -f64::from(expected));
        assert_eq!(point.violation, 0.);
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
    fn fractional_costs_preserve_the_integer_optimum_and_bound() {
        let ids = (0..12).collect::<Vec<_>>();

        for seed in 0..4 {
            let mut p = example(seed, 2);
            let best = solve(&p, &ids, || false).unwrap().objective;
            p.set_objective(p.objective().iter().map(|c| c / 8.).collect())
                .unwrap();
            let p = p.with_offset(11. / 8.).unwrap();
            let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(result.best_bound, Some(best / 8.));
            assert_eq!(result.nodes, 0);
        }

        let mut p = example(0, 2);
        p.set_objective(vec![0.1; 12]).unwrap();
        assert!(solve(&p, &ids, || false).is_none());
    }

    #[test]
    fn coarse_usage_lattice_rounds_both_sides_inward() {
        let ids = (0..12).collect::<Vec<_>>();
        let vars = Bounds::new(vec![0.; 12], vec![1.; 12]).unwrap();
        let entries = (0..12).flat_map(|j| [(j % 4, j, 1.), (4, j, 100000.)]);
        let a = Csr::from_triplets(5, 12, entries).unwrap();
        let make = |lo| {
            Problem::minimize(
                vec![1.; 12],
                a.clone(),
                Bounds::new(vec![0., 0., 0., 0., lo], vec![1., 1., 1., 1., 299999.]).unwrap(),
                vars.clone(),
            )
            .unwrap()
        };
        assert_eq!(solve(&make(100001.), &ids, || false).unwrap().objective, 2.);
        assert!(solve(&make(200001.), &ids, || false).is_none());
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
