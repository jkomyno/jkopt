//! Fixed-charge production on paths and cycles. For fixed binary switches
//! the remaining problem is a network flow with integral bounds and supply.
//! An integral optimal flow exists even when production and stock are continuous.

mod bands;
mod cumulative;
mod cyclic;
mod intervals;
mod prices;

use prices::Currency;

mod shared;
mod transport;

pub(super) use cyclic::solve as cyclic_inventory;
pub(super) use shared::solve as shared_inventory;
pub(super) use transport::{optimize as transport_cost, shipments};

use super::{Device, MilpError, MilpSolution, MilpStatus, Problem, candidate};

const INF: u32 = 1_000_000_000;

#[derive(Clone, Copy)]
struct Stage {
    // Path recognition admits at most three columns per period plus
    // accounting totals. Even the longest path fits 16-bit indices.
    produce: u16,
    switch: u16,
    stock: Option<u16>,
    // demand, capacity, setup charge, unit cost, holding cost, stock limit
    data: [u32; 6],
}

impl Stage {
    fn assign(&self, x: &mut [f64], amount: u32, stock: u32) {
        x[usize::from(self.produce)] = f64::from(amount);
        x[usize::from(self.switch)] = f64::from(amount != 0);

        if let Some(j) = self.stock {
            x[usize::from(j)] = f64::from(stock);
        }
    }
}

pub(super) struct Flow {
    prices: Currency,
    stages: Vec<Stage>,
    starts: Vec<usize>,
    width: usize,
    // Defining row and output position in that row, in evaluation order.
    totals: Vec<(usize, usize)>,
}

fn small(v: f64) -> Option<u32> {
    (v.fract() == 0. && (0.0..=65535.).contains(&v)).then_some(v as u32)
}

// For ending stock t and demand d, a positive order requires prior
// stock s in [d+t-cap, d+t). Its cost depends on s only through
// before[s] - unit*s. Retain the cheapest entries in this moving
// interval, charging a setup only for a strictly positive order.
fn step(
    before: &[u32],
    after: &mut [u32],
    stage: &Stage,
    choices: &mut [u32],
    opening: u32,
    base: u32,
) {
    let [demand, cap, fixed, unit, hold, _] = stage.data;
    // The indices in each row start at the least attainable stock.
    // Charge holding on the full quantity, including mandatory stock.
    let demand = demand + base - opening;
    let mut next = 0;
    let (mut first, mut end) = (0, 0);

    for (stock, cost) in after.iter_mut().enumerate() {
        let required = demand as usize + stock;
        let lower = required.saturating_sub(cap as usize);

        // The lower endpoint advances by at most one per step.
        if first < end && (choices[first] as usize) < lower {
            first += 1;
        }

        next = next.max(lower);

        while next < required.min(before.len()) {
            let prior = before[next];

            if prior < INF {
                // Compare at the same stock level. The difference is at
                // most cap, so the checked production cost bounds the sum.
                while first < end {
                    let s = choices[end - 1] as usize;

                    if before[s] + unit * ((next - s) as u32) < prior {
                        break;
                    }

                    end -= 1;
                }
                choices[end] = next as u32;
                end += 1;
            }

            next += 1;
        }
        let mut best = before.get(required).copied().unwrap_or(INF);

        if first < end {
            let s = choices[first] as usize;
            best = best.min(before[s] + fixed + unit * (required - s) as u32);
        }

        if best < INF {
            *cost = best + hold * (base + stock as u32);
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Role {
    Other,
    Closed,
    Switch,
    Product(u16, u16),
}

struct Gates {
    used: Vec<bool>,
    role: Vec<Role>,
}

fn gates(p: &Problem, ids: &[usize], expired: &impl Fn() -> bool) -> Option<Gates> {
    use Role::*;
    let rows = p.row_bounds();
    let binary = super::binary_mask(p.var_bounds(), ids)?;

    let mut role = vec![Other; p.num_vars()];
    let mut closed = 0;

    for i in 0..p.num_rows() {
        if i.is_multiple_of(64) && expired() {
            return None;
        }
        let (lo, hi) = (rows.lower()[i], rows.upper()[i]);

        if lo == hi {
            continue;
        }

        let (cols, weights) = p.constraints().row(i);
        let (x, entry) = if let [j] = cols {
            let x = *j as usize;
            let a = weights[0];

            if lo > 0. || hi < 0. {
                return None;
            }

            let upper = p.var_bounds().upper()[x];

            if !binary[x] && (a > 0. && hi == 0. || a < 0. && lo == 0.) {
                // In x <= 0*y the zero term disappears.
                closed += 1;
                (x, Closed)
            } else if (a == 1. && hi >= upper) || (a == -1. && lo <= -upper) {
                continue;
            } else {
                return None;
            }
        } else {
            let (x, y, cap) = gate_bound(p, i, |j| binary[j])?;

            if role[y] != Other {
                return None;
            }
            role[y] = Switch;
            (x, Product(u16::try_from(y).ok()?, small(cap)? as u16))
        };

        if role[x] != Other {
            return None;
        }
        role[x] = entry;
    }

    // Closed periods never use their switches. Each remaining switch
    // has a nonnegative direct or derived price so any bijection works.
    let mut next = 0;

    for &j in ids {
        if role[j] == Switch {
            continue;
        }

        if closed == 0 {
            return None;
        }

        while role[next] != Closed {
            next += 1;
        }
        role[next] = Product(u16::try_from(j).ok()?, 0);
        role[j] = Switch;
        closed -= 1;
    }
    // Every binary has now been assigned and every other column is
    // still free for a balance, an inventory, or an accounting total.
    (closed == 0).then_some(Gates { used: binary, role })
}

// Scaling the whole row must preserve the exact capacity.
// A quotient rounded up could otherwise certify an overloaded lane.
fn exact_ratio(value: f64, weight: f64) -> Option<f64> {
    if weight == 1. {
        return Some(value);
    }
    if weight == 0. {
        return None;
    }
    let (lo, hi) = super::rounding::quotient(value, weight);
    (lo == hi && lo.is_finite()).then_some(lo)
}

fn gate_bound(
    problem: &Problem,
    i: usize,
    binary: impl Fn(usize) -> bool,
) -> Option<(usize, usize, f64)> {
    let (col, val) = problem.constraints().row(i);
    let rows = problem.row_bounds();

    // Both x - M z <= 0 and M z - x >= 0 impose the same capacity.
    // A finite opposite side would add a second restriction.
    let sign = match (rows.lower()[i], rows.upper()[i]) {
        (f64::NEG_INFINITY, 0.) => 1.,
        (0., f64::INFINITY) => -1.,
        _ => return None,
    };

    if col.len() != 2 {
        return None;
    }
    let b = usize::from(binary(col[1] as usize));
    let (y, x) = (col[b] as usize, col[1 - b] as usize);

    let weight = sign * val[1 - b];

    if !binary(y) || binary(x) || weight <= 0. {
        return None;
    }
    // The gate can provide a finite capacity even if the flow
    // column has no separate upper bound.
    let cap = exact_ratio(-sign * val[b], weight)?.min(problem.var_bounds().upper()[x]);
    (cap >= 0.).then_some((x, y, cap))
}

struct Costs {
    data: Vec<u32>,
    // Device output has constant width. CPU output begins with an
    // offset for each row and one extra for the end of the last row.
    stride: Option<usize>,
}

impl Costs {
    fn row(&self, i: usize) -> &[u32] {
        match self.stride {
            Some(w) => &self.data[i * w..(i + 1) * w],
            None => &self.data[self.data[i] as usize..self.data[i + 1] as usize],
        }
    }
}

impl Flow {
    fn fits(stages: &[Stage]) -> bool {
        let mut maximum = 0_u64;

        for stage in stages {
            let [_, cap, fixed, unit, hold, limit] = stage.data;
            maximum += u64::from(fixed)
                + u64::from(unit) * u64::from(cap)
                + u64::from(hold) * u64::from(limit);

            if maximum >= u64::from(INF) {
                return false;
            }
        }
        true
    }

    pub fn recognize(
        problem: &Problem,
        integers: &[usize],
        device: Device,
        expired: impl Fn() -> bool,
    ) -> Option<Self> {
        let n = integers.len();
        let vars = problem.var_bounds();
        let rows = problem.row_bounds();
        let a = problem.constraints();
        let m = problem.num_vars();

        if device == Device::Cpu && m >= 3 * n {
            return cumulative::read(problem, integers, expired);
        }

        if !(1..=4096).contains(&n)
            || problem.num_rows() != 2 * n
            || !(2 * n..3 * n).contains(&m)
            || problem.sense() != crate::Sense::Minimize
            || vars.lower().iter().any(|&x| x != 0.)
        {
            return None;
        }
        let Gates { mut used, role } = gates(problem, integers, &expired)?;

        let mut next = vec![None; m];
        let mut roots = 0;
        let mut width = 1;

        for i in 0..2 * n {
            if i.is_multiple_of(128) && expired() {
                return None;
            }

            if rows.lower()[i] != rows.upper()[i] {
                continue;
            }
            // A gate identifies production even when demand vanishes.
            // Its coefficient fixes the sign and unit of the balance.
            let (col, val) = a.row(i);
            let k = col
                .iter()
                .position(|&j| matches!(role[j as usize], Role::Product(..)))?;

            let x = col[k] as usize;

            if used[x] {
                return None;
            }
            used[x] = true;
            let Role::Product(y, cap) = role[x] else {
                return None;
            };
            let (y, cap) = (usize::from(y), u32::from(cap));
            let scale = val[k];
            let demand = small(exact_ratio(rows.lower()[i], scale)?)?;
            let (mut input, mut output) = (None, None);

            for (&j, &v) in col.iter().zip(val) {
                let j = j as usize;

                if j == x {
                    continue;
                }
                if role[j] != Role::Other {
                    return None;
                }
                if v == scale && input.is_none() {
                    input = Some(j);
                } else if v == -scale && output.is_none() && !used[j] {
                    output = Some(j);
                    used[j] = true;
                } else {
                    return None;
                }
            }

            let limit = if let Some(s) = output {
                small(vars.upper()[s])?
            } else {
                0
            };
            width = width.max(limit as usize + 1);

            if (width > 128 && device != Device::Cpu) || width * n > 4_194_304 {
                return None;
            }

            let stage = Stage {
                produce: x as u16,
                switch: y as u16,
                stock: output.map(|j| j as u16),
                data: [demand, cap, 0, 0, 0, limit],
            };

            if let Some(k) = input {
                if next[k].replace(stage).is_some() {
                    return None;
                }
            } else {
                // A switch never supplies inventory to another period.
                // Its unused successor slot can hold the start of a path.
                next[y] = Some(stage);
                roots += 1;
            }
        }

        if used.contains(&false) {
            return None;
        }

        let mut stages = Vec::with_capacity(n);
        let mut starts = Vec::with_capacity(roots + 1);

        for &j in integers {
            let Some(mut stage) = next[j].take() else {
                continue;
            };
            starts.push(stages.len());

            loop {
                stages.push(stage);
                let Some(j) = stage.stock else {
                    break;
                };
                stage = next[usize::from(j)].take()?;
            }
        }
        starts.push(stages.len());

        if stages.len() != n {
            return None;
        }

        let mut prices = Currency::new(problem)?;

        for path in starts.windows(2) {
            prices.costs(&mut stages[path[0]..path[1]], problem)?;
        }
        Self::fits(&stages).then_some(Self {
            prices,
            stages,
            starts,
            width,
            totals: Vec::new(),
        })
    }

    // Stock cannot exceed what can be produced so far, what can
    // still be consumed, or the physical limit. Retain the zero
    // entry even on an infeasible path so the final INF propagates.
    fn widths(&self) -> impl Iterator<Item = usize> + '_ {
        self.starts.windows(2).flat_map(|pair| {
            let path = &self.stages[pair[0]..pair[1]];
            let mut left = path.iter().map(|stage| stage.data[0]).sum::<u32>();
            let mut stock = 0;
            path.iter().map(move |stage| {
                let [d, cap, _, _, _, limit] = stage.data;
                left -= d;
                stock = (stock + cap).saturating_sub(d).min(left).min(limit);
                stock as usize + 1
            })
        })
    }

    // A later order can use at most its capacity. Work backwards to
    // find the least stock each period must carry into its successor.
    // Reuse the table offsets to store these minima until each row
    // is filled. During recovery the same recurrence regenerates them.
    fn minimum(&self, mut visit: impl FnMut(usize, u32)) -> Option<usize> {
        let mut skip = 0;

        for pair in self.starts.windows(2) {
            let mut need = 0;

            for i in (pair[0]..pair[1]).rev() {
                let [d, cap, _, _, _, limit] = self.stages[i].data;

                if need > limit {
                    return None;
                }
                visit(i, need);
                skip += need as usize;
                need = (need + d).saturating_sub(cap);
            }
            if need != 0 {
                return None;
            }
        }
        Some(skip)
    }

    fn cpu(&self, expired: impl Fn() -> bool) -> Option<Costs> {
        if expired() {
            return None;
        }

        let first = self.stages.len() + 1;
        let (size, width) = self
            .widths()
            .fold((first, 1), |(n, w), v| (n + v, w.max(v)));

        let Some(skip) = self.minimum(|_, _| {}) else {
            return Some(Costs {
                data: vec![INF; self.stages.len()],
                stride: Some(1),
            });
        };
        let size = size - skip;
        let mut data = vec![INF; size + width];
        let (rows, choices) = data.split_at_mut(size);
        let (offsets, mut rest) = rows.split_at_mut(first);

        if skip != 0 {
            self.minimum(|i, lo| offsets[i] = lo)?;
        }

        let mut sizes = self.widths();

        for pair in self.starts.windows(2) {
            let mut before: &[u32] = &[0];
            let mut last = 0;

            for i in pair[0]..pair[1] {
                if expired() {
                    return None;
                }

                let lo = if skip != 0 { offsets[i] } else { 0 };
                offsets[i] = (size - rest.len()) as u32;
                let (after, next) = rest.split_at_mut(sizes.next()? - lo as usize);
                rest = next;

                step(before, after, &self.stages[i], choices, last, lo);
                last = lo;
                before = after;
            }
        }
        offsets[first - 1] = size as u32;
        data.truncate(size);
        Some(Costs { data, stride: None })
    }

    fn recover(&self, table: &Costs, x: &mut [f64], expired: impl Fn() -> bool) -> Option<u32> {
        let mut total = 0;

        for pair in self.starts.windows(2) {
            let mut end = 0;
            let mut base = 0;
            total += table.row(pair[1] - 1)[0];

            for i in (pair[0]..pair[1]).rev() {
                if expired() {
                    return None;
                }

                let stage = self.stages[i];
                let [demand, cap, fixed, unit, hold, _] = stage.data;
                let required = demand + end;
                let cost = table.row(i)[(end - base) as usize];
                base = if table.stride.is_none() {
                    (base + demand).saturating_sub(cap)
                } else {
                    0
                };

                let before: &[u32] = if i == pair[0] { &[0] } else { table.row(i - 1) };

                let start = (required.saturating_sub(cap)
                    ..=required.min(base + (before.len() - 1) as u32))
                    .find(|&s| {
                        let prev = before[(s - base) as usize];
                        let amount = required - s;
                        prev < INF
                            && prev
                                + unit * amount
                                + if amount == 0 { 0 } else { fixed }
                                + hold * end
                                == cost
                    })?;
                stage.assign(x, required - start, end);
                end = start;
            }
        }

        Some(total)
    }

    fn point(
        &self,
        problem: &Problem,
        table: &Costs,
        x: &mut [f64],
        expired: impl Fn() -> bool,
    ) -> Option<u32> {
        let cost = self.recover(table, x, expired)?;
        self.bills(problem, x);
        Some(cost)
    }

    fn bills(&self, problem: &Problem, x: &mut [f64]) {
        for &(i, pos) in &self.totals {
            let (cols, values) = problem.constraints().row(i);
            x[cols[pos] as usize] = -values[pos] * problem.constraints().row_dot(i, x);
        }
    }

    pub fn solve(
        &self,
        problem: &Problem,
        integers: &[usize],
        result: &mut MilpSolution,
        device: Device,
        expired: impl Fn() -> bool,
    ) -> Result<(), MilpError> {
        let publish = |result: &mut MilpSolution, x, cost| {
            if let Some(point) = candidate(problem, x, integers, 0.)
                .filter(|point| point.objective == self.prices.value(i64::from(cost)))
                && !expired()
            {
                result.best_bound = Some(point.objective);
                result.gap = Some(0.);
                result.incumbent = Some(point);
                result.status = MilpStatus::Optimal;
                return true;
            }
            false
        };

        if device == Device::Cpu
            && self.width >= 32
            && let Some((mut x, cost)) = intervals::solve(self, problem.num_vars(), &expired)
                .or_else(|| bands::solve(self, problem.num_vars(), &expired))
        {
            self.bills(problem, &mut x);

            if publish(result, x, cost) {
                return Ok(());
            }
        }

        let values = match device {
            Device::Cpu => self.cpu(&expired),
            #[cfg(all(any(feature = "wgpu", feature = "cuda"), not(target_family = "wasm")))]
            Device::Wgpu | Device::Cuda if !expired() => {
                let params = self.stages.iter().map(|s| s.data).collect::<Vec<_>>();
                Some(Costs {
                    stride: Some(self.width),
                    data: crate::pdlp::block_on(crate::pdlp::gpu::flow::solve(
                        device,
                        &params,
                        &self.starts,
                        self.width,
                    ))
                    .map_err(MilpError::Relaxation)?,
                })
            }
            _ if expired() => None,
            _ => {
                return Err(MilpError::Relaxation(
                    super::SettingsError::DeviceUnavailable { device },
                ));
            }
        };

        let Some(table) = values.filter(|_| !expired()) else {
            result.status = MilpStatus::TimeLimit;
            return Ok(());
        };

        if self.starts[1..]
            .iter()
            .any(|&end| table.row(end - 1)[0] == INF)
        {
            result.status = MilpStatus::Infeasible;
            return Ok(());
        }

        let mut x = vec![0.; problem.num_vars()];
        result.status = MilpStatus::NumericalError;

        if let Some(cost) = self.point(problem, &table, &mut x, &expired)
            && !expired()
            && publish(result, x, cost)
        {
            return Ok(());
        }
        if expired() {
            result.status = MilpStatus::TimeLimit;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn production_orients_empty_and_positive_periods_independently() {
        use crate::{Bounds, Csr};
        let ids = [3, 4, 5];

        for mask in 0..512 {
            let mut rows = Vec::new();
            let mut lo = vec![0.; 6];
            let mut hi = lo.clone();

            for t in 0..3 {
                let sign = [1., -1., 0.125, -0.5, 3., -7., 2.5, -12.][(mask >> (3 * t)) & 7];
                lo[t] = if t == 2 { 3. * sign } else { 0. };
                hi[t] = lo[t];
                rows.push((t, t, sign));

                if t > 0 {
                    rows.push((t, 5 + t, sign));
                }
                if t < 2 {
                    rows.push((t, 6 + t, -sign));
                }
                lo[3 + t] = f64::NEG_INFINITY;
                rows.push((3 + t, t, 1.));
                rows.push((3 + t, 3 + t, -3.));
            }

            let p = Problem::minimize(
                vec![0., 0., 0., 1., 10., 20., 1., 1.],
                Csr::from_triplets(6, 8, rows).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; 8], vec![3., 3., 3., 1., 1., 1., 3., 3.]).unwrap(),
            )
            .unwrap();
            let repriced = crate::pdlp::milp::units::reprice(&p, |i| [-7.5, 0.125, 3.25][i]);
            let repriced_flow = Flow::recognize(&repriced, &ids, Device::Cpu, || false).unwrap();
            let table = repriced_flow.cpu(|| false).unwrap();
            let mut plan = [0.; 8];
            let charge = repriced_flow
                .point(&repriced, &table, &mut plan, || false)
                .unwrap();
            assert_eq!(repriced_flow.prices.value(i64::from(charge)), 7.);
            assert_eq!(repriced.objective_value(&plan), 7.);
            assert_eq!(p.objective_value(&plan), 7.);
            assert!(candidate(&p, plan.to_vec(), &ids, 0.).is_some());

            let mut changed = p.constraints().clone();
            changed.row_mut(1).1[0] = changed.row(1).1[0].next_up();
            let bad = p.with_linear_rows(changed, p.row_bounds().clone()).unwrap();
            assert!(Flow::recognize(&bad, &ids, Device::Cpu, || false).is_none());
            let flow = Flow::recognize(&p, &ids, Device::Cpu, || false)
                .unwrap_or_else(|| panic!("mask {mask}"));
            let table = flow.cpu(|| false).unwrap();
            let mut x = vec![0.; 8];
            assert_eq!(flow.point(&p, &table, &mut x, || false), Some(7));
            assert_eq!(x, [3., 0., 0., 1., 0., 0., 3., 3.]);
            assert_eq!(x, plan);
            assert!(candidate(&p, x, &ids, 0.).is_some());
        }
    }

    #[test]
    fn unavailable_periods_do_not_need_a_stored_zero_coefficient() {
        use crate::{Bounds, Csr};
        // The middle setup is cheap but its period cannot produce.
        for cumulative in [false, true] {
            for sign in [1., -2.] {
                let mut entries = vec![
                    (0, 0, 1.),
                    (0, 6, -1.),
                    (1, 1, 1.),
                    (1, 7, -1.),
                    (2, 2, 1.),
                    (3, 1, sign),
                    (4, 2, 1.),
                    (4, 5, -4.),
                    (5, 0, 1.),
                    (5, 3, -4.),
                ];

                let mut upper = vec![4., 0., 4., 1., 1., 1., 4., 4.];
                let mut c = vec![0., 0., 0., 3., 1., 10., 1., 1.];

                if cumulative {
                    entries.extend([(1, 0, 1.), (2, 0, 1.), (2, 1, 1.), (2, 8, -1.)]);
                    upper.push(4.);
                    c.push(1.);
                } else {
                    entries.extend([(1, 6, 1.), (2, 7, 1.)]);
                }
                let mut lo = vec![
                    0.,
                    2.,
                    if cumulative { 4. } else { 2. },
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ];

                let mut hi = vec![lo[0], lo[1], lo[2], 0., 0., 0.];

                if sign < 0. {
                    lo[3] = 0.;
                    hi[3] = f64::INFINITY;
                }

                let n = c.len();
                let p = Problem::minimize(
                    c,
                    Csr::from_triplets(6, n, entries).unwrap(),
                    Bounds::new(lo, hi).unwrap(),
                    Bounds::new(vec![0.; n], upper).unwrap(),
                )
                .unwrap();

                for ids in [[3, 4, 5], [4, 5, 3]] {
                    let flow = Flow::recognize(&p, &ids, Device::Cpu, || false).unwrap();
                    let table = flow.cpu(|| false).unwrap();

                    let mut x = vec![0.; n];
                    assert_eq!(flow.point(&p, &table, &mut x, || false), Some(9));
                    assert_eq!(&x[..8], &[4., 0., 0., 1., 0., 0., 4., 2.]);
                    assert!(candidate(&p, x, &ids, 0.).is_some());
                }
            }
        }
    }

    #[test]
    fn mandatory_stock_matches_an_uncompressed_table_on_disjoint_paths() {
        let mut draw = crate::pdlp::milp::random_index(612517);
        let mut counts = [0; 3];

        for _ in 0..1024 {
            let mut flow = Flow {
                prices: Currency::direct(0.),
                stages: Vec::new(),
                starts: vec![0, 4, 8],
                width: 9,
                totals: Vec::new(),
            };

            for i in 0..8u16 {
                flow.stages.push(Stage {
                    produce: i,
                    switch: i + 8,
                    stock: Some(i + 16),
                    data: [
                        draw(5) as u32,
                        draw(9) as u32,
                        draw(7) as u32,
                        draw(6) as u32,
                        draw(3) as u32,
                        draw(9) as u32,
                    ],
                });
            }

            // Full rows, as on a device with fixed stride. Price every
            // possible starting stock independently of the moving queue.
            let mut full = Costs {
                stride: Some(9),
                data: vec![INF; 9 * 8],
            };

            for pair in flow.starts.windows(2) {
                for i in pair[0]..pair[1] {
                    let [d, cap, fixed, unit, hold, limit] = flow.stages[i].data;

                    for end in 0..=limit {
                        let prev = if i == pair[0] {
                            &[0][..]
                        } else {
                            full.row(i - 1)
                        };

                        let best = prev
                            .iter()
                            .enumerate()
                            .filter_map(|(j, &price)| {
                                let q = (end + d).checked_sub(j as u32)?;
                                (q <= cap && price < INF).then_some(
                                    price + q * unit + hold * end + if q == 0 { 0 } else { fixed },
                                )
                            })
                            .min()
                            .unwrap_or(INF);
                        full.data[9 * i + end as usize] = best;
                    }
                }
            }

            let table = flow.cpu(|| false).unwrap();
            let impossible = |t: &Costs| flow.starts[1..].iter().any(|&v| t.row(v - 1)[0] == INF);
            assert_eq!(impossible(&full), impossible(&table));

            if impossible(&table) {
                assert!(bands::solve(&flow, 24, &|| false).is_none());
                counts[0] += 1;
                continue;
            }

            let mut a = [0.; 24];
            let mut b = [0.; 24];
            let cost = flow.recover(&full, &mut a, || false).unwrap();
            assert_eq!(flow.recover(&table, &mut b, || false), Some(cost));
            assert_eq!(a, b);
            let (plan, price) = bands::solve(&flow, 24, &|| false).unwrap();
            assert_eq!(price, cost);
            assert_eq!(plan, a);
            assert!(bands::solve(&flow, 24, &|| true).is_none());
            let original = flow.widths().sum::<usize>() + flow.stages.len() + 1;
            let skip = original - table.data.len();
            assert_eq!(flow.minimum(|_, _| {}), Some(skip));
            counts[1 + usize::from(skip > 0)] += 1;
        }
        assert!(counts.into_iter().all(|n| n > 25), "{counts:?}");
    }

    #[test]
    fn moving_minimum_matches_enumeration_with_gaps_and_empty_windows() {
        for width in [1, 2, 12, 129, 257] {
            let mut queue = vec![0; width];

            for id in 0..96 {
                let before = (0..width)
                    .map(|i| {
                        if (i * 7 + id) % 11 < 4 {
                            INF
                        } else {
                            ((i * 93 + id * 17) % 173) as u32
                        }
                    })
                    .collect::<Vec<_>>();

                let demand = [0, 1, 7, 17, 139, 513][id % 6];
                let cap = [0, 1, 31, 255, 360, 600, 65535][id % 7];
                let unit = [0, 1, 29, 10000][id / 5 % 4];
                let hold = (id % 5) as u32;
                let fixed = (id / 5) as u32;
                let limit = match id % 5 {
                    1 => 0,
                    2 => width as u32 + 13,
                    _ => (width - 1) as u32,
                };

                let stage = Stage {
                    produce: 0,
                    switch: 1,
                    stock: None,
                    data: [demand, cap, fixed, unit, hold, limit],
                };

                let mut after = vec![INF; limit as usize + 1];
                step(&before, &mut after, &stage, &mut queue, 0, 0);

                for (t, &cost) in after.iter().enumerate() {
                    let expected = before
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &prior)| {
                            let amount = (demand + t as u32).checked_sub(i as u32)?;
                            (amount <= cap && prior < INF).then_some(
                                prior
                                    + unit * amount
                                    + if amount == 0 { 0 } else { fixed }
                                    + hold * t as u32,
                            )
                        })
                        .min()
                        .unwrap_or(INF);
                    assert_eq!(cost, expected, "width={width} step={id} stock={t}");
                }
            }
        }
    }
}
