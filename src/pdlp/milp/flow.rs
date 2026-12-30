//! Fixed-charge production on paths and cycles. For fixed binary switches
//! the remaining problem is a network flow with integral bounds and supply.
//! An integral optimal flow exists even when production and stock are continuous.

mod cumulative;
mod cyclic;
mod transport;

pub(super) use cyclic::solve as cyclic_inventory;
pub(super) use transport::{optimize as transport_cost, shipments};

use super::{Device, MilpError, MilpSolution, MilpStatus, Problem, candidate};

const INF: u32 = 1_000_000_000;

#[derive(Clone, Copy)]
struct Stage {
    produce: usize,
    switch: usize,
    stock: Option<usize>,
    // demand, capacity, setup charge, unit cost, holding cost, stock limit
    data: [u32; 6],
}

pub(super) struct Flow {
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
fn step(before: &[u32], after: &mut [u32], stage: &Stage, choices: &mut [u32]) {
    let [demand, cap, fixed, unit, hold, _] = stage.data;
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
            *cost = best + hold * stock as u32;
        }
    }
}

fn gate(problem: &Problem, i: usize, binary: &[bool]) -> Option<(usize, usize, u32)> {
    let (x, y, upper) = gate_bound(problem, i, binary)?;
    Some((x, y, small(upper)?))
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

fn gate_bound(problem: &Problem, i: usize, binary: &[bool]) -> Option<(usize, usize, f64)> {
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
    let b = usize::from(binary[col[1] as usize]);
    let (y, x) = (col[b] as usize, col[1 - b] as usize);

    let weight = sign * val[1 - b];

    if !binary[y] || binary[x] || weight <= 0. {
        return None;
    }
    // The gate can provide a finite capacity even if the flow
    // column has no separate upper bound.
    let cap = exact_ratio(-sign * val[b], weight)?.min(problem.var_bounds().upper()[x]);
    (cap >= 0.).then_some((x, y, cap))
}

impl Flow {
    pub fn recognize(
        problem: &Problem,
        integers: &[usize],
        device: Device,
        expired: impl Fn() -> bool,
    ) -> Option<Self> {
        let n = integers.len();
        let vars = problem.var_bounds();
        let rows = problem.row_bounds();
        let costs = problem.objective();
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
        let binary = super::binary_mask(vars, integers)?;

        let mut switches = vec![None; m];

        let mut used = vec![false; m];

        for i in 0..2 * n {
            if i.is_multiple_of(128) && expired() {
                return None;
            }

            if rows.lower()[i] == rows.upper()[i] {
                continue;
            }
            let (x, y, cap) = gate(problem, i, &binary)?;

            if used[y] || switches[x].is_some() {
                return None;
            }
            switches[x] = Some((y, cap));
            used[y] = true;
        }

        let mut next = vec![None; m];
        let mut roots = Vec::new();
        let mut width = 1;
        let mut maximum = 0_u64;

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
            let k = col.iter().position(|&j| switches[j as usize].is_some())?;
            let x = col[k] as usize;
            if used[x] {
                return None;
            }
            used[x] = true;
            let (y, cap) = switches[x]?;
            let scale = val[k];
            let demand = small(exact_ratio(rows.lower()[i], scale)?)?;
            let (mut input, mut output) = (None, None);

            for (&j, &v) in col.iter().zip(val) {
                let j = j as usize;
                if j == x {
                    continue;
                }
                if binary[j] || switches[j].is_some() {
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
            let (fixed, unit) = (small(costs[y])?, small(costs[x])?);
            let (hold, limit) = if let Some(s) = output {
                (small(costs[s])?, small(vars.upper()[s])?)
            } else {
                (0, 0)
            };
            width = width.max(limit as usize + 1);
            maximum += u64::from(fixed)
                + u64::from(unit) * u64::from(cap)
                + u64::from(hold) * u64::from(limit);

            if (width > 128 && device != Device::Cpu)
                || width * n > 4_194_304
                || maximum >= u64::from(INF)
            {
                return None;
            }

            let stage = Stage {
                produce: x,
                switch: y,
                stock: output,
                data: [demand, cap, fixed, unit, hold, limit],
            };

            if let Some(k) = input {
                if next[k].replace(stage).is_some() {
                    return None;
                }
            } else {
                roots.push(stage);
            }
        }
        if used.contains(&false) {
            return None;
        }

        let mut stages = Vec::with_capacity(n);
        let mut starts = Vec::new();

        for mut stage in roots {
            starts.push(stages.len());

            loop {
                stages.push(stage);
                let Some(j) = stage.stock else {
                    break;
                };
                stage = next[j].take()?;
            }
        }
        starts.push(stages.len());
        (stages.len() == n).then_some(Self {
            stages,
            starts,
            width,
            totals: Vec::new(),
        })
    }

    fn cpu(&self, expired: impl Fn() -> bool) -> Option<Vec<u32>> {
        let w = self.width;
        let cells = self.stages.len() * w;

        // Each earlier stock enters the queue at most once per stage,
        // so one extra row suffices for every moving minimum.
        let mut table = vec![INF; cells + w];
        let (values, choices) = table.split_at_mut(cells);

        for pair in self.starts.windows(2) {
            let path = &self.stages[pair[0]..pair[1]];
            let rows = values[pair[0] * w..pair[1] * w].chunks_exact_mut(w);
            let mut before: &[u32] = &[0];

            for (stage, row) in path.iter().zip(rows) {
                if expired() {
                    return None;
                }

                // Only visit stock levels reachable from the previous row.
                let [demand, cap, _, _, _, limit] = stage.data;
                let width = (before.len() + cap as usize)
                    .saturating_sub(demand as usize)
                    .min(limit as usize + 1);

                if width == 0 {
                    // This path's terminal cost stays at INF.
                    break;
                }
                let after = &mut row[..width];
                step(before, after, stage, choices);
                before = after;
            }
        }

        table.truncate(cells);
        Some(table)
    }

    fn recover(&self, table: &[u32], x: &mut [f64], expired: impl Fn() -> bool) -> Option<u32> {
        let mut total = 0;
        let w = self.width;

        for pair in self.starts.windows(2) {
            let mut end = 0;
            total += table[(pair[1] - 1) * w];

            for i in (pair[0]..pair[1]).rev() {
                if expired() {
                    return None;
                }

                let stage = self.stages[i];
                let [demand, cap, fixed, unit, hold, _] = stage.data;
                let required = demand + end;
                let cost = table[i * w + end as usize];
                let before: &[u32] = if i == pair[0] {
                    &[0]
                } else {
                    &table[(i - 1) * w..i * w]
                };

                let start = (required.saturating_sub(cap)
                    ..=required.min((before.len() - 1) as u32))
                    .find(|&s| {
                        let prev = before[s as usize];
                        let amount = required - s;
                        prev < INF
                            && prev
                                + unit * amount
                                + if amount == 0 { 0 } else { fixed }
                                + hold * end
                                == cost
                    })?;
                x[stage.produce] = (required - start) as f64;
                x[stage.switch] = f64::from(required != start);

                if let Some(j) = stage.stock {
                    x[j] = end as f64;
                }

                end = start;
            }
        }

        Some(total)
    }

    fn point(
        &self,
        problem: &Problem,
        table: &[u32],
        x: &mut [f64],
        expired: impl Fn() -> bool,
    ) -> Option<u32> {
        let cost = self.recover(table, x, expired)?;

        for &(i, pos) in &self.totals {
            let (cols, values) = problem.constraints().row(i);
            x[cols[pos] as usize] = -values[pos] * problem.constraints().row_dot(i, x);
        }

        Some(cost)
    }

    pub fn solve(
        &self,
        problem: &Problem,
        integers: &[usize],
        result: &mut MilpSolution,
        device: Device,
        expired: impl Fn() -> bool,
    ) -> Result<(), MilpError> {
        let values = match device {
            Device::Cpu => self.cpu(&expired),
            #[cfg(all(any(feature = "wgpu", feature = "cuda"), not(target_family = "wasm")))]
            Device::Wgpu | Device::Cuda if !expired() => {
                let params = self.stages.iter().map(|s| s.data).collect::<Vec<_>>();
                Some(
                    crate::pdlp::block_on(crate::pdlp::gpu::flow::solve(
                        device,
                        &params,
                        &self.starts,
                        self.width,
                    ))
                    .map_err(MilpError::Relaxation)?,
                )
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
            .any(|&end| table[(end - 1) * self.width] == INF)
        {
            result.status = MilpStatus::Infeasible;
            return Ok(());
        }

        let mut x = vec![0.; problem.num_vars()];
        result.status = MilpStatus::NumericalError;

        let verified = self
            .point(problem, &table, &mut x, &expired)
            .and_then(|cost| {
                if expired() {
                    return None;
                }

                candidate(problem, x, integers, 0.)
                    .filter(|point| point.objective == f64::from(cost) + problem.offset())
            });

        if expired() {
            result.status = MilpStatus::TimeLimit;
        } else if let Some(point) = verified {
            result.best_bound = Some(point.objective);
            result.gap = Some(0.);
            result.incumbent = Some(point);
            result.status = MilpStatus::Optimal;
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
            assert!(candidate(&p, x, &ids, 0.).is_some());
        }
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
                step(&before, &mut after, &stage, &mut queue);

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
