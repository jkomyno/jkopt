//! Fixed-charge production on disjoint paths. For fixed binary switches
//! the remaining problem is a network flow with integral bounds and supply.
//! An integral optimal flow exists even when production and stock are continuous.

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
}

fn small(v: f64) -> Option<u32> {
    (v.fract() == 0. && (0.0..=65535.).contains(&v)).then_some(v as u32)
}

impl Flow {
    pub fn recognize(problem: &Problem, integers: &[usize]) -> Option<Self> {
        let n = integers.len();
        let vars = problem.var_bounds();
        let rows = problem.row_bounds();
        let costs = problem.objective();
        let a = problem.constraints();
        let m = problem.num_vars();

        if !(1..=4096).contains(&n)
            || problem.num_rows() != 2 * n
            || !(2 * n..3 * n).contains(&m)
            || problem.sense() != crate::Sense::Minimize
            || vars.lower().iter().any(|&x| x != 0.)
        {
            return None;
        }
        let mut binary = vec![false; m];

        for &j in integers {
            if binary[j] || vars.upper()[j] != 1. {
                return None;
            }
            binary[j] = true;
        }

        let mut switches = vec![None; m];

        let mut used = vec![false; m];

        for i in 0..2 * n {
            if rows.lower()[i] == rows.upper()[i] {
                continue;
            }
            let (col, val) = a.row(i);

            if rows.lower()[i] != f64::NEG_INFINITY || rows.upper()[i] != 0. || col.len() != 2 {
                return None;
            }
            let b = usize::from(binary[col[1] as usize]);
            let (y, x) = (col[b] as usize, col[1 - b] as usize);

            if !binary[y] || binary[x] || used[y] || switches[x].is_some() || val[1 - b] != 1. {
                return None;
            }
            let cap = small(-val[b])?.min(small(vars.upper()[x])?);
            switches[x] = Some((y, cap));
            used[y] = true;
        }

        let mut next = vec![None; m];
        let mut roots = Vec::new();
        let mut width = 1;
        let mut maximum = 0_u64;

        for i in 0..2 * n {
            if rows.lower()[i] != rows.upper()[i] {
                continue;
            }
            let demand = small(rows.lower()[i])?;
            let (col, val) = a.row(i);
            let (mut production, mut input, mut output) = (None, None, None);

            for (&j, &v) in col.iter().zip(val) {
                let j = j as usize;

                match v {
                    1. if switches[j].is_some() && production.is_none() && !used[j] => {
                        production = Some(j);
                        used[j] = true;
                    }
                    1. if !binary[j] && switches[j].is_none() && input.is_none() => input = Some(j),
                    -1. if switches[j].is_none() && output.is_none() && !used[j] => {
                        output = Some(j);
                        used[j] = true;
                    }
                    _ => return None,
                }
            }
            let x = production?;
            let (y, cap) = switches[x]?;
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

            if width > 128 || maximum >= u64::from(INF) {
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
        })
    }

    fn cpu(&self, expired: impl Fn() -> bool) -> Option<Vec<u32>> {
        let w = self.width;
        let mut table = vec![INF; self.stages.len() * w];

        let mut initial = vec![INF; w];
        initial[0] = 0;

        for pair in self.starts.windows(2) {
            for (idx, stage) in self.stages[pair[0]..pair[1]].iter().enumerate() {
                let i = pair[0] + idx;

                if expired() {
                    return None;
                }

                let (prefix, rest) = table.split_at_mut(i * w);
                let before = if i == pair[0] {
                    &initial[..]
                } else {
                    &prefix[prefix.len() - w..]
                };

                let [demand, cap, fixed, unit, hold, limit] = stage.data;
                let after = &mut rest[..=limit as usize];

                for (stock, &prior) in before.iter().enumerate() {
                    if prior == INF {
                        continue;
                    }

                    let stock = stock as u32;

                    if stock >= demand && stock - demand <= limit {
                        let s = stock - demand;
                        after[s as usize] = after[s as usize].min(prior + hold * s);
                    }
                    let first = (stock + 1).saturating_sub(demand);

                    if stock + cap < demand + first {
                        continue;
                    }
                    let last = limit.min(stock + cap - demand);

                    if first > last {
                        continue;
                    }
                    let base = prior + fixed + unit * (demand + first - stock) + hold * first;

                    // Consecutive ending stocks have the same marginal cost.
                    // This contiguous minimum loop can use packed integer SIMD.
                    for (k, v) in after[first as usize..=last as usize].iter_mut().enumerate() {
                        *v = (*v).min(base + (unit + hold) * k as u32);
                    }
                }
            }
        }

        Some(table)
    }

    fn recover(&self, table: &[u32], x: &mut [f64]) -> Option<u32> {
        let mut total = 0;
        let w = self.width;

        for pair in self.starts.windows(2) {
            let mut end = 0;
            total += table[(pair[1] - 1) * w];

            for i in (pair[0]..pair[1]).rev() {
                let stage = self.stages[i];
                let [demand, cap, fixed, unit, hold, _] = stage.data;
                let required = demand + end;
                let cost = table[i * w + end as usize];
                let start =
                    (required.saturating_sub(cap)..=required.min((w - 1) as u32)).find(|&s| {
                        let prev = if i == pair[0] {
                            if s != 0 {
                                return false;
                            }
                            0
                        } else {
                            table[(i - 1) * w + s as usize]
                        };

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

        if let Some(cost) = self.recover(&table, &mut x)
            && let Some(point) = candidate(problem, x, integers, 0.)
            && point.objective == f64::from(cost) + problem.offset()
        {
            result.best_bound = Some(point.objective);
            result.gap = Some(0.);
            result.incumbent = Some(point);
            result.status = MilpStatus::Optimal;
        }
        Ok(())
    }
}
