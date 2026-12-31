//! Price one chain of balances. For fixed setups the cheapest flow can
//! use a forest: each component has one producer and consecutive demands.

use super::SCALE;

pub(super) struct Stage {
    pub demand: i64,
    pub production: usize,
    pub switch: usize,
    pub slot: usize,
    // From this stage to the next, and back. The reverse arc may be gated.
    pub link: Option<(usize, usize, Option<usize>)>,
}

pub(super) struct Path {
    pub stages: Vec<Stage>,
    budget: Option<usize>,
    // Row k gives the cost of serving up to each endpoint from k.
    // Right endpoints include the setup and production for k itself.
    cost: Vec<i64>,
}

#[derive(Clone, Copy)]
pub(super) struct Run {
    start: usize,
    pub source: usize,
    end: usize,
}

pub(super) struct Plan {
    pub cost: i64,
    pub runs: Vec<Run>,
}

impl Path {
    pub fn new(stages: Vec<Stage>, budget: Option<usize>, cost_of: impl Fn(usize) -> i64) -> Self {
        let n = stages.len();
        let mut cost = vec![0; n * n];

        for (k, s) in stages.iter().enumerate() {
            let row = &mut cost[k * n..][..n];
            let unit = cost_of(s.production);
            row[k] = cost_of(s.switch) + unit * s.demand;
            let mut price = unit;
            let mut total = 0;

            for i in (0..k).rev() {
                let (_, back, gate) = stages[i].link.expect("interior link");
                price += cost_of(back);
                total += price * stages[i].demand + gate.map_or(0, &cost_of);
                row[i] = total;
            }

            price = unit;
            total = row[k];

            for i in k + 1..n {
                price += cost_of(stages[i - 1].link.expect("interior link").0);
                total += price * stages[i].demand;
                row[i] = total;
            }
        }
        Self {
            stages,
            budget,
            cost,
        }
    }

    pub fn plan(&self, prices: &[i64], stop: &impl Fn() -> bool) -> Option<Plan> {
        let n = self.stages.len();
        let width = self.budget.unwrap_or(0) + 1;
        let stride = n + 1;
        let mut dp = vec![i64::MAX / 2; stride * width];

        for layer in dp.chunks_exact_mut(stride) {
            layer[0] = 0;
        }

        let mut prefix = vec![0; n * width];

        let mut starts = vec![0u8; n * width];

        // A run [i,j] produced at k costs left(i,k) + fixed(k) +
        // right(k,j). Minimize over i once for every possible j.
        for (k, stage) in self.stages.iter().enumerate() {
            if stop() {
                return None;
            }

            let row = &self.cost[k * n..][..n];
            let price = prices[stage.slot];

            for b in 0..width {
                let mut base = dp[b * stride + k];
                let mut start = k;
                let first = if self.budget.is_some() {
                    k.saturating_sub(b)
                } else {
                    0
                };

                for i in first..k {
                    let spent = if self.budget.is_some() { k - i } else { 0 };
                    let value = dp[(b - spent) * stride + i] + row[i] * SCALE;

                    if value < base {
                        base = value;
                        start = i;
                    }
                }
                base += price;
                prefix[b * n + k] = base;
                starts[b * n + k] = start as u8;

                // All right endpoints share this prefix. Store only
                // costs in the contiguous minimum loop.
                let layer = &mut dp[b * stride..][..stride];

                for (next, &right) in layer[k + 1..].iter_mut().zip(&row[k..]) {
                    *next = (*next).min(base + right * SCALE);
                }
            }
        }

        let mut end = n;
        let mut b = width - 1;
        let cost = dp[b * stride + end];
        let mut runs = Vec::new();

        while end != 0 {
            // Replay the first minimizing source to preserve tie order.
            let source = (0..end).find(|&k| {
                prefix[b * n + k] + self.cost[k * n + end - 1] * SCALE == dp[b * stride + end]
            })?;

            let start = starts[b * n + source] as usize;
            runs.push(Run { start, source, end });

            if self.budget.is_some() {
                b -= source - start;
            }

            end = start;
        }

        Some(Plan { cost, runs })
    }

    pub fn expand(&self, plan: &Plan, x: &mut [f64]) {
        for &Run { start, source, end } in &plan.runs {
            let mut amount = 0;

            for s in &self.stages[start..source] {
                let (_, back, gate) = s.link.expect("interior link");
                amount += s.demand;
                x[back] = amount as f64;

                if let Some(j) = gate {
                    x[j] = 1.;
                }
            }

            let mut forward = 0;

            for i in (source + 1..end).rev() {
                forward += self.stages[i].demand;
                x[self.stages[i - 1].link.expect("interior link").0] = forward as f64;
            }
            let s = &self.stages[source];
            x[s.production] = (amount + forward + s.demand) as f64;
            x[s.switch] = 1.;
        }
    }
}
