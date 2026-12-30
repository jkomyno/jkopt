//! Project bounded difference constraints onto their binary switches.
//! Every arc has the form y[v] - y[u] <= rhs + gain * x[k]. Summing a
//! path cancels the internal potentials. All switches share a positive gain.

use super::rounding::{quotient, sum};
use super::{Bounds, Problem};
use crate::{Csr, Sense};

#[derive(Clone, Copy)]
struct Arc {
    to: usize,
    rhs: f64,
    switch: Option<usize>,
}

pub(super) struct Projection {
    pub problem: Problem,
    objective: Option<usize>,
    constant: f64,
    gain: f64,
    paths: Vec<(usize, Arc)>,
}

struct Cover {
    weights: Vec<usize>,
    demand: usize,
    slack: usize,
}

impl Cover {
    // Removing switch weight d loses at most d units because x <= 1.
    fn implies(&self, other: &Self) -> bool {
        if self.demand < other.demand {
            return false;
        }
        let mut budget = self.demand - other.demand;

        for (&a, &b) in self.weights.iter().zip(&other.weights) {
            let loss = a.saturating_sub(b);

            if loss > budget {
                return false;
            }
            budget -= loss;
        }
        true
    }
}

impl Projection {
    pub fn build(p: &Problem, ids: &[usize], expired: impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let m = ids.len();
        let vars = p.var_bounds();
        let rows = p.row_bounds();

        if !(1..=256).contains(&m)
            || n > 4096
            || m + 2 > n
            || p.num_rows() > n - m - 1
            || p.sense() != Sense::Minimize
            || p.quadratic().is_some()
            || !p.cones().is_empty()
            || expired()
        {
            return None;
        }

        // The switch count can appear directly or through a free total.
        let price = p.objective();
        let first = price.iter().position(|&a| a != 0.)?;
        let objective = (vars.lower()[first] == f64::NEG_INFINITY
            && vars.upper()[first] == f64::INFINITY)
            .then_some(first);

        let terms = if objective.is_some() { 1 } else { m };

        if price[first] != 1. || price.iter().filter(|&&a| a != 0.).count() != terms {
            return None;
        }

        let mut index = vec![None; n];

        for (k, &j) in ids.iter().enumerate() {
            if index.get_mut(j)?.replace(k).is_some()
                || vars.lower()[j] != 0.
                || vars.upper()[j] != 1.
                || (objective.is_none() && price[j] != 1.)
            {
                return None;
            }
        }

        let mut next = vec![None; n];

        let mut incoming = vec![0; n];
        let mut constant = objective.is_none().then_some(0.);
        let mut gain = None;

        for i in 0..p.num_rows() {
            let (cols, values) = p.constraints().row(i);
            let rhs = rows.upper()[i];

            // z - sum(x) = constant. CSR columns are distinct.
            if rows.lower()[i] == rhs {
                let total = objective?;

                if constant.replace(rhs).is_some()
                    || cols.len() != m + 1
                    || !cols.iter().zip(values).all(|(&j, &a)| {
                        let j = j as usize;
                        (j == total && a == 1.) || (index[j].is_some() && a == -1.)
                    })
                {
                    return None;
                }

                continue;
            }

            if rows.lower()[i] != f64::NEG_INFINITY || !rhs.is_finite() {
                return None;
            }

            let (mut from, mut to, mut switch) = (None, None, None);

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;

                if Some(j) == objective {
                    return None;
                }
                if let Some(k) = index[j] {
                    if a >= 0. || switch.replace(k).is_some() || *gain.get_or_insert(-a) != -a {
                        return None;
                    }
                } else if a == -1. && from.is_none() {
                    from = Some(j);
                } else if a == 1. && to.is_none() {
                    to = Some(j);
                } else {
                    return None;
                }
            }

            let arc = Arc {
                to: to?,
                rhs,
                switch,
            };

            if next[from?].replace(arc).is_some() {
                return None;
            }
            incoming[arc.to] += 1;
        }

        let gain = gain?;
        let constant = constant?;
        let (offset, upper) = sum(p.offset(), constant);

        if offset != upper {
            return None;
        }

        let mut ready = Vec::new();

        for (j, &degree) in incoming.iter().enumerate() {
            if Some(j) != objective
                && (!vars.lower()[j].is_finite() || !vars.upper()[j].is_finite())
            {
                return None;
            }
            if degree == 0 {
                ready.push(j);
            }
        }

        let mut paths = Vec::new();

        while let Some(u) = ready.pop() {
            if let Some(arc) = next[u] {
                paths.push((u, arc));
                incoming[arc.to] -= 1;

                if incoming[arc.to] == 0 {
                    ready.push(arc.to);
                }
            }
        }
        if paths.len() + usize::from(objective.is_some()) != p.num_rows() {
            return None;
        }

        let mut covers = Vec::new();
        let mut steps = 0;

        for &(start, _) in &paths {
            if expired() {
                return None;
            }

            let mut u = start;
            let mut bound = vars.upper()[start];

            let mut counts = vec![0usize; m];
            let mut demand = 0;
            let mut total = 0;

            while let Some(arc) = next[u] {
                steps += 1;

                if steps > 131072 {
                    return None;
                }

                if let Some(k) = arc.switch {
                    counts[k] += 1;
                    total += 1;
                }

                u = arc.to;
                bound = sum(bound, arc.rhs).1;
                let deficit = sum(vars.lower()[u], -bound).0;
                let required = quotient(deficit, gain).0.ceil();

                if !required.is_finite() || required > total as f64 {
                    return None;
                }
                // A shorter prefix with equal or greater demand dominates.
                if required <= demand as f64 {
                    continue;
                }
                demand = required as usize;
                covers.push(Cover {
                    weights: counts.clone(),
                    demand,
                    slack: total - demand,
                });

                // Dividing by two and rounding weights up preserves validity.
                // With odd demand, integrality then strengthens the relaxation.
                if !demand.is_multiple_of(2) && counts.iter().any(|&v| v >= 2) {
                    let weights: Vec<_> = counts.iter().map(|v| v.div_ceil(2)).collect();
                    let half = demand.div_ceil(2);
                    covers.push(Cover {
                        slack: weights.iter().sum::<usize>() - half,
                        weights,
                        demand: half,
                    });
                }

                if covers.len() > 8192 {
                    return None;
                }
            }
        }

        if covers.is_empty() {
            return None;
        }

        covers.sort_unstable_by_key(|c| (c.slack, std::cmp::Reverse(c.demand)));
        let mut keep: Vec<Cover> = Vec::new();

        for c in covers {
            if expired() {
                return None;
            }

            if !keep.iter().any(|prior| prior.implies(&c)) {
                if keep.len() == 1024 {
                    return None;
                }
                keep.push(c);
            }
        }

        let entries = keep.iter().enumerate().flat_map(|(i, c)| {
            c.weights
                .iter()
                .enumerate()
                .filter(|&(_, &v)| v > 0)
                .map(move |(j, &v)| (i, j, v as f64))
        });

        let problem = Problem::minimize(
            vec![1.; m],
            Csr::from_triplets(keep.len(), m, entries).ok()?,
            Bounds::at_least(keep.iter().map(|c| c.demand as f64).collect()).ok()?,
            Bounds::new(vec![0.; m], vec![1.; m]).ok()?,
        )
        .ok()?
        .with_offset(offset)
        .ok()?;

        Some(Self {
            problem,
            objective,
            constant,
            gain,
            paths,
        })
    }

    // Removing a switch consumes capacity in each covering row. Visit
    // subsets in index order and prune when even removing every remaining
    // switch cannot improve the best count.
    pub fn small_solution(&self, expired: impl Fn() -> bool) -> Option<Vec<f64>> {
        let n = self.problem.num_vars();

        if n > 20 {
            return None;
        }
        let mut uses = vec![Vec::new(); n];
        let mut slack = Vec::new();

        for (i, &demand) in self.problem.row_bounds().lower().iter().enumerate() {
            let (cols, values) = self.problem.constraints().row(i);
            slack.push((values.iter().sum::<f64>() - demand) as usize);

            for (&j, &weight) in cols.iter().zip(values) {
                uses[j as usize].push((i, weight as usize));
            }
        }

        let mut search = Subsets {
            uses,
            slack,
            best: 0,
            work: 0,
        };
        search.visit(0, 0, &expired)?;

        Some(
            (0..n)
                .map(|k| f64::from(search.best & (1 << k) == 0))
                .collect(),
        )
    }

    // Propagate the smallest admissible potentials backwards. The caller
    // must check the expanded point on the original rows and bounds.
    pub fn expand(&self, p: &Problem, ids: &[usize], x: Vec<f64>) -> Option<Vec<f64>> {
        if x.len() != ids.len() || x.iter().any(|&v| v != 0. && v != 1.) {
            return None;
        }

        let mut values = p.var_bounds().lower().to_vec();

        if let Some(j) = self.objective {
            values[j] = self.constant + x.iter().sum::<f64>();
        }

        for (&j, &v) in ids.iter().zip(&x) {
            values[j] = v;
        }

        for &(u, arc) in self.paths.iter().rev() {
            let gain = arc.switch.map_or(0., |k| self.gain * x[k]);
            let lower = sum(sum(values[arc.to], -arc.rhs).1, -gain).1;

            if !lower.is_finite() {
                return None;
            }
            values[u] = values[u].max(lower);
        }

        Some(values)
    }
}

struct Subsets {
    uses: Vec<Vec<(usize, usize)>>,
    slack: Vec<usize>,
    best: u32,
    work: usize,
}

impl Subsets {
    fn visit(&mut self, mask: u32, start: usize, expired: &impl Fn() -> bool) -> Option<()> {
        if self.work >= 2_000_000 || expired() {
            return None;
        }
        if mask.count_ones() > self.best.count_ones() {
            self.best = mask;
        }
        let n = self.uses.len();

        for k in start..n {
            if mask.count_ones() as usize + n - k <= self.best.count_ones() as usize {
                break;
            }
            self.work += self.uses[k].len();

            if self.uses[k].iter().all(|&(i, w)| self.slack[i] >= w) {
                for &(i, w) in &self.uses[k] {
                    self.slack[i] -= w;
                }

                self.visit(mask | (1 << k), k + 1, expired)?;

                for &(i, w) in &self.uses[k] {
                    self.slack[i] += w;
                }
            }
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const IDS: [usize; 4] = [7, 8, 9, 10];

    fn chain(switches: [usize; 6], rhs: [f64; 6]) -> Problem {
        let mut entries = vec![(0, 11, 1.)];
        entries.extend(IDS.map(|j| (0, j, -1.)));

        for (i, k) in switches.into_iter().enumerate() {
            entries.extend([(i + 1, i, -1.), (i + 1, i + 1, 1.), (i + 1, IDS[k], -4.)]);
        }

        let mut upper = vec![32.; 12];
        upper[0] = 0.;
        upper[7..11].fill(1.);
        upper[11] = f64::INFINITY;
        let mut lower = vec![0.; 12];
        lower[11] = f64::NEG_INFINITY;
        let mut row_lower = vec![f64::NEG_INFINITY; 7];
        row_lower[0] = 15.;
        let mut row_upper = vec![15.];
        row_upper.extend(rhs);
        let mut cost = vec![0.; 12];
        cost[11] = 1.;

        Problem::minimize(
            cost,
            Csr::from_triplets(7, 12, entries).unwrap(),
            Bounds::new(row_lower, row_upper).unwrap(),
            Bounds::new(lower, upper).unwrap(),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap()
    }

    fn feasible(p: &Problem, x: &[f64]) -> bool {
        (0..p.num_vars())
            .all(|i| (p.var_bounds().lower()[i]..=p.var_bounds().upper()[i]).contains(&x[i]))
            && (0..p.num_rows()).all(|i| {
                let (cols, values) = p.constraints().row(i);
                let activity = cols
                    .iter()
                    .zip(values)
                    .map(|(&j, &v)| x[j as usize] * v)
                    .sum::<f64>();
                (p.row_bounds().lower()[i]..=p.row_bounds().upper()[i]).contains(&activity)
            })
    }

    #[test]
    fn projections_match_enumeration_with_repeated_switches() {
        let mut state = 17_u64;
        let mut draw = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };

        for _ in 0..128 {
            let switches = std::array::from_fn(|_| draw() % IDS.len());
            let mut rhs = std::array::from_fn(|_| (draw() % 7) as f64 - 4.);
            rhs[0] = -1.;
            let p = chain(switches, rhs);
            let reduced = Projection::build(&p, &IDS, || false).unwrap();
            let direct = super::super::reduce::project(&p, &IDS, || false).unwrap();
            let plain = Projection::build(&direct.problem, &IDS, || false).unwrap();

            let solution = reduced.small_solution(|| false).unwrap();
            assert!(feasible(&reduced.problem, &solution));

            for mask in 0..16 {
                let x: Vec<_> = (0..4).map(|j| ((mask >> j) & 1) as f64).collect();
                // Forward propagation gives the largest reachable value
                // at each vertex, independently of the backward expansion.
                let mut value = 0.;
                let expected = (0..6).all(|i| {
                    value = f64::min(32., value + rhs[i] + 4. * x[switches[i]]);
                    value >= 0.
                });
                assert_eq!(feasible(&reduced.problem, &x), expected);
                assert_eq!(feasible(&plain.problem, &x), expected);

                if expected {
                    let cost = reduced.problem.objective_value(&x);
                    assert!(reduced.problem.objective_value(&solution) <= cost);
                    let without_total = plain.expand(&direct.problem, &IDS, x.clone()).unwrap();
                    assert!(feasible(&direct.problem, &without_total));
                    assert_eq!(direct.problem.objective_value(&without_total), cost);
                    let full = reduced.expand(&p, &IDS, x).unwrap();
                    assert!(feasible(&p, &full));
                    assert_eq!(p.objective_value(&full), cost);
                }
            }
        }
    }

    #[test]
    fn solve_checks_the_lift_and_original_offset() {
        let p = chain([0, 1, 2, 1, 1, 3], [-1.; 6]);
        let result = crate::solve_milp(&p, &IDS, crate::Settings::default(), 100).unwrap();
        let point = result.incumbent.unwrap();
        assert_eq!(result.status, crate::MilpStatus::Optimal);
        assert!(feasible(&p, &point.x));
        assert_eq!(point.objective, 14.);
        assert_eq!(result.best_bound, Some(14.));
    }

    #[test]
    fn interrupted_or_incomplete_projection_abstains() {
        let p = chain([0, 1, 2, 1, 1, 3], [-1.; 6]);
        assert!(Projection::build(&p, &IDS, || true).is_none());
        assert!(Projection::build(&p, &IDS[..3], || false).is_none());

        let mut direct = super::super::reduce::project(&p, &IDS, || false)
            .unwrap()
            .problem;
        let mut cost = direct.objective().to_vec();
        cost[IDS[2]] = 1.0_f64.next_up();
        direct.set_objective(cost.clone()).unwrap();
        assert!(Projection::build(&direct, &IDS, || false).is_none());
        cost[IDS[2]] = 0.;
        cost[0] = 1.;
        direct.set_objective(cost).unwrap();
        assert!(Projection::build(&direct, &IDS, || false).is_none());
    }
}
