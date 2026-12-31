//! Project bounded difference constraints onto their binary switches.
//! Every arc has the form y[v] - y[u] <= rhs + gain * x[k]. Summing a
//! path cancels the internal potentials. All switches share a positive gain.

use super::rounding::{quotient, sum};
use super::{Bounds, Problem};
use crate::{Csr, Sense};

// At most 4,096 columns and 256 switches. Keep the two vertices
// beside the coefficient so the lift can use the same arc record.
#[derive(Clone, Copy)]
struct Arc {
    from: u16,
    to: u16,
    rhs: f64,
    switch: Option<u16>,
}

pub(super) struct Projection {
    pub problem: Problem,
    objective: Option<usize>,
    constant: f64,
    gain: f64,
    paths: Vec<Arc>,
}

const MAX_SWITCHES: usize = 256;

// A candidate needs only the endpoints and its demand until the
// dominance test. Every vertex has at most one outgoing arc.
struct Cover {
    start: u16,
    end: u16,
    round: bool,
    demand: u16,
    slack: u16,
}

impl Cover {
    fn weights(&self, next: &[Option<Arc>], counts: &mut [u16]) {
        counts.fill(0);

        let mut u = usize::from(self.start);

        while u != usize::from(self.end) {
            let arc = next[u].expect("previously traversed path");

            if let Some(k) = arc.switch {
                counts[usize::from(k)] += 1;
            }

            u = usize::from(arc.to);
        }

        if self.round {
            for v in counts {
                *v = v.div_ceil(2);
            }
        }
    }

    // Removing switch weight d loses at most d units because x <= 1.
    fn redundant(&self, point: &[u16], kept: &[(u16, u16)], rows: &[(u32, u16)]) -> bool {
        let mut start = 0;

        for &(end, demand) in rows {
            let prior = &kept[start..end as usize];
            start = end as usize;

            if demand < self.demand {
                continue;
            }
            let mut budget = demand - self.demand;

            if prior.iter().all(|&(j, a)| {
                let loss = a.saturating_sub(point[usize::from(j)]);

                if loss > budget {
                    return false;
                }
                budget -= loss;
                true
            }) {
                return true;
            }
        }
        false
    }
}

impl Projection {
    pub fn build(p: &Problem, ids: &[usize], expired: impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let m = ids.len();
        let vars = p.var_bounds();
        let rows = p.row_bounds();

        if !(1..=MAX_SWITCHES).contains(&m)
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
            if index.get_mut(j)?.replace(k as u16).is_some()
                || vars.lower()[j] != 0.
                || vars.upper()[j] != 1.
                || (objective.is_none() && price[j] != 1.)
            {
                return None;
            }
        }

        let mut next = vec![None; n];

        let mut incoming = vec![0u16; n];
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
                from: from? as u16,
                to: to? as u16,
                rhs,
                switch,
            };

            if next[from?].replace(arc).is_some() {
                return None;
            }
            incoming[usize::from(arc.to)] += 1;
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

        let mut paths = Vec::with_capacity(p.num_rows());

        while let Some(u) = ready.pop() {
            if let Some(arc) = next[u] {
                paths.push(arc);
                incoming[usize::from(arc.to)] -= 1;

                if incoming[usize::from(arc.to)] == 0 {
                    ready.push(usize::from(arc.to));
                }
            }
        }
        if paths.len() + usize::from(objective.is_some()) != p.num_rows() {
            return None;
        }

        let mut covers = Vec::new();
        // An acyclic path has at most 4,095 arcs.
        let mut counts = [0u16; MAX_SWITCHES];
        let counts = &mut counts[..m];
        let mut steps = 0;

        for path in &paths {
            let start = usize::from(path.from);

            if expired() {
                return None;
            }

            let mut u = start;
            let mut bound = vars.upper()[start];

            counts.fill(0);

            let mut rounded = 0;
            let mut demand = 0;
            let mut total = 0;

            while let Some(arc) = next[u] {
                steps += 1;

                if steps > 131072 {
                    return None;
                }

                if let Some(k) = arc.switch {
                    counts[usize::from(k)] += 1;
                    // The rounded weight increases on the first, third,
                    // and every subsequent odd occurrence of this switch.
                    rounded += usize::from(counts[usize::from(k)] & 1);
                    total += 1;
                }

                u = usize::from(arc.to);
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
                    start: start as u16,
                    end: u as u16,
                    round: false,
                    demand: demand as u16,
                    slack: (total - demand) as u16,
                });

                // Dividing by two and rounding weights up preserves validity.
                // With odd demand, integrality then strengthens the relaxation.
                if !demand.is_multiple_of(2) && rounded < total {
                    let half = demand.div_ceil(2);
                    covers.push(Cover {
                        slack: (rounded - half) as u16,
                        start: start as u16,
                        end: u as u16,
                        round: true,
                        demand: half as u16,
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
        // Retain only nonzero weights. Their order is already canonical
        // inside each row, and 1,024 rows of 256 columns fit u32 offsets.
        let mut rows = Vec::new();
        let mut kept = Vec::new();

        for c in covers {
            if expired() {
                return None;
            }

            c.weights(&next, counts);

            if !c.redundant(counts, &kept, &rows) {
                if rows.len() == 1024 {
                    return None;
                }

                for (j, &v) in counts.iter().enumerate() {
                    if v > 0 {
                        kept.push((j as u16, v));
                    }
                }
                rows.push((kept.len() as u32, c.demand));
            }
        }

        let ptr = std::iter::once(0)
            .chain(rows.iter().map(|&(end, _)| end))
            .collect();

        let columns = kept.iter().map(|&(j, _)| u32::from(j)).collect();
        let values = kept.into_iter().map(|(_, a)| f64::from(a)).collect();
        let problem = Problem::minimize(
            vec![1.; m],
            Csr::from_raw_parts(rows.len(), m, ptr, columns, values).ok()?,
            Bounds::at_least(rows.into_iter().map(|(_, v)| f64::from(v)).collect()).ok()?,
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

        for arc in self.paths.iter().rev() {
            let u = usize::from(arc.from);
            let gain = arc.switch.map_or(0., |k| self.gain * x[usize::from(k)]);
            let lower = sum(sum(values[usize::from(arc.to)], -arc.rhs).1, -gain).1;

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
    fn counts_survive_a_long_chain_using_the_last_switch() {
        let edges = 300;
        let ids = (edges + 1..=edges + MAX_SWITCHES).collect::<Vec<_>>();
        let last = ids[MAX_SWITCHES - 1];
        let n = last + 1;

        let mut cost = vec![0.; n];
        cost[ids[0]..].fill(1.);
        let mut upper = vec![1024.; n];
        upper[0] = 0.;
        upper[ids[0]..].fill(1.);
        let rows = (0..edges).flat_map(|i| [(i, i, -1.), (i, i + 1, 1.), (i, last, -1.)]);
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(edges, n, rows).unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY; edges], vec![-1.; edges]).unwrap(),
            Bounds::new(vec![0.; n], upper).unwrap(),
        )
        .unwrap();

        let reduced = Projection::build(&p, &ids, || false).unwrap();
        assert_eq!(reduced.problem.num_rows(), 1);
        assert_eq!(reduced.problem.row_bounds().lower(), &[300.]);
        let (cols, a) = reduced.problem.constraints().row(0);
        assert_eq!(cols, &[255]);
        assert_eq!(a, &[300.]);
        let mut x = vec![0.; MAX_SWITCHES];
        assert!(!feasible(&reduced.problem, &x));
        x[255] = 1.;
        assert!(feasible(&p, &reduced.expand(&p, &ids, x).unwrap()));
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
