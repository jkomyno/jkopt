//! RINS as a sub-MIP for any model with integer columns. Integer columns
//! on which the incumbent and a node's relaxation agree are fixed, and a
//! short branch and bound over the other columns looks for a better point.
//! Callers only receive points that pass the candidate check on the full
//! problem.

use super::{Bounds, Incumbent, Instant, MilpSolution, Problem, Settings, candidate, search};
use crate::{Csr, Sense};

/// An integer column agrees when its relaxed value is this close to the
/// incumbent's.
const AGREE: f64 = 1e-6;
/// Node limit of one sub-MIP.
const NODES: u64 = 500;
/// A sub-MIP with fewer nodes rarely gets past its root.
const MIN_NODES: u64 = 50;
/// Nodes from one sub-MIP to the next. Each failure doubles it.
const GAP: u64 = 500;
/// One sub-MIP may use this fraction of the remaining time and nodes.
const SHARE: u32 = 20;

/// When to search the neighborhood of the incumbent, and the box of the
/// root, which bounds the columns left free.
pub(super) struct Rins {
    lo: Vec<f64>,
    hi: Vec<f64>,
    start: Instant,
    node_limit: u64,
    next: u64,
    gap: u64,
}

impl Rins {
    pub(super) fn new(lo: &[f64], hi: &[f64], start: Instant, node_limit: u64) -> Self {
        Self {
            lo: lo.to_vec(),
            hi: hi.to_vec(),
            start,
            node_limit,
            next: 0,
            gap: GAP,
        }
    }

    pub(super) fn due(&self, nodes: u64) -> bool {
        nodes >= self.next
    }

    /// Fixes the integer columns on which `relaxation` agrees with the
    /// incumbent and searches the rest. The sub-MIP's nodes and iterations
    /// count toward `result`. Returns whether it replaced the incumbent.
    pub(super) fn improve(
        &mut self,
        p: &Problem,
        integers: &[usize],
        relaxation: &[f64],
        settings: &Settings,
        result: &mut MilpSolution,
    ) -> bool {
        let Some(incumbent) = &result.incumbent else {
            return false;
        };

        let nodes = NODES.min(self.node_limit.saturating_sub(result.nodes) / u64::from(SHARE));
        let iterations = settings.iteration_limit.saturating_sub(result.iterations);

        // Deeper nodes agree with the incumbent on more columns, so a
        // neighborhood that is too wide is retried at the next node.
        if nodes < MIN_NODES || iterations == 0 {
            return false;
        }

        let Some((sub, start)) =
            Neighborhood::fix(p, integers, &self.lo, &self.hi, relaxation, incumbent)
        else {
            return false;
        };

        let sign = p.sense().sign();
        let cost = sign * incumbent.objective;
        let limits = Settings {
            iteration_limit: iterations,
            time_limit: settings
                .time_limit
                .map(|t| t.saturating_sub(self.start.elapsed()) / SHARE),
            ..settings.clone()
        };

        let point = match search(
            &sub.problem,
            &sub.integers,
            limits,
            nodes,
            |_| {},
            super::Origin::Neighborhood(start),
        ) {
            Ok(answer) => {
                result.nodes += answer.nodes;
                result.iterations += answer.iterations;
                answer.incumbent
            }
            Err(_) => None,
        }
        .and_then(|point| {
            candidate(
                p,
                sub.expand(point.x),
                integers,
                settings.tolerance.min(1e-8),
            )
        })
        .filter(|point| sign * point.objective < cost);

        let improved = point.is_some();

        if improved {
            result.incumbent = point;
        } else {
            self.gap = self.gap.saturating_mul(2);
        }
        self.next = result.nodes.saturating_add(self.gap);

        improved
    }
}

/// The problem left after fixing agreeing integer columns at their
/// incumbent values.
struct Neighborhood {
    problem: Problem,
    integers: Vec<usize>,
    /// The full column of each free column.
    columns: Vec<usize>,
    /// The incumbent, which supplies the fixed values.
    x: Vec<f64>,
}

impl Neighborhood {
    /// Returns the neighborhood and the incumbent restricted to its columns.
    fn fix(
        p: &Problem,
        integers: &[usize],
        lo: &[f64],
        hi: &[f64],
        relaxation: &[f64],
        incumbent: &Incumbent,
    ) -> Option<(Self, Incumbent)> {
        let n = p.num_vars();
        let x = &incumbent.x;

        let mut fixed = vec![false; n];

        for &j in integers {
            fixed[j] = (relaxation[j] - x[j]).abs() <= AGREE;
        }

        let count = integers.iter().filter(|&&j| fixed[j]).count();

        // With few fixings this is nearly the whole problem. With every
        // integer column fixed nothing discrete is left to search.
        if count * 10 < integers.len() * 3 || count == integers.len() {
            return None;
        }

        let columns = (0..n).filter(|&j| !fixed[j]).collect::<Vec<_>>();

        let mut index = vec![usize::MAX; n];

        for (k, &j) in columns.iter().enumerate() {
            index[j] = k;
        }

        // Move the fixed activity of each row into its bounds and drop rows
        // left without a free column. The incumbent satisfies those.
        let rows = p.row_bounds();
        let (mut lower, mut upper, mut entries) = (Vec::new(), Vec::new(), Vec::new());

        for i in 0..p.num_rows() {
            let (cols, values) = p.constraints().row(i);
            let before = entries.len();
            let mut shift = 0.;

            for (&j, &v) in cols.iter().zip(values) {
                let j = j as usize;

                if fixed[j] {
                    shift += v * x[j];
                } else {
                    entries.push((lower.len(), index[j], v));
                }
            }

            if entries.len() > before {
                lower.push(rows.lower()[i] - shift);
                upper.push(rows.upper()[i] - shift);
            }
        }

        let c = p.objective();
        let offset = p.offset()
            + (0..n)
                .filter(|&j| fixed[j])
                .map(|j| c[j] * x[j])
                .sum::<f64>();

        let pick = |v: &[f64]| columns.iter().map(|&j| v[j]).collect::<Vec<_>>();
        let build = match p.sense() {
            Sense::Minimize => Problem::minimize,
            Sense::Maximize => Problem::maximize,
        };

        let problem = build(
            pick(c),
            Csr::from_triplets(lower.len(), columns.len(), entries).ok()?,
            Bounds::new(lower, upper).ok()?,
            Bounds::new(pick(lo), pick(hi)).ok()?,
        )
        .ok()?
        .with_offset(offset)
        .ok()?;

        let start = Incumbent {
            x: pick(x),
            objective: incumbent.objective,
            violation: incumbent.violation,
        };

        let integers = integers
            .iter()
            .filter(|&&j| !fixed[j])
            .map(|&j| index[j])
            .collect();

        Some((
            Self {
                problem,
                integers,
                columns,
                x: x.clone(),
            },
            start,
        ))
    }

    fn expand(&self, free: Vec<f64>) -> Vec<f64> {
        let mut x = self.x.clone();

        for (&j, v) in self.columns.iter().zip(free) {
            x[j] = v;
        }
        x
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Duration, MilpMethod, MilpStatus};
    use super::*;

    const SITES: usize = 7;

    // Open up to two modules of capacity cap[j] at site j for open[j] each,
    // then ship x[j] <= cap[j] * modules[j] at ship[j] per unit to meet a
    // demand. Columns are the module counts, then the shipments.
    fn sites(open: &[f64], ship: &[f64], cap: &[f64], demand: f64) -> Problem {
        let demand_row = (0..SITES).map(|j| (0, SITES + j, 1.));
        let links = (0..SITES).flat_map(|j| [(1 + j, SITES + j, 1.), (1 + j, j, -cap[j])]);

        let mut lower = vec![demand];
        let mut upper = vec![f64::INFINITY];
        lower.extend([f64::NEG_INFINITY; SITES]);
        upper.extend([0.; SITES]);
        let mut vars_upper = vec![2.; SITES];
        vars_upper.extend([f64::INFINITY; SITES]);

        Problem::minimize(
            open.iter().chain(ship).copied().collect(),
            Csr::from_triplets(1 + SITES, 2 * SITES, demand_row.chain(links)).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; 2 * SITES], vars_upper).unwrap(),
        )
        .unwrap()
    }

    // The cheapest shipments for fixed module counts fill the demand from
    // the lowest unit cost up.
    fn shipments(ship: &[f64], cap: &[f64], demand: f64, modules: &[f64]) -> Option<Vec<f64>> {
        let mut order = (0..SITES).collect::<Vec<_>>();
        order.sort_by(|&j, &k| ship[j].total_cmp(&ship[k]));
        let mut x = vec![0.; SITES];
        let mut left = demand;

        for j in order {
            x[j] = left.min(cap[j] * modules[j]);
            left -= x[j];
        }
        (left <= 0.).then_some(x)
    }

    fn cost(open: &[f64], ship: &[f64], point: &[f64]) -> f64 {
        open.iter().chain(ship).zip(point).map(|(c, v)| c * v).sum()
    }

    #[test]
    fn accepts_only_the_best_feasible_point_of_the_neighborhood() {
        let mut state = 11u64;
        let mut sample = |m: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 33) % m) as f64
        };

        let integers = (0..SITES).collect::<Vec<_>>();
        let mut improved = 0;

        for seed in 0..24 {
            let open = (0..SITES).map(|_| 5. + sample(40)).collect::<Vec<_>>();
            let ship = (0..SITES).map(|_| 1. + sample(9)).collect::<Vec<_>>();
            let cap = (0..SITES).map(|_| 2. + sample(7)).collect::<Vec<_>>();
            let demand = (cap.iter().sum::<f64>() * 0.6).floor();
            let p = sites(&open, &ship, &cap, demand);

            // Start from every module open. The relaxation agrees with it
            // on three sites, which RINS fixes, and differs on the rest.
            let full = [2.; SITES];
            let mut x = full.to_vec();
            x.extend(shipments(&ship, &cap, demand, &full).unwrap());
            let start = Incumbent {
                objective: cost(&open, &ship, &x),
                x,
                violation: 0.,
            };

            let fixed = [seed % SITES, (seed + 2) % SITES, (seed + 5) % SITES];
            let mut relaxation = vec![0.5; 2 * SITES];

            for &j in &fixed {
                relaxation[j] = 2.;
            }

            // Enumerate the module counts of the free sites.
            let mut best = start.objective;
            let free = (0..SITES)
                .filter(|j| !fixed.contains(j))
                .collect::<Vec<_>>();

            for code in 0..3_usize.pow(free.len() as u32) {
                let mut modules = full;
                let mut rest = code;

                for &j in &free {
                    modules[j] = (rest % 3) as f64;
                    rest /= 3;
                }

                if let Some(x) = shipments(&ship, &cap, demand, &modules) {
                    let point = modules.iter().copied().chain(x).collect::<Vec<_>>();
                    best = best.min(cost(&open, &ship, &point));
                }
            }

            let mut result = MilpSolution {
                method: MilpMethod::BranchAndBound,
                status: MilpStatus::TimeLimit,
                incumbent: Some(start.clone()),
                first_incumbent_time: None,
                best_bound: None,
                gap: None,
                nodes: 0,
                iterations: 0,
                solve_time: Duration::ZERO,
            };

            let settings = Settings {
                tolerance: 1e-9,
                ..Settings::default()
            };

            let mut rins = Rins::new(
                p.var_bounds().lower(),
                p.var_bounds().upper(),
                Instant::now(),
                1 << 20,
            );
            let accepted = rins.improve(&p, &integers, &relaxation, &settings, &mut result);
            let point = result.incumbent.unwrap();

            assert!(result.nodes > 0, "seed {seed}");
            assert_eq!(accepted, best < start.objective - 1e-9, "seed {seed}");

            if !accepted {
                assert_eq!(point.x, start.x, "seed {seed}");
                continue;
            }

            improved += 1;
            assert!(
                (point.objective - best).abs() <= 1e-9 * best.abs(),
                "seed {seed}"
            );
            assert!(
                (point.objective - cost(&open, &ship, &point.x)).abs() <= 1e-9 * best.abs(),
                "seed {seed}"
            );

            for &j in &fixed {
                assert_eq!(
                    point.x[j], 2.,
                    "seed {seed}: site {j} left the neighborhood"
                );
            }

            let (modules, x) = point.x.split_at(SITES);
            assert!(
                modules
                    .iter()
                    .all(|&y| y.fract() == 0. && (0. ..=2.).contains(&y))
            );
            assert!(x.iter().sum::<f64>() >= demand - 1e-9, "seed {seed}");

            for j in 0..SITES {
                assert!(
                    x[j] >= -1e-9 && x[j] <= cap[j] * modules[j] + 1e-9,
                    "seed {seed}"
                );
            }
        }

        assert!(
            improved >= 12,
            "{improved} of 24 neighborhoods held a better point"
        );
    }
}
