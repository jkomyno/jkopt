//! Search connected groups of integer columns, then use RINS. Integer columns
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
/// Initial delay between restrictions, doubled after unsuccessful tree searches.
const GAP: u64 = 500;
/// One sub-MIP may use this fraction of the remaining time and nodes.
const SHARE: u32 = 20;

/// Node allowance of the next sub-MIP. Misses that use at least half of
/// their budget are expensive. After two such misses each halves the
/// allowance, down to `MIN_NODES`. An improvement resets the count and
/// doubles it, up to `NODES`. Cheap misses change neither.
#[derive(Debug)]
struct Allowance {
    nodes: u64,
    misses: u8,
}

impl Allowance {
    const fn new() -> Self {
        Self {
            nodes: NODES,
            misses: 0,
        }
    }

    /// Records an attempt that was given `budget` nodes and used `spent`.
    fn record(&mut self, budget: u64, spent: u64, improved: bool) {
        if improved {
            self.misses = 0;
            self.nodes = self.nodes.saturating_mul(2).min(NODES);
        } else if spent.saturating_mul(2) >= budget {
            self.misses = self.misses.saturating_add(1);

            if self.misses >= 2 {
                self.nodes = (self.nodes / 2).max(MIN_NODES);
            }
        }
    }
}

/// When to search the neighborhood of the incumbent, and the box of the
/// root, which bounds the columns left free.
pub(super) struct Rins {
    lo: Vec<f64>,
    hi: Vec<f64>,
    start: Instant,
    node_limit: u64,
    next: u64,
    gap: u64,
    groups: u8,
    allowance: Allowance,
}

impl Rins {
    // The first possible restriction follows at least one tree LP.
    pub(super) fn available(limit: u64) -> bool {
        limit.saturating_sub(1) / u64::from(SHARE) >= MIN_NODES
    }

    pub(super) fn new(lo: &[f64], hi: &[f64], start: Instant, node_limit: u64) -> Self {
        Self {
            lo: lo.to_vec(),
            hi: hi.to_vec(),
            start,
            node_limit,
            next: 0,
            gap: GAP,
            groups: 0,
            allowance: Allowance::new(),
        }
    }

    pub(super) fn due(&self, nodes: u64) -> bool {
        nodes >= self.next
    }

    /// Searches a restricted subproblem. Its nodes and iterations
    /// count toward `result`. Returns whether it replaced the incumbent.
    pub(super) fn improve(
        &mut self,
        p: &Problem,
        integers: &[usize],
        relaxation: &[f64],
        settings: &Settings,
        result: &mut MilpSolution,
        solver: &super::Solver,
    ) -> bool {
        let Some(incumbent) = &result.incumbent else {
            return false;
        };

        let nodes = self
            .allowance
            .nodes
            .min(self.node_limit.saturating_sub(result.nodes) / u64::from(SHARE));

        let iterations = settings.iteration_limit.saturating_sub(result.iterations);

        // Deeper nodes agree with the incumbent on more columns, so a
        // neighborhood that is too wide is retried at the next node.
        if nodes < MIN_NODES || iterations == 0 {
            return false;
        }

        let mut fixed = vec![false; p.num_vars()];
        let local = self.groups < 3
            && integers.len() >= 40
            && p.constraints().nnz() <= 500_000
            && connected(solver, integers, relaxation, &incumbent.x, &mut fixed);

        if local {
            self.groups += 1;
        } else {
            for &j in integers {
                fixed[j] = (relaxation[j] - incumbent.x[j]).abs() <= AGREE;
            }
        }

        let Some((sub, start)) =
            Neighborhood::fix(p, integers, &self.lo, &self.hi, &fixed, incumbent)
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

        let until = limits.time_limit.map(|t| self.start.elapsed() + t);
        let budget = if local { nodes.min(48) } else { nodes };
        let mut spent = 0;
        let mut presolved = false;
        let point = match search(
            &sub.problem,
            &sub.integers,
            limits,
            budget,
            &drop,
            super::Origin::Neighborhood(start),
        ) {
            Ok(answer) => {
                spent = answer.nodes;
                presolved = spent == 0 && answer.status == super::MilpStatus::Optimal;
                result.nodes += answer.nodes;
                result.iterations += answer.iterations;

                answer.incumbent
            }
            Err(_) => None,
        }
        .and_then(|point| {
            candidate(
                p,
                sub.expand(&incumbent.x, point.x),
                integers,
                settings.tolerance.min(1e-8),
            )
        })
        .filter(|point| sign * point.objective < cost);

        let improved = point.is_some();

        // Local searches have their own small fixed budget, so only their
        // improvements say anything about the allowance.
        if improved || !local {
            self.allowance.record(budget, spent, improved);
        }

        if let Some(point) = point {
            // Lift the neighborhood fixes before shifting linked phases.
            let shifted = super::periodic::shift::improve(p, integers, &point, || {
                settings.cancelled() || until.is_some_and(|t| self.start.elapsed() >= t)
            });
            result.incumbent = Some(shifted.unwrap_or(point));
        } else if !local && !presolved {
            // Reserve longer waits for searches that needed a tree or
            // ran out of budget. A solved restriction still waits a gap.
            self.gap = self.gap.saturating_mul(2);
        }

        self.next = result
            .nodes
            .saturating_add(if local { 100 } else { self.gap });

        improved
    }
}

// Start at the largest disagreement with the LP. Borrow both sparse
// orientations from the node and visit each short row at most once.
// Long coupling rows would connect distant columns in a single step.
fn connected(
    solver: &super::Solver,
    integers: &[usize],
    relaxation: &[f64],
    x: &[f64],
    fixed: &mut [bool],
) -> bool {
    let super::super::Backend::Simplex(simplex) = &solver.backend else {
        return false;
    };

    let distance = |j: usize| (relaxation[j] - x[j]).abs();
    let Some(&seed) = integers
        .iter()
        .max_by(|&&j, &&k| distance(j).total_cmp(&distance(k)))
    else {
        return false;
    };

    let p = solver.problem();
    let mut rows = vec![false; p.num_rows()];

    for &j in integers {
        fixed[j] = true;
    }
    fixed[seed] = false;
    let limit = (integers.len() / 5).clamp(24, 96);
    let mut queue = Vec::with_capacity(limit);
    queue.push(seed);

    let mut head = 0;

    while head < queue.len() {
        let j = queue[head];
        head += 1;

        for &i in simplex.column_rows(j) {
            let i = i as usize;

            if std::mem::replace(&mut rows[i], true) {
                continue;
            }
            let js = p.constraints().row(i).0;

            if js.len() > 64 {
                continue;
            }

            for &k in js {
                let k = k as usize;

                if std::mem::take(&mut fixed[k]) {
                    queue.push(k);

                    if queue.len() == limit {
                        return true;
                    }
                }
            }
        }
    }
    true
}

/// The problem left after fixing selected integers at their incumbent values.
struct Neighborhood {
    problem: Problem,
    integers: Vec<usize>,
    /// The full column of each free column.
    columns: Vec<usize>,
}

impl Neighborhood {
    /// Returns the neighborhood and the incumbent restricted to its columns.
    fn fix(
        p: &Problem,
        integers: &[usize],
        lo: &[f64],
        hi: &[f64],
        fixed: &[bool],
        incumbent: &Incumbent,
    ) -> Option<(Self, Incumbent)> {
        let n = p.num_vars();
        let x = &incumbent.x;
        let count = integers.iter().filter(|&&j| fixed[j]).count();

        // With few fixings this is nearly the whole problem. With every
        // integer column fixed nothing discrete is left to search.
        if count * 10 < integers.len() * 3 || count == integers.len() {
            return None;
        }

        let mut columns = Vec::with_capacity(n - count);
        columns.extend((0..n).filter(|&j| !fixed[j]));

        let mut index = vec![u32::MAX; n];

        for (k, &j) in columns.iter().enumerate() {
            index[j] = k as u32;
        }

        // Move the fixed activity of each row into its bounds and drop rows
        // left without a free column. The incumbent satisfies those.
        let rows = p.row_bounds();
        // Removing columns preserves their relative order and uniqueness.
        // Count surviving entries once, then fill the sparse arrays in order.
        let a = p.constraints();
        let kept = a.col_idx().iter().filter(|&&j| !fixed[j as usize]).count();
        let mut indices = Vec::with_capacity(kept);
        let mut weights = Vec::with_capacity(kept);
        let mut ptr = Vec::with_capacity(a.nrows() + 1);
        let mut lower = Vec::with_capacity(a.nrows());
        let mut upper = Vec::with_capacity(a.nrows());

        ptr.push(0);

        for i in 0..a.nrows() {
            let (cols, values) = a.row(i);
            let mut retain = false;
            let mut shift = 0.;

            for (&j, &v) in cols.iter().zip(values) {
                let j = j as usize;

                if fixed[j] {
                    shift += v * x[j];
                } else {
                    retain = true;

                    if v != 0. {
                        indices.push(index[j]);
                        weights.push(v);
                    }
                }
            }

            if retain {
                ptr.push(indices.len() as u32);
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
            Csr::from_raw_parts(lower.len(), columns.len(), ptr, indices, weights).ok()?,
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
            .map(|&j| index[j] as usize)
            .collect();

        Some((
            Self {
                problem,
                integers,
                columns,
            },
            start,
        ))
    }

    fn expand(&self, incumbent: &[f64], free: Vec<f64>) -> Vec<f64> {
        let mut x = incumbent.to_vec();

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

    #[test]
    fn a_restriction_needs_the_root_and_a_share_of_the_remaining_nodes() {
        let minimum = u64::from(SHARE) * MIN_NODES;
        assert!(!Rins::available(0));
        assert!(!Rins::available(minimum));
        assert!(Rins::available(minimum + 1));
    }

    #[test]
    fn restricting_sorted_rows_keeps_the_incumbent_and_empty_free_rows() {
        // Fix x = 1. Its equality disappears. A stored zero in y
        // leaves an empty row after removing the fixed activity.
        let p = Problem::maximize(
            vec![1., 2., -4.],
            Csr::from_raw_parts(
                3,
                3,
                vec![0, 1, 3, 6],
                vec![0, 0, 1, 0, 1, 2],
                vec![1., -2., 0., 4., -1., 2.],
            )
            .unwrap(),
            Bounds::new(vec![1., -3., 1.], vec![1., -2., 7.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![2.; 3]).unwrap(),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap();
        let b = p.var_bounds();
        let incumbent = candidate(&p, vec![1., 1., 0.5], &[1, 0], 0.).unwrap();
        let (sub, seed) = Neighborhood::fix(
            &p,
            &[1, 0],
            b.lower(),
            b.upper(),
            &[true, false, false],
            &incumbent,
        )
        .unwrap();

        let model = &sub.problem;
        assert_eq!(sub.integers, [0]);
        assert_eq!(model.constraints().row_ptr(), [0, 0, 2]);
        assert_eq!(model.constraints().col_idx(), [0, 1]);
        assert_eq!(model.constraints().values(), [-1., 2.]);
        assert_eq!(model.row_bounds().lower(), [-1., -3.]);
        assert_eq!(model.row_bounds().upper(), [0., 3.]);
        assert_eq!(model.objective_value(&seed.x), incumbent.objective);
        assert_eq!(sub.expand(&incumbent.x, seed.x), incumbent.x);
    }

    #[test]
    fn allowance_shrinks_only_after_repeated_expensive_misses() {
        let mut allowance = Allowance::new();

        // Cheap misses neither shrink the allowance nor count as repeats.
        for _ in 0..5 {
            allowance.record(NODES, NODES / 2 - 1, false);
        }
        assert_eq!(allowance.nodes, NODES);

        allowance.record(NODES, NODES, false);
        assert_eq!(allowance.nodes, NODES);
        allowance.record(NODES, NODES / 2, false);
        assert_eq!(allowance.nodes, 250);

        allowance.record(250, 3, false);
        assert_eq!(allowance.nodes, 250);
        allowance.record(250, 200, false);
        assert_eq!(allowance.nodes, 125);

        for _ in 0..10 {
            allowance.record(allowance.nodes, allowance.nodes, false);
        }
        assert_eq!(allowance.nodes, MIN_NODES);
    }

    #[test]
    fn allowance_recovers_on_improvements_up_to_the_cap() {
        let mut allowance = Allowance {
            nodes: MIN_NODES,
            misses: 7,
        };

        allowance.record(MIN_NODES, MIN_NODES, true);
        assert_eq!(allowance.nodes, 2 * MIN_NODES);

        // The improvement reset the count, so one expensive miss is kept.
        allowance.record(allowance.nodes, allowance.nodes, false);
        assert_eq!(allowance.nodes, 2 * MIN_NODES);

        for _ in 0..10 {
            allowance.record(allowance.nodes, 1, true);
        }
        assert_eq!(allowance.nodes, NODES);
        assert_eq!(allowance.misses, 0);
    }

    #[test]
    fn solving_a_restriction_without_an_lp_does_not_double_the_wait() {
        let p = Problem::minimize(
            vec![0., 0., 1.],
            Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.), (0, 2, 1.)]).unwrap(),
            Bounds::equal_to(vec![1.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1., 1., f64::INFINITY]).unwrap(),
        )
        .unwrap();

        let mut result = MilpSolution::presolve(MilpStatus::TimeLimit, Duration::ZERO);
        result.incumbent = candidate(&p, vec![1., 0., 0.], &[0, 1], 0.);
        let settings = Settings::default();
        let solver = super::super::Solver::new_simplex(&p, settings.clone()).unwrap();
        let mut rins = Rins::new(
            p.var_bounds().lower(),
            p.var_bounds().upper(),
            Instant::now(),
            10_000,
        );

        assert!(!rins.improve(
            &p,
            &[0, 1],
            &[0.5, 0., 0.5],
            &settings,
            &mut result,
            &solver
        ));
        assert_eq!(result.nodes, 0);
        assert!(!rins.due(GAP - 1));
        assert!(rins.due(GAP));
    }

    #[test]
    fn connected_search_trades_switches_and_reoptimizes_continuous_flow() {
        // A dense budget couples all 70 switches. The first pair also
        // shares a short equality and controls a continuous shipment.
        let mut costs = vec![0.; 71];
        costs[1] = 4.;
        costs[2] = 9.;
        costs[70] = 1.;
        let entries =
            (0..70)
                .map(|j| (0, j, 1.))
                .chain([(1, 0, 1.), (1, 1, 1.), (2, 0, -0.5), (2, 70, 1.)]);

        let p = Problem::minimize(
            costs,
            Csr::from_triplets(3, 71, entries).unwrap(),
            Bounds::new(vec![0., 1., 0.], vec![35., 1., 0.]).unwrap(),
            Bounds::new(vec![0.; 71], vec![1.; 71]).unwrap(),
        )
        .unwrap();

        let ids = (0..70).collect::<Vec<_>>();
        let mut x = vec![0.; 71];
        x[1] = 1.;
        x[2] = 1.;
        let mut result = MilpSolution {
            method: MilpMethod::BranchAndBound,
            status: MilpStatus::TimeLimit,
            incumbent: candidate(&p, x, &ids, 0.),
            first_incumbent_time: None,
            best_bound: None,
            gap: None,
            nodes: 0,
            iterations: 0,
            solve_time: Duration::ZERO,
        };

        let settings = Settings::default();
        let solver = super::super::Solver::new_simplex(&p, settings.clone()).unwrap();
        let mut rins = Rins::new(
            p.var_bounds().lower(),
            p.var_bounds().upper(),
            Instant::now(),
            10_000,
        );

        let mut lp = vec![0.; 71];
        lp[0] = 1.;
        lp[2] = 0.5;
        lp[70] = 0.5;
        assert!(rins.improve(&p, &ids, &lp, &settings, &mut result, &solver));
        let point = result.incumbent.unwrap();
        assert_eq!(&point.x[..3], &[1., 0., 1.]);
        assert_eq!(point.x[70], 0.5);
        assert_eq!(point.objective, 9.5);
        assert!(result.nodes <= 48);
    }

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

            let solver = super::super::Solver::new_simplex(&p, settings.clone()).unwrap();
            let accepted =
                rins.improve(&p, &integers, &relaxation, &settings, &mut result, &solver);
            let point = result.incumbent.unwrap();

            assert!(result.nodes > 0, "seed {seed}");
            assert_eq!(accepted, best < start.objective - 1e-9, "seed {seed}");

            if !accepted {
                assert_eq!(rins.gap, 2 * GAP, "seed {seed}");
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
