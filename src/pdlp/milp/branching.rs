//! Reliability branching. Probe objectives guide variable choice. Only
//! independently checked bounds and infeasibility rays restrict the tree.

use std::collections::BTreeMap;

use super::super::{Solution, simplex::Simplex};
use super::{Duration, Instant, MilpError, MilpSolution, Problem, Settings, SettingsError, Status};

const RELIABLE: u32 = 2;
const INITIAL_PROBES: usize = 24;
const SPLITS: usize = 3;
const REFRESH_INTERVAL: usize = 32;

#[derive(Default, Clone, Copy)]
struct Costs {
    // Pack the two counts together so each variable needs three
    // machine words on 64-bit targets. Side 0 is down and 1 is up.
    total: [f64; 2],
    count: [u32; 2],
}

impl Costs {
    fn update(&mut self, side: usize, unit: f64) {
        if unit.is_finite() {
            self.total[side] += unit.max(0.);
            self.count[side] += 1;
        }
    }

    fn mean(&self, side: usize) -> f64 {
        self.total[side] / f64::from(self.count[side].max(1))
    }
}

// Down and up means from the last tree, keyed by original column.
#[derive(Debug, Default)]
pub(super) struct History(BTreeMap<usize, [f64; 2]>);

#[derive(Clone, Copy)]
pub(super) enum Transfer {
    Restriction,
    Drift,
}

#[derive(Clone, Copy, Default)]
struct Probe {
    j: usize,
    value: f64,
    up: bool,
}

struct Workspace {
    child: Problem,
    simplex: Simplex,
    column: usize,
}

struct Trial {
    primal: Option<Vec<f64>>,
    iterations: u64,
    objective: Option<f64>,
    lower: f64,
}

pub(super) struct Decision {
    pub column: usize,
    pub incumbent: Option<super::Incumbent>,
    pub lower: f64,
    // Indexed by the selected variable's down and up branches.
    pub children: [f64; 2],
    // The opposite side is infeasible or cannot beat the incumbent.
    pub forced: Vec<(usize, bool)>,
}

pub(super) struct Brancher {
    // Reuse storage proportional to the largest fractional set seen.
    candidates: Vec<(usize, f64)>,
    prices: Vec<Costs>,
    average: Costs,
    prior: Vec<Option<[f64; 2]>>,
    transfer: Transfer,
    min_step: f64,
    remaining: usize,
    decisions: usize,
    #[cfg(feature = "threads")]
    pool: Option<rayon::ThreadPool>,
}

pub(super) struct Limits<'a> {
    pub original: &'a Problem,
    pub collect_history: bool,
    pub bound: f64,
    pub start: Instant,
    pub objective_step: Option<f64>,
    pub settings: &'a Settings,
    pub nodes: u64,
    pub result: &'a mut MilpSolution,
}

impl Brancher {
    pub(super) fn new(n: usize, threads: usize) -> Result<Self, MilpError> {
        #[cfg(not(feature = "threads"))]
        if threads > 1 {
            return Err(MilpError::Relaxation(SettingsError::ThreadsUnavailable));
        }
        #[cfg(feature = "threads")]
        let pool = if threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads.min(6))
                    .build()
                    .map_err(|_| MilpError::Relaxation(SettingsError::ThreadsUnavailable))?,
            )
        } else {
            None
        };
        Ok(Self {
            prices: vec![Costs::default(); n],
            candidates: Vec::new(),
            average: Costs::default(),
            prior: Vec::new(),
            transfer: Transfer::Drift,
            min_step: 0.,
            remaining: INITIAL_PROBES,
            decisions: 0,
            #[cfg(feature = "threads")]
            pool,
        })
    }

    pub(super) fn import(
        &mut self,
        history: &History,
        columns: Option<&[usize]>,
        transfer: Transfer,
    ) -> usize {
        self.transfer = transfer;
        self.prior.clear();

        if history.0.is_empty() {
            return 0;
        }

        let mut imported = 0;

        self.prior.resize(self.prices.len(), None);

        for (j, prior) in self.prior.iter_mut().enumerate() {
            let original = columns.map_or(j, |ids| ids[j]);

            if let Some(&means) = history.0.get(&original) {
                *prior = Some(means);
                imported += 1;
            }
        }

        imported
    }

    pub(super) fn export(self, columns: Option<&[usize]>) -> History {
        let mut history = History::default();

        // A single cheap or infeasible side is a poor predictor of a split.
        for (j, costs) in self.prices.into_iter().enumerate() {
            if (0..2).all(|k| costs.count[k] >= RELIABLE && costs.total[k].is_finite()) {
                let original = columns.map_or(j, |ids| ids[j]);
                history.0.insert(original, [costs.mean(0), costs.mean(1)]);
            }
        }

        history
    }

    // On repeated splits of a general integer, a tiny fractional part
    // can inflate the predicted gain for later, much larger moves. Cap
    // the multiplier at 100 for both the column and the shared prior.
    pub(super) fn damp_short_steps(&mut self) {
        self.min_step = 0.01;
    }

    pub(super) fn observe(&mut self, j: usize, value: f64, up: bool, gain: f64) {
        if self.prices.is_empty() {
            return;
        }

        let step = if up {
            value.ceil() - value
        } else {
            value - value.floor()
        };

        if step > 1e-7 {
            let unit = gain / step.max(self.min_step);
            let side = usize::from(up);
            self.prices[j].update(side, unit);
            self.average.update(side, unit);
        }
    }

    fn score(&self, j: usize, v: f64) -> f64 {
        let costs = &self.prices[j];
        let unit = |k: usize| {
            let count = costs.count[k];
            let mut prior = if self.average.count[k] == 0 {
                1.
            } else {
                self.average.mean(k)
            };

            // Let the new tree spend its probes on fresh scores. Between
            // probe rounds a prior can replace one missing observation.
            if self.remaining == 0
                && count < RELIABLE
                && let Some(Some(previous)) = self.prior.get(j)
            {
                // A tighter variable box is itself a branch restriction.
                // For other changes discount the old mean by the number
                // of new gains already observed in this tree.
                let weight = match self.transfer {
                    Transfer::Restriction => 1.,
                    Transfer::Drift => {
                        1. / (1.
                            + f64::from(self.average.count[0])
                            + f64::from(self.average.count[1]))
                    }
                };

                let fraction = weight / f64::from(RELIABLE - count);
                prior = fraction * previous[k] + (1. - fraction) * prior;
            }

            let weight = f64::from(count.min(RELIABLE)) / f64::from(RELIABLE);
            costs.mean(k) * weight + prior * (1. - weight)
        };
        let d = (v - v.floor()) * unit(0);
        let u = (v.ceil() - v) * unit(1);
        d.min(u) + 0.1 * d.max(u)
    }

    pub(super) fn choose(
        &mut self,
        p: &Problem,
        parent: &Simplex,
        lp: &Solution,
        ids: &[usize],
        budget: Limits<'_>,
    ) -> Option<Decision> {
        if self.prices.is_empty() {
            return None;
        }

        let b = p.var_bounds();
        let x = &lp.x;
        let mut candidates = ids.iter().copied().filter(|&j| {
            b.lower()[j] < b.upper()[j]
                && x[j] > b.lower()[j]
                && x[j] < b.upper()[j]
                && (x[j] - x[j].round()).abs() > 1e-6
        });
        let first = candidates.next()?;
        let second = candidates.next()?;

        // Reserve early work for finding an incumbent. Once we have
        // one, count only multi-candidate decisions in this tree.
        // Probes, cuts and sub-MIP nodes cannot fund more probes.
        if self.remaining == 0 && budget.result.incumbent.is_some() {
            self.decisions += 1;

            if self.decisions == REFRESH_INTERVAL {
                self.remaining = 2;
                self.decisions = 0;
            }
        }

        // Selection and sorting revisit the same candidates. Evaluate
        // their pseudocosts once, preserving the order of tied splits.
        self.candidates.clear();

        for j in [first, second].into_iter().chain(candidates) {
            self.candidates.push((j, self.score(j, x[j])));
        }

        let candidates = &mut self.candidates;
        let rank = |a: &(usize, f64), b: &(usize, f64)| b.1.total_cmp(&a.1);

        // When each fractional column could receive an initial probe,
        // try one disjunction at a time. A single pair of child bounds
        // can then close the node without probing unrelated columns.
        // Warm searches need both observations in each direction
        // to export a price. Keep their full learning batch.
        let sequential = !budget.collect_history && candidates.len() <= INITIAL_PROBES;

        if candidates.len() > SPLITS {
            candidates.select_nth_unstable_by(SPLITS, rank);
            candidates.truncate(SPLITS);
        }
        candidates.sort_by(rank);

        let mut lower = f64::NEG_INFINITY;
        let sign = p.sense().sign();
        let mut best = budget
            .result
            .incumbent
            .as_ref()
            .map_or(f64::INFINITY, |point| sign * point.objective);

        let mut incumbent = None;
        let mut forced = Vec::new();
        let mut sides = [[f64::NEG_INFINITY; 2]; SPLITS];

        let spare = budget.nodes.saturating_sub(budget.result.nodes + 1);
        let mut probes = [Probe::default(); 2 * SPLITS];
        let mut count = 0;

        for &(j, _) in candidates.iter() {
            for up in [false, true] {
                if count < self.remaining
                    && (count as u64) < spare
                    && self.prices[j].count[usize::from(up)] < RELIABLE
                {
                    probes[count] = Probe { j, value: x[j], up };
                    count += 1;
                }
            }
        }
        let probes = &probes[..count];
        let iters = (budget.settings.iteration_limit - budget.result.iterations)
            / (probes.len().max(1) as u64);

        if !probes.is_empty() && iters > 0 {
            let mut settings = budget.settings.clone();
            settings.iteration_limit = iters.min(48);
            let start = budget.start;
            // Siblings change only variable bounds. Restore the same
            // parent basis in a private LP for each sequential batch.
            let probe = |workspace: &mut Option<Workspace>, v: &Probe| {
                evaluate(
                    workspace,
                    p,
                    parent,
                    *v,
                    &settings,
                    start,
                    budget.objective_step,
                )
            };

            // Parallel probes return in split order. The serial loop
            // can use each point immediately, releasing its vector
            // before starting the next LP.
            #[cfg(feature = "threads")]
            let mut parallel = self.pool.as_ref().filter(|_| !sequential).map(|pool| {
                use rayon::prelude::*;
                let batch: Vec<_> =
                    pool.install(|| probes.par_iter().map_init(|| None, probe).collect());
                batch.into_iter()
            });
            #[cfg(not(feature = "threads"))]
            let mut parallel: Option<std::vec::IntoIter<Option<Trial>>> = None;

            let mut workspace = None;

            for v in probes {
                self.remaining -= 1;
                let answer = match &mut parallel {
                    Some(batch) => batch.next().expect("one result per probe"),
                    None => probe(&mut workspace, v),
                };

                if let Some(trial) = answer {
                    budget.result.nodes += 1;
                    budget.result.iterations += trial.iterations;

                    if let Some(cost) = trial.objective {
                        self.observe(v.j, v.value, v.up, p.sense().sign() * (cost - lp.objective));
                    }

                    // Reuse the child LP point even if another variable wins
                    // the split. Only the original rows can accept it.
                    if trial.lower < best
                        && let Some(x) = trial.primal
                        && let Some(point) =
                            rounded(budget.original, x, ids, budget.settings.tolerance.min(1e-8))
                        && sign * point.objective < best
                        && sign * point.objective >= budget.bound.max(trial.lower)
                    {
                        best = sign * point.objective;
                        incumbent = Some(point);
                    }

                    let k = self.candidates.iter().position(|&(j, _)| j == v.j).unwrap();
                    sides[k][usize::from(v.up)] = trial.lower;

                    if sequential
                        && super::gap_closed(sides[k][0].min(sides[k][1]), best, settings.tolerance)
                    {
                        break;
                    }
                }
            }

            // Each split covers every integer point. Either child may
            // contain the optimum, so only the weaker bound transfers.
            for (k, [down, up]) in sides.into_iter().take(self.candidates.len()).enumerate() {
                let j = self.candidates[k].0;
                // A probe changes the averages even for an unprobed column.
                self.candidates[k].1 = self.score(j, x[j]);
                lower = lower.max(down.min(up));

                if down >= best || up >= best {
                    forced.push((j, down >= best));
                }
            }
        }

        let (index, &(j, _)) = self
            .candidates
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| a.1.total_cmp(&b.1))?;

        Some(Decision {
            column: j,
            incumbent,
            children: sides[index],
            lower,
            forced,
        })
    }
}

// A relaxation can settle every priced variable while leaving a
// fractional circulation. Rounding each flow to its nearest integer
// may overload a resource. Also try removing the fractional uses,
// reusing the failed candidate and checking all original rows again.
fn rounded(
    p: &Problem,
    mut x: Vec<f64>,
    ids: &[usize],
    tolerance: f64,
) -> Option<super::Incumbent> {
    // Bound the retry scratch space. Larger sets still get the usual rounding.
    let mut remove = [0; 16];
    let mut n = 0;

    for &j in ids {
        let v = x[j];

        if (v - v.round()).abs() <= 1e-6 {
            continue;
        }
        if p.objective()[j] != 0. || !(0.0..1.0).contains(&v) || n == remove.len() {
            return super::candidate(p, x, ids, tolerance);
        }
        if v >= 0.5 {
            remove[n] = j;
            n += 1;
        }
    }

    let point = super::take_candidate(p, p.row_bounds(), &mut x, ids, tolerance);

    if point.is_some() || n == 0 {
        return point;
    }
    for &j in &remove[..n] {
        x[j] = 0.;
    }
    super::candidate(p, x, ids, tolerance)
}

fn evaluate(
    workspace: &mut Option<Workspace>,
    p: &Problem,
    parent: &Simplex,
    v: Probe,
    settings: &Settings,
    start: Instant,
    objective_step: Option<f64>,
) -> Option<Trial> {
    if settings.expired(start) {
        return None;
    }

    // One workspace belongs to one parent batch. Restore the last
    // change before applying this split, including both sides when
    // trying the other direction of the same column.
    let vars = p.var_bounds();
    let Workspace {
        child,
        simplex,
        column,
    } = match workspace {
        Some(work) => work,
        None => workspace.insert(Workspace {
            child: p.clone(),
            simplex: parent.probe(p).ok()?,
            column: v.j,
        }),
    };

    if *column != v.j {
        child.set_var_interval(*column, vars.lower()[*column], vars.upper()[*column])?;
    }
    let (lo, hi) = if v.up {
        (v.value.ceil(), vars.upper()[v.j])
    } else {
        (vars.lower()[v.j], v.value.floor())
    };
    child.set_var_interval(v.j, lo, hi)?;
    *column = v.j;
    simplex.extend_basis(child, parent);

    let mut settings = settings.clone();
    settings.time_limit = settings
        .time_limit
        .map(|t| t.saturating_sub(start.elapsed()));

    if settings.time_limit == Some(Duration::ZERO) {
        return None;
    }
    let mut lp = simplex.solve(child, &settings);
    let lower = match lp.status {
        Status::Infeasible if lp.certificate.as_ref().is_some_and(|c| c.verify(child)) => {
            f64::INFINITY
        }
        Status::Optimal | Status::IterationLimit | Status::TimeLimit => {
            super::prices::project(child, &mut lp.y);
            super::prices::bound_with(
                Some(simplex.price_work()),
                child,
                child.var_bounds(),
                &lp.y,
                objective_step,
            )
            .unwrap_or(f64::NEG_INFINITY)
        }
        _ => f64::NEG_INFINITY,
    };

    Some(Trial {
        primal: matches!(
            lp.status,
            Status::Optimal | Status::IterationLimit | Status::TimeLimit
        )
        .then_some(lp.x),
        iterations: lp.iterations,
        objective: (lp.status == Status::Optimal).then_some(lp.objective),
        lower,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, solve_milp};

    #[test]
    fn history_follows_original_columns_and_expires_without_new_observations() {
        let mut first = Brancher::new(4, 1).unwrap();

        for _ in 0..RELIABLE {
            first.observe(0, 0.5, false, 4.);
            first.observe(0, 0.5, true, 4.);
            first.observe(1, 0.5, false, 0.);
            first.observe(1, 0.5, true, 0.);
            first.observe(2, 0.5, true, 2.);
        }
        first.observe(3, 0.5, false, 1.);
        first.observe(3, 0.5, true, 1.);
        let history = first.export(Some(&[4, 2, 1, 3]));

        let mut second = Brancher::new(5, 1).unwrap();
        assert_eq!(second.import(&history, None, Transfer::Drift), 2);
        assert_eq!(second.score(2, 0.5), second.score(4, 0.5));
        second.remaining = 0;
        assert!(second.score(2, 0.5) < second.score(1, 0.5));
        assert!(second.score(1, 0.5) < second.score(4, 0.5));

        let mut reduced = Brancher::new(2, 1).unwrap();
        assert_eq!(
            reduced.import(&history, Some(&[1, 4]), Transfer::Restriction),
            1
        );
        reduced.remaining = 0;
        assert!(reduced.score(1, 0.5) > reduced.score(0, 0.5));
        let next = reduced.export(Some(&[1, 4]));
        assert_eq!(
            Brancher::new(5, 1)
                .unwrap()
                .import(&next, None, Transfer::Drift),
            0
        );
    }

    #[test]
    fn new_observations_discount_old_gains_after_a_model_change() {
        let mut first = Brancher::new(2, 1).unwrap();

        for _ in 0..RELIABLE {
            first.observe(0, 0.5, false, 4.);
            first.observe(0, 0.5, true, 4.);
        }
        let history = first.export(None);
        let score = |policy, samples| {
            let mut next = Brancher::new(2, 1).unwrap();
            next.import(&history, None, policy);
            next.remaining = 0;

            for _ in 0..samples {
                next.observe(1, 0.5, false, 1.);
                next.observe(1, 0.5, true, 1.);
            }
            next.score(0, 0.5)
        };
        let constant = score(Transfer::Restriction, 1);
        assert_eq!(constant, score(Transfer::Restriction, 10));
        assert!(score(Transfer::Drift, 1) < constant);
        assert!(score(Transfer::Drift, 10) < score(Transfer::Drift, 1));
    }

    #[test]
    fn short_steps_do_not_dominate_repeated_integer_splits() {
        let mut brancher = Brancher::new(2, 1).unwrap();
        brancher.damp_short_steps();
        brancher.observe(0, 3.000001, false, 0.02);
        brancher.observe(0, 3.999999, true, 0.01);
        brancher.observe(1, 0.25, false, 1.);
        brancher.observe(1, 0.75, true, 1.);
        assert!(brancher.score(0, 0.5) < brancher.score(1, 0.5));
        assert_eq!(brancher.average.mean(0), 3.);
        assert_eq!(brancher.average.mean(1), 2.5);
        brancher.observe(0, 3., false, 100.);
        brancher.observe(0, 4. - 1e-9, true, 100.);
        assert_eq!(brancher.prices[0].count, [1, 1]);
    }

    #[test]
    fn ranking_reuses_only_current_fractional_columns_and_respects_ties() {
        let n = 48;
        let p = Problem::maximize(
            vec![1.; n],
            Csr::from_triplets(n, n, (0..n).map(|j| (j, j, 1.))).unwrap(),
            Bounds::at_most(vec![0.5; n]).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap();

        let settings = Settings::default();
        let mut parent = Simplex::new(&p).unwrap();
        let lp = parent.solve(&p, &settings);
        assert!(lp.x.iter().all(|&x| x == 0.5));

        let mut brancher = Brancher::new(n, 1).unwrap();
        brancher.remaining = 0;

        for up in [false, true] {
            for _ in 0..RELIABLE {
                brancher.observe(n - 1, 0.5, up, 4.);
                brancher.observe(0, 0.5, up, 0.);
            }
        }

        let mut choose = |ids: &[usize]| {
            let mut result = MilpSolution::presolve(MilpStatus::NodeLimit, Duration::ZERO);
            let decision = brancher.choose(
                &p,
                &parent,
                &lp,
                ids,
                Limits {
                    collect_history: false,
                    original: &p,
                    bound: -lp.objective,
                    start: Instant::now(),
                    objective_step: None,
                    settings: &settings,
                    nodes: 1,
                    result: &mut result,
                },
            );
            assert_eq!(result.nodes, 0);
            decision.map(|d| d.column)
        };

        let all: Vec<_> = (0..n).collect();
        assert_eq!(choose(&all), Some(n - 1));
        assert_eq!(choose(&[0]), None);
        // Equal scores retain the last candidate after stable sorting.
        assert_eq!(choose(&[1, 2, 3]), Some(3));
        assert_eq!(choose(&[2, 1]), Some(1));
        assert_eq!(choose(&[1, 0]), Some(1));
        assert_eq!(choose(&all), Some(n - 1));
    }

    #[test]
    fn probe_can_drop_a_fractional_circulation_but_not_a_required_flow() {
        let model = |demand, capacity: f64| {
            Problem::minimize(
                vec![0., 0., 7.],
                Csr::from_triplets(
                    2,
                    3,
                    [(0, 0, 1.), (0, 1, -1.), (1, 0, 3.), (1, 2, -capacity)],
                )
                .unwrap(),
                Bounds::new(vec![0., f64::NEG_INFINITY], vec![0., 0.]).unwrap(),
                Bounds::new(vec![demand, 0., 0.], vec![1.; 3]).unwrap(),
            )
            .unwrap()
        };

        let probe = |p: &Problem| rounded(p, vec![2. / 3., 2. / 3., 1.], &[1, 2, 0], 0.);
        let point = probe(&model(0., 2.)).unwrap();
        assert_eq!(point.x, [0., 0., 1.]);
        assert_eq!(point.objective, 7.);
        assert!(probe(&model(0.5, 2.)).is_none());
        assert_eq!(probe(&model(0., 3.)).unwrap().x, [1., 1., 1.]);
    }

    #[test]
    fn probe_finds_a_maximizer_and_rechecks_it_against_the_original_rows() {
        // The parent has x = y = 0.75. Either down probe gives (0,0).
        // An extra original requirement x + y >= 1 rules that point out.
        let model = |minimum| {
            Problem::maximize(
                vec![1., 1.],
                Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, -1.), (1, 0, 1.), (1, 1, 1.)])
                    .unwrap(),
                Bounds::new(vec![0., minimum], vec![0., 1.5]).unwrap(),
                Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
            )
            .unwrap()
        };
        let p = model(0.);
        let settings = Settings::default();
        let mut parent = Simplex::new(&p).unwrap();
        let lp = parent.solve(&p, &settings);
        let decide = |original: &Problem| {
            let mut result = solve_milp(&p, &[0, 1], settings.clone(), 1).unwrap();
            result.incumbent = None;
            let mut brancher = Brancher::new(2, 1).unwrap();
            let before = result.nodes;
            let decision = brancher
                .choose(
                    &p,
                    &parent,
                    &lp,
                    &[0, 1],
                    Limits {
                        collect_history: false,
                        original,
                        bound: -1.5,
                        start: Instant::now(),
                        objective_step: Some(1.),
                        settings: &settings,
                        nodes: 10,
                        result: &mut result,
                    },
                )
                .unwrap();
            // The first complete split proves optimality when its
            // zero point is feasible. A rejected point saves no LPs.
            let expected = if decision.incumbent.is_some() { 2 } else { 4 };
            assert_eq!(brancher.remaining, INITIAL_PROBES - expected);
            assert_eq!(result.nodes - before, expected as u64);

            decision
        };
        let decision = decide(&p);
        assert_eq!(decision.incumbent.unwrap().x, [0., 0.]);
        assert_eq!(decision.lower, 0.);
        assert!(decide(&model(1.)).incumbent.is_none());
    }

    #[test]
    fn the_more_expensive_sibling_keeps_its_own_probe_bound() {
        // Minimize |x - 1/4| + |z - 1/4|. The LP costs zero, the
        // down-child costs 1/4 and the pending up-child costs 3/4.
        // Finding the optimum of 1/2 on the left closes the right.
        let mut costs = vec![0.; 10];
        costs[8..].fill(1.);
        let mut hi = vec![0.; 10];
        hi[..2].fill(1.);
        hi[8..].fill(1.);
        let p = Problem::minimize(
            costs,
            Csr::from_triplets(
                4,
                10,
                (0..2).flat_map(|j| {
                    [
                        (2 * j, j, 0.5),
                        (2 * j, 8 + j, -0.5),
                        (2 * j + 1, j, -0.5),
                        (2 * j + 1, 8 + j, -0.5),
                    ]
                }),
            )
            .unwrap(),
            Bounds::at_most(vec![0.125, -0.125, 0.125, -0.125]).unwrap(),
            Bounds::new(vec![0.; 10], hi).unwrap(),
        )
        .unwrap();

        for threads in [1, if cfg!(feature = "threads") { 3 } else { 1 }] {
            let answer = solve_milp(
                &p,
                &(0..8).collect::<Vec<_>>(),
                Settings {
                    threads,
                    ..Default::default()
                },
                8,
            )
            .unwrap();
            assert_eq!(answer.best_bound, Some(0.5), "{answer:?}");
            assert_eq!(answer.status, MilpStatus::Optimal);
            assert_eq!(answer.incumbent.unwrap().objective, 0.5);
        }
    }

    fn triangles(upper: f64) -> Problem {
        // Three disjoint triangles must cover each edge. The LP optimum sets
        // every x_i = 0.5 for 4.5, while each triangle needs two ones.
        Problem::minimize(
            vec![1.; 9],
            Csr::from_triplets(
                9,
                9,
                (0..9).flat_map(|i| [(i, i, 0.5), (i, i / 3 * 3 + (i + 1) % 3, 0.5)]),
            )
            .unwrap(),
            Bounds::new(vec![0.5; 9], vec![f64::INFINITY; 9]).unwrap(),
            Bounds::new(vec![0.; 9], vec![upper; 9]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn reusing_a_probe_lp_preserves_independent_child_answers() {
        let p = triangles(2.);
        let mut settings = Settings::default();
        let mut parent = Simplex::new(&p).unwrap();
        let lp = parent.solve(&p, &settings);
        let mut workspace = None;
        let initial = parent.basis();
        let status = (initial.0.to_vec(), initial.1.to_vec());

        for (limit, j, up) in [
            (1, 2, true),
            (48, 2, false),
            (48, 4, false),
            (1, 8, false),
            (48, 2, false),
            (48, 0, true),
        ] {
            settings.iteration_limit = limit;
            let probe = Probe {
                j,
                value: lp.x[j],
                up,
            };

            let run = |scratch: &mut Option<Workspace>| {
                evaluate(
                    scratch,
                    &p,
                    &parent,
                    probe,
                    &settings,
                    Instant::now(),
                    Some(1.),
                )
                .unwrap()
            };
            let reused = run(&mut workspace);
            let fresh = run(&mut None);
            assert_eq!(reused.iterations, fresh.iterations);
            assert_eq!(reused.objective, fresh.objective);
            assert_eq!(reused.lower, fresh.lower);
            assert_eq!(reused.primal, fresh.primal);
            let work = workspace.as_ref().unwrap();
            let b = work.child.var_bounds();

            for k in 0..p.num_vars() {
                let bounds = if k == j && up {
                    (lp.x[j].ceil(), 2.)
                } else if k == j {
                    (0., lp.x[j].floor())
                } else {
                    (0., 2.)
                };
                assert_eq!((b.lower()[k], b.upper()[k]), bounds);
            }
        }

        assert_eq!(parent.basis(), (status.0.as_slice(), status.1.as_slice()));
    }

    #[test]
    fn imported_means_leave_both_probe_directions_open() {
        let p = triangles(2.);
        let ids = (0..9).collect::<Vec<_>>();
        let settings = Settings::default();
        let mut parent = Simplex::new(&p).unwrap();
        let lp = parent.solve(&p, &settings);
        let mut result = solve_milp(&p, &ids, settings.clone(), 0).unwrap();
        let mut previous = Brancher::new(9, 1).unwrap();

        for &j in &ids {
            for _ in 0..RELIABLE {
                previous.observe(j, 0.5, false, 1.);
                previous.observe(j, 0.5, true, 1.);
            }
        }

        let history = previous.export(None);

        let mut brancher = Brancher::new(9, 1).unwrap();
        assert_eq!(brancher.import(&history, None, Transfer::Drift), 9);
        let decision = brancher
            .choose(
                &p,
                &parent,
                &lp,
                &ids,
                Limits {
                    collect_history: false,
                    original: &p,
                    bound: f64::NEG_INFINITY,
                    start: Instant::now(),
                    objective_step: Some(1.),
                    settings: &settings,
                    nodes: 7,
                    result: &mut result,
                },
            )
            .unwrap();
        assert_eq!(decision.children, [5., 5.]);
    }

    #[test]
    fn refreshed_probes_wait_for_an_incumbent_and_reserve_a_child_node() {
        let p = triangles(2.);
        let ids = (0..9).collect::<Vec<_>>();
        let settings = Settings::default();
        let mut parent = Simplex::new(&p).unwrap();
        let lp = parent.solve(&p, &settings);
        let mut result = solve_milp(&p, &ids, settings.clone(), 512).unwrap();
        let point = result.incumbent.take().unwrap();
        let used = result.nodes;
        let mut brancher = Brancher::new(9, 1).unwrap();
        brancher.remaining = 0;

        let mut decide = |result: &mut MilpSolution, nodes| {
            brancher
                .choose(
                    &p,
                    &parent,
                    &lp,
                    &ids,
                    Limits {
                        collect_history: false,
                        original: &p,
                        bound: f64::NEG_INFINITY,
                        start: Instant::now(),
                        objective_step: Some(1.),
                        settings: &settings,
                        nodes,
                        result,
                    },
                )
                .unwrap()
        };

        for _ in 0..REFRESH_INTERVAL {
            decide(&mut result, used + 10);
        }
        assert_eq!(result.nodes, used);
        result.incumbent = Some(point);

        for _ in 1..REFRESH_INTERVAL {
            decide(&mut result, used + 10);
        }
        assert_eq!(result.nodes, used);
        decide(&mut result, used + 2);
        assert_eq!(result.nodes, used + 1);
        decide(&mut result, used + 10);
        assert_eq!(result.nodes, used + 2);
        decide(&mut result, used + 10);
        assert_eq!(result.nodes, used + 2);
    }

    #[test]
    fn binary_triangles_close_in_one_root_reoptimization() {
        let p = triangles(1.);
        let ids = (0..9).collect::<Vec<_>>();
        let result = solve_milp(&p, &ids, Settings::default(), 2).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.incumbent.unwrap().objective, 6.);
    }

    #[test]
    fn bounded_triangles_close_before_the_first_probe() {
        let p = triangles(2.);
        let ids = (0..9).collect::<Vec<_>>();
        let solution = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(solution.status, MilpStatus::Optimal);
        assert_eq!((solution.nodes, solution.iterations), (0, 0));
        assert_eq!(solution.best_bound, Some(6.));
        assert_eq!(solution.incumbent.unwrap().objective, 6.);
    }

    #[test]
    fn probe_batches_respect_both_limits_and_match_the_integer_minimum() {
        // With no upper bounds, the same cover needs branching.
        let p = triangles(f64::INFINITY);
        let ids = (0..9).collect::<Vec<_>>();
        let solve = |threads, limit, nodes| {
            solve_milp(
                &p,
                &ids,
                Settings {
                    threads,
                    iteration_limit: limit,
                    ..Default::default()
                },
                nodes,
            )
            .unwrap()
        };
        let full = solve(1, 10000, 512);
        assert_eq!(full.status, MilpStatus::Optimal);
        assert_eq!(full.incumbent.as_ref().unwrap().objective, 6.);
        // Closing splits early saves seven probes. Check the same
        // work at every thread count below.
        assert_eq!(full.nodes, 20);
        // Integer solutions cost whole numbers, so eight nodes certify the
        // rounded LP value 5 but not the optimum 6.
        assert_eq!(solve(1, 10000, 8).best_bound, Some(5.));

        for threads in [1, if cfg!(feature = "threads") { 3 } else { 1 }] {
            for limit in [1, 10, 24, 150] {
                let stopped = solve(threads, limit, 8);
                assert!(stopped.nodes <= 8 && stopped.iterations <= limit);
                assert!(stopped.best_bound.is_none_or(|b| b <= 6.));
            }

            let again = solve(threads, 10000, 512);
            assert_eq!(
                (again.nodes, again.iterations),
                (full.nodes, full.iterations)
            );
            assert_eq!(again.incumbent.unwrap().objective, 6.);
        }
    }
}
