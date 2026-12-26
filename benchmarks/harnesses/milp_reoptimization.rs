//! Sequential MILP solves. Raw TSV goes to stdout and batch means to stderr.
//! JKOPT_MILP_TRIALS repeats each series. JKOPT_MILP_TREE_NODES and
//! JKOPT_MILP_WALL_US set the branching and wall-clock budgets.
//! JKOPT_MILP_REPLAY names a TSV of per-step node limits for paired replay.

use jkopt::{
    Bounds, Csr, MilpError, MilpSolution, MilpStatus, MilpWarmState, Problem, Settings, solve_milp,
    solve_milp_with_hint,
};
use std::time::{Duration, Instant};

const N: usize = 16;
const ROWS: usize = 4;
const STEPS: usize = 50;
const BATCH: usize = 10;
const EXTRA_PROFIT: f64 = 2.;
const TOL: f64 = 1e-8;

fn weight(i: usize, j: usize) -> f64 {
    let k = i * N + j;
    (5 + (k * k + 17 * k) % 29) as f64
}

// For fixed binary choices the last variable earns positive profit and
// consumes one unit of each resource. Its largest feasible value is integral.
fn optimum(p: &Problem, activities: &[[f64; ROWS]]) -> f64 {
    let mut profits = vec![0.; activities.len()];
    let mut best: f64 = 0.;
    let upper = p.var_bounds().upper().get(N).copied().unwrap_or(0.);

    for (mask, used) in activities.iter().enumerate() {
        if mask != 0 {
            profits[mask] =
                profits[mask & (mask - 1)] + p.objective()[mask.trailing_zeros() as usize];
        }

        let slack = p
            .row_bounds()
            .upper()
            .iter()
            .zip(used)
            .map(|(rhs, load)| rhs - load)
            .fold(upper, f64::min);

        if slack >= 0. {
            best = best.max(profits[mask] + EXTRA_PROFIT * slack);
        }
    }

    best
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Family {
    Objective,
    Rhs,
    Bounds,
}

impl Family {
    const ALL: [Self; 3] = [Self::Objective, Self::Rhs, Self::Bounds];

    fn name(self) -> &'static str {
        match self {
            Self::Objective => "objective",
            Self::Rhs => "rhs",
            Self::Bounds => "bounds",
        }
    }
}

fn series(family: Family, activities: &[[f64; ROWS]]) -> Vec<(Problem, f64)> {
    let n = N + usize::from(family == Family::Bounds);
    let entries =
        (0..ROWS).flat_map(|i| (0..n).map(move |j| (i, j, if j == N { 1. } else { weight(i, j) })));
    let matrix = Csr::from_triplets(ROWS, n, entries).unwrap();
    let mut costs: Vec<_> = (0..N).map(|j| (10 + 13 * j % 29) as f64).collect();
    let mut rhs = activities.last().unwrap().map(|total| (total / 2.).floor());

    let mut upper = vec![1.; n];

    if family == Family::Bounds {
        costs.push(EXTRA_PROFIT);
        upper[N] = 51.;
    }

    (0..STEPS)
        .map(|step| {
            if step > 0 {
                match family {
                    Family::Objective => {
                        let j = 5 * step % N;
                        costs[j] = 10. + (costs[j] - 10. + 13.) % 29.;
                    }
                    Family::Rhs => {
                        let i = step % ROWS;
                        rhs[i] += if (step / ROWS + 3 * i) % 14 < 7 {
                            4.
                        } else {
                            -4.
                        };
                    }
                    Family::Bounds => upper[N] -= 1.,
                }
            }

            let p = Problem::maximize(
                costs.clone(),
                matrix.clone(),
                Bounds::at_most(rhs.to_vec()).unwrap(),
                Bounds::new(vec![0.; n], upper.clone()).unwrap(),
            )
            .unwrap();
            let exact = optimum(&p, activities);
            (p, exact)
        })
        .collect()
}

#[derive(Clone, Copy)]
struct Budget {
    name: &'static str,
    nodes: u64,
    time: Duration,
}

enum Mode {
    Cold,
    Hint(Option<Vec<f64>>),
    Pool(MilpWarmState),
    Warm(MilpWarmState),
}

#[derive(Default)]
struct Reuse {
    seed: Option<f64>,
    rejected: bool,
    columns: usize,
    similarity: Option<f64>,
    pool: usize,
}

impl Mode {
    fn pool_only() -> Self {
        let mut pool = MilpWarmState::new();
        pool.set_similarity_threshold(1.).unwrap();
        Self::Pool(pool)
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Cold => "cold",
            Self::Hint(_) => "hint",
            Self::Pool(_) => "pool",
            Self::Warm(_) => "warm",
        }
    }

    fn run(&mut self, p: &Problem, ids: &[usize], budget: Budget) -> (MilpSolution, f64, Reuse) {
        let mut reuse = Reuse::default();
        let settings = |time| Settings {
            tolerance: TOL,
            threads: 1,
            time_limit: Some(time),
            ..Settings::default()
        };

        let start = Instant::now();
        let result = match self {
            Self::Cold => solve_milp(p, ids, settings(budget.time), budget.nodes),
            Self::Hint(last) => {
                let hint = last.as_deref();

                let attempt =
                    solve_milp_with_hint(p, ids, settings(budget.time), budget.nodes, hint);
                match attempt {
                    Err(MilpError::InvalidHint) => {
                        reuse.rejected = true;
                        let left = budget.time.saturating_sub(start.elapsed());
                        solve_milp(p, ids, settings(left), budget.nodes)
                    }
                    other => other,
                }
            }
            Self::Pool(state) | Self::Warm(state) => {
                state.solve(p, ids, settings(budget.time), budget.nodes)
            }
        }
        .unwrap();

        match self {
            Self::Cold => {}
            Self::Hint(last) => {
                if !reuse.rejected {
                    reuse.seed = last.as_deref().map(|x| p.objective_value(x));
                }

                *last = result.incumbent.as_ref().map(|point| point.x.clone());
            }
            Self::Pool(state) | Self::Warm(state) => {
                reuse.seed = state.seed_objective();
                reuse.columns = state.reused_columns();
                reuse.similarity = state.similarity();
                reuse.pool = state.pool_len();
            }
        }

        (result, start.elapsed().as_secs_f64(), reuse)
    }
}

fn check(p: &Problem, exact: f64, result: &MilpSolution, budget: Budget, seed: Option<f64>) {
    assert!(result.nodes <= budget.nodes);

    if let Some(point) = &result.incumbent {
        let x = &point.x;
        assert_eq!(x.len(), p.num_vars());
        assert!(
            x.iter()
                .zip(p.var_bounds().upper())
                .all(|(&v, &upper)| v.fract() == 0. && v >= 0. && v <= upper)
        );
        assert!((0..ROWS).all(|i| p.constraints().row_dot(i, x) <= p.row_bounds().upper()[i]));
        assert_eq!(point.objective, p.objective_value(x));
        assert!(point.objective <= exact);
        assert!(seed.is_none_or(|value| point.objective >= value));
    } else {
        assert!(seed.is_none());
    }

    if let Some(bound) = result.best_bound {
        assert!(bound.is_finite() && bound >= exact - TOL);
    }

    if result.status == MilpStatus::Optimal {
        assert_eq!(result.incumbent.as_ref().unwrap().objective, exact);
        assert!((result.best_bound.unwrap() - exact).abs() <= TOL * exact);
    } else {
        assert_ne!(budget.name, "proof", "{result:?}");
        assert!(
            matches!(result.status, MilpStatus::NodeLimit | MilpStatus::TimeLimit),
            "{result:?}"
        );
    }
}

// MIPcc23 uses the larger magnitude in the denominator, even for an
// unfinished solve. A missing bound gets the worst gap.
fn relative_gap(primal: Option<f64>, dual: Option<f64>) -> f64 {
    match (primal, dual) {
        (Some(0.), Some(0.)) => 0.,
        (Some(p), Some(d)) if p.is_finite() && d.is_finite() && p.signum() == d.signum() => {
            (p - d).abs() / p.abs().max(d.abs())
        }
        _ => 1.,
    }
}

fn field(value: Option<f64>) -> String {
    value.map_or_else(String::new, |v| v.to_string())
}

#[derive(Default)]
struct Totals {
    count: usize,
    nodes: u64,
    elapsed: f64,
    solved: usize,
    proof: f64,
    reltime: f64,
    gap: f64,
    nofeas: usize,
    dual_error: f64,
    seeded: usize,
    reused: usize,
    rejected: usize,
}

impl Totals {
    fn report(&self, label: &str, mode: &str, from: usize, to: usize) {
        let n = self.count as f64;
        let score = (self.reltime + self.gap + self.nofeas as f64) / n;
        eprintln!(
            "{label}\t{mode}\t{from}\t{to}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{score}\t{}\t{}\t{}\t{}",
            self.nodes,
            self.elapsed,
            self.solved,
            self.proof,
            self.reltime / n,
            self.gap / n,
            self.nofeas as f64 / n,
            self.dual_error / n,
            self.seeded,
            self.reused,
            self.rejected,
        );
    }
}

fn trial(cases: &[(Problem, f64)], family: &str, budget: Budget, trial: usize) {
    let mut modes = [
        Mode::Cold,
        Mode::Hint(None),
        Mode::pool_only(),
        Mode::Warm(MilpWarmState::new()),
    ];

    let ids: Vec<_> = (0..cases[0].0.num_vars()).collect();

    let label = format!("{trial}\t{family}\t{}", budget.name);
    let mut batches: [Totals; 4] = std::array::from_fn(|_| Totals::default());
    let mut totals: [Totals; 4] = std::array::from_fn(|_| Totals::default());

    for (step, (p, exact)) in cases.iter().enumerate() {
        let exact = *exact;
        let episode = step + 1;

        for position in 0..modes.len() {
            let i = (step + trial - 1 + position) % modes.len();
            let mode = modes[i].name();
            let (result, seconds, reuse) = modes[i].run(p, &ids, budget);
            let solved = result.status == MilpStatus::Optimal;
            let objective = result.incumbent.as_ref().map(|point| point.objective);
            let nofeas = usize::from(objective.is_none());
            let bound = result.best_bound;
            let gap = relative_gap(objective, bound);
            let dual_error = relative_gap(Some(exact), bound);
            let ratio = seconds / budget.time.as_secs_f64();
            let reltime = if solved { ratio } else { ratio.max(1.) };
            let score = reltime + gap + nofeas as f64;

            check(p, exact, &result, budget, reuse.seed);

            let point = result.incumbent.as_ref();
            let mask = point.map(|z| (0..N).fold(0_u32, |bits, j| bits | ((z.x[j] as u32) << j)));
            let extra = point.and_then(|z| z.x.get(N).copied());
            println!(
                "{label}\t{}\t{}\t{mode}\t{}\t{}\t{:?}\t{}\t{}\t{seconds}\t{}\t{}\t{exact}\t{reltime}\t{gap}\t{nofeas}\t{score}\t{dual_error}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                episode,
                position + 1,
                budget.nodes,
                budget.time.as_micros(),
                result.status,
                result.nodes,
                result.iterations,
                field(objective),
                field(bound),
                field(solved.then_some(seconds)),
                field(reuse.seed),
                usize::from(reuse.rejected),
                reuse.pool,
                field(reuse.similarity),
                field(mask.map(f64::from)),
                field(extra),
                reuse.columns,
            );

            if mode == "pool" {
                assert_eq!(reuse.columns, 0);
            }

            for row in [&mut batches[i], &mut totals[i]] {
                row.count += 1;
                row.nodes += result.nodes;
                row.elapsed += seconds;
                row.solved += usize::from(solved);
                row.proof += if solved { seconds } else { 0. };
                row.reltime += reltime;
                row.gap += gap;
                row.nofeas += nofeas;
                row.dual_error += dual_error;
                row.seeded += usize::from(reuse.seed.is_some());
                row.reused += usize::from(reuse.columns > 0);
                row.rejected += usize::from(reuse.rejected);
            }
        }

        if episode.is_multiple_of(BATCH) {
            for (row, mode) in batches.iter_mut().zip(&modes) {
                row.report(&label, mode.name(), episode - BATCH + 1, episode);
                *row = Totals::default();
            }
        }
    }

    for (row, mode) in totals.iter().zip(&modes) {
        row.report(&label, mode.name(), 1, STEPS);
    }
}

fn replay(schedules: &str, activities: &[[f64; ROWS]]) {
    println!(
        "trial\tfamily\tschedule\tpool_error\twarm_error\tstronger\ttied\tweaker\tpool_proofs\twarm_proofs"
    );
    let mut count = 0;

    for family in Family::ALL {
        let cases = series(family, activities);
        let family = family.name();
        let ids = (0..cases[0].0.num_vars()).collect::<Vec<_>>();

        for line in schedules.lines().skip(1) {
            let fields: Vec<_> = line.split('\t').collect();
            assert_eq!(fields.len(), STEPS + 3);

            if fields[1] != family {
                continue;
            }

            count += 1;
            let mut modes = [Mode::pool_only(), Mode::Warm(MilpWarmState::new())];
            let mut error = [0.; 2];
            let mut proofs = [0; 2];
            let (mut stronger, mut weaker) = (0, 0);

            for ((p, exact), limit) in cases.iter().zip(&fields[3..]) {
                let budget = Budget {
                    name: "replay",
                    nodes: limit.parse().expect("expected an unsigned node count"),
                    time: Duration::from_secs(2),
                };

                let mut bounds = [None; 2];

                for (j, mode) in modes.iter_mut().enumerate() {
                    let (result, _, reuse) = mode.run(p, &ids, budget);
                    check(p, *exact, &result, budget, reuse.seed);
                    assert_ne!(result.status, MilpStatus::TimeLimit);
                    bounds[j] = result.best_bound;
                    proofs[j] += usize::from(result.status == MilpStatus::Optimal);
                    error[j] += relative_gap(Some(*exact), bounds[j]);
                }

                let [pool, warm] = bounds.map(|b| b.unwrap_or(f64::INFINITY));
                stronger += usize::from(warm + 1e-9 < pool);
                weaker += usize::from(pool + 1e-9 < warm);
            }

            let [pool, warm] = error.map(|v| v / STEPS as f64);
            let tied = STEPS - stronger - weaker;
            println!(
                "{}\t{family}\t{}\t{pool}\t{warm}\t{stronger}\t{tied}\t{weaker}\t{}\t{}",
                fields[0], fields[2], proofs[0], proofs[1]
            );
        }
    }
    assert_eq!(count + 1, schedules.lines().count(), "unknown drift family");
}

fn positive(name: &str, default: usize) -> usize {
    let value = std::env::var(name).map_or(default, |v| v.parse().unwrap());
    assert!(value > 0, "{name} must be positive");
    value
}

fn main() {
    let trials = positive("JKOPT_MILP_TRIALS", 1);
    let micros = positive("JKOPT_MILP_WALL_US", 500);
    let budgets = [
        Budget {
            name: "short",
            nodes: 8,
            time: Duration::from_secs(1),
        },
        Budget {
            name: "tree",
            nodes: positive("JKOPT_MILP_TREE_NODES", 64) as u64,
            time: Duration::from_secs(1),
        },
        Budget {
            name: "proof",
            nodes: 65_536,
            time: Duration::from_secs(1),
        },
        Budget {
            name: "wall",
            nodes: 65_536,
            time: Duration::from_micros(micros as u64),
        },
    ];

    let activities: Vec<_> = (0..1 << N)
        .map(|mask| {
            std::array::from_fn(|i| {
                (0..N)
                    .filter(|j| mask & (1 << j) != 0)
                    .map(|j| weight(i, j))
                    .sum()
            })
        })
        .collect();

    if let Some(path) = std::env::var_os("JKOPT_MILP_REPLAY") {
        replay(&std::fs::read_to_string(path).unwrap(), &activities);
        return;
    }

    println!(
        "trial\tfamily\tbudget\tstep\tposition\tmode\tnode_limit\ttime_limit_us\tstatus\tnodes\titerations\tseconds\tobjective\tbound\toptimum\treltime\tgap\tnofeas\tscore\tdual_error\tproof_s\tseed\trejected\tpool_len\tsimilarity\tmask\textra\treused_columns"
    );
    eprintln!(
        "trial\tfamily\tbudget\tmode\tfrom\tto\tnodes\tseconds\tsolved\tproof_s\treltime\tgap\tnofeas\tscore\tdual_error\tseeded\treused\trejected"
    );

    for family in Family::ALL {
        let cases = series(family, &activities);

        for budget in budgets {
            for number in 1..=trials {
                trial(&cases, family.name(), budget, number);
            }
        }
    }
}
