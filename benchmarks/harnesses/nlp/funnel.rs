//! Matched SQP solves. Model setup and validation are outside the timed interval.

use super::{Jacobian, point_error, settings, small};
use jkopt::SqpGlobalization::{Funnel, Merit};
use jkopt::trajectory::profile;
use jkopt::{Bounds, Nlp, SqpGlobalization, SqpSolution, SqpStatus, solve_nlp_with_globalization};
use std::num::NonZeroUsize;
use std::time::Instant;

enum Reference<'a> {
    Point(&'a [f64]),
    Pendulum,
}

struct Case<'a> {
    name: &'a str,
    problem: &'a dyn Nlp,
    start: &'a [f64],
    rows: Bounds,
    vars: Bounds,
    reference: Reference<'a>,
}

fn feasible(values: &[f64], bounds: &Bounds, tolerance: f64) -> bool {
    values.len() == bounds.len()
        && values.iter().enumerate().all(|(i, &v)| {
            v.is_finite() && (v - v.clamp(bounds.lower()[i], bounds.upper()[i])).abs() <= tolerance
        })
}

impl Case<'_> {
    fn validate(&self, result: &SqpSolution, tolerance: f64) -> (bool, f64) {
        let x = &result.x;

        if !feasible(x, &self.vars, tolerance) {
            return (false, f64::NAN);
        }

        let mut rows = vec![f64::NAN; self.rows.len()];
        let objective = self.problem.values(x, &mut rows);
        let valid = feasible(&rows, &self.rows, tolerance)
            && (result.objective - objective).abs() <= tolerance;

        match self.reference {
            Reference::Point(target) => {
                let error = point_error(x, target);
                (
                    valid && x.len() == target.len() && error <= tolerance,
                    error,
                )
            }
            Reference::Pendulum => {
                let (error, baseline) = replay(x);
                (valid && error < 1e-5 && objective < 0.9 * baseline, error)
            }
        }
    }

    fn solve(&self, trial: usize, order: usize, method: SqpGlobalization) {
        let n = self.start.len();
        let settings = settings(n);
        let tolerance = settings.tolerance;
        let iterations = settings.iteration_limit;
        let limit = settings
            .time_limit
            .expect("the NLP panel has a time budget");

        let start = Instant::now();
        let (result, stats) = profile::measure_auto(|| {
            solve_nlp_with_globalization(
                self.problem,
                self.start,
                &self.rows,
                &self.vars,
                settings,
                method,
            )
        });

        let elapsed = start.elapsed();
        let prefix = format!(
            "{method:?}\t{trial}\t{order}\t{}\t{n}\t{}\t{}\t{iterations}\t{tolerance:e}\t{}\t{}\t{}\t{}",
            self.name,
            self.rows.len(),
            limit.as_millis(),
            elapsed.as_secs_f64(),
            elapsed <= limit,
            stats.subproblems,
            stats.restorations
        );

        match result {
            Ok(r) => {
                let (verified, error) = self.validate(&r, tolerance);
                let accepted = verified
                    && elapsed <= limit
                    && r.status == SqpStatus::Converged
                    && r.violation <= tolerance
                    && r.kkt_residual <= tolerance;

                println!(
                    "{prefix}\t{:?}\t{accepted}\t{}\t{}\t{}\t{}\t{verified}\t{error}",
                    r.status, r.iterations, r.kkt_residual, r.violation, r.objective
                );
            }
            Err(error) => {
                println!("{prefix}\t{error:?}\tfalse\tNA\tNA\tNA\tNA\tfalse\tNA");
            }
        }
    }
}

// The same infeasible linearization can require moving against a steep objective.
enum Radius {
    Square,
    Clearance,
}

impl Nlp for Radius {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        rows[0] = x[0] * x[0];

        match self {
            Self::Square => rows[0],
            Self::Clearance => 100. * x[0],
        }
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        grad[0] = match self {
            Self::Square => 2. * x[0],
            Self::Clearance => 100.,
        };
        jac.push((0, 0, 2. * x[0]));
    }
}

// Match the six-stage NMPC problem and the independent torque replay in tests/nlp.rs.
const HORIZON: usize = 6;
const INITIAL: f64 = 0.6;
const DT: f64 = 0.25;

struct Pendulum;

impl Nlp for Pendulum {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        let (mut prev, mut angle) = (INITIAL, INITIAL);
        let mut cost = 0.;

        for (row, &[next, u]) in rows.iter_mut().zip(x.as_chunks::<2>().0) {
            *row = next - 2. * angle + prev + DT * DT * (angle.sin() - u);
            cost += next * next + 0.05 * u * u;
            (prev, angle) = (angle, next);
        }

        cost
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        for t in 0..HORIZON {
            let j = 2 * t;
            grad[j] = 2. * x[j];
            grad[j + 1] = 0.1 * x[j + 1];
            jac.extend([(t, j, 1.), (t, j + 1, -DT * DT)]);

            if t > 0 {
                jac.push((t, j - 2, -2. + DT * DT * x[j - 2].cos()));
            }
            if t > 1 {
                jac.push((t, j - 4, 1.));
            }
        }
    }
}

fn replay(x: &[f64]) -> (f64, f64) {
    let (mut angle, mut velocity) = (INITIAL, 0.);
    let (mut free, mut speed) = (INITIAL, 0.);
    let (mut error, mut baseline) = (0_f64, 0.);

    for &[next, torque] in x.as_chunks::<2>().0 {
        velocity += DT * (torque - angle.sin());
        angle += DT * velocity;
        error = error.max((angle - next).abs());
        speed -= DT * free.sin();
        free += DT * speed;
        baseline += free * free;
    }

    (error, baseline)
}

pub(super) fn run() {
    let trials = std::env::var_os("JKOPT_FUNNEL_TRIALS").map_or(1, |s| {
        s.to_str()
            .and_then(|v| v.parse::<NonZeroUsize>().ok())
            .expect("JKOPT_FUNNEL_TRIALS must be a positive integer")
            .get()
    });

    println!(
        "method\ttrial\torder\tproblem\tn\trows\tlimit_ms\titeration_limit\ttolerance\tseconds\twithin_budget\tqp_calls\trestorations\tstatus\taccepted\tsteps\tkkt\tviolation\tobjective\tverified\tvalidation_error"
    );

    for trial in 0..trials {
        let mut methods = if trial.is_multiple_of(2) {
            [Merit, Funnel]
        } else {
            [Funnel, Merit]
        };

        let mut pair = |case: Case<'_>| {
            for (order, method) in methods.into_iter().enumerate() {
                case.solve(trial, order, method);
            }
            methods.reverse();
        };

        small(|name, problem, start, rows, vars, point| {
            pair(Case {
                name,
                problem,
                start,
                rows,
                vars,
                reference: Reference::Point(point),
            });
        });

        // The two linearizations require x = 5.05 and x >= 2.125 outside the box.
        pair(Case {
            name: "impossible-start",
            problem: &Radius::Square,
            start: &[0.1],
            rows: Bounds::equal_to(vec![1.]).expect("finite radius"),
            vars: Bounds::new(vec![0.], vec![2.]).expect("consistent box"),
            reference: Reference::Point(&[1.]),
        });
        pair(Case {
            name: "clearance",
            problem: &Radius::Clearance,
            start: &[0.25],
            rows: Bounds::at_least(vec![1.]).expect("positive clearance"),
            vars: Bounds::new(vec![0.], vec![2.]).expect("consistent box"),
            reference: Reference::Point(&[1.]),
        });
        pair(Case {
            name: "pendulum",
            problem: &Pendulum,
            start: &[0.; 2 * HORIZON],
            rows: Bounds::equal_to(vec![0.; HORIZON]).expect("finite defects"),
            vars: Bounds::new([-3., -1.].repeat(HORIZON), [3., 1.].repeat(HORIZON))
                .expect("consistent angle and torque bounds"),
            reference: Reference::Pendulum,
        });
    }
}
