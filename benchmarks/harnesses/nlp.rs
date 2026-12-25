//! Smooth nonlinear models with known solutions or an independent replay.

#[cfg(feature = "trajectory-check")]
#[path = "nlp/funnel.rs"]
mod funnel;

use jkopt::{Bounds, Nlp, SqpSettings, solve_nlp};
use std::time::{Duration, Instant};

type Jacobian = Vec<(usize, usize, f64)>;

struct Valley;

impl Nlp for Valley {
    fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
        x.as_chunks::<2>()
            .0
            .iter()
            .map(|&[a, b]| (1. - a).powi(2) + 100. * (b - a * a).powi(2))
            .sum()
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], _: &mut Jacobian) {
        for (&[a, b], g) in x.as_chunks::<2>().0.iter().zip(grad.as_chunks_mut::<2>().0) {
            g[1] = 200. * (b - a * a);
            g[0] = 2. * (a - 1.) - 2. * a * g[1];
        }
    }
}

struct Circle(f64, f64);

impl Nlp for Circle {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        rows[0] = self.0 * (x[0] * x[0] + x[1] * x[1]);
        -x[0] + self.1 * (rows[0] - self.0)
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        grad.copy_from_slice(&[
            -1. + 2. * self.1 * self.0 * x[0],
            2. * self.1 * self.0 * x[1],
        ]);
        jac.extend([(0, 0, 2. * self.0 * x[0]), (0, 1, 2. * self.0 * x[1])]);
    }
}

// A chain of nonlinear equality constraints with a unique zero-cost solution.
struct Chain;

impl Nlp for Chain {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        for (r, pair) in rows.iter_mut().zip(x.windows(2)) {
            *r = pair[1] - pair[0].sin();
        }

        x.iter().map(|v| v * v).sum()
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        for (i, &v) in x.iter().enumerate() {
            grad[i] = 2. * v;

            if i + 1 < x.len() {
                jac.extend([(i, i, -v.cos()), (i, i + 1, 1.)]);
            }
        }
    }
}

// Minimize squared distance to (2, 0) on each unit disk. The
// nonnegative box is also active at the solution (1, 0).
struct Disks;

impl Nlp for Disks {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        let mut cost = 0.;

        for (r, &[a, b]) in rows.iter_mut().zip(x.as_chunks::<2>().0) {
            *r = a * a + b * b;
            cost += (a - 2.).powi(2) + b * b;
        }

        cost
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        for (i, &[a, b]) in x.as_chunks::<2>().0.iter().enumerate() {
            grad[2 * i] = 2. * (a - 2.);
            grad[2 * i + 1] = 2. * b;
            jac.extend([(i, 2 * i, 2. * a), (i, 2 * i + 1, 2. * b)]);
        }
    }
}

// One shared budget. Half the population hits its lower bound.
// The equality multiplier is 1 and the other half receives 2.
struct Budget;

impl Nlp for Budget {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        rows[0] = x.iter().sum();
        x.as_chunks::<2>()
            .0
            .iter()
            .map(|&[a, b]| 0.5 * ((a + 2.).powi(2) + (b - 1.).powi(2)))
            .sum()
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        for (i, g) in grad.iter_mut().enumerate() {
            *g = x[i] + if i % 2 == 0 { 2. } else { -1. };
            jac.push((0, i, 1.));
        }
    }
}

// Two offsets give distant row couplings. Since |sin(t)| <= |t|,
// any feasible x satisfies ||x||∞ <= 0.8 ||x||∞, hence x = 0.
struct Network;

impl Nlp for Network {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        for (i, row) in rows.iter_mut().enumerate() {
            *row = x[i] - 0.2 * x[(i + 1) % x.len()].sin() - 0.6 * x[(i + 71) % x.len()].sin();
        }

        0.5 * x.iter().map(|v| (v - 1.).powi(2)).sum::<f64>()
    }

    fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Jacobian) {
        for (i, g) in grad.iter_mut().enumerate() {
            let j = (i + 1) % x.len();
            let k = (i + 71) % x.len();
            *g = x[i] - 1.;
            jac.extend([
                (i, i, 1.),
                (i, j, -0.2 * x[j].cos()),
                (i, k, -0.6 * x[k].cos()),
            ]);
        }
    }
}

fn large(n: usize) {
    let start: Vec<_> = (0..n).map(|i| (i as f64).sin()).collect();
    run(
        "network",
        &Network,
        &start,
        Bounds::equal_to(vec![0.; n]).unwrap(),
        Bounds::free(n),
        &vec![0.; n],
    );
    run(
        "chain",
        &Chain,
        &vec![0.75; n],
        Bounds::equal_to(vec![0.; n - 1]).unwrap(),
        Bounds::free(n),
        &vec![0.; n],
    );
    run(
        "disks",
        &Disks,
        &[0.6, 0.8].repeat(n / 2),
        Bounds::new(vec![f64::NEG_INFINITY; n / 2], vec![1.; n / 2]).unwrap(),
        Bounds::nonnegative(n),
        &[1., 0.].repeat(n / 2),
    );
    run(
        "budget",
        &Budget,
        &vec![1.; n],
        Bounds::equal_to(vec![n as f64]).unwrap(),
        Bounds::nonnegative(n),
        &[0., 2.].repeat(n / 2),
    );
    run(
        "box",
        &Valley,
        &[-1.2, 1.].repeat(n / 2),
        Bounds::free(0),
        Bounds::new(vec![-2.; n], [0.8, 2.].repeat(n / 2)).unwrap(),
        &[0.8, 0.64].repeat(n / 2),
    );
}

fn settings(n: usize) -> SqpSettings {
    SqpSettings {
        tolerance: 1e-8,
        time_limit: Some(Duration::from_secs(if n == 1_000_000 { 15 } else { 2 })),
        ..SqpSettings::default()
    }
}

fn point_error(x: &[f64], target: &[f64]) -> f64 {
    x.iter()
        .zip(target)
        .map(|(a, b)| (a - b).abs())
        .fold(0., f64::max)
}

fn run(name: &str, problem: &dyn Nlp, x: &[f64], rows: Bounds, vars: Bounds, target: &[f64]) {
    let settings = settings(x.len());
    let start = Instant::now();
    let r = match solve_nlp(problem, x, &rows, &vars, settings) {
        Ok(r) => r,
        Err(e) => {
            println!(
                "{name}\t{}\t{e:?}\t0\t{}\t-\t-\t-\t-",
                x.len(),
                start.elapsed().as_secs_f64()
            );
            return;
        }
    };

    let seconds = start.elapsed().as_secs_f64();
    let error = point_error(&r.x, target);

    println!(
        "{name}\t{}\t{:?}\t{}\t{seconds}\t{}\t{}\t{}\t{error}",
        x.len(),
        r.status,
        r.iterations,
        r.objective,
        r.violation,
        r.kkt_residual
    );
}

fn main() {
    if std::env::args().any(|a| a == "--funnel") {
        #[cfg(feature = "trajectory-check")]
        return funnel::run();

        #[cfg(not(feature = "trajectory-check"))]
        {
            eprintln!("--funnel requires --features trajectory-check");
            std::process::exit(2);
        }
    }

    println!("problem\tn\tstatus\tsteps\tseconds\tobjective\tviolation\tkkt\tpoint_error");
    if std::env::args().any(|a| a == "--million") {
        large(1_000_000);
        return;
    }

    if std::env::args().any(|a| a == "--large") {
        for n in [256, 1024, 70_000] {
            large(n);
        }

        return;
    }

    small(run);
}

fn small(mut run: impl FnMut(&str, &dyn Nlp, &[f64], Bounds, Bounds, &[f64])) {
    for n in [2, 32, 256] {
        run(
            "valley",
            &Valley,
            &[-1.2, 1.].repeat(n / 2),
            Bounds::free(0),
            Bounds::free(n),
            &vec![1.; n],
        );
    }

    run(
        "box",
        &Valley,
        &[-1.2, 1.],
        Bounds::free(0),
        Bounds::new(vec![-2.; 2], vec![0.8, 2.]).unwrap(),
        &[0.8, 0.64],
    );

    for (name, scale) in [("circle", 1.), ("small-row", 1e-5), ("large-row", 1e5)] {
        run(
            name,
            &Circle(scale, 0.),
            &[0., 1.],
            Bounds::equal_to(vec![scale]).unwrap(),
            Bounds::free(2),
            &[1., 0.],
        );
    }

    run(
        "disk",
        &Circle(1., 0.),
        &[0., 0.5],
        Bounds::new(vec![f64::NEG_INFINITY], vec![1.]).unwrap(),
        Bounds::free(2),
        &[1., 0.],
    );
    run(
        "curved",
        &Circle(1., 100.),
        &[0.8, 0.6],
        Bounds::equal_to(vec![1.]).unwrap(),
        Bounds::free(2),
        &[1., 0.],
    );
    let varied: Vec<_> = (0..8).flat_map(|i| [-1.2 + i as f64 / 8., 1.]).collect();
    run(
        "varied",
        &Valley,
        &varied,
        Bounds::free(0),
        Bounds::free(16),
        &[1.; 16],
    );

    for n in [12, 48] {
        run(
            "chain",
            &Chain,
            &vec![0.75; n],
            Bounds::equal_to(vec![0.; n - 1]).unwrap(),
            Bounds::free(n),
            &vec![0.; n],
        );
    }
}
