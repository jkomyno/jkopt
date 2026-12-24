//! Smooth nonlinear models with analytically known solutions.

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

fn run(name: &str, problem: &dyn Nlp, x: &[f64], rows: Bounds, vars: Bounds, target: &[f64]) {
    let settings = SqpSettings {
        tolerance: 1e-8,
        time_limit: Some(Duration::from_secs(2)),
        ..SqpSettings::default()
    };

    let start = Instant::now();
    let r = solve_nlp(problem, x, &rows, &vars, settings).unwrap();
    let seconds = start.elapsed().as_secs_f64();
    let error =
        r.x.iter()
            .zip(target)
            .map(|(a, b)| (a - b).abs())
            .fold(0., f64::max);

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
    println!("problem\tn\tstatus\tsteps\tseconds\tobjective\tviolation\tkkt\tpoint_error");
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
