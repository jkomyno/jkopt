//! Known solutions with widely varying curvature, units or nearly dependent rows.

use jkopt::{Bounds, Csr, Nlp, Problem, Settings, Solver, SqpSettings, solve_nlp};
use std::time::{Duration, Instant};

const LIMIT: Duration = Duration::from_secs(2);
const TOL: f64 = 1e-8;

fn error(x: &[f64], target: &[f64]) -> f64 {
    assert_eq!(x.len(), target.len());
    if x.iter().any(|v| !v.is_finite()) {
        return f64::INFINITY;
    }

    x.iter()
        .zip(target)
        .map(|(x, t)| (x - t).abs())
        .fold(0., f64::max)
}

fn scale(i: usize) -> f64 {
    2f64.powi((i * 17 % 31) as i32 - 15)
}

struct Valley {
    weights: Vec<f64>,
    paired: bool,
    coupling: f64,
    quartic: f64,
}

impl Nlp for Valley {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        for (i, r) in rows.iter_mut().enumerate() {
            *r = scale(i) * (x[2 * i] + x[2 * i + 1]);
        }

        x.iter()
            .zip(&self.weights)
            .map(|(x, w)| w * x * x * (0.5 + self.quartic * x * x))
            .sum::<f64>()
            + 0.5 * self.coupling * x.windows(2).map(|w| (w[0] - w[1]).powi(2)).sum::<f64>()
    }

    fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Vec<(usize, usize, f64)>) {
        for (i, v) in g.iter_mut().enumerate() {
            *v = self.weights[i] * x[i] * (1. + 4. * self.quartic * x[i] * x[i]);

            for k in [i.wrapping_sub(1), i + 1] {
                if k < x.len() {
                    *v += self.coupling * (x[i] - x[k]);
                }
            }
            if self.paired && i % 2 == 0 {
                j.extend([(i / 2, i, scale(i / 2)), (i / 2, i + 1, scale(i / 2))]);
            }
        }
    }
}

// Permute the rows so adjacent variables can couple distant constraints.
// The difference of each pair fixes the odd variable at zero.
struct Near(f64);

impl Nlp for Near {
    fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
        let m = x.len() / 2;

        for (i, p) in x.as_chunks::<2>().0.iter().enumerate() {
            let a = p[0] + p[0].powi(3);
            r[i] = scale(i) * (a + p[1]);
            r[i + m] = scale(i + m) * (a + (1. + self.0) * p[1]);
        }

        x.iter().map(|v| 0.5 * (v - 1.).powi(2)).sum()
    }

    fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Vec<(usize, usize, f64)>) {
        let m = x.len() / 2;

        for (i, v) in g.iter_mut().enumerate() {
            *v = x[i] - 1.;
        }

        for (i, p) in x.as_chunks::<2>().0.iter().enumerate() {
            for (r, b) in [(i, 1.), (i + m, 1. + self.0)] {
                j.extend([
                    (r, 2 * i, scale(r) * (1. + 3. * p[0] * p[0])),
                    (r, 2 * i + 1, scale(r) * b),
                ]);
            }
        }
    }
}

fn nonlinear(n: usize) {
    let start: Vec<_> = (0..n)
        .map(|i| if i % 2 == 0 { 0.75 } else { -0.75 })
        .collect();

    let target = vec![0.; n];

    for (name, m, quartic, exp) in [
        ("spectrum", 0, 0., 26),
        ("quartic", 0, 0.25, 20),
        ("box", 0, 0.25, 20),
        ("paired", n / 2, 0.25, 20),
        ("coupled", 0, 0.25, 20),
        ("near", n, 0., 16),
        ("dependent", n, 0., 24),
        ("uneven", n / 2, 0.25, 20),
    ] {
        let varied: Vec<_> = (0..n).map(|i| (i as f64 * 1.713 + 0.314).sin()).collect();
        let initial = if matches!(name, "coupled" | "dependent" | "uneven") {
            &varied
        } else {
            &start
        };

        let valley = Valley {
            coupling: if name == "coupled" { 0.25 } else { 0. },
            paired: m > 0,
            weights: (0..n)
                .map(|i| {
                    2f64.powi(
                        (((if name == "uneven" { i } else { i / 2 }) * 13) % (exp + 1)) as i32,
                    )
                })
                .collect(),
            quartic,
        };

        let near = Near(2f64.powi(-(exp as i32)));
        let problem: &dyn Nlp = if m == n { &near } else { &valley };
        let rows = Bounds::equal_to(vec![0.; m]).unwrap();
        let bounds = if name == "box" {
            Bounds::new(vec![-1.; n], vec![1.; n]).unwrap()
        } else {
            Bounds::free(n)
        };

        let settings = SqpSettings {
            tolerance: TOL,
            time_limit: Some(LIMIT),
            ..Default::default()
        };

        let t = Instant::now();
        let r = solve_nlp(problem, initial, &rows, &bounds, settings).unwrap();
        let seconds = t.elapsed().as_secs_f64();
        let err = error(&r.x, &target);
        println!(
            "{name}\t{n}\t{:?}\t{}\t{seconds}\t{}\t{}\t{}\t{err}",
            r.status, r.iterations, r.objective, r.violation, r.kkt_residual
        );
    }
}

fn linear(n: usize) {
    for name in [
        "poisson-lp",
        "lower-lp",
        "poisson-qp",
        "linked-qp",
        "shuffled-lp",
        "shuffled-qp",
    ] {
        let shuffled = name.starts_with("shuffled");
        let target: Vec<_> = (0..n)
            .map(|i| {
                if shuffled {
                    1. + (i as f64).sin()
                } else {
                    1. + (i % 7) as f64 / 8.
                }
            })
            .collect();

        let qp = name.ends_with("qp");
        let m = match name {
            "poisson-qp" => 0,
            "linked-qp" => n / 2,
            _ => n,
        };

        let mut triplets = Vec::new();

        for i in 0..m {
            let s = scale(i);

            if shuffled {
                // The sizes are powers of two. This odd multiplier permutes
                // the rows of a nonsingular upper triangular matrix.
                let j = (89 * i) % n;
                triplets.push((i, j, 2.3 * s));

                for k in 1..=1 + i % 3 {
                    if j + k < n {
                        triplets.push((i, j + k, -s / (k as f64 + 0.7)));
                    }
                }
            } else if qp {
                triplets.extend([(i, 2 * i, s), (i, 2 * i + 1, s)]);
            } else {
                triplets.push((i, i, 2. * s));

                if i > 0 {
                    triplets.push((i, i - 1, -s));
                }
                if i + 1 < n {
                    triplets.push((i, i + 1, -s));
                }
            }
        }
        let a = Csr::from_triplets(m, n, triplets).unwrap();

        let mut rhs = vec![0.; m];
        a.mul_vec(&target, &mut rhs);
        let mut c = vec![0.; n];
        let y: Vec<_> = (0..m).map(|i| (1. + (i % 3) as f64) / scale(i)).collect();
        a.transpose().mul_vec(&y, &mut c);

        let mut h = Vec::new();

        if qp {
            for (i, v) in c.iter_mut().enumerate() {
                let w = if m == 0 {
                    1.
                } else {
                    2f64.powi((i * 13 % 21) as i32)
                };
                h.push((i, i, 2. * w));
                *v -= 2. * w * target[i];

                for j in [i.wrapping_sub(1), i + 1] {
                    if j < n {
                        h.push((i, j, -1.));
                        *v += target[j];
                    }
                }
            }
        }

        let bounds = if name == "lower-lp" {
            Bounds::at_least(rhs).unwrap()
        } else {
            Bounds::equal_to(rhs).unwrap()
        };

        let mut p = Problem::minimize(c, a, bounds, Bounds::free(n)).unwrap();

        if qp {
            p = p
                .with_quadratic(Csr::from_triplets(n, n, h).unwrap())
                .unwrap();
        }

        let settings = Settings {
            tolerance: TOL,
            time_limit: Some(LIMIT),
            ..Default::default()
        };

        let t = Instant::now();
        let mut solver = if qp {
            Solver::new_qp(&p, settings)
        } else {
            Solver::new_lp(&p, settings)
        }
        .unwrap();
        let r = solver.solve();
        let seconds = t.elapsed().as_secs_f64();
        let err = error(&r.x, &target);
        let res = r.residuals;
        let worst = res.primal.max(res.dual).max(res.gap);
        println!(
            "{name}\t{n}\t{:?}\t{}\t{seconds}\t{}\t{}\t{worst}\t{err}",
            r.status, r.iterations, r.objective, res.primal
        );
    }
}

fn main() {
    println!("problem\tn\tstatus\tsteps\tseconds\tobjective\tprimal\tkkt\tpoint_error");
    for n in [1_024, 32_768, 131_072] {
        nonlinear(n);
        linear(n);
    }
}
