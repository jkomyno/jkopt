//! Stress cross-variable curvature and the conditioning of dense rows.

use jkopt::{Bounds, Nlp, SqpSettings, solve_nlp};
use std::time::{Duration, Instant};

type Entries = Vec<(usize, usize, f64)>;

fn target(n: usize) -> Vec<f64> {
    (0..n).map(|i| 0.25 * (i as f64 * 1.713).sin()).collect()
}

fn run(name: &str, model: &impl Nlp, solution: &[f64], rows: Bounds, vars: Bounds) {
    let n = solution.len();
    let start: Vec<_> = (0..n)
        .map(|i| 0.5 * (i as f64 * 2.35 + 0.4).cos())
        .collect();
    let tight = std::env::args().any(|arg| arg == "--tight");
    let settings = SqpSettings {
        tolerance: if tight { 1e-9 } else { 1e-8 },
        step_tolerance: if tight { 1e-12 } else { 1e-10 },
        time_limit: Some(Duration::from_secs(3)),
        ..Default::default()
    };

    let t = Instant::now();
    let r = solve_nlp(model, &start, &rows, &vars, settings).unwrap();
    let seconds = t.elapsed().as_secs_f64();
    assert_eq!(r.x.len(), n);
    assert!(r.x.iter().all(|v| v.is_finite()));
    let err =
        r.x.iter()
            .zip(solution)
            .map(|(x, t)| (x - t).abs())
            .fold(0., f64::max);

    println!(
        "{name}\t{n}\t{}\t{:?}\t{}\t{seconds}\t{}\t{}\t{}\t{err}",
        rows.len(),
        r.status,
        r.iterations,
        r.objective,
        r.violation,
        r.kkt_residual
    );
}

// Orthogonal Walsh-Hadamard mixing evaluates a dense quadratic and
// quartic in O(n log n) without exposing the rotation to the solver.
fn rotate(x: &mut [f64]) {
    let mut k = 1;

    while k < x.len() {
        for pair in x.chunks_exact_mut(2 * k) {
            let (u, v) = pair.split_at_mut(k);

            for (a, b) in u.iter_mut().zip(v) {
                (*a, *b) = (*a + *b, *a - *b);
            }
        }
        k *= 2;
    }
    let scale = (x.len() as f64).sqrt().recip();

    for v in x {
        *v *= scale;
    }
}

struct Rotated {
    center: Vec<f64>,
    weights: Vec<f64>,
}

impl Nlp for Rotated {
    fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
        let mut z: Vec<_> = x.iter().zip(&self.center).map(|(x, c)| x - c).collect();
        rotate(&mut z);
        z.iter()
            .zip(&self.weights)
            .map(|(t, w)| w * t * t * (0.5 + 0.125 * t * t))
            .sum()
    }

    fn derivatives(&self, x: &[f64], g: &mut [f64], _: &mut Entries) {
        for ((v, x), c) in g.iter_mut().zip(x).zip(&self.center) {
            *v = x - c;
        }
        rotate(g);

        for (t, w) in g.iter_mut().zip(&self.weights) {
            *t *= w * (1. + 0.5 * *t * *t);
        }
        rotate(g);
    }
}

// A linear tilt pushes selected coordinates against a lower bound.
// The remaining coordinates are coupled through the entire rotation.
struct Tilted(Rotated);

impl Nlp for Tilted {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        self.0.values(x, rows)
            + x.iter()
                .zip(&self.0.center)
                .step_by(7)
                .map(|(x, c)| x - c)
                .sum::<f64>()
    }

    fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Entries) {
        self.0.derivatives(x, g, j);

        for v in g.iter_mut().step_by(7) {
            *v += 1.;
        }
    }
}

struct Network {
    center: Vec<f64>,
    edges: Vec<(usize, usize, f64)>,
}

impl Nlp for Network {
    fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
        let u = |i: usize| x[i] - self.center[i];
        (0..x.len()).map(|i| 0.5 * u(i).powi(2)).sum::<f64>()
            + self
                .edges
                .iter()
                .map(|&(i, j, w)| {
                    let d = u(i) - u(j);
                    w * d * d * (0.5 + 0.125 * d * d)
                })
                .sum::<f64>()
    }

    fn derivatives(&self, x: &[f64], g: &mut [f64], _: &mut Entries) {
        let u = |i: usize| x[i] - self.center[i];

        for (i, v) in g.iter_mut().enumerate() {
            *v = u(i);
        }
        for &(i, j, w) in &self.edges {
            let d = u(i) - u(j);
            let change = w * d * (1. + 0.5 * d * d);
            g[i] += change;
            g[j] -= change;
        }
    }
}

// All rows act on nonlinear coordinates. Adding a multiple of an
// equality to the objective gives nonzero prices at the known solution.
struct Dense {
    center: Vec<f64>,
    rows: Vec<Vec<f64>>,
    cost: Vec<f64>,
    weights: Vec<f64>,
}

impl Nlp for Dense {
    fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
        let mut z = Vec::with_capacity(x.len());
        let mut f = 0.;

        for (i, v) in x.iter().enumerate() {
            let d = v - self.center[i];
            let t = d + 0.25 * d.powi(3);
            z.push(t);
            f += 0.5 * self.weights[i] * d * d + self.cost[i] * t;
        }

        for (v, a) in r.iter_mut().zip(&self.rows) {
            *v = a.iter().zip(&z).map(|(a, t)| a * t).sum();
        }

        f
    }

    fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Entries) {
        let mut slopes = Vec::with_capacity(x.len());

        for (i, v) in x.iter().enumerate() {
            let d = v - self.center[i];
            let s = 1. + 0.75 * d * d;
            slopes.push(s);
            g[i] = self.weights[i] * d + self.cost[i] * s;
        }
        j.reserve(x.len() * self.rows.len());

        for (i, a) in self.rows.iter().enumerate() {
            j.extend(a.iter().enumerate().map(|(k, v)| (i, k, v * slopes[k])));
        }
    }
}

fn dense(n: usize, m: usize, name: &str) {
    let mixed = matches!(name, "mixed" | "faces");
    let center = target(n);
    let mut rows = Vec::new();

    let mut cost = vec![0.; n];

    let mut lower = vec![0.; m];

    let mut upper = vec![0.; m];

    for i in 0..m {
        let price = if mixed && i % 4 == 0 {
            0.
        } else if i % 2 == 0 {
            0.25
        } else {
            -0.5
        };

        if mixed && price == 0. {
            lower[i] = -1.;
            upper[i] = 1.;
        } else if name == "inequalities" || (mixed && i % 4 != 3) {
            if price > 0. {
                upper[i] = f64::INFINITY;
            } else {
                lower[i] = f64::NEG_INFINITY;
            }
        }

        let mut a = vec![0.; n];

        if name == "square" || name == "near-rows" {
            if i % 2 == 1 {
                a[i - 1] = 1.;
                a[i] = 1e-5;
            } else {
                a[i] = 1.;
            }
        } else {
            a[i] = 1.;
        }
        rotate(&mut a);

        let s = 2f64.powi((i * 7 % 17) as i32 - 8);

        for (j, v) in a.iter_mut().enumerate() {
            *v *= 1. + 0.125 * (j as f64 * 0.973).cos();
            cost[j] += price * *v;
            *v *= s;
        }
        rows.push(a);
    }

    let weights = (0..n)
        .map(|i| {
            if name == "stiff" || mixed {
                1. + (i * 137 % 1009) as f64
            } else {
                1.
            }
        })
        .collect();

    let vars = if name == "faces" {
        let mut lower = vec![-1.; n];

        let mut upper = vec![1.; n];

        for i in (0..n).step_by(7) {
            if i % 2 == 0 {
                lower[i] = center[i];
                cost[i] += 1.;
            } else {
                upper[i] = center[i];
                cost[i] -= 1.;
            }
        }
        Bounds::new(lower, upper).unwrap()
    } else {
        Bounds::free(n)
    };

    let p = Dense {
        center,
        rows,
        cost,
        weights,
    };
    run(
        name,
        &p,
        &p.center,
        Bounds::new(lower, upper).unwrap(),
        vars,
    );
}

// A shift leaves the minimizer and derivatives unchanged, even if
// the represented objective rounds to a constant on the search path.
struct Quadratic {
    scale: f64,
    offset: f64,
    target: Vec<f64>,
}

impl Nlp for Quadratic {
    fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
        self.offset
            + x.iter()
                .zip(&self.target)
                .map(|(x, t)| 0.5 * self.scale * (x - t).powi(2))
                .sum::<f64>()
    }

    fn derivatives(&self, x: &[f64], g: &mut [f64], _: &mut Entries) {
        for ((x, t), v) in x.iter().zip(&self.target).zip(g) {
            *v = self.scale * (x - t);
        }
    }
}

// Add the sum of the equality residuals to the cost, so the exact
// solution has unit row prices. Neighboring triples share one variable.
struct Blocks {
    overlap: bool,
    offset: f64,
}

impl Blocks {
    fn weight(&self, i: usize) -> f64 {
        if self.overlap {
            1. + (i * 101 % 4093) as f64
        } else {
            1. + (i * 137 % 1009) as f64
        }
    }
}

impl Nlp for Blocks {
    fn values(&self, x: &[f64], r: &mut [f64]) -> f64 {
        for (i, t) in r.iter_mut().enumerate() {
            *t = x[2 * i] + x[2 * i + 1];

            if self.overlap {
                *t += 0.5 * x[2 * i + 2];
            }
        }

        let cost = x
            .iter()
            .enumerate()
            .map(|(i, &t)| {
                let quartic = if self.overlap { 0.125 * t * t } else { 0. };
                self.weight(i) * t * t * (0.5 + quartic)
            })
            .sum::<f64>();
        cost + r.iter().sum::<f64>() + self.offset
    }

    fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Entries) {
        for (i, &v) in x.iter().enumerate() {
            let quartic = if self.overlap { 0.5 * v * v } else { 0. };
            g[i] = self.weight(i) * v * (1. + quartic);
        }
        for i in 0..x.len() / 2 {
            g[2 * i] += 1.;
            g[2 * i + 1] += 1.;
            j.extend([(i, 2 * i, 1.), (i, 2 * i + 1, 1.)]);

            if self.overlap {
                g[2 * i + 2] += 0.5;
                j.push((i, 2 * i + 2, 0.5));
            }
        }
    }
}

fn stress() {
    for n in [256, 8192] {
        for (name, offset, scale, fixed) in [
            ("shift", 1e20, 3., false),
            ("steep", 0., 1e20, false),
            ("fixed", 0., 3., true),
        ] {
            let mut target = vec![0.; n];

            let mut lo = vec![f64::NEG_INFINITY; n];

            let mut hi = vec![f64::INFINITY; n];

            if fixed {
                target[0] = 1e13;
                lo[0] = target[0];
                hi[0] = target[0];
            }
            let p = Quadratic {
                offset,
                scale,
                target,
            };
            run(
                name,
                &p,
                &p.target,
                Bounds::free(0),
                Bounds::new(lo, hi).unwrap(),
            );
        }

        run(
            "blocks",
            &Blocks {
                overlap: false,
                offset: 0.,
            },
            &vec![0.; n],
            Bounds::equal_to(vec![0.; n / 2]).unwrap(),
            Bounds::free(n),
        );
    }

    for m in [96, 128] {
        for name in ["stiff", "mixed", "faces"] {
            dense(512, m, name);
        }
    }

    for n in [513, 8193, 32769] {
        for (name, offset) in [("overlap", 0.), ("overlap-12", 1e12), ("overlap-20", 1e20)] {
            run(
                name,
                &Blocks {
                    overlap: true,
                    offset,
                },
                &vec![0.; n],
                Bounds::equal_to(vec![0.; n / 2]).unwrap(),
                Bounds::free(n),
            );
        }
    }
}

fn main() {
    println!("problem\tn\tm\tstatus\tsteps\tseconds\tobjective\tviolation\tkkt\tpoint_error");
    if std::env::args().any(|arg| arg == "--stress") {
        return stress();
    }

    for n in [256, 512, 1024] {
        dense(n, n, "square");
        dense(n, n / 4, "near-rows");
    }

    for n in [512, 4096] {
        dense(n, 16, "stiff");
        dense(n, 16, "inequalities");
        dense(n, 16, "mixed");
        dense(n, 16, "faces");
    }

    let mut state = 12345_u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize
    };

    for n in [512, 4096, 32768] {
        let p = Rotated {
            center: target(n),
            weights: (0..n).map(|_| 2f64.powi((next() % 19) as i32)).collect(),
        };
        run("rotated", &p, &p.center, Bounds::free(0), Bounds::free(n));
        run(
            "box",
            &p,
            &p.center,
            Bounds::free(0),
            Bounds::new(vec![-0.6; n], vec![0.6; n]).unwrap(),
        );

        if n <= 4096 {
            let mut lower = vec![-0.6; n];

            for i in (0..n).step_by(7) {
                lower[i] = p.center[i];
            }

            let tilted = Tilted(p);
            run(
                "tilted",
                &tilted,
                &tilted.0.center,
                Bounds::free(0),
                Bounds::new(lower, vec![0.6; n]).unwrap(),
            );
        }

        let graph = Network {
            center: target(n),
            edges: (0..n * 3)
                .map(|i| (i % n, next() % n, 2f64.powi((next() % 13) as i32)))
                .collect(),
        };
        run(
            "network",
            &graph,
            &graph.center,
            Bounds::free(0),
            Bounds::free(n),
        );
    }
}
