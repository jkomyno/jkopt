//! Small holdout panels with independent optima. Every attempted solve gets a row.
//! Run with --features direct to include the automatic QP path.

use jkopt::game::{Game, Scoring};
use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status, solve_milp};
use std::time::{Duration, Instant};

fn settings(tolerance: f64) -> Settings {
    Settings {
        tolerance,
        time_limit: Some(Duration::from_secs(1)),
        ..Settings::default()
    }
}

fn games() {
    println!("lanes\ttaggers\trunners\tpairs\tstatus\tlower\tupper\toracle\tmicroseconds");
    for lanes in 2u32..=5 {
        let tags: Vec<_> = (1..=lanes).map(|i| vec![0, i, i]).collect();
        let runs: Vec<_> = (1..=lanes).map(|i| vec![6, i, 7]).collect();

        for (n, m) in [(1, 3), (3, 1), (2, 3), (3, 3), (4, 4)] {
            let game = Game {
                taggers: &vec![tags.clone(); n],
                runners: &vec![runs.clone(); m],
                safe: &[7],
                scoring: Scoring::Distinct,
            };

            // Uniform subsets cover min(n, lanes) lanes. Uniform runner
            // marginals give a matching upper bound even with correlation.
            let oracle = (m * n.min(lanes as usize)) as f64 / f64::from(lanes);
            let pairs = lanes.pow((n + m) as u32);
            let start = Instant::now();
            let result = game.solve(settings(1e-8));
            let us = start.elapsed().as_micros();
            let (status, lo, hi) = match result {
                Ok(s) => {
                    let ok = (s.lower - oracle).abs() <= 1e-8 && (s.upper - oracle).abs() <= 1e-8;
                    (
                        if ok { "checked" } else { "wrong" }.to_owned(),
                        s.lower,
                        s.upper,
                    )
                }
                Err(e) => (e.to_string(), f64::NAN, f64::NAN),
            };

            println!("{lanes}\t{n}\t{m}\t{pairs}\t{status}\t{lo}\t{hi}\t{oracle}\t{us}");
        }
    }
}

struct Random(u64);

impl Random {
    fn draw(&mut self, n: u32) -> u32 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1);
        (self.0 >> 32) as u32 % n
    }
}

// Construct Ax=b and c=A'y-Qx at a known interior point. For the QP,
// Q = I + D'D with D the first difference. All data are dyadic.
fn planted(n: usize, seed: u64, qp: bool) -> (Problem, f64) {
    let mut random = Random(seed);
    let x: Vec<_> = (0..n)
        .map(|_| f64::from(random.draw(31)) / 16. - 1.)
        .collect();

    let mut entries = Vec::new();
    let mut rhs = Vec::new();

    let mut c = vec![0.; n];
    let mut optimum = 0.;
    let mut hessian = Vec::new();

    for i in 0..n - 1 {
        let scale = f64::from(random.draw(4) + 1);
        let price = f64::from(random.draw(17)) / 8. - 1.;
        entries.extend([(i, i, 1.), (i, i + 1, scale)]);
        let b = x[i] + scale * x[i + 1];
        rhs.push(b);
        c[i] += price;
        c[i + 1] += scale * price;
        optimum += b * price;
    }

    if qp {
        for i in 0..n {
            let mut diagonal = 1.;

            for j in [i.wrapping_sub(1), i + 1].into_iter().filter(|&j| j < n) {
                hessian.push((i, j, -1.));
                c[i] += x[j];
                diagonal += 1.;
            }
            hessian.push((i, i, diagonal));
            c[i] -= diagonal * x[i];
            optimum -= 0.5 * x[i] * x[i];

            if i > 0 {
                optimum -= 0.5 * (x[i] - x[i - 1]).powi(2);
            }
        }
    }

    let mut p = Problem::minimize(
        c,
        Csr::from_triplets(n - 1, n, entries).unwrap(),
        Bounds::equal_to(rhs).unwrap(),
        Bounds::new(vec![-2.; n], vec![2.; n]).unwrap(),
    )
    .unwrap();

    if qp {
        p.set_quadratic(Csr::from_triplets(n, n, hessian).unwrap())
            .unwrap();
    }
    (p, optimum)
}

fn continuous() {
    println!(
        "seed\tn\tmethod\ttolerance\tstatus\titerations\tsetup_us\ttotal_us\tprimal\tdual\tgap\tobjective\toracle\tchecked"
    );
    for seed in 24901..24905 {
        for n in [32, 128, 512] {
            for method in ["hsd", "lp", "pdhg", "qp"] {
                let qp = matches!(method, "pdhg" | "qp");
                let (p, oracle) = planted(n, seed, qp);

                for tol in [1e-4, 1e-6] {
                    let constructor = match method {
                        "hsd" => Solver::new_hsd,
                        "lp" => Solver::new_lp,
                        "qp" => Solver::new_qp,
                        _ => Solver::new,
                    };

                    let start = Instant::now();
                    let mut solver = constructor(&p, settings(tol)).unwrap();
                    let setup = start.elapsed().as_micros();
                    let s = solver.solve();
                    let us = start.elapsed().as_micros();
                    let r = s.residuals;
                    let checked = s.status == Status::Optimal
                        && r.primal <= tol
                        && r.dual <= tol
                        && r.gap <= tol
                        && (s.objective - oracle).abs() <= tol * oracle.abs().max(1.);

                    println!(
                        "{seed}\t{n}\t{method}\t{tol}\t{:?}\t{}\t{setup}\t{us}\t{}\t{}\t{}\t{}\t{oracle}\t{checked}",
                        s.status, s.iterations, r.primal, r.dual, r.gap, s.objective
                    );
                }
            }
        }
    }
}

// Choose jobs with two limited resources and continuous paid overtime.
// For fixed bits the cheapest overtime is exactly the positive excess.
fn mixed<const N: usize>(seeds: std::ops::Range<u64>, minimum: u32) {
    println!(
        "seed\tnode_limit\tstatus\tnodes\tfirst_us\tobjective\tbound\toracle\tchecked_point\tvalid_bound"
    );
    for seed in seeds {
        let mut r = Random(seed);
        let jobs: Vec<_> = (0..N)
            .map(|_| [1 + r.draw(25), 1 + r.draw(17), 3 + r.draw(32)])
            .collect();

        let mut entries = vec![(0, N, -1.), (1, N + 1, -1.)];
        let mut cost = Vec::new();

        for (i, &[a, b, p]) in jobs.iter().enumerate() {
            entries.extend([(0, i, f64::from(a)), (1, i, f64::from(b))]);
            cost.push(-f64::from(p));
        }

        let evaluate = |chosen: &dyn Fn(usize) -> bool| {
            let mut sums = [0i32; 3];

            for (j, values) in jobs.iter().enumerate() {
                if chosen(j) {
                    for (s, &v) in sums.iter_mut().zip(values) {
                        *s += v as i32;
                    }
                }
            }

            [(sums[0] - 91).max(0), (sums[1] - 65).max(0), sums[2]]
        };

        let oracle = f64::from(
            (0..1u32 << N)
                .filter(|bits| bits.count_ones() >= minimum)
                .map(|bits| {
                    let [a, b, p] = evaluate(&|i| bits & (1 << i) != 0);
                    2 * a + 3 * b - p
                })
                .min()
                .unwrap(),
        );
        cost.extend([2., 3.]);
        let mut upper = vec![1.; N];
        upper.extend([f64::INFINITY; 2]);
        let rows = if minimum == 0 {
            Bounds::at_most(vec![91., 65.]).unwrap()
        } else {
            entries.extend((0..N).map(|j| (2, j, 1.)));
            Bounds::new(
                vec![f64::NEG_INFINITY, f64::NEG_INFINITY, f64::from(minimum)],
                vec![91., 65., f64::INFINITY],
            )
            .unwrap()
        };

        let p = Problem::minimize(
            cost,
            Csr::from_triplets(rows.len(), N + 2, entries).unwrap(),
            rows,
            Bounds::new(vec![0.; N + 2], upper).unwrap(),
        )
        .unwrap();

        for limit in [1, 2500] {
            let s = solve_milp(&p, &(0..N).collect::<Vec<_>>(), settings(1e-8), limit).unwrap();
            let mut objective = f64::NAN;
            let checked = s.incumbent.is_some_and(|point| {
                let x = &point.x;
                let [a, b, profit] = evaluate(&|i| x[i] == 1.);
                objective = point.objective;
                x[..N].iter().all(|&v| v == 0. || v == 1.)
                    && x[..N].iter().sum::<f64>() >= f64::from(minimum)
                    && x[N] + 1e-8 >= f64::from(a)
                    && x[N + 1] + 1e-8 >= f64::from(b)
                    && (2. * x[N] + 3. * x[N + 1] - f64::from(profit) - objective).abs() <= 1e-8
                    && objective + 1e-8 >= oracle
            });

            let bound = s.best_bound.unwrap_or(f64::NAN);
            let first = s
                .first_incumbent_time
                .map_or_else(|| "NA".to_string(), |d| d.as_micros().to_string());

            println!(
                "{seed}\t{limit}\t{:?}\t{}\t{first}\t{objective}\t{bound}\t{oracle}\t{checked}\t{}",
                s.status,
                s.nodes,
                bound <= oracle + 1e-8
            );
        }
    }
}

fn main() {
    match std::env::args().skip(1).find(|a| a != "--bench").as_deref() {
        None | Some("games") => games(),
        Some("mixed") => mixed::<16>(24901..24917, 0),
        Some("mixed-required") => mixed::<20>(26101..26133, 10),
        Some("continuous") => continuous(),
        _ => panic!("choose games, mixed, mixed-required or continuous"),
    }
}
