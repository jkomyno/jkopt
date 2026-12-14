//! Check derivatives of solutions against finite differences and duality.
#![cfg(feature = "direct")]

use jkopt::{
    Bounds, Csr, Problem, ProblemTangent, SecondOrderCone, Sense, Sensitivity, SensitivityError,
    Settings, Solution, SolutionTangent, Solver, Status,
};

struct Random(u64);

impl Random {
    /// Uniform in −1..1.
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    }

    fn fill(&mut self, values: &mut [f64]) {
        values.iter_mut().for_each(|v| *v = self.next());
    }
}

/// A feasible problem with one equality, ranged rows and boxes. Without a
/// Hessian the boxes keep it bounded.
fn random(seed: u64, quadratic: bool, sense: Sense) -> Problem {
    let mut rng = Random(0x1234_5678_9abc_def1 ^ (seed << 20));
    let (rows, cols) = (4, 7);
    let mut entries = vec![];

    for i in 0..rows {
        for j in 0..cols {
            if i == 0 || rng.next() > -0.4 {
                entries.push((i, j, rng.next()));
            }
        }
    }
    let a = Csr::from_triplets(rows, cols, entries).unwrap();
    let inside: Vec<_> = (0..cols).map(|_| 0.5 * rng.next()).collect();

    let mut middle = vec![0.; rows];
    a.mul_vec(&inside, &mut middle);
    let lower = (0..rows)
        .map(|i| middle[i] - if i == 0 { 0. } else { 0.2 })
        .collect();

    let upper = (0..rows)
        .map(|i| middle[i] + if i == 0 { 0. } else { 0.3 })
        .collect();
    let rows = Bounds::new(lower, upper).unwrap();
    let vars = Bounds::new(vec![-1.; cols], vec![1.; cols]).unwrap();
    let cost = (0..cols).map(|_| rng.next()).collect();
    let problem = match sense {
        Sense::Minimize => Problem::minimize(cost, a, rows, vars),
        Sense::Maximize => Problem::maximize(cost, a, rows, vars),
    }
    .unwrap();

    if !quadratic {
        return problem;
    }

    let factor: Vec<f64> = (0..cols * cols).map(|_| rng.next()).collect();
    let mut hessian = vec![];

    for i in 0..cols {
        for j in 0..cols {
            let gram: f64 = (0..cols)
                .map(|k| factor[k * cols + i.min(j)] * factor[k * cols + i.max(j)])
                .sum();
            let value = gram + if i == j { 0.3 } else { 0. };
            hessian.push((i, j, sense.sign() * value));
        }
    }

    problem
        .with_quadratic(Csr::from_triplets(cols, cols, hessian).unwrap())
        .unwrap()
}

fn solve(problem: &Problem) -> Solution {
    let settings = Settings {
        tolerance: 1e-11,
        ..Settings::default()
    };
    let solution = if problem.quadratic().is_some() {
        Solver::new_direct(problem, settings).unwrap().solve()
    } else {
        Solver::new_simplex(problem, settings).unwrap().solve()
    };
    assert_eq!(solution.status, Status::Optimal);
    solution
}

/// Every vector in a fixed order, to treat the data as one flat vector.
fn parts(t: &mut ProblemTangent) -> [&mut Vec<f64>; 7] {
    [
        &mut t.objective,
        &mut t.row_lower,
        &mut t.row_upper,
        &mut t.var_lower,
        &mut t.var_upper,
        &mut t.constraints,
        &mut t.quadratic,
    ]
}

fn moved(problem: &Problem, change: &ProblemTangent, step: f64) -> Problem {
    let add =
        |v: &[f64], d: &[f64]| -> Vec<_> { v.iter().zip(d).map(|(v, d)| v + step * d).collect() };

    let matrix = |m: &Csr<f64>, d: &[f64]| {
        let values = add(m.values(), d);
        Csr::from_raw_parts(
            m.nrows(),
            m.ncols(),
            m.row_ptr().to_vec(),
            m.col_idx().to_vec(),
            values,
        )
        .unwrap()
    };

    let bounds = |b: &Bounds, lower: &[f64], upper: &[f64]| {
        Bounds::new(add(b.lower(), lower), add(b.upper(), upper)).unwrap()
    };

    let build = match problem.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let result = build(
        add(problem.objective(), &change.objective),
        matrix(problem.constraints(), &change.constraints),
        bounds(problem.row_bounds(), &change.row_lower, &change.row_upper),
        bounds(problem.var_bounds(), &change.var_lower, &change.var_upper),
    )
    .unwrap();

    match problem.quadratic() {
        Some(q) => result.with_quadratic(matrix(q, &change.quadratic)).unwrap(),
        None => result,
    }
}

/// A random change that keeps equalities and the symmetry of the Hessian.
fn change(problem: &Problem, rng: &mut Random) -> ProblemTangent {
    let mut change = ProblemTangent::zeros(problem);
    parts(&mut change).into_iter().for_each(|v| rng.fill(v));
    change.row_upper[0] = change.row_lower[0];

    if problem.quadratic().is_some() {
        let n = problem.num_vars();

        for i in 0..n {
            for j in 0..i {
                change.quadratic[i * n + j] = change.quadratic[j * n + i];
            }
        }
    }
    change
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

#[test]
fn both_modes_match_finite_differences() {
    let mut rng = Random(99);
    let mut tested = 0;

    for seed in 0..40 {
        let sense = if seed % 2 == 0 {
            Sense::Minimize
        } else {
            Sense::Maximize
        };

        let problem = random(seed, seed % 4 < 2, sense);
        let solution = solve(&problem);
        let mut sensitivity = Sensitivity::new(&problem, &solution).unwrap();
        let mut change = change(&problem, &mut rng);
        let tangent = sensitivity.jvp(&change).unwrap();

        let step = 1e-6;
        let plus = solve(&moved(&problem, &change, step));
        let minus = solve(&moved(&problem, &change, -step));
        let slope = |a: f64, b: f64| (a - b) / (2. * step);
        let close = |found: f64, expected: f64| {
            assert!(
                (found - expected).abs() <= 1e-3 * (1. + expected.abs()),
                "seed {seed}: {found} instead of {expected}"
            );
        };

        for j in 0..problem.num_vars() {
            close(tangent.x[j], slope(plus.x[j], minus.x[j]));
        }

        for i in 0..problem.num_rows() {
            close(tangent.y[i], slope(plus.y[i], minus.y[i]));
        }

        close(tangent.objective, slope(plus.objective, minus.objective));

        // Reverse mode is the transpose of forward mode.
        let mut upstream = SolutionTangent::zeros(&problem);
        rng.fill(&mut upstream.x);
        rng.fill(&mut upstream.y);
        upstream.objective = rng.next();
        let mut gradient = sensitivity.vjp(&upstream).unwrap();
        let forward = dot(&upstream.x, &tangent.x)
            + dot(&upstream.y, &tangent.y)
            + upstream.objective * tangent.objective;

        let reverse: f64 = parts(&mut gradient)
            .into_iter()
            .zip(parts(&mut change))
            .map(|(g, c)| dot(g, c))
            .sum();
        assert!(
            (forward - reverse).abs() <= 1e-9 * (1. + forward.abs()),
            "seed {seed}: {forward} and {reverse}"
        );
        tested += 1;
    }
    assert_eq!(tested, 40);
}

#[test]
fn a_loose_first_order_solution_gives_accurate_derivatives() {
    let problem = random(0, true, Sense::Minimize);
    let exact = solve(&problem);
    let settings = Settings {
        tolerance: 1e-5,
        ..Settings::default()
    };
    let loose = Solver::new(&problem, settings).unwrap().solve();
    assert_eq!(loose.status, Status::Optimal);
    let change = change(&problem, &mut Random(5));
    let a = Sensitivity::new(&problem, &exact)
        .unwrap()
        .jvp(&change)
        .unwrap();

    let b = Sensitivity::new(&problem, &loose)
        .unwrap()
        .jvp(&change)
        .unwrap();

    for (a, b) in a.x.iter().zip(&b.x) {
        assert!((a - b).abs() < 1e-9);
    }
}

#[test]
fn tiny_and_huge_upstreams_scale_the_gradient() {
    let problem = random(1, true, Sense::Maximize);
    let solution = solve(&problem);
    let mut sensitivity = Sensitivity::new(&problem, &solution).unwrap();
    let mut upstream = SolutionTangent::zeros(&problem);
    upstream.x[2] = 1.;
    let unit = sensitivity.vjp(&upstream).unwrap();

    for scale in [1e-30, 1e30] {
        upstream.x[2] = scale;
        let scaled = sensitivity.vjp(&upstream).unwrap();

        for (a, b) in unit.objective.iter().zip(&scaled.objective) {
            assert!((a - b / scale).abs() < 1e-12);
        }
    }
}

/// minimize cᵀx  subject to  x₀ + x₁ = total,  0 ≤ x ≤ 1
fn split(cost: Vec<f64>, total: f64, rows: usize) -> Problem {
    let entries = (0..rows).flat_map(|i| [(i, 0, 1.), (i, 1, 1.)]);
    Problem::minimize(
        cost,
        Csr::from_triplets(rows, 2, entries).unwrap(),
        Bounds::equal_to(vec![total; rows]).unwrap(),
        Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
    )
    .unwrap()
}

#[test]
fn problems_without_a_derivative_are_rejected() {
    let error = |p: &Problem| Sensitivity::new(p, &solve(p)).unwrap_err();

    // Equal costs: every split is optimal.
    assert!(matches!(
        error(&split(vec![1., 1.], 0.5, 1)),
        SensitivityError::NotUnique | SensitivityError::DegenerateVariable(_)
    ));
    // A repeated equality: the multipliers are not unique.
    assert_eq!(
        error(&split(vec![1., 2.], 0.5, 2)),
        SensitivityError::NotUnique
    );
    // The total empties or fills a variable exactly, where the response to
    // the total changes.
    assert!(matches!(
        error(&split(vec![1., 2.], 1., 1)),
        SensitivityError::NotUnique | SensitivityError::DegenerateVariable(_)
    ));

    // The unconstrained minimizer lies exactly on its bound.
    let touching = Problem::minimize(
        vec![0.],
        Csr::from_triplets(0, 1, []).unwrap(),
        Bounds::free(0),
        Bounds::nonnegative(1),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap())
    .unwrap();
    assert_eq!(error(&touching), SensitivityError::DegenerateVariable(0));
}

#[test]
fn invalid_inputs_are_rejected() {
    let problem = split(vec![1., 2.], 0.5, 1);
    let mut solution = solve(&problem);
    let mut sensitivity = Sensitivity::new(&problem, &solution).unwrap();
    let mut change = ProblemTangent::zeros(&problem);
    change.constraints.pop();
    assert_eq!(
        sensitivity.jvp(&change).unwrap_err(),
        SensitivityError::DimensionMismatch {
            what: "constraint entries",
            expected: 2,
            found: 1
        }
    );
    let mut upstream = SolutionTangent::zeros(&problem);
    upstream.x[0] = f64::NAN;
    assert_eq!(
        sensitivity.vjp(&upstream).unwrap_err(),
        SensitivityError::Numerical
    );

    solution.status = Status::IterationLimit;
    assert_eq!(
        Sensitivity::new(&problem, &solution).unwrap_err(),
        SensitivityError::NotOptimal
    );
    solution.status = Status::Optimal;
    let cone = Problem::minimize(
        vec![1., 0.],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap(),
        Bounds::free(2),
        Bounds::free(2),
    )
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, vec![0.; 2]).unwrap()])
    .unwrap();
    assert_eq!(
        Sensitivity::new(&cone, &solution).unwrap_err(),
        SensitivityError::Cones
    );
}
