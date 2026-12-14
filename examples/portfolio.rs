//! Differentiate a mean-variance portfolio with respect to its inputs.
//!
//! Forward mode answers "what happens to every weight if this input moves?".
//! Reverse mode answers "which inputs drive this one number?".

use jkopt::{
    Bounds, Csr, Problem, ProblemTangent, Sensitivity, Settings, SolutionTangent, Solver, Status,
};

const ASSETS: [&str; 4] = ["bonds", "equity", "property", "gold"];

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let returns = [0.03, 0.08, 0.06, 0.02];
    let risk = [
        [0.0025, 0.0010, 0.0008, 0.0002],
        [0.0010, 0.0400, 0.0180, 0.0010],
        [0.0008, 0.0180, 0.0300, 0.0005],
        [0.0002, 0.0010, 0.0005, 0.0225],
    ];

    let n = ASSETS.len();
    let entries = |values: &[[f64; 4]; 4]| {
        let values = *values;
        (0..n).flat_map(move |i| (0..n).map(move |j| (i, j, values[i][j])))
    };

    // minimize variance / 2 − return / 4, fully invested, at most 60% each.
    let problem = Problem::minimize(
        returns.iter().map(|r| -0.25 * r).collect(),
        Csr::from_triplets(1, n, (0..n).map(|j| (0, j, 1.0)))?,
        Bounds::equal_to(vec![1.0])?,
        Bounds::new(vec![0.0; n], vec![0.6; n])?,
    )?
    .with_quadratic(Csr::from_triplets(n, n, entries(&risk))?)?;

    let solution = Solver::new_auto(&problem, Settings::default())?.solve();

    if solution.status != Status::Optimal {
        return Err(format!("stopped with {:?}", solution.status).into());
    }
    let mut sensitivity = Sensitivity::new(&problem, &solution)?;

    // Raise the expected equity return by one percentage point.
    let mut change = ProblemTangent::zeros(&problem);
    change.objective[1] = -0.25 * 0.01;
    let moved = sensitivity.jvp(&change)?;

    // Differentiate the equity weight with respect to everything.
    let mut equity = SolutionTangent::zeros(&problem);
    equity.x[1] = 1.0;
    let gradient = sensitivity.vjp(&equity)?;

    println!("asset     weight  equity return +1%  d equity / d own variance");

    for (j, asset) in ASSETS.iter().enumerate() {
        println!(
            "{asset:8} {:7.2}% {:+17.2}% {:26.3}",
            100.0 * solution.x[j].max(0.0),
            100.0 * moved.x[j],
            gradient.quadratic[j * n + j],
        );
    }

    // Both modes agree on the response of equity to its own return.
    let reverse = -0.25 * 0.01 * gradient.objective[1];
    assert!((moved.x[1] - reverse).abs() < 1e-12);
    Ok(())
}
