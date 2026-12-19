//! Time independent team quotas as continuous and binary programs.
//! Each team selects half its members. The costs permute 1 through the
//! team size, so the cheapest feasible set and its price are known.

use jkopt::{Bounds, Csr, MilpStatus, Problem, Settings, Solver, Status, solve_milp};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("method\tvariables\ttotal_us\titerations\tobjective");

    for (teams, size) in [(4, 32), (32, 64), (64, 128)] {
        let n = teams * size;
        let costs = (0..n).map(|j| ((j * 173 + 31) % size + 1) as f64).collect();
        let quota = size / 2;
        let optimum = (teams * quota * (quota + 1) / 2) as f64;
        let p = Problem::minimize(
            costs,
            Csr::from_triplets(teams, n, (0..n).map(|j| (j / size, j, 1.)))?,
            Bounds::equal_to(vec![quota as f64; teams])?,
            Bounds::new(vec![0.; n], vec![1.; n])?,
        )?;

        let ids = (0..n).collect::<Vec<_>>();

        for method in ["lp", "milp"] {
            let start = Instant::now();
            let (x, value, iterations) = if method == "lp" {
                let r = Solver::new_auto(&p, Settings::default())?.solve();
                assert_eq!(r.status, Status::Optimal);
                assert_eq!(r.dual_objective, optimum);
                (r.x, r.objective, r.iterations)
            } else {
                let r = solve_milp(&p, &ids, Settings::default(), 1000)?;
                assert_eq!(r.status, MilpStatus::Optimal);
                assert_eq!(r.best_bound, Some(optimum));
                let point = r.incumbent.expect("optimal binary selection");
                (point.x, point.objective, r.iterations)
            };

            let us = start.elapsed().as_secs_f64() * 1e6;
            assert_eq!(value, optimum);
            assert_eq!(x.len(), n);
            assert!(
                x.iter()
                    .zip(p.objective())
                    .all(|(&x, &c)| x == f64::from(c <= quota as f64))
            );
            println!("{method}\t{n}\t{us:.3}\t{iterations}\t{value}");
        }
    }

    Ok(())
}
