//! Time cold assignment solves from one square cost matrix per line.
use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
use std::io;
use std::time::Instant;

fn main() {
    for line in io::stdin().lines() {
        let c: Vec<f64> = line
            .unwrap()
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        let m = c.len();
        let n = m.isqrt();
        assert_eq!(n * n, m);
        let entries = (0..m).flat_map(|j| [(j / n, j, 1.), (n + j % n, j, 1.)]);
        let lp = Problem::minimize(
            c,
            Csr::from_triplets(2 * n, m, entries).unwrap(),
            Bounds::equal_to(vec![1.; 2 * n]).unwrap(),
            Bounds::new(vec![0.; m], vec![1.; m]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_auto(&lp, Settings::default()).unwrap();
        let start = Instant::now();
        let sol = solver.solve();
        let ns = start.elapsed().as_nanos();
        assert_eq!(sol.status, Status::Optimal);
        assert_eq!(sol.objective, sol.dual_objective);
        assert!(sol.x.iter().all(|&x| x == 0. || x == 1.));
        let mut total = 0.;
        for (j, &cost) in lp.objective().iter().enumerate() {
            let price = sol.y[j / n] + sol.y[n + j % n];
            if sol.x[j] == 1. {
                // At the unit upper bound the reduced cost may be negative.
                assert!(price >= cost);
                total += cost;
            } else {
                assert!(price <= cost);
            }
        }
        assert_eq!(total, sol.objective);
        for i in 0..n {
            assert_eq!(sol.x[i * n..(i + 1) * n].iter().sum::<f64>(), 1.);
            assert_eq!(sol.x[i..].iter().step_by(n).sum::<f64>(), 1.);
        }
        println!("{ns} {}", sol.objective);
    }
}
