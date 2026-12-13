//! Row scaling sweep. Pass an optional first seed and use the same example on both revisions.

use jkopt::{Bounds, Csr, MilpStatus, Problem, Settings, solve_milp};
use std::time::Duration;

const N: usize = 9;
const POWERS: [i32; 5] = [-60, -30, 0, 30, 60];

// Independent counter ranges of 128 SplitMix64 samples per problem.
fn sample(k: &mut u64, range: u64) -> i32 {
    *k += 1;
    let mut z = k.wrapping_mul(0x9e3779b97f4a7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    ((z ^ (z >> 31)) % range) as i32
}

fn product(row: &[i32; N], mask: usize) -> i32 {
    row.iter()
        .enumerate()
        .filter(|(j, _)| mask & (1 << j) != 0)
        .map(|(_, a)| a)
        .sum()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let first = std::env::args()
        .nth(1)
        .map(|s| s.parse::<u32>())
        .transpose()?
        .unwrap_or(0);
    let first = u64::from(first);
    let count = 10000;
    let mut wrong = [0; 5];
    let mut unresolved = [0; 5];
    let mut failed = 0;
    let settings = Settings {
        time_limit: Some(Duration::from_secs(1)),
        tolerance: 1e-8,
        ..Settings::default()
    };

    let columns = std::array::from_fn::<_, N, _>(|j| j);

    for seed in first..first + count {
        let mut k = seed * 128;
        let c = std::array::from_fn(|_| sample(&mut k, 27) - 10);
        let witness = sample(&mut k, 1 << N) as usize;
        let a = [(); 4].map(|_| std::array::from_fn(|_| sample(&mut k, 15) - 7));
        let rhs: [i32; 4] = std::array::from_fn(|i| {
            product(&a[i], witness) + if i == 0 { 0 } else { sample(&mut k, 4) }
        });

        let feasible =
            |mask| product(&a[0], mask) == rhs[0] && (1..4).all(|i| product(&a[i], mask) <= rhs[i]);

        let optimum = (0..1 << N)
            .filter(|&mask| feasible(mask))
            .map(|mask| product(&c, mask))
            .min()
            .unwrap();

        let mut pass = true;

        for (index, power) in POWERS.iter().enumerate() {
            let scale = 2f64.powi(*power);
            let entries = a.iter().enumerate().flat_map(|(i, row)| {
                row.iter()
                    .enumerate()
                    .map(move |(j, &v)| (i, j, scale * f64::from(v)))
            });

            let upper = rhs.map(|v| scale * f64::from(v));
            let mut lower = vec![f64::NEG_INFINITY; 4];
            lower[0] = upper[0];
            let p = Problem::minimize(
                c.map(f64::from).to_vec(),
                Csr::from_triplets(4, N, entries)?,
                Bounds::new(lower, upper.to_vec())?,
                Bounds::new(vec![0.; N], vec![1.; N])?,
            )?;
            let r = solve_milp(&p, &columns, settings.clone(), 2048)?;

            if r.status == MilpStatus::Optimal {
                let point = r.incumbent.unwrap();
                let mask = point
                    .x
                    .iter()
                    .enumerate()
                    .fold(0, |m, (j, &v)| m | ((v == 1.) as usize) << j);

                if point.x.iter().all(|&v| v == 0. || v == 1.)
                    && feasible(mask)
                    && product(&c, mask) == optimum
                    && point.objective == f64::from(optimum)
                {
                    continue;
                }

                wrong[index] += 1;
            } else if r.status == MilpStatus::Infeasible {
                wrong[index] += 1;
            } else {
                unresolved[index] += 1;
            }

            pass = false;

            eprintln!("{seed}\t{power}\t{:?}", r.status);
        }

        failed += u64::from(!pass);
    }

    println!("power\tmodels\twrong\tunresolved");
    for i in 0..5 {
        println!("{}\t{count}\t{}\t{}", POWERS[i], wrong[i], unresolved[i]);
    }

    eprintln!("failed models {failed}/{count}");
    Ok(())
}
