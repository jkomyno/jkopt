//! Emit the original affine cone and each CPU answer as binary64 words.
//! Run through `mise run check-lean` to certify the exported points.

use jkopt::{Bounds, Csr, Precision, Problem, SecondOrderCone, Settings, Solver, Status};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Minimize t subject to (t + 2, 3, 4) in the Lorentz cone.
    let problem = Problem::minimize(
        vec![1.],
        Csr::from_triplets(3, 1, [(0, 0, 1.)])?,
        Bounds::free(3),
        Bounds::free(1),
    )?
    .with_cones(vec![SecondOrderCone::new(0, vec![2., 3., 4.])?])?;

    let block = &problem.cones()[0];

    for precision in [Precision::F32, Precision::F64] {
        let settings = Settings {
            precision,
            tolerance: 1e-11,
            iteration_limit: 100_000,
            ..Settings::default()
        };
        let answer = Solver::new(&problem, settings)?.solve();

        if answer.status != Status::Optimal {
            return Err(format!("uncertified cone solve: {:?}", answer.status).into());
        }

        print!("{precision}");

        for value in [
            problem.objective()[0],
            problem.offset(),
            answer.x[0],
            answer.objective,
        ] {
            print!(" {:016x}", value.to_bits());
        }

        for (row, offset) in block.rows().zip(block.offset()) {
            let coefficient = problem.constraints().row_dot(row, &[1.]);
            print!(" {:016x} {:016x}", coefficient.to_bits(), offset.to_bits());
        }

        println!();
    }
    Ok(())
}
