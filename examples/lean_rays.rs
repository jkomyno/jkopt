//! Export the numerical simplex witnesses for two one-sided LPs as binary64 words.
//! Both variables are nonnegative. Run through `mise run check-lean`.

use jkopt::{Bounds, Certificate, Csr, Problem, Settings, Solver, Status};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    for (c, row, rhs, expected) in [
        ([1., 1.], [1., 2.], -1., Status::Infeasible),
        ([-2., 1.], [1., -1.], -1., Status::Unbounded),
    ] {
        let p = Problem::minimize(
            c.to_vec(),
            Csr::from_triplets(1, 2, [(0, 0, row[0]), (0, 1, row[1])])?,
            Bounds::at_most(vec![rhs])?,
            Bounds::nonnegative(2),
        )?;

        let result = Solver::new_simplex(&p, Settings::default())?.solve();
        let proof = result.certificate.ok_or("missing simplex certificate")?;

        if result.status != expected || !proof.verify(&p) {
            return Err("unexpected status or invalid numerical certificate".into());
        }

        let words = match (result.status, proof) {
            (Status::Infeasible, Certificate::Infeasible { y }) => y,
            (
                Status::Unbounded,
                Certificate::Unbounded {
                    mut feasible,
                    direction,
                },
            ) => {
                feasible.extend(direction);
                feasible
            }
            _ => return Err("certificate does not match status".into()),
        };

        print!("{expected:?}");

        for value in c.into_iter().chain(row).chain([rhs]).chain(words) {
            print!(" {:016x}", value.to_bits());
        }

        println!();
    }
    Ok(())
}
