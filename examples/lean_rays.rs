//! Export simplex and PDHG witnesses as binary64 words for `mise run check-lean`.

use jkopt::{
    Bounds, Certificate, Csr, Precision, Problem, SecondOrderCone, Settings, Solution, Solver,
    Status,
};

fn export(
    problem: &Problem,
    result: Solution,
    expected: Status,
    prefix: &str,
    data: impl Iterator<Item = f64>,
) -> Result<(), Box<dyn std::error::Error>> {
    if result.status != expected {
        return Err(format!("expected {prefix}{expected:?}, got {:?}", result.status).into());
    }

    let proof = result.certificate.ok_or("missing certificate")?;

    if !proof.verify(problem) {
        return Err("invalid numerical certificate".into());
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

    print!("{prefix}{expected:?}");

    for value in data.chain(words) {
        print!(" {:016x}", value.to_bits());
    }

    println!();
    Ok(())
}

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

        export(
            &p,
            Solver::new_simplex(&p, Settings::default())?.solve(),
            expected,
            "",
            c.into_iter().chain(row).chain([rhs]),
        )?;
    }

    let settings = Settings {
        precision: Precision::F64,
        tolerance: 1e-8,
        check_every: 1,
        iteration_limit: 8,
        ..Settings::default()
    };

    let qp = Problem::minimize(
        vec![-1., -1.],
        Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, -1.)])?,
        Bounds::equal_to(vec![0.])?,
        Bounds::free(2),
    )?
    .with_quadratic(Csr::from_triplets(
        2,
        2,
        [(0, 0, 1.), (0, 1, -1.), (1, 0, -1.), (1, 1, 1.)],
    )?)?;
    let hessian = qp.quadratic().ok_or("missing Hessian")?;

    export(
        &qp,
        Solver::new(&qp, settings.clone())?.solve(),
        Status::Unbounded,
        "Qp",
        qp.objective()
            .iter()
            .chain(qp.constraints().values())
            .chain(qp.row_bounds().upper())
            .chain(hessian.values())
            .copied(),
    )?;

    let socp = Problem::minimize(
        vec![0.],
        Csr::from_triplets(4, 1, [(1, 0, 1.), (3, 0, 1.)])?,
        Bounds::free(4),
        Bounds::free(1),
    )?
    .with_cones(vec![
        SecondOrderCone::new(0, vec![1., -2.])?,
        SecondOrderCone::new(2, vec![1., 2.])?,
    ])?;
    let blocks = socp.cones().iter().flat_map(|cone| {
        cone.rows()
            .zip(cone.offset())
            .flat_map(|(row, &offset)| [socp.constraints().row_dot(row, &[1.]), offset])
    });

    export(
        &socp,
        Solver::new(&socp, settings)?.solve(),
        Status::Infeasible,
        "Socp",
        blocks,
    )
}
