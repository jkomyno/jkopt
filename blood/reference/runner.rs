//! Numerical oracle for the Blood port. Link the unmodified v0.1.3 library.
use jkopt::{Csr, Settings, Solver};
use std::fmt::Write;
use std::time::Instant;

fn floats(out: &mut String, v: &[f64]) {
    for value in v {
        write!(out, " {}", value.to_bits()).unwrap();
    }
    out.push('\n');
}

fn matrix(out: &mut String, a: &Csr<f64>) {
    for value in a.row_ptr().iter().chain(a.col_idx()) {
        write!(out, " {value}").unwrap();
    }
    out.push('\n');
    floats(out, a.values());
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [path, method, repetitions, limits @ ..] = args.as_slice() else {
        return Err("expected FILE METHOD REPETITIONS LIMIT...".into());
    };
    let model = jkopt::parse_qps(&std::fs::read_to_string(path)?)?;
    let problem = &model.problem;
    let mut out = String::new();
    if method == "input" {
        floats(&mut out, &[problem.offset()]);
        floats(&mut out, problem.objective());
        for bounds in [problem.var_bounds(), problem.row_bounds()] {
            floats(&mut out, bounds.lower());
            floats(&mut out, bounds.upper());
        }
        matrix(&mut out, problem.constraints());
        if let Some(q) = problem.quadratic() {
            matrix(&mut out, q);
        }
        for j in &model.integer_columns {
            write!(&mut out, " {j}")?;
        }
        writeln!(&mut out)?;
        print!("{out}");
        return Ok(());
    }
    let count: usize = repetitions.parse()?;
    for limit in limits {
        let settings = Settings {
            tolerance: 1e-6,
            iteration_limit: limit.parse()?,
            ..Settings::default()
        };
        for trial in 0..count {
            let mut config = settings.clone();
            let progress = (method == "progress").then(jkopt::Control::new);
            config.control = progress.clone();
            let start = Instant::now();
            if method == "milp" || progress.is_some() {
                let r = model.solve_milp(config, 10_000)?;
                let ns = start.elapsed().as_nanos();
                writeln!(out, "{ns}")?;
                if trial + 1 == count {
                    writeln!(
                        out,
                        "{:?} {} 0 {:?} {}",
                        r.status, r.iterations, r.method, r.nodes
                    )?;
                    let (x, value, violation) = r
                        .incumbent
                        .as_ref()
                        .map_or((&[][..], f64::NAN, f64::NAN), |s| {
                            (s.x.as_slice(), s.objective, s.violation)
                        });
                    floats(
                        &mut out,
                        &[
                            value,
                            r.best_bound.unwrap_or(f64::NAN),
                            violation,
                            r.gap.unwrap_or(f64::NAN),
                            f64::from(r.first_incumbent_time.is_some()),
                        ],
                    );
                    floats(&mut out, x);
                    if let Some(control) = progress {
                        let p = control.progress();
                        floats(
                            &mut out,
                            &[
                                p.root_bound.unwrap_or(f64::NAN),
                                p.strengthened_bound.unwrap_or(f64::NAN),
                            ],
                        );
                        writeln!(out, " {} {}", p.tree_lps, p.mir_rounds)?;
                    } else {
                        out.push_str("\n\n");
                    }
                }
            } else {
                let mut solver = match method.as_str() {
                    "simplex" => Solver::new_simplex(problem, config)?,
                    "pdhg" => Solver::new(problem, config)?,
                    _ => return Err("unsupported method".into()),
                };
                let r = solver.solve();
                let basis = solver.basis().map(|(cols, rows)| {
                    cols.iter()
                        .chain(rows)
                        .map(|s| *s as u8)
                        .collect::<Vec<_>>()
                });
                drop(solver);
                let ns = start.elapsed().as_nanos();
                writeln!(out, "{ns}")?;
                if trial + 1 == count {
                    writeln!(
                        out,
                        "{:?} {} {} {method} 0",
                        r.status, r.iterations, r.restarts
                    )?;
                    floats(
                        &mut out,
                        &[
                            r.objective,
                            r.dual_objective,
                            r.residuals.primal,
                            r.residuals.dual,
                            r.residuals.gap,
                        ],
                    );
                    floats(&mut out, &r.x);
                    floats(&mut out, &r.y);
                    if let Some(sides) = basis {
                        for side in sides {
                            write!(out, " {side}")?;
                        }
                    }
                    out.push('\n');
                }
            }
        }
    }
    print!("{out}");
    Ok(())
}
