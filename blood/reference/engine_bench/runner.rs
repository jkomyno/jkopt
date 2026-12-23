//! Exercise the actual single-thread CPU implementations from jkopt 0.1.3.
//! The private modules expect these names at their parent and crate roots.
use jkopt::{Real, SettingsError};
use sparse::Csr;
use std::fmt::Write;
use std::time::Instant;

mod problem {
    pub use jkopt::{Bounds, SecondOrderCone};
}
mod scalar {
    pub use jkopt::Real;
}
#[path = "../../../src/sparse.rs"]
mod sparse;

// Scaling calls crate-private Csr::row_mut, so import sparse.rs and
// transfer the parsed data before constructing the engine.
fn local(a: &jkopt::Csr<f64>) -> Result<Csr<f64>, sparse::SparseError> {
    Csr::from_raw_parts(
        a.nrows(),
        a.ncols(),
        a.row_ptr().to_vec(),
        a.col_idx().to_vec(),
        a.values().to_vec(),
    )
}
#[path = "../../../src/pdlp/engine.rs"]
mod engine;
#[path = "../../../src/pdlp/scaling.rs"]
mod scaling;
#[path = "../../../src/pdlp/split.rs"]
mod split;

use engine::{Centered, CpuEngine, Engine, Movement, Steps, block_on};
use scaling::Scaling;
use split::{QuadraticWeight, SplitEngine};

fn floats(out: &mut String, v: &[f64]) {
    for x in v {
        assert!(x.is_finite(), "non-finite checkpoint");
        write!(out, " {}", x.to_bits()).unwrap();
    }
    out.push('\n');
}

fn input(out: &mut String, v: &[f64]) {
    for x in v {
        write!(out, " {}", x.to_bits()).unwrap();
    }
    out.push('\n');
}

fn matrix(out: &mut String, a: &Csr<f64>) {
    for x in a.row_ptr().iter().chain(a.col_idx()) {
        write!(out, " {x}").unwrap();
    }
    out.push('\n');
    input(out, a.values());
}

fn movement(out: &mut String, m: Movement) {
    floats(
        out,
        &[
            m.primal_sq,
            m.dual_sq,
            m.cross,
            m.auxiliary_sq,
            m.auxiliary_cross,
        ],
    );
}

fn candidate(out: &mut String, engine: &dyn Engine, x: &mut [f64], y: &mut [f64]) {
    engine.read_candidate(x, y);
    floats(out, x);
    floats(out, y);
    floats(out, &[engine.auxiliary_drift_sq()]);
}

// Same eligibility test as pdlp::diagonal_curvature.
fn diagonal(q: &Csr<f64>) -> Option<Vec<f64>> {
    (0..q.nrows())
        .map(|i| {
            let (cols, values) = q.row(i);
            cols.iter()
                .zip(values)
                .try_fold(0.0, |sum, (&col, &v)| {
                    (col as usize == i).then_some(sum + v)
                })
                .filter(|v| *v >= 0.0)
        })
        .collect()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [path, mode, count] = args.as_slice() else {
        return Err("expected FILE trace|time BATCHES".into());
    };
    let trace = match mode.as_str() {
        "trace" => true,
        "time" => false,
        _ => return Err("unknown mode".into()),
    };
    let count: usize = count.parse()?;
    if !(1..=4096).contains(&count) {
        return Err("invalid number of batches".into());
    }
    let model = jkopt::parse_qps(&std::fs::read_to_string(path)?)?;
    let p = &model.problem;
    if p.sense().sign() != 1.0 || !p.cones().is_empty() {
        return Err("expected minimization without cones".into());
    }
    let rows = p.row_bounds();
    let vars = p.var_bounds();
    let original = local(p.constraints())?;
    let hessian = p.quadratic().map(local).transpose()?;
    let (mut scale, a) = Scaling::new(&original, rows, p.objective(), &[]);
    if p.quadratic().is_none() {
        scale.scale_lp_costs(p.objective(), vars);
    }
    let q = hessian.as_ref().map(|q| scale.quadratic(q, 1.0));
    let curvature = q.as_ref().and_then(diagonal);
    let mut engine: Box<dyn Engine>;
    let steps;
    let kind;
    if let Some(q) = q.as_ref().filter(|_| curvature.is_none()) {
        kind = "split";
        let weight = QuadraticWeight::new(&a, q);
        let eta = weight.step();
        steps = Steps {
            primal: eta,
            dual: eta / weight.delta(),
            auxiliary: eta * weight.delta(),
        };
        engine = Box::new(SplitEngine::<f64>::new(&a, q));
    } else {
        let norm = if curvature.is_some() {
            scaling::power_iteration(&a, 200).unwrap_or_else(|| scaling::spectral_bound(&a))
        } else {
            scaling::scaled_norm(&a)
        };
        let eta = if norm > 0.0 { 0.998 / norm } else { 1.0 };
        steps = Steps {
            primal: eta,
            dual: eta,
            auxiliary: 0.0,
        };
        let cpu = CpuEngine::<f64>::new(&a, 1)?;
        engine = if let Some(d) = curvature {
            kind = "diagonal";
            Box::new(cpu.with_curvature(&d))
        } else {
            kind = "linear";
            Box::new(cpu)
        };
    }
    let mut x = vec![0.0; p.num_vars()];
    let mut y = vec![0.0; p.num_rows()];
    let mut out = String::new();
    let centered = Centered {
        objective: &scale.objective(p.objective().iter().copied()),
        row_lower: &scale.rows(rows.lower().iter().copied()),
        row_upper: &scale.rows(rows.upper().iter().copied()),
        var_lower: &scale.vars(vars.lower().iter().copied()),
        var_upper: &scale.vars(vars.upper().iter().copied()),
        dual_center: &y,
        cone_shift: &[],
    };
    if trace {
        input(&mut out, &[p.offset()]);
        input(&mut out, p.objective());
        for b in [vars, rows] {
            input(&mut out, b.lower());
            input(&mut out, b.upper());
        }
        matrix(&mut out, &original);
        if let Some(q) = &hessian {
            matrix(&mut out, q);
        }
        for j in &model.integer_columns {
            write!(out, " {j}")?;
        }
        out.push('\n');
        matrix(&mut out, &a);
        if let Some(q) = &q {
            matrix(&mut out, q);
        }
        for v in [
            centered.objective,
            centered.row_lower,
            centered.row_upper,
            centered.var_lower,
            centered.var_upper,
            centered.dual_center,
        ] {
            input(&mut out, v);
        }
    }
    writeln!(out, "{kind}")?;
    floats(&mut out, &[steps.primal, steps.dual, steps.auxiliary]);
    engine.recenter(&centered);
    let mut movements = Vec::with_capacity(count);
    // One executor for the entire loop, as in Solver::solve. Creating
    // a new block_on for every batch would allocate one waker per call.
    let elapsed = block_on(async {
        let warmup = engine
            .advance(steps, 64)
            .await
            .map_err(|_| "CPU engine failed")?;
        movement(&mut out, warmup);
        if trace {
            candidate(&mut out, engine.as_ref(), &mut x, &mut y);
        }
        let start = Instant::now();
        for _ in 0..count {
            let m = engine
                .advance(steps, 64)
                .await
                .map_err(|_| "CPU engine failed")?;
            movements.push(m);
            if trace {
                candidate(&mut out, engine.as_ref(), &mut x, &mut y);
            }
        }
        Ok::<_, &str>(start.elapsed().as_nanos())
    })?;
    for m in movements {
        movement(&mut out, m);
    }
    candidate(&mut out, engine.as_ref(), &mut x, &mut y);
    println!("{}\n{out}", if trace { 0 } else { elapsed });
    Ok(())
}
