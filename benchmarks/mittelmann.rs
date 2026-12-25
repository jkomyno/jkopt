//! CPU workers for the LPopt basis test and two Mittelmann AMPL models.

#[path = "harnesses/point.rs"]
mod point;

use jkopt::{BasisStatus, Bounds, Nlp, Settings, Solver, SqpSettings, Status, solve_nlp};
use std::f64::consts::TAU;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::{Duration, Instant};

const N: usize = 400;

struct Electrons;

impl Nlp for Electrons {
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
        let mut energy = 0.;
        let (points, _) = x.as_chunks::<3>();

        for (i, p) in points.iter().enumerate() {
            rows[i] = p.iter().map(|x| x * x).sum();

            for q in &points[..i] {
                let d2: f64 = (0..3).map(|k| (p[k] - q[k]).powi(2)).sum();
                energy += 1. / d2.sqrt();
            }
        }

        energy
    }

    fn derivatives(&self, x: &[f64], gradient: &mut [f64], jac: &mut Vec<(usize, usize, f64)>) {
        let (points, _) = x.as_chunks::<3>();

        gradient.fill(0.);

        for (i, p) in points.iter().enumerate() {
            jac.extend(p.iter().enumerate().map(|(k, v)| (i, 3 * i + k, 2. * v)));

            for (j, q) in points[..i].iter().enumerate() {
                let d2: f64 = (0..3).map(|k| (p[k] - q[k]).powi(2)).sum();
                let scale = 1. / (d2 * d2.sqrt());

                for k in 0..3 {
                    let delta = (p[k] - q[k]) * scale;
                    gradient[3 * i + k] -= delta;
                    gradient[3 * j + k] += delta;
                }
            }
        }
    }
}

// With the zero boundary eliminated, each interior edge occurs in two
// triangles. The AMPL source uses different weights for the two triangles.
struct Bearing {
    horizontal: Vec<f64>,
    vertical: Vec<f64>,
    load: Vec<f64>,
}

impl Bearing {
    fn new() -> Self {
        let hx = TAU / (N + 1) as f64;
        let hy = 20. / (N + 1) as f64;
        let w = |i: usize| (1. + 0.1 * (i as f64 * hx).cos()).powi(3);
        Self {
            horizontal: (0..=N)
                .map(|i| (3. * w(i) + 4. * w(i + 1)) * hy / (6. * hx))
                .collect(),
            vertical: (1..=N)
                .map(|i| (3. * w(i) + 2. * (w(i - 1) + w(i + 1))) * hx / (6. * hy))
                .collect(),
            load: (1..=N)
                .map(|i| hx * hy * 0.1 * (i as f64 * hx).sin())
                .collect(),
        }
    }

    fn hessian_row(&self, x: &[f64], i: usize, j: usize) -> f64 {
        let k = i * N + j;
        let left = if i == 0 { 0. } else { x[k - N] };
        let right = if i + 1 == N { 0. } else { x[k + N] };
        let down = if j == 0 { 0. } else { x[k - 1] };
        let up = if j + 1 == N { 0. } else { x[k + 1] };
        self.horizontal[i] * (x[k] - left)
            + self.horizontal[i + 1] * (x[k] - right)
            + self.vertical[i] * (2. * x[k] - down - up)
    }
}

impl Nlp for Bearing {
    fn values(&self, x: &[f64], _: &mut [f64]) -> f64 {
        let mut cost = 0.;

        for i in 0..N {
            for j in 0..N {
                cost += x[i * N + j] * (0.5 * self.hessian_row(x, i, j) - self.load[i]);
            }
        }

        cost
    }

    fn derivatives(&self, x: &[f64], gradient: &mut [f64], _: &mut Vec<(usize, usize, f64)>) {
        for i in 0..N {
            for j in 0..N {
                gradient[i * N + j] = self.hessian_row(x, i, j) - self.load[i];
            }
        }
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [task, input, limit, tolerance, output] = args.as_slice() else {
        return Err("expected task, input, seconds, tolerance and point path".into());
    };

    let time_limit = Some(Duration::try_from_secs_f64(limit.parse()?)?);
    let tolerance = tolerance.parse()?;
    let output = Path::new(output);

    match task.as_str() {
        "lpopt" => {
            let model = jkopt::parse_qps(&std::fs::read_to_string(input)?)?;

            if !model.integer_columns.is_empty() {
                return Err("expected continuous LP".into());
            }

            let settings = Settings {
                time_limit,
                tolerance,
                ..Settings::default()
            };

            let start = Instant::now();
            let mut solver = Solver::new_simplex(&model.problem, settings)?;
            let r = solver.solve();
            let seconds = start.elapsed().as_secs_f64();
            println!(
                "{:?}\t{seconds}\t{}\t{}",
                r.status, r.iterations, r.objective
            );

            if r.status == Status::Optimal {
                let (columns, rows) = solver.basis().ok_or("missing simplex basis")?;
                let basis: Vec<_> = columns
                    .iter()
                    .chain(rows)
                    .map(|status| match status {
                        BasisStatus::Basic => b'B',
                        BasisStatus::Lower => b'L',
                        BasisStatus::Upper => b'U',
                        BasisStatus::Free => b'F',
                    })
                    .collect();
                std::fs::write(output.with_extension("basis"), basis)?;
                point::export_point(output, &model, &r, seconds)?;
            }
        }
        "bearing_400" | "elec_400" => {
            let bearing = Bearing::new();
            let model: &dyn Nlp;
            let initial: Vec<_>;
            let (rows, vars) = if task == "bearing_400" {
                model = &bearing;
                initial = (1..=N)
                    .flat_map(|i| {
                        std::iter::repeat_n((TAU * i as f64 / (N + 1) as f64).sin().max(0.), N)
                    })
                    .collect();
                (Bounds::free(0), Bounds::nonnegative(initial.len()))
            } else {
                model = &Electrons;
                let bytes = std::fs::read(input)?;

                if bytes.len() != 400 * 3 * 8 {
                    return Err("expected 400 starting points on the sphere".into());
                }

                initial = bytes
                    .as_chunks::<8>()
                    .0
                    .iter()
                    .map(|&v| f64::from_le_bytes(v))
                    .collect();

                (
                    Bounds::equal_to(vec![1.; 400])?,
                    Bounds::free(initial.len()),
                )
            };

            let settings = SqpSettings {
                time_limit,
                tolerance,
                iteration_limit: 10_000,
                ..SqpSettings::default()
            };

            let start = Instant::now();
            let r = solve_nlp(model, &initial, &rows, &vars, settings)?;
            let seconds = start.elapsed().as_secs_f64();
            println!(
                "{:?}\t{seconds}\t{}\t{}",
                r.status, r.iterations, r.objective
            );

            let mut out = BufWriter::new(std::fs::File::create_new(output)?);

            let mut gradient = vec![0.; initial.len()];
            model.derivatives(&r.x, &mut gradient, &mut Vec::new());

            for value in r.x.into_iter().chain(gradient) {
                out.write_all(&value.to_le_bytes())?;
            }

            out.flush()?;
        }
        _ => return Err("unknown Mittelmann task".into()),
    }

    Ok(())
}
