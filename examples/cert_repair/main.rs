//! CPU-only LP experiment. Run without features. Each arm gets the same
//! deadline from parsing an in-memory MPS through exact replay and fallback.

mod denominator;
mod dual;
mod exact;
mod fold;
mod fractions;
mod local;
mod moves;
mod prices;

use jkopt::{Problem, Settings, Solver};
use std::time::{Duration, Instant};

const GRID: i128 = 30;
const DENOMINATORS: [i128; 14] = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 30, 48, 60];
const WALL: Duration = Duration::from_secs(1);

#[derive(Debug, Clone)]
struct Row {
    terms: Vec<(usize, i128)>,
    lo: Option<i128>,
    hi: Option<i128>,
}

fn integer(v: f64) -> Option<i128> {
    (v.abs() < 1e9 && v.fract() == 0.).then_some(v as i128)
}

fn settings(deadline: Instant) -> Settings {
    Settings {
        tolerance: 1e-8,
        time_limit: Some(deadline.saturating_duration_since(Instant::now())),
        ..Default::default()
    }
}

fn round(values: &[f64], d: i128) -> Option<Vec<i128>> {
    values
        .iter()
        .map(|&v| {
            let t = v * d as f64;
            (v.abs() < 1e10 && t.abs() < 2f64.powi(52)).then_some(t.round() as i128)
        })
        .collect()
}

// Reconstruct a solver result without performing any repair. Approximate
// agreement only generates a candidate for the integer replay.
fn reconstruct(values: &[f64], deadline: Instant) -> Option<(Vec<i128>, i128)> {
    let mut d = 1;

    for &v in values {
        if v.abs() >= 1e10 || !v.is_finite() {
            return None;
        }

        let close = |q: i128| {
            let a = v * q as f64;
            (a - a.round()).abs() < 1e-8
        };

        if !close(d) {
            d = (d..=1_000_000).step_by(d as usize).find(|&q| close(q))?;

            if Instant::now() >= deadline {
                return None;
            }
        }
    }
    Some((round(values, d)?, d))
}

#[derive(Default)]
struct Log {
    setup: Duration,
    replay: Duration,
    fallback: Duration,
    attempts: usize,
    rejected: usize,
    searches: usize,
    iterations: u64,
    fallback_status: String,
    initial_status: String,
}

struct Proof {
    via: &'static str,
    objective: i128,
    dx: i128,
    dy: i128,
    edits: Option<(usize, usize, usize)>,
}

impl Log {
    fn verify(&mut self, p: &Problem, x: &[i128], dx: i128, y: &[i128], dy: i128) -> Option<i128> {
        let now = Instant::now();
        let value = exact::replay(p, x, dx, y, dy);
        self.replay += now.elapsed();
        value
    }

    fn direct(
        &mut self,
        p: &Problem,
        x: &[f64],
        y: &[f64],
        via: &'static str,
        deadline: Instant,
    ) -> Option<Proof> {
        let (x, dx) = reconstruct(x, deadline)?;
        let (y, dy) = reconstruct(y, deadline)?;
        let objective = self.verify(p, &x, dx, &y, dy)?;
        Some(Proof {
            via,
            objective,
            dx,
            dy,
            edits: None,
        })
    }

    fn repair(
        &mut self,
        p: &Problem,
        x: &[f64],
        y: &[f64],
        priority: bool,
        deadline: Instant,
    ) -> Option<Proof> {
        let guess = round(x, GRID)?;
        let mut projected = y.to_vec();
        fold::project(p, &mut projected);

        for dy in DENOMINATORS {
            let raw = round(y, dy)?;
            let projected_price = round(&projected, dy);

            for mode in 0..3 {
                if Instant::now() >= deadline {
                    return None;
                }

                let adjusted;
                let price = if mode == 2 {
                    let Some(v) = projected_price.as_ref() else {
                        continue;
                    };

                    if v == &raw {
                        continue;
                    }
                    v
                } else if mode == 1 {
                    let Some(v) = prices::correct(p, &raw, dy, x, deadline) else {
                        continue;
                    };

                    if v == raw {
                        continue;
                    }
                    adjusted = v;
                    &adjusted
                } else {
                    &raw
                };

                self.attempts += 1;
                let Some(rows) = exact::face(p, price, dy, GRID) else {
                    self.rejected += 1;
                    continue;
                };

                for prefer in [true, false] {
                    if prefer && !priority {
                        continue;
                    }

                    if Instant::now() >= deadline {
                        return None;
                    }

                    self.searches += 1;
                    let Some((point, unsigned, signed)) =
                        moves::repair(&rows, &guess, prefer, deadline)
                    else {
                        continue;
                    };
                    let Some(objective) = self.verify(p, &point, GRID, price, dy) else {
                        continue;
                    };

                    let edits = guess.iter().zip(&point).filter(|(a, b)| a != b).count();

                    if edits < unsigned.max(signed) {
                        return None;
                    }

                    let via = match (mode, prefer) {
                        (2, true) => "projected_priority",
                        (2, false) => "projected_full",
                        (1, true) => "corrected_priority",
                        (1, false) => "corrected_full",
                        (_, true) => "rounded_priority",
                        (_, false) => "rounded_full",
                    };
                    return Some(Proof {
                        via,
                        objective,
                        dx: GRID,
                        dy,
                        edits: Some((edits, unsigned, signed)),
                    });
                }
            }
        }
        None
    }

    fn first(&mut self, p: &Problem, arm: &str, deadline: Instant) -> Option<Proof> {
        if Instant::now() >= deadline || arm == "normal" {
            return None;
        }
        if arm == "fold" {
            let (x, mut y) = fold::fold(p, deadline, &mut self.setup)?;
            fold::project(p, &mut y);
            return self.direct(p, &x, &y, "fold", deadline);
        }

        let setup = Instant::now();
        let mut opts = settings(deadline);
        opts.iteration_limit = 256;
        opts.time_limit = opts.time_limit.map(|t| t.min(Duration::from_millis(250)));
        let solver = Solver::new(p, opts);
        self.setup += setup.elapsed();
        let z = solver.ok()?.solve();
        self.iterations = z.iterations;
        self.initial_status = format!("{:?}", z.status);

        if let Some(proof) = self.direct(p, &z.x, &z.y, "raw", deadline) {
            return Some(proof);
        }
        if arm == "raw" {
            let x = round(&z.x, GRID)?;
            let y = round(&z.y, 1)?;
            let objective = self.verify(p, &x, GRID, &y, 1)?;
            return Some(Proof {
                via: "raw_grid",
                objective,
                dx: GRID,
                dy: 1,
                edits: None,
            });
        }
        self.repair(p, &z.x, &z.y, arm == "priority", deadline)
    }

    fn fallback(&mut self, p: &Problem, end: Instant) -> Option<Proof> {
        let now = Instant::now();
        let solver = Solver::new_auto(p, settings(end));
        self.setup += now.elapsed();
        let mut solver = solver.ok()?;

        if Instant::now() >= end {
            return None;
        }

        let now = Instant::now();
        let z = solver.solve();
        self.fallback = now.elapsed();
        self.fallback_status = format!("{:?}", z.status);

        if Instant::now() >= end {
            return None;
        }

        self.direct(p, &z.x, &z.y, "fallback", end)
    }
}

fn run(name: &str, text: &str, arm: &str) -> Result<(), Box<dyn std::error::Error>> {
    let start = Instant::now();
    let end = start + WALL;
    let model = jkopt::parse_mps(text)?;
    let p = &model.problem;

    if !model.indicators.is_empty()
        || p.sense() != jkopt::Sense::Minimize
        || p.quadratic().is_some()
        || !p.cones().is_empty()
    {
        eprintln!("{name} unsupported model");
        return Ok(());
    }

    let integral = p
        .constraints()
        .values()
        .iter()
        .chain(p.objective())
        .chain([&p.offset()])
        .all(|&v| integer(v).is_some())
        && [p.row_bounds(), p.var_bounds()].iter().all(|b| {
            b.lower()
                .iter()
                .chain(b.upper())
                .all(|&v| v.is_infinite() || integer(v).is_some())
        });

    if arm == "local" {
        return local::run(name, p);
    }

    if arm == "denominator" {
        return denominator::run(name, p, integral, start);
    }

    if arm == "dual" {
        return dual::run(name, p, integral, start);
    }

    if arm == "fractions" {
        return fractions::run(name, p, integral, start);
    }

    let mut log = Log {
        setup: start.elapsed(),
        ..Default::default()
    };
    let first = if integral {
        log.first(p, arm, start + WALL / 2)
    } else {
        None
    };

    let before_fallback = start.elapsed().as_nanos();
    let proof = first.or_else(|| {
        if Instant::now() < end {
            log.fallback(p, end)
        } else {
            None
        }
    });

    let total = start.elapsed();
    let search = total.saturating_sub(log.setup + log.replay + log.fallback);
    let status = if total > WALL {
        "late"
    } else if proof.is_some() {
        "exact"
    } else {
        "abstain"
    };

    let mut fields = vec!["-".to_string(); 8];

    if let Some(q) = proof {
        fields[0] = q.via.to_string();
        fields[1] = q.objective.to_string();
        fields[2] = q.dx.to_string();
        fields[3] = q.dy.to_string();

        if let Some((e, u, s)) = q.edits {
            fields[4] = e.to_string();
            fields[5] = u.to_string();
            fields[6] = s.to_string();
            fields[7] = (e == u.max(s)).to_string();
        }
    }

    let verified = if status == "exact" {
        total.as_nanos().to_string()
    } else {
        "-".into()
    };

    println!(
        "{name}\t{arm}\t{status}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{verified}\t{integral}\t{before_fallback}",
        fields.join("\t"),
        log.iterations,
        log.attempts,
        log.rejected,
        log.searches,
        log.initial_status,
        log.fallback_status,
        log.setup.as_nanos(),
        search.as_nanos(),
        log.replay.as_nanos(),
        log.fallback.as_nanos(),
        total.as_nanos()
    );
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let diagnostic = match std::env::args().nth(1).as_deref() {
        Some("--local") => Some(("local", "name\tglobal_ok\tlocal_ok\tglobal_ns\tlocal_ns")),
        Some("--denominator") => Some(("denominator", denominator::HEADER)),
        Some("--dual") => Some(("dual", dual::HEADER)),
        Some("--fractions") => Some(("fractions", fractions::HEADER)),
        _ => None,
    };

    if let Some((arm, header)) = diagnostic {
        println!("{header}");
        for path in std::env::args().skip(2) {
            let text = std::fs::read_to_string(&path)?;
            let name = std::path::Path::new(&path)
                .file_stem()
                .and_then(|v| v.to_str())
                .ok_or("invalid path")?;
            run(name, &text, arm)?;
        }
        return Ok(());
    }

    println!(
        "name\tarm\tstatus\tvia\tobjective_num\tdx\tdy\tedits\tunsigned\tsigned\tminimum\titerations\tattempts\trejected\tsearches\tpdhg_status\tfallback_status\tsetup_ns\tsearch_ns\treplay_ns\tfallback_ns\ttotal_ns\tverified_ns\tintegral\tfirst_end_ns"
    );
    let mut arms = ["normal", "raw", "fold", "full", "priority"];

    for path in std::env::args().skip(1) {
        let text = std::fs::read_to_string(&path)?;
        let name = std::path::Path::new(&path)
            .file_stem()
            .and_then(|v| v.to_str())
            .ok_or("invalid path")?;

        for arm in arms {
            run(name, &text, arm)?;
        }
        arms.rotate_left(1);
    }
    Ok(())
}

#[test]
fn equality_correction_repairs_a_free_column_after_integer_prices_fail() {
    let p = Problem::minimize(
        vec![1.],
        jkopt::Csr::from_triplets(1, 1, [(0, 0, 3.)]).unwrap(),
        jkopt::Bounds::equal_to(vec![3.]).unwrap(),
        jkopt::Bounds::free(1),
    )
    .unwrap();
    let mut log = Log::default();
    let proof = log
        .repair(&p, &[0.9], &[0.15], true, Instant::now() + WALL)
        .unwrap();
    assert!(log.rejected >= 2);
    assert_eq!(proof.via, "corrected_priority");
    assert_eq!((proof.objective, proof.dx, proof.dy), (30, 30, 3));
    assert_eq!(proof.edits, Some((1, 1, 1)));
}
