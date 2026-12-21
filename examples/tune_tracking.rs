//! Tune an acceleration penalty through an open-loop double-integrator QP.
//! The layer has soft tracking rows. Audit physical limits separately.

use jkopt::{Csr, Precision, QuadraticLayer, Settings};

const N: usize = 20;
const DT: f64 = 0.2;

type Error = Box<dyn std::error::Error>;

#[derive(Debug, Default)]
struct Score {
    loss: f64,
    gradient: f64,
    rms: f64,
    speed: f64,
    acceleration: f64,
    violations: usize,
}

fn evaluate(weight: f64, routes: std::ops::Range<usize>) -> Result<Score, Error> {
    let count = routes.len() * N;
    let targets: Vec<_> = routes
        .flat_map(|seed| {
            let amplitude = 0.6 + 0.04 * (seed % 11) as f64;
            let rate = 0.7 + 0.1 * (seed % 9) as f64;
            (1..=N).map(move |i| amplitude * (1. - (rate * DT * i as f64).cos()))
        })
        .collect();

    let entries =
        (0..N).flat_map(|i| (0..=i).map(move |j| (i, j, DT * DT * ((i - j) as f64 + 0.5))));

    let mut layer = QuadraticLayer::new(
        Csr::from_triplets(N, N, entries)?,
        vec![weight; N],
        vec![1.; N],
        Settings {
            precision: Precision::F64,
            tolerance: 1e-10,
            ..Settings::default()
        },
    )?;
    let output = layer.forward(&vec![0.; count], &targets)?;
    let mut score = Score::default();

    let mut adjoint = vec![0.; count];

    for ((commands, route), gradient) in output
        .primal()
        .as_chunks::<N>()
        .0
        .iter()
        .zip(targets.as_chunks::<N>().0)
        .zip(adjoint.as_chunks_mut::<N>().0)
    {
        let (mut position, mut velocity) = (0., 0.);
        let mut errors = [0.; N];

        for (i, &a) in commands.iter().enumerate() {
            position += DT * (velocity + 0.5 * DT * a);
            velocity += DT * a;
            errors[i] = position - route[i];
            score.rms += errors[i].powi(2);
            score.speed = score.speed.max(velocity.abs());
            score.acceleration = score.acceleration.max(a.abs());
            score.violations += usize::from(velocity.abs() > 1.5 || a.abs() > 2.);
        }

        // Differentiate the integrated trajectory backwards. Penalize
        // acceleration above 90% of the actuator rating during training.
        let (mut dp, mut dv) = (0., 0.);

        for i in (0..N).rev() {
            let excess = commands[i] - commands[i].clamp(-1.8, 1.8);
            score.loss += 0.5 * (errors[i].powi(2) + excess.powi(2));
            dp += errors[i];
            gradient[i] = DT * (dv + 0.5 * DT * dp) + excess;
            dv += DT * dp;
        }
    }

    score.gradient = layer
        .backward(&output, &adjoint)?
        .curvature
        .iter()
        .sum::<f64>()
        / count as f64;

    score.loss /= count as f64;
    score.rms = (score.rms / count as f64).sqrt();
    Ok(score)
}

fn main() -> Result<(), Error> {
    let mut weight = 1.;
    let h = 1e-4;
    let finite = (evaluate(weight + h, 0..16)?.loss - evaluate(weight - h, 0..16)?.loss) / (2. * h);
    assert!((finite - evaluate(weight, 0..16)?.gradient).abs() < 1e-6);

    for _ in 0..24 {
        let gradient = evaluate(weight, 0..16)?.gradient;
        weight *= (-200. * weight * gradient).clamp(-0.4, 0.4).exp();
    }

    // Calibrate against the largest amplitude and highest rate together.
    // Sampled limits on this trajectory do not guarantee general safety.
    let mut guarded = weight;

    for _ in 0..24 {
        let envelope = evaluate(guarded, 98..99)?;

        if envelope.acceleration <= 1.9 && envelope.speed <= 1.45 {
            break;
        }

        guarded *= 1.25;
    }

    for w in [1., weight, guarded] {
        let development = evaluate(w, 16..64)?;
        let held_out = evaluate(w, 64..96)?;
        println!("weight={w:.6} development={development:?} held_out={held_out:?}");
    }
    Ok(())
}
