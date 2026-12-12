//! Fit a linear predictor through a constrained projection.
//! Each prediction must allocate the observed net demand across three sites.
//! Negative shares represent export. The targets below are synthetic.

use jkopt::{Csr, Device, Precision, QuadraticLayer, Settings};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let (device, precision) = match std::env::args().nth(1).as_deref() {
        Some("wgpu") => (Device::Wgpu, Precision::F32),
        Some("cuda") => (Device::Cuda, Precision::F64),
        Some("cpu") | None => (Device::Cpu, Precision::F64),
        _ => return Err("expected cpu, wgpu or cuda".into()),
    };

    let mut layer = QuadraticLayer::new(
        Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.), (0, 2, 1.)])?,
        vec![1.; 3],
        vec![0.],
        Settings {
            device,
            precision,
            tolerance: 1e-9,
            ..Settings::default()
        },
    )?;

    let signal = [-1., -0.5, 0.5, 1.];
    let demand = [3., 1.5, 2.25, 3.75];
    let labels = [
        [0.5, 1.25, 1.25],
        [0.25, 0.625, 0.625],
        [1., 0.625, 0.625],
        [1.75, 1., 1.],
    ];

    let mut weights = [0.; 3];

    for epoch in 0..=20 {
        // Project the raw prediction onto sum(x) = demand by minimizing
        // ½ ||x||² - predictionᵀ x.
        let costs: Vec<_> = signal
            .iter()
            .flat_map(|s| weights.map(|w| -w * s))
            .collect();
        let output = layer.forward(&costs, &demand)?;
        let errors: Vec<_> = output
            .primal()
            .iter()
            .zip(labels.iter().flatten())
            .map(|(x, label)| x - label)
            .collect();

        let loss = errors.iter().map(|e| e * e).sum::<f64>() / (2. * signal.len() as f64);

        if epoch % 5 == 0 {
            println!("epoch {epoch:2}  loss {loss:.3e}");
        }

        if epoch == 20 {
            assert!(loss < 1e-12);
            break;
        }

        let grad = layer.backward(&output, &errors)?;

        // Chain the layer VJP through c = -weights * signal and take
        // one gradient step on the mean loss with learning rate one.
        for (dc, s) in grad.costs.as_chunks::<3>().0.iter().zip(signal) {
            for (weight, g) in weights.iter_mut().zip(dc) {
                *weight += s * g / signal.len() as f64;
            }
        }
    }
    Ok(())
}
