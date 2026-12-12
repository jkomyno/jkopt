//! Compare the implicit adjoint with perturbed forward solves.

use jkopt::{Csr, LayerError, QuadraticLayer, Settings};

fn settings() -> Settings {
    Settings {
        tolerance: 1e-11,
        iteration_limit: 100,
        ..Settings::default()
    }
}

fn model(data: &[f64], options: Settings) -> QuadraticLayer {
    let matrix =
        Csr::from_raw_parts(2, 3, vec![0, 2, 5], vec![0, 2, 0, 1, 2], data[..5].to_vec()).unwrap();
    QuadraticLayer::new(matrix, data[5..8].to_vec(), data[8..10].to_vec(), options).unwrap()
}

const DATA: [f64; 20] = [
    1., -2., 0.4, 1.5, -1., 1., 2., 0.5, 0.3, 0.7, 0.1, 2., -1., -3., 0.4, 1., 2., 4., -1., 3.,
];
const UP: [f64; 6] = [1., 2., -1., 0.2, -0.4, 3.];

#[test]
fn every_vjp_entry_matches_central_differences_on_a_batch() {
    let mut layer = model(&DATA, settings());
    let out = layer.forward(&DATA[10..16], &DATA[16..]).unwrap();
    // Backpropagating an earlier output after a different batch must
    // leave the more recent forward warm start intact.
    layer.forward(&DATA[10..13], &DATA[16..18]).unwrap();
    let grad = layer.backward(&out, &UP).unwrap();
    assert_eq!(
        layer
            .forward(&DATA[10..13], &DATA[16..18])
            .unwrap()
            .iterations(),
        0
    );
    let derivatives = [
        grad.values,
        grad.curvature,
        grad.compliance,
        grad.costs,
        grad.targets,
    ]
    .concat();
    let loss = |d: &[f64]| {
        model(d, settings())
            .forward(&d[10..16], &d[16..])
            .unwrap()
            .primal()
            .iter()
            .zip(UP)
            .map(|(x, g)| x * g)
            .sum::<f64>()
    };
    assert_eq!(derivatives.len(), DATA.len());
    for (i, &expected) in derivatives.iter().enumerate() {
        let mut d = DATA;
        let h = 1e-5;
        d[i] += h;
        let plus = loss(&d);
        d[i] -= 2. * h;
        let numerical = (plus - loss(&d)) / (2. * h);
        assert!(
            (numerical - expected).abs() < 1e-8,
            "input {i} numerical {numerical}, adjoint {expected}"
        );
    }
}

#[test]
fn hard_and_soft_rows_reuse_slots_and_reject_invalid_batches() {
    let mut data = DATA;
    data[8] = 0.;
    let mut layer = model(&data, settings());
    let (c, b) = (&data[10..16], &data[16..]);
    let out = layer.forward(c, b).unwrap();
    assert!(out.iterations() > 0);
    for ((x, y), target) in out
        .primal()
        .chunks(3)
        .zip(out.dual().chunks(2))
        .zip(b.chunks(2))
    {
        assert!((x[0] - 2. * x[2] - target[0]).abs() < 1e-10);
        assert!((0.4 * x[0] + 1.5 * x[1] - x[2] + 0.7 * y[1] - target[1]).abs() < 1e-10);
    }
    assert_eq!(layer.forward(&c[..5], b).unwrap_err(), LayerError::Shape);
    assert_eq!(
        layer.forward(c, &[f64::NAN; 4]).unwrap_err(),
        LayerError::InvalidData
    );
    assert_eq!(layer.backward(&out, &[]).unwrap_err(), LayerError::Shape);
    assert_eq!(
        model(&DATA, settings()).backward(&out, &UP).unwrap_err(),
        LayerError::ForeignOutput
    );
    assert_eq!(layer.forward(c, b).unwrap().iterations(), 0);
    layer.reset();
    assert!(layer.forward(c, b).unwrap().iterations() > 0);
}

#[test]
fn rank_and_limits_do_not_silently_produce_gradients() {
    let a = Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 0, 2.)]).unwrap();
    assert!(matches!(
        QuadraticLayer::new(a.clone(), vec![1.; 2], vec![0.; 2], settings()),
        Err(LayerError::Rank)
    ));
    assert!(QuadraticLayer::new(a, vec![1.; 2], vec![0., 1.], settings()).is_ok());
    let mut layer = model(
        &DATA,
        Settings {
            iteration_limit: 1,
            ..settings()
        },
    );
    let out = layer.forward(&[0.; 6], &[0.; 4]).unwrap();
    assert_eq!(
        layer.backward(&out, &UP).unwrap_err(),
        LayerError::IterationLimit
    );
    assert_eq!(
        layer.forward(&DATA[10..16], &DATA[16..]).unwrap_err(),
        LayerError::IterationLimit
    );
    assert_eq!(layer.forward(&[0.; 6], &[0.; 4]).unwrap().iterations(), 0);
}
