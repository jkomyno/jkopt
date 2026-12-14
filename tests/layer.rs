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
fn gradients_scale_with_the_upstream_at_a_loose_tolerance() {
    let mut layer = model(
        &DATA,
        Settings {
            tolerance: 1e-4,
            ..settings()
        },
    );
    let out = layer.forward(&DATA[10..16], &DATA[16..]).unwrap();
    let unit = layer.backward(&out, &UP).unwrap();

    for scale in [2f64.powi(-60), 2f64.powi(-20), 2f64.powi(40)] {
        // Samples scale independently within a batch.
        let mut up = UP;
        up[..3].iter_mut().for_each(|g| *g *= scale);
        let grad = layer.backward(&out, &up).unwrap();

        for (j, (a, b)) in grad.costs.iter().zip(&unit.costs).enumerate() {
            assert_eq!(*a, if j < 3 { b * scale } else { *b });
        }

        for (i, (a, b)) in grad.targets.iter().zip(&unit.targets).enumerate() {
            assert_eq!(*a, if i < 2 { b * scale } else { *b });
        }
    }

    let zero = layer.backward(&out, &[0.; 6]).unwrap();
    assert!(zero.costs.iter().chain(&zero.values).all(|&g| g == 0.));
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

#[cfg(any(feature = "wgpu", feature = "cuda"))]
fn device_matches_cpu(device: jkopt::Device, precision: jkopt::Precision) {
    let m = 137;
    let n = 2 * m;
    let a = Csr::from_triplets(
        m,
        n,
        (0..m).flat_map(|i| [(i, i, 1.), (i, i + m, -0.4), (i, (i + 1) % m, 0.2)]),
    )
    .unwrap();

    let build = |options| {
        QuadraticLayer::new(
            a.clone(),
            (0..n).map(|i| 1. + (i % 4) as f64).collect(),
            (0..m).map(|i| 0.25 * (i % 3) as f64).collect(),
            options,
        )
        .unwrap()
    };
    let mut host = build(settings());
    let mut accelerator = build(Settings {
        device,
        precision,
        check_every: 16,
        ..settings()
    });

    for batch in [17, 1, 3] {
        let mut b: Vec<_> = (0..m * batch).map(|i| (i as f64).sin()).collect();
        let mut c: Vec<_> = (0..n * batch).map(|i| (i as f64).cos()).collect();

        if batch > 1 {
            b[..m].fill(0.);
            c[..n].fill(0.);
        }
        let expected = host.forward(&c, &b).unwrap();
        let actual = accelerator.forward(&c, &b).unwrap();
        let close = |a: &[f64], b: &[f64]| {
            assert_eq!(a.len(), b.len());
            for (&v, &w) in a.iter().zip(b) {
                assert!((v - w).abs() < 1e-8 * (1. + v.abs()), "{v} vs {w}");
            }
        };
        close(expected.primal(), actual.primal());
        close(expected.dual(), actual.dual());
        assert_eq!(accelerator.forward(&c, &b).unwrap().iterations(), 0);
        let left = host.backward(&expected, &c).unwrap();
        let right = accelerator.backward(&actual, &c).unwrap();
        close(&left.costs, &right.costs);
        close(&left.targets, &right.targets);
        close(&left.values, &right.values);
        close(&left.curvature, &right.curvature);
        close(&left.compliance, &right.compliance);
    }
}

#[cfg(feature = "wgpu")]
#[test]
fn batched_wgpu_forward_and_adjoint() {
    device_matches_cpu(jkopt::Device::Wgpu, jkopt::Precision::F32);
}

#[cfg(feature = "cuda")]
#[test]
#[ignore = "requires an NVIDIA GPU"]
fn batched_cuda_forward_and_adjoint() {
    device_matches_cpu(jkopt::Device::Cuda, jkopt::Precision::F64);
    device_matches_cpu(jkopt::Device::Cuda, jkopt::Precision::F32);
}
