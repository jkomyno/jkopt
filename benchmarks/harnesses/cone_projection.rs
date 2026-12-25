//! Time just the synchronized projection on resident device vectors.

use super::*;
use crate::pdlp::{block_on, precision};
use std::time::Instant;

type Shape = (&'static str, &'static [(usize, usize)]);

// (block width including head, number of blocks). Width one denotes box rows.
const SHAPES: &[Shape] = &[
    ("one9", &[(9, 1)]),
    ("few9", &[(3, 16), (4, 16), (9, 1)]),
    ("few16", &[(3, 16), (4, 16), (16, 1)]),
    ("few33", &[(3, 16), (4, 16), (33, 1)]),
    ("few65", &[(3, 16), (4, 16), (65, 1)]),
    ("few129", &[(3, 16), (4, 16), (129, 1)]),
    ("many9", &[(3, 32768), (4, 24576), (9, 1)]),
    ("many16", &[(3, 32768), (4, 24576), (16, 1)]),
    ("many33", &[(3, 32768), (4, 24576), (33, 1)]),
    ("many65", &[(3, 32768), (4, 24576), (65, 1)]),
    ("many129", &[(3, 32768), (4, 24576), (129, 1)]),
    ("many257", &[(3, 32768), (4, 24576), (257, 1)]),
    ("wide_grid", &[(3, 17), (17, 65537), (1, 23)]),
    ("tiny", &[(3, 16), (4, 16)]),
    (
        "sparse_mix",
        &[(3, 32), (4, 16), (33, 4), (257, 2), (1025, 1)],
    ),
    ("small", &[(3, 32768), (4, 24576)]),
    ("eight", &[(8, 24576)]),
    ("nine", &[(9, 21845)]),
    ("sixteen", &[(16, 12288)]),
    ("thirty_three", &[(33, 5958)]),
    ("sixty_four", &[(64, 3072)]),
    ("one_twenty_eight", &[(128, 1536)]),
    ("two_fifty_six", &[(256, 768)]),
    ("five_twelve", &[(512, 384)]),
    ("one_k", &[(1024, 192)]),
    ("long", &[(4097, 48)]),
    ("one_norm", &[(3, 32768), (4, 24576), (4097, 1)]),
    (
        "rare",
        &[(3, 32768), (4, 24576), (33, 1), (513, 1), (4097, 1)],
    ),
    (
        "mixed",
        &[
            (3, 16384),
            (4, 8192),
            (1, 127),
            (33, 2048),
            (129, 512),
            (4097, 4),
        ],
    ),
    (
        "ragged",
        &[
            (1, 19),
            (8, 8791),
            (9, 257),
            (17, 31),
            (49, 1407),
            (257, 137),
            (513, 39),
            (1024, 9),
            (1025, 3),
            (8193, 1),
        ],
    ),
    ("epigraph", &[(4, 16384), (513, 256), (2049, 8)]),
];

struct Fixture {
    cones: Vec<SecondOrderCone>,
    rows: Vec<f64>,
    y: Vec<f64>,
    shift: Vec<f64>,
    expected: Vec<f64>,
}

impl Fixture {
    fn new(pattern: &[(usize, usize)]) -> Self {
        let n = pattern
            .iter()
            .map(|(width, count)| width * count)
            .sum::<usize>();

        let mut cones = Vec::new();
        let mut rows = Vec::with_capacity(n * 3);

        let mut y = vec![0.; n];

        let mut shift = vec![0.; n];

        let mut expected = vec![0.; n];
        let mut first = 0;

        for &(width, count) in pattern {
            for _ in 0..count {
                let end = first + width;

                if width == 1 {
                    rows.extend([-1., 1., 0.]);
                    y[first] = 1.25;
                    expected[first] = 0.5;
                    first = end;
                    continue;
                }

                // Solve backwards for a fixed point of the in-place kernel.
                // Repeated launches then have the same polar, inside, and
                // curved cases without copying the inputs between launches.
                let mut values = vec![0.; width];
                let kind = cones.len() % 5;
                let mut norm = 0_f64;

                for (j, v) in values.iter_mut().enumerate().skip(1) {
                    if kind != 0 {
                        *v = (((first + 13 * j) % 31) as f64 - 15.) / 16.;
                    }

                    norm = norm.hypot(*v);
                }

                let head = match kind {
                    0 => 1.,
                    1 => -1.25 * norm,
                    2 => 1.25 * norm,
                    3 => 0.25 * norm,
                    _ => -0.25 * norm,
                };
                values[0] = head;
                let projected = if norm <= head {
                    head
                } else {
                    0.5 * (norm + head).max(0.)
                };

                for (j, &v) in values.iter().enumerate() {
                    let i = first + j;
                    let center = ((i % 7) as f64 - 3.) / 16.;
                    rows.extend([f64::NEG_INFINITY, f64::INFINITY, center]);
                    shift[i] = ((i % 13) as f64 - 6.) / 32.;
                    let full = if j == 0 {
                        projected
                    } else if norm == 0. {
                        0.
                    } else {
                        v * (projected / norm).min(1.)
                    };
                    expected[i] = full - center;
                    y[i] = v - center + 0.5 * (expected[i] + shift[i]);
                }
                cones.push(SecondOrderCone::new(first, shift[first..end].to_vec()).unwrap());
                first = end;
            }
        }

        Self {
            cones,
            rows,
            y,
            shift,
            expected,
        }
    }
}

fn error<T: GpuReal>(name: &str, values: &[f64], expected: &[f64]) -> f64 {
    assert_eq!(values.len(), expected.len());
    let mut error = 0_f64;

    for (&found, &expected) in values.iter().zip(expected) {
        let diff = (found - expected).abs() / (1. + expected.abs());
        assert!(diff.is_finite(), "{name} {found} != {expected}");
        error = error.max(diff);
    }

    let tolerance = if T::PRECISION == Precision::F32 {
        2e-5
    } else {
        2e-12
    };
    assert!(error <= tolerance, "{name} error={error}");

    error
}

fn measure<T: GpuReal>(
    client: &Client,
    device: Device,
    trial: usize,
    shape: Shape,
    repeats: usize,
) {
    let (name, pattern) = shape;
    let data = Fixture::new(pattern);
    let n = data.y.len();
    let mut cones = Cones::<T>::new(client, n, &data.cones).unwrap();
    cones.recenter(client, &data.shift);
    let buffer = |x: &[f64]| Buffer::<T>::upload(client, &crate::pdlp::engine::cast(x));
    let rows = buffer(&data.rows);
    let y = buffer(&data.y);
    let candidate = buffer(&data.expected);
    let project = || cones.project(client, &rows, &y, &candidate, 0.5);

    for _ in 0..4 {
        project();
    }

    block_on(client.sync()).unwrap();

    let start = Instant::now();

    for _ in 0..repeats {
        project();
    }

    block_on(client.sync()).unwrap();

    let ns = start.elapsed().as_nanos();
    let [values] = block_on(read(client, [&candidate])).unwrap();
    let error = error::<T>(name, &values, &data.expected);
    println!(
        "projection\t{name}\t{device}\t{}\t{trial}\t{n}\t{}\t{repeats}\t{ns}\t{error:e}",
        T::PRECISION,
        data.cones.len()
    );
}

#[test]
#[ignore = "requires a CubeCL runtime"]
fn projection_panel() {
    use precision::{device, variable};
    let device = device();
    let client = match device {
        Device::Cpu => cubecl::Device::cpu()
            .expect("requires --features wgpu,cubecl/cpu")
            .client(),
        _ => block_on(client(device)).unwrap(),
    };

    let repeats: usize = variable("REPEATS", "128").parse().unwrap();
    let trials: usize = variable("TRIALS", "5").parse().unwrap();
    let specified = variable("INPUTS", "");
    let mut shapes: Vec<_> = SHAPES
        .iter()
        .copied()
        .filter(|(name, _)| specified.is_empty() || specified.split(',').any(|s| s == *name))
        .collect();
    assert!(repeats > 0 && trials > 0 && !shapes.is_empty());
    let hardware = &client.properties().hardware;
    eprintln!(
        "plane {}..{} ops={}",
        hardware.plane_size_min,
        hardware.plane_size_max,
        client
            .features()
            .plane
            .contains(cubecl::features::Plane::Ops)
    );
    println!("projection\tname\tdevice\tprecision\ttrial\trows\tcones\trepeats\tns\terror");

    for trial in 0..trials {
        for &shape in &shapes {
            measure::<f32>(&client, device, trial, shape, repeats);

            if GpuEngine::<f64>::supported(&client) {
                measure::<f64>(&client, device, trial, shape, repeats);
            }
        }
        shapes.reverse();
    }
}

fn recentered<T: GpuReal>(client: &Client) {
    let buffer = |x: &[f64]| Buffer::<T>::upload(client, &crate::pdlp::engine::cast(x));

    // The timing loop uses a fixed point. Offset every input by one and
    // compensate in y so that any skipped row now fails the same oracle.
    for &(name, pattern) in SHAPES {
        let data = Fixture::new(pattern);
        let mut cones = Cones::<T>::new(client, data.y.len(), &data.cones).unwrap();
        cones.recenter(client, &data.shift);
        let rows = buffer(&data.rows);
        let y = buffer(&data.y.iter().map(|x| x + 0.5).collect::<Vec<_>>());
        let candidate = buffer(&data.expected.iter().map(|x| x + 1.).collect::<Vec<_>>());
        cones.project(client, &rows, &y, &candidate, 0.5);
        let [found] = block_on(read(client, [&candidate])).unwrap();
        error::<T>(name, &found, &data.expected);
    }

    let mut blocks = Vec::new();
    let mut count = 0;

    for width in [3, 8, 9, 16, 17, 33, 512, 513, 1024, 1025] {
        blocks.push(SecondOrderCone::new(count, vec![0.; width]).unwrap());
        count += width;
    }

    let mut cones = Cones::<T>::new(client, count, &blocks).unwrap();

    let zero = vec![0.; count];
    let rows = buffer(&vec![0.; 3 * count]);
    let y = buffer(&zero);
    let (large, tol) = if T::PRECISION == Precision::F32 {
        (f64::from(f32::MAX), 1e-6)
    } else {
        (f64::MAX, 1e-14)
    };

    let mut outputs = Vec::new();

    for (input, expected) in [
        ([0., 3., -4.], [2.5, 1.5, -2.]),
        ([-6., 3., -4.], [0.; 3]),
        ([6., 3., -4.], [6., 3., -4.]),
        ([-1., 0., 0.], [0.; 3]),
        (
            [0., large, -large],
            [
                large * std::f64::consts::FRAC_1_SQRT_2,
                0.5 * large,
                -0.5 * large,
            ],
        ),
    ] {
        let mut shift = zero.clone();
        let mut want = zero.clone();

        for cone in &blocks {
            let start = cone.rows().start;
            let end = cone.rows().end;

            for (index, pair) in [start, start + 1, end - 1]
                .into_iter()
                .zip(input.into_iter().zip(expected))
            {
                shift[index] = -pair.0;
                want[index] = pair.1;
            }
        }

        let candidate = buffer(&zero);

        cones.recenter(client, &shift);
        cones.project(client, &rows, &y, &candidate, 1.);
        outputs.push((candidate, want));
    }

    // Queue every shift before the first read to catch stale or overwritten data.
    for (candidate, want) in outputs {
        let [values] = block_on(read(client, [&candidate])).unwrap();

        for (i, (a, b)) in values.iter().zip(want).enumerate() {
            assert!(
                a.is_finite() && (a - b).abs() <= tol * b.abs().max(1.),
                "row {i}: {a} != {b}"
            );
        }
    }
}

#[cfg(feature = "wgpu")]
#[test]
fn recentered_projections_on_wgpu() {
    let client = block_on(client(Device::Wgpu)).unwrap();
    recentered::<f32>(&client);

    if GpuEngine::<f64>::supported(&client) {
        recentered::<f64>(&client);
    }
}

#[test]
#[ignore = "requires --features wgpu,cubecl/cpu"]
fn recentered_projections_on_cpu() {
    let client = cubecl::Device::cpu().expect("CubeCL CPU runtime").client();
    recentered::<f32>(&client);
    recentered::<f64>(&client);
}
