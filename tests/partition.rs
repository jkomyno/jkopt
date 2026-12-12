//! Solver behavior across grids, including tiles with no nonzeros.

use jkopt::{Bounds, Csr, Device, Precision, Problem, Settings, SettingsError, Solver, Status};

fn problem() -> Problem {
    let a = Csr::from_triplets(
        3,
        5,
        [
            (0, 0, 1.),
            (0, 1, 1.),
            (0, 2, 2.),
            (1, 0, 1.),
            (1, 2, 1.),
            (1, 3, 1.),
            (2, 3, 1.),
            (2, 4, 1.),
        ],
    )
    .unwrap();
    Problem::minimize(
        vec![-1., -2., -1., -3., -1.],
        a,
        Bounds::at_most(vec![4., 3., 4.]).unwrap(),
        Bounds::new(vec![0.; 5], vec![2.; 5]).unwrap(),
    )
    .unwrap()
}

fn compare(device: Device) {
    for precision in [Precision::F32, Precision::F64] {
        let settings = Settings {
            precision,
            tolerance: 1e-7,
            iteration_limit: 5000,
            ..Settings::default()
        };

        let lp = problem();
        let mut cpu = Solver::new(&lp, settings.clone()).unwrap();
        let mut grid = Solver::new(&lp, Settings { device, ..settings }).unwrap();

        for bound in [4., 2.5] {
            let rows = Bounds::at_most(vec![bound, 3., 4.]).unwrap();
            cpu.set_row_bounds(rows.clone()).unwrap();
            grid.set_row_bounds(rows).unwrap();
            let expected = cpu.solve();
            let actual = grid.solve();
            assert_eq!(expected.status, Status::Optimal);
            assert_eq!(actual.status, Status::Optimal, "{device} {precision}");
            assert!((actual.objective - expected.objective).abs() < 1e-5);
            assert_eq!(grid.solve().iterations, 0);
        }
    }
}

#[test]
fn partitioned_solves_survive_bound_updates() {
    for (rows, cols) in [(1, 2), (2, 1), (2, 3)] {
        compare(Device::CpuGrid { rows, cols });
    }
}

#[test]
fn invalid_grids_fail_during_setup() {
    let lp = problem();

    for (rows, cols) in [(0, 1), (1, 0), (4, 1), (1, 6), (usize::MAX, 2)] {
        let settings = Settings {
            device: Device::CpuGrid { rows, cols },
            ..Settings::default()
        };
        assert_eq!(
            Solver::new(&lp, settings).unwrap_err(),
            SettingsError::InvalidGrid
        );
    }
}

#[cfg(not(feature = "cuda"))]
#[test]
fn a_build_without_cuda_rejects_cuda_grids() {
    let device = Device::CudaGrid { rows: 1, cols: 2 };
    let settings = Settings {
        device,
        ..Settings::default()
    };
    assert_eq!(
        Solver::new(&problem(), settings).unwrap_err(),
        SettingsError::DeviceUnavailable { device }
    );
}

#[cfg(feature = "cuda")]
#[test]
#[ignore = "requires two CUDA devices with NCCL"]
fn two_gpus_match_the_cpu_in_both_orientations() {
    compare(Device::CudaGrid { rows: 1, cols: 2 });
    compare(Device::CudaGrid { rows: 2, cols: 1 });
}

#[test]
fn thin_grids_cannot_turn_an_empty_matrix_into_a_large_allocation() {
    let lp = Problem::minimize(
        vec![0.; 5000],
        Csr::from_triplets(5000, 5000, []).unwrap(),
        Bounds::free(5000),
        Bounds::free(5000),
    )
    .unwrap();

    let settings = Settings {
        device: Device::CpuGrid {
            rows: 1,
            cols: 5000,
        },
        ..Settings::default()
    };
    assert_eq!(
        Solver::new(&lp, settings).unwrap_err(),
        SettingsError::InvalidGrid
    );
}
