//! A rectangular grid of local matrices. Primal projections use the sum
//! down a tile column and dual projections use the sum across a tile row.

use core::ops::Range;

use super::engine::{CpuEngine, Engine, RowProduct};
use super::{Device, SettingsError};
use crate::{Csr, Precision, Real};

pub(super) async fn engine(
    matrix: &Csr<f64>,
    device: Device,
    precision: Precision,
) -> Result<Box<dyn Engine>, SettingsError> {
    let (Device::CpuGrid { rows, cols } | Device::CudaGrid { rows, cols }) = device else {
        return Err(SettingsError::InvalidGrid);
    };

    // CubeCL identifies a device within its runtime by a u16 ordinal.
    if rows == 0
        || cols == 0
        || rows > matrix.nrows()
        || cols > matrix.ncols()
        || rows
            .checked_mul(cols)
            .is_none_or(|count| count - 1 > usize::from(u16::MAX))
    {
        return Err(SettingsError::InvalidGrid);
    }

    // Each tile stores row pointers for both A and Aᵀ. Even an empty
    // matrix could otherwise require hundreds of GiB for a thin grid.
    if matches!(device, Device::CpuGrid { .. }) {
        let extra = matrix
            .nrows()
            .saturating_mul(cols - 1)
            .saturating_add(matrix.ncols().saturating_mul(rows - 1));

        if extra > 16 * 1024 * 1024 {
            return Err(SettingsError::InvalidGrid);
        }
    }

    let layout = Layout {
        rows: blocks(matrix.nrows(), rows),
        cols: blocks(matrix.ncols(), cols),
    };

    match (device, precision) {
        (Device::CpuGrid { .. }, Precision::F32) => layout.simulate::<f32>(matrix),
        (Device::CpuGrid { .. }, Precision::F64) => layout.simulate::<f64>(matrix),
        (Device::CpuGrid { .. }, Precision::Mixed) => {
            Err(SettingsError::PrecisionUnsupported { device, precision })
        }
        #[cfg(feature = "cuda")]
        (Device::CudaGrid { .. }, _) => super::gpu::cuda_grid(matrix, device, precision, &layout),
        _ => Err(SettingsError::DeviceUnavailable { device }),
    }
}

fn blocks(len: usize, count: usize) -> Vec<Range<usize>> {
    let boundary = |i: usize| i * (len / count) + i.min(len % count);
    (0..count).map(|i| boundary(i)..boundary(i + 1)).collect()
}

pub(super) struct Layout {
    pub(super) rows: Vec<Range<usize>>,
    pub(super) cols: Vec<Range<usize>>,
}

impl Layout {
    pub(super) fn tile(
        &self,
        matrix: &Csr<f64>,
        i: usize,
        j: usize,
    ) -> Result<Csr<f64>, SettingsError> {
        let (rows, cols) = (&self.rows[i], &self.cols[j]);
        let mut ptr = Vec::with_capacity(rows.len() + 1);
        let mut indices = Vec::new();
        let mut values = Vec::new();

        ptr.push(0);

        for row in rows.clone() {
            let (idx, val) = matrix.row(row);
            let first = idx.partition_point(|&col| (col as usize) < cols.start);
            let end = idx.partition_point(|&col| (col as usize) < cols.end);
            indices.extend(idx[first..end].iter().map(|col| col - cols.start as u32));
            values.extend_from_slice(&val[first..end]);
            ptr.push(values.len() as u32);
        }

        Csr::from_raw_parts(rows.len(), cols.len(), ptr, indices, values)
            .map_err(|_| SettingsError::InvalidGrid)
    }

    fn simulate<T: Real>(&self, matrix: &Csr<f64>) -> Result<Box<dyn Engine>, SettingsError> {
        let mut forward = Bands::<T>::new(&self.rows);
        let mut transpose = Bands::<T>::new(&self.cols);

        for (i, row) in forward.0.iter_mut().enumerate() {
            for (j, col) in transpose.0.iter_mut().enumerate() {
                let tile = self.tile(matrix, i, j)?.cast();
                col.tiles.push(tile.transpose());
                row.tiles.push(tile);
            }
        }
        Ok(Box::new(CpuEngine::with_matrices(
            (matrix.nrows(), matrix.ncols()),
            forward,
            transpose,
            1,
        )?))
    }
}

struct Band<T> {
    rows: Range<usize>,
    tiles: Vec<Csr<T>>,
}

struct Bands<T>(Vec<Band<T>>);

impl<T> Bands<T> {
    fn new(ranges: &[Range<usize>]) -> Self {
        Self(
            ranges
                .iter()
                .map(|rows| Band {
                    rows: rows.clone(),
                    tiles: Vec::new(),
                })
                .collect(),
        )
    }
}

impl<T: Real> RowProduct<T> for Bands<T> {
    fn row_dot(&self, row: usize, mut vector: &[T]) -> T {
        let band = &self.0[self.0.partition_point(|band| band.rows.end <= row)];
        let mut sum = T::ZERO;

        for tile in &band.tiles {
            let (local, rest) = vector.split_at(tile.ncols());
            sum += tile.row_dot(row - band.rows.start, local);
            vector = rest;
        }
        sum
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::engine::{
        Steps, block_on,
        testing::{Random, Vectors},
    };

    #[test]
    fn uneven_tiles_preserve_batched_movements_and_candidates() {
        let mut random = Random(37);
        let matrix = random.matrix(17, 23, 5);
        let steps = Steps {
            primal: 0.11,
            dual: 0.07,
            auxiliary: 0.0,
        };

        for precision in [Precision::F32, Precision::F64] {
            let mut cpu: Box<dyn Engine> = match precision {
                Precision::F32 => Box::new(CpuEngine::<f32>::new(&matrix, 1).unwrap()),
                Precision::F64 => Box::new(CpuEngine::<f64>::new(&matrix, 1).unwrap()),
                Precision::Mixed => unreachable!(),
            };

            let device = Device::CpuGrid { rows: 3, cols: 4 };
            let mut grid = block_on(engine(&matrix, device, precision)).unwrap();
            let tolerance = if precision == Precision::F32 {
                2e-5
            } else {
                1e-12
            };

            for _ in 0..2 {
                let vectors = Vectors::random(&mut random, 17, 23);
                cpu.recenter(&vectors.centered());
                grid.recenter(&vectors.centered());

                for batch in [1, 7, 19] {
                    let measure = |e: &mut dyn Engine| {
                        let movement = block_on(e.advance(steps, batch)).unwrap();
                        let mut data = vec![0.; 23 + 17];
                        let (x, y) = data.split_at_mut(23);
                        e.read_candidate(x, y);

                        data.extend([movement.primal_sq, movement.dual_sq, movement.cross]);
                        data
                    };

                    for (a, b) in measure(&mut *cpu).into_iter().zip(measure(&mut *grid)) {
                        assert!((a - b).abs() <= tolerance * (1. + a.abs()), "{a} vs {b}");
                    }
                }
            }
        }
    }
}
