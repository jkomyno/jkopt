//! Project disjoint Lorentz blocks and intervening box rows. Short cones
//! share the box launch. A long cone gets a workgroup for its scaled norm.

use super::*;
use crate::SecondOrderCone;

const WIDTH: u32 = 128;
const LONG_TAIL: usize = 1024;

pub(super) struct Cones<T> {
    // Interleaved first and exclusive last indices. In the scalar pass
    // every member of these blocks, including the head, is marked as tail.
    long: Option<Buffer<u32>>,
    scalar: bool,
    // 0 on box rows, 1 on tails, exclusive end on each head (always >= 2).
    end: Buffer<u32>,
    shift: Buffer<T>,
}

impl<T: GpuReal> Cones<T> {
    pub(super) fn new(client: &Client, rows: usize, cones: &[SecondOrderCone]) -> Option<Self> {
        if cones.is_empty() {
            return None;
        }

        let mut end = vec![0; rows];
        let mut long = Vec::new();
        let mut scalar_rows = rows;

        for block in cones {
            let range = block.rows();
            end[range.clone()].fill(1);
            let stop = u32::try_from(range.end).expect("validated CSR row count");

            // Keep the launch within WebGPU's portable per-axis limit.
            if range.len() > LONG_TAIL && long.len() / 2 < 65_535 {
                long.extend([
                    u32::try_from(range.start).expect("validated CSR row count"),
                    stop,
                ]);
                scalar_rows -= range.len();
            } else {
                end[range.start] = stop;
            }
        }

        Some(Self {
            long: (!long.is_empty()).then(|| Buffer::upload(client, &long)),
            scalar: scalar_rows != 0,
            end: Buffer::upload(client, &end),
            shift: Buffer::reserve(client, rows),
        })
    }

    pub(super) fn recenter(&mut self, client: &Client, shift: &[f64]) {
        self.shift = Buffer::upload(client, &crate::pdlp::engine::cast(shift));
    }

    pub(super) fn dual<M: GpuReal>(
        &self,
        engine: &GpuEngine<T, M>,
        activity: Product<'_, T, M>,
        steps: Steps,
    ) {
        let client = &engine.client;
        let (count, dim) = grid(client, engine.rows);
        row_products::launch::<T, M>(
            client,
            count.clone(),
            dim,
            activity.ptr.arg(),
            activity.idx.arg(),
            activity.val.arg(),
            activity.vector.arg(),
            engine.candidate_y.arg(),
            activity.summed,
        );

        if let Some(long) = &self.long {
            project_long::launch::<T>(
                client,
                CubeCount::Static(
                    u32::try_from(long.len / 2).expect("bounded block count"),
                    1,
                    1,
                ),
                CubeDim::new_1d(WIDTH),
                long.arg(),
                self.shift.arg(),
                engine.row_data.arg(),
                engine.y.arg(),
                engine.candidate_y.arg(),
                T::from_f64(steps.dual),
                WIDTH as usize,
            );
        }
        if !self.scalar {
            return;
        }
        project::launch::<T>(
            client,
            count,
            dim,
            self.end.arg(),
            self.shift.arg(),
            engine.row_data.arg(),
            engine.y.arg(),
            engine.candidate_y.arg(),
            T::from_f64(steps.dual),
            T::from_f64(1.0 / steps.dual),
        );
    }
}

#[allow(
    clippy::needless_range_loop,
    reason = "CubeCL kernels index device buffers"
)]
#[cube(launch)]
fn project<F: Float + LaunchArg>(
    ends: &[u32],
    shift: &[F],
    rows: &[F],
    y: &[F],
    candidate: &mut [F],
    sigma: F,
    inverse: F,
) {
    let row = ABSOLUTE_POS;
    if row < ends.len() {
        let end = ends[row] as usize;
        if end == 0 {
            candidate[row] = box_proximal::<F>(rows, y[row], row, candidate[row], sigma, inverse);
        } else if end > 1 {
            // Project the full dual, then subtract the center. Scaling the
            // tail before squaring keeps its norm in range for large inputs.
            let zero = F::new(0.0_f32);
            let one = F::new(1.0_f32);
            let half = F::new(0.5_f32);
            let mut scale = zero;
            for i in row..end {
                let value = y[i] + rows[i * 3 + 2] - sigma * (candidate[i] + shift[i]);
                candidate[i] = value;
                if i > row {
                    scale = max(scale, F::abs(value));
                }
            }
            let mut norm = zero;
            if scale > zero {
                for i in row + 1..end {
                    let ratio = candidate[i] / scale;
                    norm += ratio * ratio;
                }
                norm = scale * F::sqrt(norm);
            }
            let head = candidate[row];
            let mut factor = one;
            if norm <= zero - head {
                candidate[row] = zero;
                factor = zero;
            } else if norm > head {
                candidate[row] = half * norm + half * head;
                factor = candidate[row] / norm;
            }
            candidate[row] -= rows[row * 3 + 2];
            for i in row + 1..end {
                candidate[i] = factor * candidate[i] - rows[i * 3 + 2];
            }
        }
    }
}

// Each lane owns a strided subset of the tail. All lanes participate in
// both trees, even for partial tiles and all-zero tails. Only lane zero
// reads the original head and writes the common projection factor.
#[cube(launch)]
fn project_long<F: Float + LaunchArg>(
    ranges: &[u32],
    shift: &[F],
    rows: &[F],
    y: &[F],
    candidate: &mut [F],
    sigma: F,
    #[comptime] width: usize,
) {
    let lane = UNIT_POS as usize;
    let start = ranges[2 * CUBE_POS] as usize;
    let end = ranges[2 * CUBE_POS + 1] as usize;
    let zero = F::new(0.0_f32);
    let half = F::new(0.5_f32);
    let mut partial = Shared::new_slice(width);
    let mut scale = zero;
    let mut i = start + 1 + lane;
    while i < end {
        let value = y[i] + rows[i * 3 + 2] - sigma * (candidate[i] + shift[i]);
        candidate[i] = value;
        scale = max(scale, F::abs(value));
        i += width;
    }
    partial[lane] = scale;
    sync_cube();
    let mut stride = CUBE_DIM as usize / 2;
    while stride > 0 {
        if lane < stride {
            partial[lane] = max(partial[lane], partial[lane + stride]);
        }
        sync_cube();
        stride /= 2;
    }
    let largest = partial[0];
    sync_cube();
    let mut sum = zero;
    if largest > zero {
        let mut i = start + 1 + lane;
        while i < end {
            let ratio = candidate[i] / largest;
            sum += ratio * ratio;
            i += width;
        }
    }
    partial[lane] = sum;
    sync_cube();
    let mut stride = CUBE_DIM as usize / 2;
    while stride > 0 {
        if lane < stride {
            let other = partial[lane + stride];
            partial[lane] += other;
        }
        sync_cube();
        stride /= 2;
    }
    if lane == 0 {
        let norm = largest * F::sqrt(partial[0]);
        let center = rows[start * 3 + 2];
        let head = y[start] + center - sigma * (candidate[start] + shift[start]);
        if norm <= zero - head {
            candidate[start] = zero - center;
            partial[0] = zero;
        } else if norm > head {
            let projected = half * norm + half * head;
            candidate[start] = projected - center;
            partial[0] = projected / norm;
        } else {
            candidate[start] = head - center;
            partial[0] = F::new(1.0_f32);
        }
    }
    sync_cube();
    let factor = partial[0];
    let mut i = start + 1 + lane;
    while i < end {
        candidate[i] = factor * candidate[i] - rows[i * 3 + 2];
        i += width;
    }
}

#[cube(launch)]
pub(super) fn update<F: Float + LaunchArg>(
    candidate: &[F],
    y: &mut [F],
    weight: F,
    #[comptime] smooth: bool,
) {
    let row = ABSOLUTE_POS;
    if row < y.len() {
        let next = candidate[row];
        y[row] = weight
            * if smooth {
                next
            } else {
                F::new(2.0_f32) * next - y[row]
            };
    }
}
