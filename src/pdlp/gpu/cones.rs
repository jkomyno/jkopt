//! Project disjoint Lorentz blocks and intervening box rows. Short cones
//! share the box launch. A fixed-size plane can reduce medium cones.
//! A long cone gets a workgroup for its scaled norm.

use super::*;
use crate::SecondOrderCone;

const MAX_WIDTH: u32 = 128;
const LONG_TAIL: usize = 512;
const SHORT: usize = 8;

// Each lane writes one scalar. The binary reduction halves its
// stride at every barrier, so round the device limit down.
fn block_width(lanes: u32, shared_elements: usize) -> u32 {
    let limit = shared_elements.min(lanes.min(MAX_WIDTH) as usize);
    limit.checked_ilog2().map_or(0, |power| 1 << power)
}

pub(super) struct Cones<T> {
    // Interleaved first and exclusive last indices. In the scalar pass
    // every member of these blocks, including the head, is marked as tail.
    long: Option<(Buffer<u32>, u32)>,
    medium: Option<(Buffer<u32>, u32)>,
    scalar: bool,
    row_grid: (CubeCount, CubeDim),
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
        let mut medium = Vec::new();
        let hardware = &client.properties().hardware;
        let lanes = hardware.max_units_per_cube.min(hardware.max_cube_dim.0);
        let block = block_width(lanes, hardware.max_shared_memory_size / size_of::<T>());
        let groups = hardware.max_cube_count.0.min(65_535) as usize;
        let width = hardware.plane_size_min;
        let planes = (2..=MAX_WIDTH.min(lanes)).contains(&width)
            && width == hardware.plane_size_max
            && client
                .features()
                .plane
                .contains(cubecl::features::Plane::Ops);

        let threshold = if planes { LONG_TAIL } else { 1024 };

        for cone in cones {
            let range = cone.rows();
            end[range.clone()].fill(1);
            let stop = u32::try_from(range.end).expect("validated CSR row count");

            // Keep the launch within WebGPU's portable per-axis limit.
            let bucket = if range.len() > threshold {
                (block > 1).then_some(&mut long)
            } else if planes && range.len() > SHORT {
                Some(&mut medium)
            } else {
                None
            };

            if let Some(bucket) = bucket
                && bucket.len() / 2 < groups
            {
                bucket.extend([
                    u32::try_from(range.start).expect("validated CSR row count"),
                    stop,
                ]);
                scalar_rows -= range.len();
            } else {
                end[range.start] = stop;
            }
        }

        // An extra launch for just 9–16 row cones cost more than the
        // scalar scan in mixed short workloads on Metal. A uniform
        // plane batch can skip the scalar launch altogether.
        let ranges = medium.as_chunks::<2>().0;

        if scalar_rows != 0 && ranges.iter().all(|[start, end]| end - start <= 16) {
            for &[start, stop] in ranges {
                end[start as usize] = stop;
            }

            medium.clear();
        }

        Some(Self {
            long: (!long.is_empty()).then(|| (Buffer::upload(client, &long), block)),
            medium: (!medium.is_empty()).then(|| (Buffer::upload(client, &medium), width)),
            scalar: scalar_rows != 0,
            row_grid: grid(client, rows),
            end: Buffer::upload(client, &end),
            shift: Buffer::reserve(client, rows),
        })
    }

    pub(super) fn recenter(&mut self, client: &Client, shift: &[f64]) {
        self.shift.write(client, crate::pdlp::engine::cast(shift));
    }

    pub(super) fn dual<M: GpuReal>(
        &self,
        engine: &GpuEngine<T, M>,
        activity: Product<'_, T, M>,
        steps: Steps,
    ) {
        let client = &engine.client;
        let (count, dim) = self.row_grid.clone();
        row_products::launch::<T, M>(
            client,
            count,
            dim,
            activity.ptr.arg(),
            activity.idx.arg(),
            activity.val.arg(),
            activity.vector.arg(),
            engine.candidate_y.arg(),
            activity.summed,
        );

        self.project(
            client,
            &engine.row_data,
            &engine.y,
            &engine.candidate_y,
            steps.dual,
        );
    }

    fn project(
        &self,
        client: &Client,
        rows: &Buffer<T>,
        y: &Buffer<T>,
        candidate: &Buffer<T>,
        sigma: f64,
    ) {
        if let Some((long, width)) = &self.long {
            project_long::launch::<T>(
                client,
                CubeCount::Static(
                    u32::try_from(long.len / 2).expect("bounded block count"),
                    1,
                    1,
                ),
                CubeDim::new_1d(*width),
                long.arg(),
                self.shift.arg(),
                rows.arg(),
                y.arg(),
                candidate.arg(),
                T::from_f64(sigma),
                *width as usize,
            );
        }
        if let Some((ranges, width)) = &self.medium {
            project_plane::launch::<T>(
                client,
                CubeCount::Static(
                    u32::try_from(ranges.len / 2).expect("bounded plane count"),
                    1,
                    1,
                ),
                CubeDim::new_1d(*width),
                ranges.arg(),
                self.shift.arg(),
                rows.arg(),
                y.arg(),
                candidate.arg(),
                T::from_f64(sigma),
            );
        }
        if !self.scalar {
            return;
        }

        let (count, dim) = self.row_grid.clone();
        project::launch::<T>(
            client,
            count,
            dim,
            self.end.arg(),
            self.shift.arg(),
            rows.arg(),
            y.arg(),
            candidate.arg(),
            T::from_f64(sigma),
            T::from_f64(1.0 / sigma),
        );
    }
}

// A u32 row count gives at most 2¹⁶ times the largest tail entry.
// Above this conservative f32 limit divide by a power of two first.
// A reciprocal of a very large component can flush to zero on Metal.
const UNIT: f32 = 131_072.0;
const INV_UNIT: f32 = 1.0 / UNIT;
const SAFE_TAIL: f32 = f32::MAX / UNIT;

#[cube]
fn divisor<F: Float>(largest: F) -> F {
    if largest > F::new(SAFE_TAIL) {
        largest * F::new(INV_UNIT)
    } else {
        largest
    }
}

#[cube]
fn project_head<F: Float>(head: F, largest: F, sum: F) -> (F, F) {
    let zero = F::new(0.0_f32);
    let half = F::new(0.5_f32);
    let one = F::new(1.0_f32);
    let mut factor = one;
    let mut projected = head;
    let mut scale = largest;
    let mut t = head;
    let mut unit = one;
    if largest > F::new(SAFE_TAIL) {
        t = head * F::new(INV_UNIT);
        unit = F::new(UNIT);
        // Undo the smaller divisor, then evaluate the projection
        // in scaled units so the full norm need not be representable.
        scale = largest * F::new(INV_UNIT) * F::new(INV_UNIT);
    }
    let norm = F::sqrt(sum) * scale;
    if norm <= zero - t {
        projected = zero;
        factor = zero;
    } else if norm > t {
        let value = half * norm + half * t;
        projected = value * unit;
        factor = value / norm;
    }
    (projected, factor)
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
                let divisor = divisor::<F>(scale);
                for i in row + 1..end {
                    let ratio = candidate[i] / divisor;
                    norm += ratio * ratio;
                }
            }
            let (projected, factor) = project_head::<F>(candidate[row], scale, norm);
            candidate[row] = projected - rows[row * 3 + 2];
            for i in row + 1..end {
                candidate[i] = factor * candidate[i] - rows[i * 3 + 2];
            }
        }
    }
}

// One native plane handles a cone. Lanes beyond the end contribute zero
// to both reductions. Only lane zero accesses the in-place head.
#[cube(launch)]
fn project_plane<F: Float + LaunchArg>(
    ranges: &[u32],
    shift: &[F],
    rows: &[F],
    y: &[F],
    candidate: &mut [F],
    sigma: F,
) {
    let lane = UNIT_POS_PLANE as usize;
    let width = CUBE_DIM as usize;
    let start = ranges[2 * CUBE_POS] as usize;
    let end = ranges[2 * CUBE_POS + 1] as usize;
    let zero = F::new(0.0_f32);

    let mut scale = zero;
    let mut i = start + 1 + lane;
    while i < end {
        let v = y[i] + rows[3 * i + 2] - sigma * (candidate[i] + shift[i]);
        candidate[i] = v;
        scale = max(scale, F::abs(v));
        i += width;
    }
    let largest = plane_max(scale);
    let mut sum = zero;
    if largest > zero {
        let divisor = divisor::<F>(largest);
        let mut i = start + 1 + lane;
        while i < end {
            let ratio = candidate[i] / divisor;
            sum += ratio * ratio;
            i += width;
        }
    }

    let total = plane_sum(sum);
    let mut factor = zero;
    if lane == 0 {
        let center = rows[3 * start + 2];
        let head = y[start] + center - sigma * (candidate[start] + shift[start]);
        let (projected, multiplier) = project_head::<F>(head, largest, total);
        factor = multiplier;
        candidate[start] = projected - center;
    }
    let shared = plane_broadcast(factor, 0u32);
    let mut i = start + 1 + lane;
    while i < end {
        candidate[i] = shared * candidate[i] - rows[3 * i + 2];
        i += width;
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
        let divisor = divisor::<F>(largest);
        let mut i = start + 1 + lane;
        while i < end {
            let ratio = candidate[i] / divisor;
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
        let center = rows[start * 3 + 2];
        let head = y[start] + center - sigma * (candidate[start] + shift[start]);
        let (projected, multiplier) = project_head::<F>(head, largest, partial[0]);
        candidate[start] = projected - center;
        partial[0] = multiplier;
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

#[cfg(all(test, not(target_family = "wasm")))]
#[path = "../../../benchmarks/harnesses/cone_projection.rs"]
mod cone_projection;

#[test]
fn reductions_fit_both_the_lane_and_shared_storage_limits() {
    assert_eq!(block_width(1024, 1024), 128);
    assert_eq!(block_width(15, 128), 8);
    assert_eq!(block_width(512, 97), 64);
    assert_eq!(block_width(1, 17), 1);
    assert_eq!(block_width(128, 0), 0);
}
