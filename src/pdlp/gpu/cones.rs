//! Project disjoint Lorentz blocks and intervening box rows in one launch.
//! One invocation owns each cone. All rows gather in parallel before that
//! launch, so a long sparse row still benefits from the segmented product.

use super::*;
use crate::SecondOrderCone;

pub(super) struct Cones<T> {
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

        for block in cones {
            let range = block.rows();
            end[range.clone()].fill(1);
            end[range.start] = u32::try_from(range.end).expect("validated CSR row count");
        }
        Some(Self {
            end: Buffer::upload(client, &end),
            shift: Buffer::reserve(client, rows),
        })
    }

    pub(super) fn recenter(&mut self, client: &Client, shift: &[f64]) {
        self.shift = Buffer::upload(client, &crate::pdlp::engine::cast(shift));
    }

    pub(super) fn dual(&self, engine: &GpuEngine<T>, activity: Product<'_, T>, steps: Steps) {
        let client = &engine.client;
        let (count, dim) = grid(client, engine.rows);
        row_products::launch::<T>(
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
