//! The GPU engine: the iteration of the CPU engine, written as CubeCL kernels.
//!
//! One source serves every device CubeCL reaches. The kernels follow three
//! constraints that the CPU engine does not have:
//!
//! - **At most seven buffers per kernel.** WebGPU guarantees eight storage
//!   buffers per shader, and CubeCL spends one on scalars and lengths. The
//!   per-variable and per-row problem vectors are therefore interleaved into
//!   one buffer each, and the step that records a candidate is split in two.
//! - **One synchronization per batch.** A plain step is two kernels and reads
//!   nothing back. Only the last step of a batch measures its movement, with
//!   a tree of chunked sums, and its sums and candidate come back in a single
//!   read. Waiting for the device costs far more than the bytes.
//! - **Reductions use the vector precision.** Mixed precision widens
//!   the constraint coefficients before multiplication. Segment products
//!   and restart measurements use the same precision as the iterates.

mod cones;
#[cfg(not(target_family = "wasm"))]
pub(super) mod flow;
#[cfg(feature = "cuda")]
mod multi;
#[cfg(not(target_family = "wasm"))]
pub(super) mod normal;
#[cfg(all(test, not(target_family = "wasm")))]
#[path = "../../benchmarks/harnesses/precision_spmv.rs"]
mod precision_spmv;

#[cfg(feature = "cuda")]
pub(super) use multi::cuda_grid;

use core::marker::PhantomData;

use cubecl::calculate_cube_count_elemwise;
use cubecl::features::TypeUsage;
use cubecl::prelude::*;
use cubecl::server::Handle;
use cubecl::std::tensor::TensorHandle;

use super::engine::{Centered, DeviceFailure, Engine, Movement, Pending, Steps, halpern_weight};
use super::{Device, SettingsError};
use crate::scalar::{Precision, Real};
use crate::sparse::Csr;

/// Elements summed by one invocation of a reduction kernel.
const CHUNK: usize = 64;

/// Rows with more nonzeros than this make a matrix worth splitting.
const LONG_ROW: u32 = 128;

/// A working precision that the kernels can be launched in.
pub(crate) trait GpuReal: Real + Float + CubeElement + LaunchArg<RuntimeArg = Self> {}

impl GpuReal for f32 {}

impl GpuReal for f64 {}

/// The product of row `row` of a matrix with `vector`.
///
/// A split matrix binds its segment products in the vector slot so they
/// keep the accumulator precision even when the matrix entries are narrower.
/// In this case `ptr` indexes segments and `summed` skips the CSR gather.
#[allow(
    clippy::needless_range_loop,
    reason = "kernels index buffers; they cannot iterate over them"
)]
#[cube]
fn row_product<F: Float, M: Float>(
    ptr: &[u32],
    idx: &[u32],
    val: &[M],
    vector: &[F],
    row: usize,
    #[comptime] summed: bool,
) -> F {
    let start = ptr[row] as usize;
    let end = ptr[row + 1] as usize;
    let mut sum = F::new(0.0_f32);
    if summed {
        for k in start..end {
            sum += vector[k];
        }
    } else {
        for k in start..end {
            sum += F::cast_from(val[k]) * vector[idx[k] as usize];
        }
    }
    sum
}

/// The product of each row or segment with `vector`.
#[cube(launch)]
fn row_products<F: Float, M: Float>(
    seg_ptr: &[u32],
    idx: &[u32],
    val: &[M],
    vector: &[F],
    partial: &mut [F],
    #[comptime] summed: bool,
) {
    if ABSOLUTE_POS < partial.len() {
        partial[ABSOLUTE_POS] =
            row_product::<F, M>(seg_ptr, idx, val, vector, ABSOLUTE_POS, summed);
    }
}

/// Form c + Qx before the in-place primal update. Every product must
/// observe the same x, even when Q has off-diagonal entries.
#[cube(launch)]
fn smooth_cost<F: Float>(
    ptr: &[u32],
    idx: &[u32],
    values: &[F],
    x: &[F],
    cols: &[F],
    adjusted: &mut [F],
    #[comptime] summed: bool,
) {
    let col = ABSOLUTE_POS;
    if col < x.len() {
        let curvature = row_product::<F, F>(ptr, idx, values, x, col, summed);
        adjusted[3 * col] = cols[3 * col] + curvature;
        adjusted[3 * col + 1] = cols[3 * col + 1];
        adjusted[3 * col + 2] = cols[3 * col + 2];
    }
}

/// The primal proximal step for one variable. `cols` holds the objective,
/// lower bound and upper bound of each variable, interleaved.
#[cube]
fn primal_proximal<F: Float, M: Float>(
    t_ptr: &[u32],
    t_idx: &[u32],
    t_val: &[M],
    y: &[F],
    cols: &[F],
    x: F,
    col: usize,
    tau: F,
    #[comptime] summed: bool,
) -> F {
    let gradient = cols[col * 3] - row_product::<F, M>(t_ptr, t_idx, t_val, y, col, summed);
    clamp(x - tau * gradient, cols[col * 3 + 1], cols[col * 3 + 2])
}

/// The dual proximal step for one row, written for the full multiplier
/// `center + y` as in the CPU engine. `rows` holds the lower bound, upper
/// bound and dual center of each row, interleaved.
#[cube]
fn dual_proximal<F: Float, M: Float>(
    a_ptr: &[u32],
    a_idx: &[u32],
    a_val: &[M],
    reflected: &[F],
    rows: &[F],
    y: F,
    row: usize,
    sigma: F,
    inv_sigma: F,
    #[comptime] summed: bool,
) -> F {
    let activity = row_product::<F, M>(a_ptr, a_idx, a_val, reflected, row, summed);
    box_proximal::<F>(rows, y, row, activity, sigma, inv_sigma)
}

#[cube]
fn box_proximal<F: Float>(rows: &[F], y: F, row: usize, activity: F, sigma: F, inv_sigma: F) -> F {
    let center = rows[row * 3 + 2];
    let target = activity - (center + y) * inv_sigma;
    let projected = clamp(target, rows[row * 3], rows[row * 3 + 1]);
    let mut proximal = y - sigma * (activity - projected);
    if projected == target {
        proximal = F::new(0.0_f32) - center;
    }
    proximal
}

/// The first correction starts at zero on both sides. The transpose
/// and Hessian products therefore vanish. Reset y in the same dispatch.
#[cube(launch)]
fn start_epoch<F: Float + LaunchArg>(
    cols: &[F],
    x: &mut [F],
    y: &mut [F],
    candidate: &mut [F],
    reflected: &mut [F],
    delta: &mut [F],
    tau: F,
    weight: F,
    #[comptime] smooth: bool,
) {
    let i = ABSOLUTE_POS;
    if i < y.len() {
        y[i] = F::new(0.0_f32);
    }
    // A matrix with no columns has one unused element in each buffer.
    if i < cols.len() / 3 {
        let v = F::new(0.0_f32) - tau * cols[3 * i];
        let proximal = clamp(v, cols[3 * i + 1], cols[3 * i + 2]);
        let mirrored = F::new(2.0_f32) * proximal;
        candidate[i] = proximal;
        delta[i] = proximal;
        reflected[i] = mirrored;
        x[i] = weight * if smooth { proximal } else { mirrored };
    }
}

/// A plain primal step: the reflected point for the dual step, and the next
/// Halpern iterate in place.
#[cube(launch)]
fn primal_step<F: Float + LaunchArg, M: Float>(
    t_ptr: &[u32],
    t_idx: &[u32],
    t_val: &[M],
    y: &[F],
    cols: &[F],
    x: &mut [F],
    reflected: &mut [F],
    tau: F,
    weight: F,
    #[comptime] smooth: bool,
    #[comptime] summed: bool,
) {
    if ABSOLUTE_POS < reflected.len() {
        let old = x[ABSOLUTE_POS];
        let proximal =
            primal_proximal::<F, M>(t_ptr, t_idx, t_val, y, cols, old, ABSOLUTE_POS, tau, summed);
        let mirrored = F::new(2.0_f32) * proximal - old;
        reflected[ABSOLUTE_POS] = mirrored;
        x[ABSOLUTE_POS] = weight * if smooth { proximal } else { mirrored };
    }
}

/// A plain dual step, in place.
#[cube(launch)]
fn dual_step<F: Float + LaunchArg, M: Float>(
    a_ptr: &[u32],
    a_idx: &[u32],
    a_val: &[M],
    reflected: &[F],
    rows: &[F],
    y: &mut [F],
    sigma: F,
    inv_sigma: F,
    weight: F,
    #[comptime] smooth: bool,
    #[comptime] summed: bool,
) {
    if ABSOLUTE_POS < y.len() {
        let old = y[ABSOLUTE_POS];
        let proximal = dual_proximal::<F, M>(
            a_ptr,
            a_idx,
            a_val,
            reflected,
            rows,
            old,
            ABSOLUTE_POS,
            sigma,
            inv_sigma,
            summed,
        );
        y[ABSOLUTE_POS] = weight
            * if smooth {
                proximal
            } else {
                F::new(2.0_f32) * proximal - old
            };
    }
}

/// The first half of a recorded primal step: the candidate, leaving `x`.
#[cube(launch)]
fn primal_candidate<F: Float + LaunchArg, M: Float>(
    t_ptr: &[u32],
    t_idx: &[u32],
    t_val: &[M],
    y: &[F],
    cols: &[F],
    x: &[F],
    candidate: &mut [F],
    tau: F,
    #[comptime] summed: bool,
) {
    if ABSOLUTE_POS < candidate.len() {
        candidate[ABSOLUTE_POS] = primal_proximal::<F, M>(
            t_ptr,
            t_idx,
            t_val,
            y,
            cols,
            x[ABSOLUTE_POS],
            ABSOLUTE_POS,
            tau,
            summed,
        );
    }
}

/// The second half of a recorded primal step: the movement of each variable,
/// the reflected point, and the next Halpern iterate in place.
#[cube(launch)]
fn primal_finish<F: Float + LaunchArg>(
    candidate: &[F],
    x: &mut [F],
    reflected: &mut [F],
    delta: &mut [F],
    weight: F,
    #[comptime] smooth: bool,
) {
    if ABSOLUTE_POS < delta.len() {
        let old = x[ABSOLUTE_POS];
        let proximal = candidate[ABSOLUTE_POS];
        let mirrored = F::new(2.0_f32) * proximal - old;
        delta[ABSOLUTE_POS] = proximal - old;
        reflected[ABSOLUTE_POS] = mirrored;
        x[ABSOLUTE_POS] = weight * if smooth { proximal } else { mirrored };
    }
}

/// The first half of a recorded dual step: the candidate, leaving `y`.
#[cube(launch)]
fn dual_candidate<F: Float + LaunchArg, M: Float>(
    a_ptr: &[u32],
    a_idx: &[u32],
    a_val: &[M],
    reflected: &[F],
    rows: &[F],
    y: &[F],
    candidate: &mut [F],
    sigma: F,
    inv_sigma: F,
    #[comptime] summed: bool,
) {
    if ABSOLUTE_POS < candidate.len() {
        candidate[ABSOLUTE_POS] = dual_proximal::<F, M>(
            a_ptr,
            a_idx,
            a_val,
            reflected,
            rows,
            y[ABSOLUTE_POS],
            ABSOLUTE_POS,
            sigma,
            inv_sigma,
            summed,
        );
    }
}

/// The second half of a recorded dual step. For each row it stores the pair
/// `(Δy², Δy · (A Δx))` and writes the next Halpern iterate in place.
#[cube(launch)]
fn dual_finish<F: Float + LaunchArg, M: Float>(
    a_ptr: &[u32],
    a_idx: &[u32],
    a_val: &[M],
    delta_x: &[F],
    candidate: &[F],
    y: &mut [F],
    movement: &mut [F],
    weight: F,
    #[comptime] smooth: bool,
    #[comptime] summed: bool,
) {
    if ABSOLUTE_POS < y.len() {
        let old = y[ABSOLUTE_POS];
        let proximal = candidate[ABSOLUTE_POS];
        let delta = proximal - old;
        movement[ABSOLUTE_POS * 2] = delta * delta;
        movement[ABSOLUTE_POS * 2 + 1] =
            delta * row_product::<F, M>(a_ptr, a_idx, a_val, delta_x, ABSOLUTE_POS, summed);
        y[ABSOLUTE_POS] = weight
            * if smooth {
                proximal
            } else {
                F::new(2.0_f32) * proximal - old
            };
    }
}

/// Sums of squares over chunks of `input`.
#[allow(
    clippy::needless_range_loop,
    reason = "kernels index buffers; they cannot iterate over them"
)]
#[cube(launch)]
fn sum_squares<F: Float>(input: &[F], output: &mut [F], chunk: u32) {
    if ABSOLUTE_POS < output.len() {
        let start = ABSOLUTE_POS * (chunk as usize);
        let mut end = start + (chunk as usize);
        if end > input.len() {
            end = input.len();
        }
        let mut sum = F::new(0.0_f32);
        for k in start..end {
            sum += input[k] * input[k];
        }
        output[ABSOLUTE_POS] = sum;
    }
}

/// Sums over chunks of `input`, which interleaves `stride` sequences. The
/// output interleaves the same way.
#[cube(launch)]
fn sum_chunks<F: Float>(input: &[F], output: &mut [F], chunk: u32, stride: u32) {
    if ABSOLUTE_POS < output.len() {
        let stride = stride as usize;
        let component = ABSOLUTE_POS % stride;
        let items = input.len() / stride;
        let start = (ABSOLUTE_POS / stride) * (chunk as usize);
        let mut end = start + (chunk as usize);
        if end > items {
            end = items;
        }
        let mut sum = F::new(0.0_f32);
        for k in start..end {
            sum += input[k * stride + component];
        }
        output[ABSOLUTE_POS] = sum;
    }
}

/// A device buffer of `E` and the number of elements it is declared with.
struct Buffer<E> {
    handle: Handle,
    len: usize,
    element: PhantomData<E>,
}

impl<E: CubeElement + Default> Buffer<E> {
    /// Copies `data` to the device. An empty slice becomes one unused
    /// element, since devices reject empty buffers.
    fn upload(client: &Client, data: &[E]) -> Self {
        if data.is_empty() {
            return Self::upload(client, &[E::default()]);
        }
        Self {
            handle: client.create_from_slice(E::as_bytes(data)),
            len: data.len(),
            element: PhantomData,
        }
    }

    /// A buffer of `len` zeros.
    #[cfg(not(target_family = "wasm"))]
    fn zeros(client: &Client, len: usize) -> Self {
        Self::upload(client, &vec![E::default(); len])
    }

    /// Reserves `len` elements with unspecified contents.
    fn reserve(client: &Client, len: usize) -> Self {
        let len = len.max(1);
        Self {
            handle: client.empty(len * size_of::<E>()),
            len,
            element: PhantomData,
        }
    }

    fn arg(&self) -> BufferArg {
        TensorHandle::new_contiguous([self.len], self.handle.clone(), E::cube_type())
            .binding()
            .into_buffer_arg()
    }
}

impl<T: GpuReal> Buffer<T> {
    /// Replace the contents of a session vector without changing its binding.
    fn write(&mut self, client: &Client, values: Vec<T>) {
        debug_assert_eq!(self.len, values.len().max(1));
        if !values.is_empty() {
            client.write(&self.handle, cubecl::bytes::Bytes::from_elems(values));
        }
    }
}

/// Reads buffers back in one synchronization, as `f64`.
#[cfg(any(not(target_family = "wasm"), feature = "cuda"))]
async fn read<T: GpuReal, const N: usize>(
    client: &Client,
    buffers: [&Buffer<T>; N],
) -> Result<[Vec<f64>; N], DeviceFailure> {
    let handles = buffers.iter().map(|buffer| buffer.handle.clone()).collect();
    let read = client.read_async(handles).await;
    let mut bytes = read.map_err(|_| DeviceFailure)?.into_iter();
    let mut values = [const { Vec::new() }; N];

    for (values, buffer) in values.iter_mut().zip(buffers) {
        let bytes = bytes.next().ok_or(DeviceFailure)?;
        let read = T::from_bytes(&bytes)
            .get(..buffer.len)
            .ok_or(DeviceFailure)?;
        *values = read.iter().map(|&value| Real::to_f64(value)).collect();
    }

    Ok(values)
}

/// How many invocations cover `units` elements, and in what grouping.
fn grid(client: &Client, units: usize) -> (CubeCount, CubeDim) {
    let dim = CubeDim::new(client, units);
    (calculate_cube_count_elemwise(client, units, dim), dim)
}

/// A CSR matrix on the device, split when it has long rows.
///
/// A kernel gathers each row in one thread, so a step would take as long as
/// the longest row. A split matrix cuts every row into segments of about the
/// square root of that length. One kernel forms the product of each segment,
/// and the step kernels then add a row's segments instead of gathering.
struct DeviceCsr<T, M = T> {
    ptr: Buffer<u32>,
    idx: Buffer<u32>,
    val: Buffer<M>,
    split: Option<Split<T>>,
}

/// The second level of a split matrix.
struct Split<T> {
    segments: usize,
    /// Where each segment starts among the nonzeros.
    seg_ptr: Buffer<u32>,
    /// Where each row starts among the segments.
    row_seg: Buffer<u32>,
    /// The product of each segment with the vector last multiplied.
    partial: Buffer<T>,
}

/// The buffers from which a kernel forms the products of a matrix's rows
/// with a vector, in the argument order of [`row_product`].
struct Product<'a, T, M = T> {
    ptr: &'a Buffer<u32>,
    idx: &'a Buffer<u32>,
    val: &'a Buffer<M>,
    vector: &'a Buffer<T>,
    summed: bool,
}

impl<T: GpuReal, M: GpuReal> Product<'_, T, M> {
    fn launch(&self, client: &Client, (count, dim): (CubeCount, CubeDim), output: &Buffer<T>) {
        row_products::launch::<T, M>(
            client,
            count,
            dim,
            self.ptr.arg(),
            self.idx.arg(),
            self.val.arg(),
            self.vector.arg(),
            output.arg(),
            self.summed,
        );
    }
}

impl<T: GpuReal, M: GpuReal> DeviceCsr<T, M> {
    fn upload(client: &Client, matrix: &Csr<M>) -> Self {
        Self {
            ptr: Buffer::upload(client, matrix.row_ptr()),
            idx: Buffer::upload(client, matrix.col_idx()),
            val: Buffer::upload(client, matrix.values()),
            split: Split::of(client, matrix.row_ptr()),
        }
    }

    /// Prepares the products of the rows with `vector`: launches the segment
    /// products if the matrix is split, and names what the step kernel reads.
    fn times<'a>(&'a self, client: &Client, vector: &'a Buffer<T>) -> Product<'a, T, M> {
        let Some(split) = &self.split else {
            return Product {
                ptr: &self.ptr,
                idx: &self.idx,
                val: &self.val,
                vector,
                summed: false,
            };
        };
        let (count, dim) = grid(client, split.segments);
        row_products::launch::<T, M>(
            client,
            count,
            dim,
            split.seg_ptr.arg(),
            self.idx.arg(),
            self.val.arg(),
            vector.arg(),
            split.partial.arg(),
            false,
        );
        Product {
            ptr: &split.row_seg,
            idx: &self.idx,
            val: &self.val,
            vector: &split.partial,
            summed: true,
        }
    }
}

impl<T: GpuReal> Split<T> {
    /// Splits the rows that `row_ptr` delimits, if one is longer than
    /// [`LONG_ROW`].
    #[allow(clippy::cast_possible_truncation)]
    fn of(client: &Client, row_ptr: &[u32]) -> Option<Self> {
        let lengths = row_ptr.windows(2).map(|row| row[1] - row[0]);
        let longest = lengths.max().filter(|&longest| longest > LONG_ROW)?;
        let segment = longest.isqrt() + 1;
        let (mut seg_ptr, mut row_seg) = (vec![0_u32], vec![0_u32]);

        for row in row_ptr.windows(2) {
            let mut start = row[0];

            while start < row[1] {
                start = (start + segment).min(row[1]);
                seg_ptr.push(start);
            }
            row_seg.push(seg_ptr.len() as u32 - 1);
        }
        let segments = seg_ptr.len() - 1;
        Some(Self {
            segments,
            seg_ptr: Buffer::upload(client, &seg_ptr),
            row_seg: Buffer::upload(client, &row_seg),
            partial: Buffer::reserve(client, segments),
        })
    }
}

/// The buffers of a tree of chunked sums over `stride` interleaved sequences
/// of `items` elements each. The last level holds one sum per sequence.
struct SumTree<T> {
    levels: Vec<Buffer<T>>,
    items: usize,
    stride: usize,
}

impl<T: GpuReal> SumTree<T> {
    fn new(client: &Client, items: usize, stride: usize) -> Self {
        let mut levels = Vec::new();
        let mut remaining = items;

        loop {
            remaining = remaining.div_ceil(CHUNK);
            levels.push(Buffer::reserve(client, remaining * stride));

            if remaining <= 1 {
                break;
            }
        }
        Self {
            levels,
            items,
            stride,
        }
    }

    /// Reduces `input` to the last level, squaring its elements first when
    /// `squared` is set.
    #[allow(clippy::cast_possible_truncation)]
    fn launch(&self, client: &Client, input: &Buffer<T>, squared: bool) {
        if self.items == 0 {
            return;
        }

        let mut input = input;

        for (depth, output) in self.levels.iter().enumerate() {
            let (count, dim) = grid(client, output.len);

            if squared && depth == 0 {
                sum_squares::launch::<T>(
                    client,
                    count,
                    dim,
                    input.arg(),
                    output.arg(),
                    CHUNK as u32,
                );
            } else {
                sum_chunks::launch::<T>(
                    client,
                    count,
                    dim,
                    input.arg(),
                    output.arg(),
                    CHUNK as u32,
                    self.stride as u32,
                );
            }

            input = output;
        }
    }

    /// The buffer that holds the sums once the device has run the tree.
    fn sums(&self) -> &Buffer<T> {
        &self.levels[self.levels.len() - 1]
    }

    /// The sum of sequence `component`, given the contents of
    /// [`sums`](Self::sums). Zero when there was nothing to sum.
    fn sum(&self, read: &[f64], component: usize) -> f64 {
        if self.items == 0 {
            0.0
        } else {
            read[component]
        }
    }
}

/// Restarted reflected Halpern PDHG with iterates in `T` and constraint entries in `M`.
pub(crate) struct GpuEngine<T, M = T> {
    client: Client,
    rows: usize,
    cols: usize,
    matrix: DeviceCsr<T, M>,
    transpose: DeviceCsr<T, M>,
    /// Scaled symmetric Hessian and the scratch objective with curvature.
    quadratic: Option<(DeviceCsr<T>, Buffer<T>)>,
    cones: Option<cones::Cones<T>>,
    /// Objective, lower bound and upper bound of each variable, interleaved.
    col_data: Buffer<T>,
    /// Lower bound, upper bound and dual center of each row, interleaved.
    row_data: Buffer<T>,
    x: Buffer<T>,
    y: Buffer<T>,
    reflected: Buffer<T>,
    candidate_x: Buffer<T>,
    candidate_y: Buffer<T>,
    delta_x: Buffer<T>,
    /// The pair `(Δy², Δy · (A Δx))` of each row, interleaved.
    row_movement: Buffer<T>,
    primal_sum: SumTree<T>,
    dual_sums: SumTree<T>,
    // Only the roots need separate storage across the two reductions.
    initial_primal: Buffer<T>,
    initial_dual: Buffer<T>,
    /// The candidate as last read back. Every recorded step reads it with
    /// its sums, since one read costs the same synchronization as two.
    host_candidate: (Vec<f64>, Vec<f64>),
    /// Steps taken since the last recentering.
    inner: u32,
}

impl<T: GpuReal, M: GpuReal> GpuEngine<T, M> {
    fn supported(client: &Client) -> bool {
        let properties = client.properties();
        let storage = TypeUsage::Conversion | TypeUsage::Buffer;
        properties.type_usage(M::cube_type()).is_superset(storage)
            && properties
                .type_usage(T::cube_type())
                .is_superset(storage | TypeUsage::Arithmetic)
    }

    /// Loads the scaled matrix onto the device behind `client`. The engine
    /// is unusable until the first recentering supplies the problem vectors.
    pub(crate) fn new(client: Client, scaled_matrix: &Csr<f64>) -> Self {
        let (rows, cols) = (scaled_matrix.nrows(), scaled_matrix.ncols());
        let matrix: Csr<M> = scaled_matrix.cast();
        Self {
            quadratic: None,
            cones: None,
            transpose: DeviceCsr::upload(&client, &matrix.transpose()),
            matrix: DeviceCsr::upload(&client, &matrix),
            col_data: Buffer::reserve(&client, 3 * cols),
            row_data: Buffer::reserve(&client, 3 * rows),
            x: Buffer::reserve(&client, cols),
            y: Buffer::reserve(&client, rows),
            reflected: Buffer::reserve(&client, cols),
            candidate_x: Buffer::reserve(&client, cols),
            candidate_y: Buffer::reserve(&client, rows),
            delta_x: Buffer::reserve(&client, cols),
            row_movement: Buffer::reserve(&client, 2 * rows),
            primal_sum: SumTree::new(&client, cols, 1),
            dual_sums: SumTree::new(&client, rows, 2),
            initial_primal: Buffer::reserve(&client, 1),
            initial_dual: Buffer::reserve(&client, 2),
            host_candidate: (vec![0.0; cols], vec![0.0; rows]),
            rows,
            cols,
            inner: 0,
            client,
        }
    }

    /// Counts the next step and returns its Halpern weight.
    fn next_weight(&mut self) -> T {
        self.inner += 1;
        halpern_weight(self.inner)
    }

    fn step(&mut self, steps: Steps, record: bool) {
        let weight = self.next_weight();

        if self.inner == 1 {
            let (count, dim) = grid(&self.client, self.cols.max(self.rows).max(1));
            start_epoch::launch::<T>(
                &self.client,
                count,
                dim,
                self.col_data.arg(),
                self.x.arg(),
                self.y.arg(),
                self.candidate_x.arg(),
                self.reflected.arg(),
                self.delta_x.arg(),
                T::from_f64(steps.primal),
                weight,
                self.quadratic.is_some(),
            );
        } else if self.cols > 0 {
            let gradient = self.transpose.times(&self.client, &self.y);
            self.primal(steps, weight, gradient, record);
        }
        if self.rows > 0 {
            let activity = self.matrix.times(&self.client, &self.reflected);
            self.dual(steps, weight, activity, record);
        }
    }

    fn primal(&self, steps: Steps, weight: T, gradient: Product<'_, T, M>, record: bool) {
        let client = &self.client;
        let (count, dim) = grid(client, self.cols);
        let cols = if let Some((matrix, adjusted)) = &self.quadratic {
            let q = matrix.times(client, &self.x);
            smooth_cost::launch::<T>(
                client,
                count.clone(),
                dim,
                q.ptr.arg(),
                q.idx.arg(),
                q.val.arg(),
                q.vector.arg(),
                self.col_data.arg(),
                adjusted.arg(),
                q.summed,
            );
            adjusted
        } else {
            &self.col_data
        };

        if record {
            primal_candidate::launch::<T, M>(
                client,
                count.clone(),
                dim,
                gradient.ptr.arg(),
                gradient.idx.arg(),
                gradient.val.arg(),
                gradient.vector.arg(),
                cols.arg(),
                self.x.arg(),
                self.candidate_x.arg(),
                T::from_f64(steps.primal),
                gradient.summed,
            );
            primal_finish::launch::<T>(
                client,
                count,
                dim,
                self.candidate_x.arg(),
                self.x.arg(),
                self.reflected.arg(),
                self.delta_x.arg(),
                weight,
                self.quadratic.is_some(),
            );
        } else {
            primal_step::launch::<T, M>(
                client,
                count,
                dim,
                gradient.ptr.arg(),
                gradient.idx.arg(),
                gradient.val.arg(),
                gradient.vector.arg(),
                cols.arg(),
                self.x.arg(),
                self.reflected.arg(),
                T::from_f64(steps.primal),
                weight,
                self.quadratic.is_some(),
                gradient.summed,
            );
        }
    }

    fn dual(&self, steps: Steps, weight: T, activity: Product<'_, T, M>, record: bool) {
        let client = &self.client;
        let (count, dim) = grid(client, self.rows);

        if let Some(cones) = &self.cones {
            cones.dual(self, activity, steps);

            if !record {
                cones::update::launch::<T>(
                    client,
                    count,
                    dim,
                    self.candidate_y.arg(),
                    self.y.arg(),
                    weight,
                    self.quadratic.is_some(),
                );
                return;
            }
        } else if record {
            dual_candidate::launch::<T, M>(
                client,
                count.clone(),
                dim,
                activity.ptr.arg(),
                activity.idx.arg(),
                activity.val.arg(),
                activity.vector.arg(),
                self.row_data.arg(),
                self.y.arg(),
                self.candidate_y.arg(),
                T::from_f64(steps.dual),
                T::from_f64(1.0 / steps.dual),
                activity.summed,
            );
        } else {
            dual_step::launch::<T, M>(
                client,
                count,
                dim,
                activity.ptr.arg(),
                activity.idx.arg(),
                activity.val.arg(),
                activity.vector.arg(),
                self.row_data.arg(),
                self.y.arg(),
                T::from_f64(steps.dual),
                T::from_f64(1.0 / steps.dual),
                weight,
                self.quadratic.is_some(),
                activity.summed,
            );
            return;
        }
        // The segment products are overwritten here, after the kernel
        // above has been queued to read them.
        let moved = self.matrix.times(client, &self.delta_x);
        dual_finish::launch::<T, M>(
            client,
            count,
            dim,
            moved.ptr.arg(),
            moved.idx.arg(),
            moved.val.arg(),
            moved.vector.arg(),
            self.candidate_y.arg(),
            self.y.arg(),
            self.row_movement.arg(),
            weight,
            self.quadratic.is_some(),
            moved.summed,
        );
    }

    fn reduce_movement(&self) {
        self.primal_sum.launch(&self.client, &self.delta_x, true);
        self.dual_sums
            .launch(&self.client, &self.row_movement, false);
    }

    fn movement(&self, primal: &[f64], dual: &[f64]) -> Movement {
        Movement {
            primal_sq: self.primal_sum.sum(primal, 0),
            dual_sq: self.dual_sums.sum(dual, 0),
            cross: self.dual_sums.sum(dual, 1),
            auxiliary_sq: 0.0,
            auxiliary_cross: 0.0,
        }
    }

    async fn read_movement(&mut self, paired: bool) -> Result<[Movement; 2], DeviceFailure> {
        self.reduce_movement();
        let mut buffers = vec![
            self.primal_sum.sums(),
            self.dual_sums.sums(),
            &self.candidate_x,
            &self.candidate_y,
        ];

        if paired {
            buffers.extend([&self.initial_primal, &self.initial_dual]);
        }

        // Decode directly into the session's candidate storage. In
        // particular, avoid allocating a second pair of large host vectors.
        let handles = buffers
            .into_iter()
            .map(|buffer| buffer.handle.clone())
            .collect();
        let bytes = self
            .client
            .read_async(handles)
            .await
            .map_err(|_| DeviceFailure)?;
        let mut iter = bytes.iter();
        let mut copy = |dest: &mut [f64]| -> Result<(), DeviceFailure> {
            let values = T::from_bytes(iter.next().ok_or(DeviceFailure)?)
                .get(..dest.len())
                .ok_or(DeviceFailure)?;

            for (out, &value) in dest.iter_mut().zip(values) {
                *out = Real::to_f64(value);
            }
            Ok(())
        };

        let mut primal = [0.0];
        let mut dual = [0.0; 2];
        // Empty matrices have a one-element placeholder for each empty buffer.
        let dual_len = if self.rows == 0 { 0 } else { 2 };

        copy(&mut primal)?;
        copy(&mut dual[..dual_len])?;
        copy(&mut self.host_candidate.0)?;
        copy(&mut self.host_candidate.1)?;
        let last = self.movement(&primal, &dual);

        if paired {
            copy(&mut primal)?;
            copy(&mut dual[..dual_len])?;
        }

        Ok([self.movement(&primal, &dual), last])
    }
}

impl<T: GpuReal, M: GpuReal> Engine for GpuEngine<T, M> {
    fn recenter(&mut self, problem: &Centered<'_>) {
        let interleave = |first: &[f64], second: &[f64], third: &[f64]| -> Vec<T> {
            first
                .iter()
                .zip(second)
                .zip(third)
                .flat_map(|((&a, &b), &c)| [a, b, c])
                .map(T::from_f64)
                .collect()
        };

        let client = &self.client;

        if let Some(cones) = &mut self.cones {
            cones.recenter(client, problem.cone_shift);
        }
        self.col_data.write(
            client,
            interleave(problem.objective, problem.var_lower, problem.var_upper),
        );
        self.row_data.write(
            client,
            interleave(problem.row_lower, problem.row_upper, problem.dual_center),
        );
        self.inner = 0;
    }

    fn advance(
        &mut self,
        steps: Steps,
        iterations: u32,
    ) -> Pending<'_, Result<Movement, DeviceFailure>> {
        for k in 1..=iterations {
            self.step(steps, k == iterations);
        }

        Box::pin(async move { Ok(self.read_movement(false).await?[1]) })
    }

    fn advance_epoch(
        &mut self,
        steps: Steps,
        following: u32,
    ) -> Option<Pending<'_, Result<[Movement; 2], DeviceFailure>>> {
        self.step(steps, true);
        self.reduce_movement();

        // Preserve just three scalars. All intermediate levels can be
        // overwritten as soon as the first reduction has been queued.
        core::mem::swap(
            self.primal_sum.levels.last_mut().expect("root"),
            &mut self.initial_primal,
        );
        core::mem::swap(
            self.dual_sums.levels.last_mut().expect("root"),
            &mut self.initial_dual,
        );

        for k in 1..=following {
            self.step(steps, k == following);
        }
        Some(Box::pin(self.read_movement(true)))
    }

    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) {
        x.copy_from_slice(&self.host_candidate.0);
        y.copy_from_slice(&self.host_candidate.1);
    }
}

/// The client of the default wgpu device.
///
/// A browser cannot bring a device up without yielding to its event loop,
/// so there the setup is awaited here. Elsewhere CubeCL does it on first use.
#[cfg(feature = "wgpu")]
async fn wgpu_client() -> Option<Client> {
    use cubecl::wgpu::WgpuDeviceKind;

    #[cfg(not(target_family = "wasm"))]
    {
        let device = cubecl::Device::wgpu(WgpuDeviceKind::DefaultDevice).ok()?;
        Some(device.client())
    }
    #[cfg(target_family = "wasm")]
    {
        use cubecl::wgpu::{AutoGraphicsApi, WgpuDevice, WgpuInitError, try_init_setup_async};

        let device = WgpuDevice::new(WgpuDeviceKind::DefaultDevice);
        let setup = try_init_setup_async::<AutoGraphicsApi>(&device, Default::default()).await;
        match setup {
            // A second session finds the device already registered.
            Ok(_) | Err(WgpuInitError::Registration { .. }) => {
                Some(cubecl::Device::Wgpu(device).client())
            }
            Err(_) => None,
        }
    }
}

pub(super) async fn client(device: Device) -> Result<Client, SettingsError> {
    let unavailable = SettingsError::DeviceUnavailable { device };
    let client = match device {
        #[cfg(feature = "wgpu")]
        Device::Wgpu => wgpu_client().await.ok_or(unavailable)?,
        #[cfg(feature = "cuda")]
        Device::Cuda => cubecl::Device::cuda(0).map_err(|_| unavailable)?.client(),
        _ => return Err(unavailable),
    };
    Ok(client)
}

/// Builds the engine for `device`, which is not the CPU.
///
/// # Errors
///
/// Fails when this build has no support for the device, the machine has no
/// such device, or the device cannot compute in `precision`.
pub(crate) async fn engine(
    scaled_matrix: &Csr<f64>,
    quadratic: Option<&Csr<f64>>,
    cones: &[crate::SecondOrderCone],
    device: Device,
    precision: Precision,
) -> Result<Box<dyn Engine>, SettingsError> {
    let client = client(device).await?;

    fn checked<T: GpuReal, M: GpuReal>(
        client: Client,
        scaled_matrix: &Csr<f64>,
        quadratic: Option<&Csr<f64>>,
        cones: &[crate::SecondOrderCone],
        device: Device,
        precision: Precision,
    ) -> Result<Box<dyn Engine>, SettingsError> {
        if GpuEngine::<T, M>::supported(&client) {
            let mut engine = GpuEngine::<T, M>::new(client, scaled_matrix);
            engine.cones = cones::Cones::new(&engine.client, engine.rows, cones);
            engine.quadratic = quadratic.map(|q| {
                (
                    DeviceCsr::upload(&engine.client, &q.cast()),
                    Buffer::reserve(&engine.client, 3 * engine.cols),
                )
            });
            Ok(Box::new(engine))
        } else {
            Err(SettingsError::PrecisionUnsupported { device, precision })
        }
    }

    match precision {
        Precision::F32 => {
            checked::<f32, f32>(client, scaled_matrix, quadratic, cones, device, precision)
        }
        Precision::F64 => {
            checked::<f64, f64>(client, scaled_matrix, quadratic, cones, device, precision)
        }
        Precision::Mixed => {
            checked::<f64, f32>(client, scaled_matrix, quadratic, cones, device, precision)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::engine::testing::{Random, Vectors};
    use crate::pdlp::engine::{CpuEngine, block_on};

    fn close(found: f64, expected: f64, tolerance: f64, what: &str) {
        assert!(
            (found - expected).abs() <= tolerance * (1.0 + expected.abs()),
            "{what}: device {found}, host {expected}"
        );
    }

    /// Advances both engines by `iterations` and compares what they report.
    fn advance_both<T: GpuReal, M: GpuReal>(
        gpu: &mut GpuEngine<T, M>,
        cpu: &mut CpuEngine<T>,
        iterations: u32,
        tolerance: f64,
    ) {
        let steps = Steps {
            primal: 0.11,
            dual: 0.07,
            auxiliary: 0.0,
        };
        let on_device = block_on(gpu.advance(steps, iterations)).expect("the device answers");
        let on_host = block_on(cpu.advance(steps, iterations)).expect("the host answers");
        close(
            on_device.primal_sq,
            on_host.primal_sq,
            tolerance,
            "primal movement",
        );
        close(
            on_device.dual_sq,
            on_host.dual_sq,
            tolerance,
            "dual movement",
        );
        close(on_device.cross, on_host.cross, tolerance, "cross movement");

        let (cols, rows) = (gpu.cols, gpu.rows);
        let (mut x, mut y) = (vec![0.0; cols], vec![0.0; rows]);
        let (mut host_x, mut host_y) = (vec![0.0; cols], vec![0.0; rows]);
        gpu.read_candidate(&mut x, &mut y);
        cpu.read_candidate(&mut host_x, &mut host_y);

        for (index, (found, expected)) in x.iter().zip(&host_x).enumerate() {
            close(*found, *expected, tolerance, &format!("x[{index}]"));
        }

        for (index, (found, expected)) in y.iter().zip(&host_y).enumerate() {
            close(*found, *expected, tolerance, &format!("y[{index}]"));
        }
    }

    fn compare_steps<T: GpuReal, M: GpuReal>(client: &Client, tolerance: f64) {
        // The second shape needs three levels of sums and several workgroups.
        // The last two have rows, then columns, long enough to be split.
        for (rows, cols, per_row) in [
            (37, 53, 4),
            (4_500, 5_000, 4),
            (6, 3_000, 700),
            (2_000, 5, 3),
        ] {
            let mut random = Random(0x9E37_79B9_7F4A_7C15 ^ rows as u64);
            let matrix = random.matrix(rows, cols, per_row);
            let split = |matrix: &Csr<f64>| {
                let longest = matrix.row_ptr().windows(2).map(|row| row[1] - row[0]).max();
                longest > Some(LONG_ROW)
            };
            assert_eq!(split(&matrix), per_row > 4, "rows are split when long");
            assert_eq!(split(&matrix.transpose()), cols == 5, "columns likewise");
            let mut gpu = GpuEngine::<T, M>::new(client.clone(), &matrix);
            let rounded = matrix.cast::<M>().cast::<f64>();
            let mut cpu = CpuEngine::<T>::new(&rounded, 1).expect("one thread");

            for _ in 0..2 {
                let vectors = Vectors::random(&mut random, rows, cols);
                gpu.recenter(&vectors.centered());
                cpu.recenter(&vectors.centered());

                let steps = Steps {
                    primal: 0.11,
                    dual: 0.07,
                    auxiliary: 0.0,
                };
                let pair = block_on(gpu.advance_epoch(steps, 8).expect("combined check"))
                    .expect("the device answers");

                for (actual, count) in pair.into_iter().zip([1, 8]) {
                    let expected = block_on(cpu.advance(steps, count)).expect("CPU");
                    close(
                        actual.primal_sq,
                        expected.primal_sq,
                        tolerance,
                        "paired primal",
                    );
                    close(actual.dual_sq, expected.dual_sq, tolerance, "paired dual");
                    close(actual.cross, expected.cross, tolerance, "paired cross");
                }

                // Compare against the original sequence on the same GPU.
                // Long split rows can amplify CPU/GPU rounding over many steps.
                let paired = gpu.host_candidate.clone();
                gpu.recenter(&vectors.centered());
                let _ = block_on(gpu.advance(steps, 1)).expect("first");
                let _ = block_on(gpu.advance(steps, 8)).expect("following");
                assert_eq!(paired, gpu.host_candidate);

                gpu.recenter(&vectors.centered());
                cpu.recenter(&vectors.centered());

                for iterations in [1, 1, 6] {
                    advance_both(&mut gpu, &mut cpu, iterations, tolerance);
                }

                // Recenter over nonzero iterates, this time without a
                // recorded first step.
                gpu.recenter(&vectors.centered());
                cpu.recenter(&vectors.centered());
                advance_both(&mut gpu, &mut cpu, 4, tolerance);
            }
        }
    }

    fn check_mixed(client: &Client) {
        compare_steps::<f64, f32>(client, 1e-10);

        // Only the first coefficient rounds away its low bits. The vector
        // perturbation and the middle coefficient survive the cancellation
        // even when separate segments hold the positive and negative terms.
        let small = 2_f64.powi(-30);

        for n in [3, 257] {
            let entries = (0..n).map(|j| {
                let value = match j {
                    0 => 1. + small,
                    1 => small,
                    _ if j == n - 1 => -1.,
                    _ => 1.,
                };

                (0, j, value)
            });
            let matrix = Csr::from_triplets(1, n, entries).unwrap();
            let mut gpu = GpuEngine::<f64, f32>::new(client.clone(), &matrix);

            let mut objective = vec![0.; n];
            objective[0] = -1. - 2. * small;
            objective[1] = -1.;
            objective[n - 1] = -1.;
            gpu.recenter(&Centered {
                objective: &objective,
                var_lower: &vec![0.; n],
                var_upper: &vec![1.; n],
                row_lower: &[0.],
                row_upper: &[0.],
                dual_center: &[0.],
                cone_shift: &[],
            });

            let steps = Steps {
                primal: 0.5,
                dual: 1. / 1024.,
                auxiliary: 0.,
            };
            let movement = block_on(gpu.advance(steps, 1)).unwrap();

            let mut x = vec![0.; n];
            let mut y = [0.];
            gpu.read_candidate(&mut x, &mut y);
            assert_eq!(x[0], 0.5 + small, "width {n}");
            assert_eq!(y[0], -3. * small * steps.dual, "width {n}");
            assert_eq!(movement.cross, y[0] * 1.5 * small, "width {n}");
        }
    }

    #[cfg(feature = "wgpu")]
    #[test]
    fn steps_match_the_cpu_engine_in_single_precision() {
        let client = cubecl::Device::wgpu(cubecl::wgpu::WgpuDeviceKind::DefaultDevice)
            .expect("a wgpu device")
            .client();
        compare_steps::<f32, f32>(&client, 1e-4);
    }

    #[cfg(feature = "wgpu")]
    #[test]
    fn mixed_steps_require_double_precision_on_wgpu() {
        let client = cubecl::Device::wgpu(cubecl::wgpu::WgpuDeviceKind::DefaultDevice)
            .expect("a wgpu device")
            .client();

        if GpuEngine::<f64, f32>::supported(&client) {
            check_mixed(&client);

            crate::pdlp::precision::check_permutations(Device::Wgpu);
        } else {
            let matrix = Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap();
            let requested = Precision::Mixed;
            let result = block_on(engine(&matrix, None, &[], Device::Wgpu, requested));
            assert!(matches!(
                result,
                Err(SettingsError::PrecisionUnsupported {
                    device: Device::Wgpu,
                    precision: Precision::Mixed,
                })
            ));
        }
    }

    #[cfg(feature = "cuda")]
    #[test]
    #[ignore = "requires an NVIDIA device with double precision"]
    fn mixed_steps_cuda() {
        check_mixed(&cubecl::Device::cuda(0).expect("a CUDA device").client());

        crate::pdlp::precision::check_permutations(Device::Cuda);
    }

    #[test]
    #[ignore = "requires --features wgpu,cubecl/cpu"]
    fn mixed_steps_cubecl_cpu() {
        check_mixed(&cubecl::Device::cpu().expect("CubeCL CPU runtime").client());
    }
}
