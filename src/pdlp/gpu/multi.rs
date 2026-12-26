//! CUDA tiles replicate x down a grid column and y across a grid row.
//! Summing the products before projection keeps each replica identical.

use core::ops::Range;
use std::sync::Mutex;

use cubecl::device::DeviceId;
use cubecl::device_handle::DeviceHandle;
use cubecl::server::{ReduceOperation, Server};

use super::*;
use crate::pdlp::partition::Layout;

pub(in crate::pdlp) fn cuda_grid(
    matrix: &Csr<f64>,
    device: Device,
    precision: Precision,
    layout: &Layout,
) -> Result<Box<dyn Engine>, SettingsError> {
    let count = layout.rows.len() * layout.cols.len();
    let unavailable = SettingsError::DeviceUnavailable { device };
    let devices = (0..count)
        .map(|i| cubecl::Device::cuda(i).map_err(|_| unavailable.clone()))
        .collect::<Result<Vec<_>, _>>()?;
    let clients: Vec<_> = devices.iter().map(cubecl::Device::client).collect();

    if count > 1
        && (DeviceHandle::<dyn Server>::is_blocking()
            || clients.iter().any(|client| !client.has_device_transport()))
    {
        return Err(unavailable);
    }

    match precision {
        Precision::F32 => build::<f32>(matrix, device, layout, clients),
        Precision::F64 => build::<f64>(matrix, device, layout, clients),
        Precision::Mixed => Err(SettingsError::PrecisionUnsupported { device, precision }),
    }
}

fn build<T: GpuReal>(
    matrix: &Csr<f64>,
    device: Device,
    layout: &Layout,
    clients: Vec<Client>,
) -> Result<Box<dyn Engine>, SettingsError> {
    let width = layout.cols.len();
    let ids: Vec<_> = clients
        .iter()
        .map(|client| client.service_id().device)
        .collect();

    let mut tiles = Vec::with_capacity(clients.len());

    for (ordinal, client) in clients.into_iter().enumerate() {
        if !client.properties().supports_type(T::cube_type()) {
            return Err(SettingsError::PrecisionUnsupported {
                device,
                precision: T::PRECISION,
            });
        }

        let (i, j) = (ordinal / width, ordinal % width);
        let (rows, cols) = (layout.rows[i].clone(), layout.cols[j].clone());
        let column = ids[j..].iter().step_by(width).copied().collect();
        let row = ids[i * width..(i + 1) * width].to_vec();
        tiles.push(Tile::<T> {
            gradient: Exchange::new(&client, column, cols.len()),
            activity: Exchange::new(&client, row, rows.len()),
            local: GpuEngine::new(client, &layout.tile(matrix, i, j)?),
            rows,
            cols,
        });
    }
    Ok(Box::new(CudaGrid { tiles, inner: 0 }))
}

struct Exchange<T> {
    members: Vec<DeviceId>,
    partial: Buffer<T>,
    sum: Buffer<T>,
    offsets: Buffer<u32>,
}

impl<T: GpuReal> Exchange<T> {
    fn new(client: &Client, members: Vec<DeviceId>, len: usize) -> Option<Self> {
        // A singleton keeps the fused matrix product in the projection kernel.
        (members.len() > 1).then(|| Self {
            members,
            partial: Buffer::reserve(client, len),
            sum: Buffer::reserve(client, len),
            offsets: Buffer::upload(client, &(0..=len as u32).collect::<Vec<_>>()),
        })
    }

    fn start(&self, client: &Client, product: Product<'_, T>) {
        product.launch(client, grid(client, self.partial.len), &self.partial);
        client.clone().all_reduce(
            self.partial.handle.clone(),
            self.sum.handle.clone(),
            T::cube_type(),
            self.members.clone(),
            ReduceOperation::Sum,
        );
        // This queues a stream dependency and flushes this rank's submissions.
        // Flush every rank before any subsequent launch can wait on a peer.
        client.sync_collective();
    }

    fn product<'a>(&'a self, matrix: &'a DeviceCsr<T>) -> Product<'a, T> {
        // The reduced product has exactly one segment per output element.
        Product {
            ptr: &self.offsets,
            idx: &matrix.idx,
            val: &matrix.val,
            vector: &self.sum,
            summed: true,
        }
    }
}

struct Tile<T> {
    rows: Range<usize>,
    cols: Range<usize>,
    local: GpuEngine<T>,
    gradient: Option<Exchange<T>>,
    activity: Option<Exchange<T>>,
}

struct CudaGrid<T> {
    tiles: Vec<Tile<T>>,
    inner: u32,
}

impl<T: GpuReal> CudaGrid<T> {
    fn step(&mut self, steps: Steps, record: bool) {
        self.inner += 1;
        let weight = halpern_weight(self.inner);

        for tile in &self.tiles {
            let e = &tile.local;

            if let Some(exchange) = &tile.gradient {
                exchange.start(&e.client, e.transpose.times(&e.client, &e.y));
            }
        }
        for tile in &self.tiles {
            let e = &tile.local;
            let product = match &tile.gradient {
                Some(exchange) => exchange.product(&e.transpose),
                None => e.transpose.times(&e.client, &e.y),
            };
            e.primal(steps, weight, product, record);

            if let Some(exchange) = &tile.activity {
                exchange.start(&e.client, e.matrix.times(&e.client, &e.reflected));
            }
        }

        for tile in &self.tiles {
            let e = &tile.local;
            let product = match &tile.activity {
                Some(exchange) => exchange.product(&e.matrix),
                None => e.matrix.times(&e.client, &e.reflected),
            };
            e.dual(steps, weight, product, record);
        }
    }
}

impl<T: GpuReal> Engine for CudaGrid<T> {
    fn recenter(&mut self, problem: &Centered<'_>) {
        self.inner = 0;

        for tile in &mut self.tiles {
            let e = &mut tile.local;
            e.recenter(&Centered {
                objective: &problem.objective[tile.cols.clone()],
                var_lower: &problem.var_lower[tile.cols.clone()],
                var_upper: &problem.var_upper[tile.cols.clone()],
                row_lower: &problem.row_lower[tile.rows.clone()],
                row_upper: &problem.row_upper[tile.rows.clone()],
                dual_center: &problem.dual_center[tile.rows.clone()],
                cone_shift: &[],
            });

            // Grid steps exchange local gradients before calling primal
            // directly. They bypass the single-device start_epoch kernel.
            e.x.write(&e.client, vec![T::ZERO; e.cols]);
            e.y.write(&e.client, vec![T::ZERO; e.rows]);
        }
    }

    fn advance(
        &mut self,
        steps: Steps,
        iterations: u32,
    ) -> Pending<'_, Result<Movement, DeviceFailure>> {
        Box::pin(async move {
            // CubeCL shares communicators across sessions. Every rank must
            // submit collectives in the same order across host threads.
            static SUBMIT: Mutex<()> = Mutex::new(());
            {
                let _submission = SUBMIT.lock().map_err(|_| DeviceFailure)?;

                for k in 1..=iterations {
                    self.step(steps, k == iterations);
                }
            }

            let mut total = Movement {
                primal_sq: 0.,
                dual_sq: 0.,
                cross: 0.,
                auxiliary_sq: 0.0,
                auxiliary_cross: 0.0,
            };

            for tile in &mut self.tiles {
                let part = tile.local.read_movement(false).await?[1];

                // Norms count each replica once. Every tile contributes its
                // own Δyᵢᵀ Aᵢⱼ Δxⱼ to the cross term.
                if tile.rows.start == 0 {
                    total.primal_sq += part.primal_sq;
                }

                if tile.cols.start == 0 {
                    total.dual_sq += part.dual_sq;
                }

                total.cross += part.cross;
            }
            Ok(total)
        })
    }

    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) {
        for tile in &self.tiles {
            if tile.rows.start == 0 {
                x[tile.cols.clone()].copy_from_slice(&tile.local.host_candidate.0);
            }
            if tile.cols.start == 0 {
                y[tile.rows.clone()].copy_from_slice(&tile.local.host_candidate.1);
            }
        }
    }
}
