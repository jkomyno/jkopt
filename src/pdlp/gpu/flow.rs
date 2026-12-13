//! One workgroup per independent path, one lane per ending inventory.
//! Both barriers are uniform. A stage reads all prior costs before any
//! lane replaces one of them.

use super::*;

#[cube(launch)]
fn paths(data: &[u32], starts: &[u32], table: &mut [u32], #[comptime] width: usize) {
    let mut previous = Shared::new_slice(width);
    let s = UNIT_POS as usize;
    let path = CUBE_POS as usize;
    let infinity = 1_000_000_000u32;
    previous[s] = if s == 0 { 0u32 } else { infinity };
    sync_cube();
    for i in starts[path] as usize..starts[path + 1] as usize {
        let required = data[6 * i] + s as u32;
        let cap = data[6 * i + 1];
        let mut best = 1_000_000_000u32;
        if s as u32 <= data[6 * i + 5] {
            for k in 0..width {
                if k as u32 <= required && required <= k as u32 + cap {
                    let amount = required - k as u32;
                    let mut v = previous[k] + amount * data[6 * i + 3] + s as u32 * data[6 * i + 4];
                    if amount > 0 {
                        v += data[6 * i + 2];
                    }
                    if v < best {
                        best = v;
                    }
                }
            }
        }
        sync_cube();
        previous[s] = best;
        table[i * width + s] = best;
        sync_cube();
    }
}

pub(crate) async fn solve(
    device: Device,
    data: &[[u32; 6]],
    starts: &[usize],
    width: usize,
) -> Result<Vec<u32>, SettingsError> {
    let client = client(device).await?;
    let params = Buffer::upload(&client, data.as_flattened());
    let offsets = Buffer::upload(
        &client,
        &starts.iter().map(|&i| i as u32).collect::<Vec<_>>(),
    );
    let table = Buffer::<u32>::reserve(&client, data.len() * width);
    paths::launch(
        &client,
        CubeCount::Static((starts.len() - 1) as u32, 1, 1),
        CubeDim::new_1d(width as u32),
        params.arg(),
        offsets.arg(),
        table.arg(),
        width,
    );
    let err = SettingsError::DeviceUnavailable { device };
    let bytes = client
        .read_async(vec![table.handle])
        .await
        .map_err(|_| err.clone())?;
    let values = u32::from_bytes(bytes.first().ok_or_else(|| err.clone())?);
    Ok(values.get(..table.len).ok_or(err)?.to_vec())
}
