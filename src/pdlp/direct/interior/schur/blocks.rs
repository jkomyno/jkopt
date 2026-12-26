//! Numeric LDLᵀ for the wide supernodes in separator-ordered LPs.
//!
//! The sparse solve still uses faer's symbolic factor and column-major panel
//! layout. Its general matrix products can allocate packed operands on each
//! call. Pack the two operands once per update into reusable buffers and
//! subtract each output tile directly from the lower triangle.

use super::{Factorization, SparseColMat};
use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::ldlt::factor;
use faer::sparse::linalg::cholesky::{SymbolicCholesky, SymbolicCholeskyRaw};
use faer::{MatMut, MatRef, Par};

// Keep the diagonal factorization in faer's unblocked kernel. The remaining
// rectangular products accumulate eight rows by four columns at a time.
const PANEL: usize = 16;
const ROWS: usize = 8;
const COLS: usize = 4;

fn product(left: &[[f64; ROWS]], right: &[[f64; COLS]]) -> [[f64; ROWS]; COLS] {
    let mut tile = [[0.; ROWS]; COLS];

    for (a, b) in left.iter().zip(right) {
        for (c, &value) in tile.iter_mut().zip(b) {
            for (x, &y) in c.iter_mut().zip(a) {
                *x = y.mul_add(value, *x);
            }
        }
    }

    tile
}

pub(super) struct Blocks {
    // One destination in the permuted factor per upper-triangle input value.
    slots: Vec<usize>,
    incoming: Vec<Vec<Update>>,
    lookup: Vec<usize>,
    destination: Vec<usize>,
    scratch: Scratch,
}

// A previous panel contributes to a contiguous slice of its sorted row
// pattern. Only the leading `cols` of that slice are columns of this panel.
#[derive(Clone, Copy)]
struct Update {
    source: usize,
    skip: usize,
    cols: usize,
}

struct Scratch {
    scaled: Vec<[f64; ROWS]>,
    right: Vec<[f64; COLS]>,
}

impl Blocks {
    pub(super) fn allocate(
        symbolic: SymbolicCholesky<usize>,
        matrix: &SparseColMat<usize, f64>,
    ) -> (Factorization, Option<Self>) {
        let SymbolicCholeskyRaw::Supernodal(f) = symbolic.raw() else {
            return (Factorization::allocate(symbolic), None);
        };

        let Some((_, inverse)) = symbolic.perm().map(|p| p.arrays()) else {
            return (Factorization::allocate(symbolic), None);
        };

        let mut lookup = vec![0; f.nrows()];

        let mut incoming = vec![Vec::new(); f.n_supernodes()];
        let solve = symbolic.solve_in_place_scratch::<f64>(1, Par::Seq);
        let diagonal =
            factor::cholesky_in_place_scratch::<f64>(PANEL, Par::Seq, Default::default());

        let mut max_rows = 0;
        let mut max_width = 0;
        let mut max_right = 0;

        for (s, (&start, &end)) in f
            .supernode_begin()
            .iter()
            .zip(f.supernode_end())
            .enumerate()
        {
            lookup[start..end].fill(s);
            let width = end - start;
            let rows = f.supernode(s).pattern().len();
            max_rows = max_rows.max(rows + width);
            max_width = max_width.max(width);
            // Diagonal updates use only the preceding columns of this panel.
            max_right = max_right.max(width * width.min(PANEL).div_ceil(COLS));
        }

        // Group the trailing rows by destination supernode once. The lookup can
        // then be reused for each panel's global-to-local row map.
        for source in 0..f.n_supernodes() {
            let node = f.supernode(source);
            let width = f.supernode_end()[source] - node.start();
            let mut skip = 0;

            for rows in node.pattern().chunk_by(|&a, &b| lookup[a] == lookup[b]) {
                let cols = rows.len();
                incoming[lookup[rows[0]]].push(Update { source, skip, cols });
                max_right = max_right.max(width * cols.div_ceil(COLS));
                skip += cols;
            }
        }

        let mut slots = Vec::with_capacity(matrix.val().len());

        for j in 0..matrix.ncols() {
            for &i in &matrix.row_idx()[matrix.col_range(j)] {
                let col = inverse[i].min(inverse[j]);
                let row = inverse[i].max(inverse[j]);
                let s = lookup[col];
                let node = f.supernode(s);
                let end = f.supernode_end()[s];
                let width = end - node.start();
                let local = if row < end {
                    row - node.start()
                } else {
                    let index = node.pattern().partition_point(|&r| r < row);
                    debug_assert_eq!(node.pattern().get(index), Some(&row));
                    width + index
                };
                slots.push(
                    f.col_ptr_for_val()[s]
                        + (col - node.start()) * (width + node.pattern().len())
                        + local,
                );
            }
        }

        let blocks = Self {
            slots,
            incoming,
            lookup,
            destination: vec![0; max_rows],
            scratch: Scratch {
                scaled: vec![[0.; ROWS]; max_width],
                right: vec![[0.; COLS]; max_right],
            },
        };

        let values = vec![0.; symbolic.len_val()];

        (
            Factorization {
                symbolic,
                values,
                workspace: MemBuffer::new(solve.or(diagonal)),
            },
            Some(blocks),
        )
    }

    pub(super) fn refactor(
        &mut self,
        factor: &mut Factorization,
        matrix: &SparseColMat<usize, f64>,
    ) -> Option<()> {
        let SymbolicCholeskyRaw::Supernodal(f) = factor.symbolic.raw() else {
            return None;
        };
        let ptr = f.col_ptr_for_val();

        factor.values.fill(0.);

        for (&slot, &value) in self.slots.iter().zip(matrix.val()) {
            factor.values[slot] = value;
        }

        for (s, sources) in self.incoming.iter().enumerate() {
            let node = f.supernode(s);
            let end = f.supernode_end()[s];
            let width = end - node.start();
            let stride = width + node.pattern().len();
            let (factors, tail) = factor.values.split_at_mut(ptr[s]);
            let mut panel = MatMut::from_column_major_slice_mut(
                &mut tail[..ptr[s + 1] - ptr[s]],
                stride,
                width,
            );

            for (i, &row) in node.pattern().iter().enumerate() {
                self.lookup[row] = width + i;
            }

            for update in sources {
                let d = update.source;
                let source = f.supernode(d);
                let depth = f.supernode_end()[d] - source.start();
                let l = MatRef::from_column_major_slice(
                    &factors[ptr[d]..ptr[d + 1]],
                    depth + source.pattern().len(),
                    depth,
                );

                let rows = &source.pattern()[update.skip..];
                let dest = &mut self.destination[..rows.len()];

                for (offset, &row) in dest.iter_mut().zip(rows) {
                    *offset = if row < end {
                        row - node.start()
                    } else {
                        self.lookup[row]
                    };
                }

                self.scratch
                    .update(panel.as_mut(), l, depth + update.skip, dest, update.cols);
            }

            self.scratch.factor_panel(
                &mut tail[..ptr[s + 1] - ptr[s]],
                &mut self.destination[..stride],
                &mut factor.workspace,
            )?;
        }
        Some(())
    }
}

impl Scratch {
    // Each diagonal block first receives contributions from all preceding
    // columns of this panel, just as a panel receives its predecessor updates.
    fn factor_panel(
        &mut self,
        values: &mut [f64],
        identity: &mut [usize],
        workspace: &mut MemBuffer,
    ) -> Option<()> {
        let stride = identity.len();
        let width = values.len() / stride;

        for (i, p) in identity.iter_mut().enumerate() {
            *p = i;
        }

        for offset in (0..width).step_by(PANEL) {
            let width = PANEL.min(width - offset);
            let (done, tail) = values.split_at_mut(offset * stride);
            let values = &mut tail[..width * stride];
            let mut block =
                MatMut::from_column_major_slice_mut(values, stride, width).get_mut(offset.., ..);

            if offset > 0 {
                let l = MatRef::from_column_major_slice(done, stride, offset);
                self.update(
                    block.as_mut(),
                    l,
                    offset,
                    &identity[..stride - offset],
                    width,
                );
            }
            let top = block.get_mut(..width, ..);

            factor::cholesky_in_place(
                top,
                Default::default(),
                Par::Seq,
                MemStack::new(workspace),
                Default::default(),
            )
            .ok()?;

            if stride == offset + width {
                continue;
            }

            // Solve X Lᵀ = B below the diagonal before scaling by D⁻¹.
            // Keep X intact until all columns have used it.
            for j in 1..width {
                let (solved, remaining) = values.split_at_mut(j * stride);
                let column = &mut remaining[offset + width..stride];

                for prior in solved.chunks_exact(stride) {
                    let weight = -prior[offset + j];

                    for (dst, &x) in column.iter_mut().zip(&prior[offset + width..]) {
                        *dst = weight.mul_add(x, *dst);
                    }
                }
            }

            for (j, column) in values.chunks_exact_mut(stride).enumerate() {
                let scale = column[offset + j].recip();

                for x in &mut column[offset + width..] {
                    *x *= scale;
                }
            }
        }
        Some(())
    }

    // Subtract L D Lᵀ at the rows in dest and columns in dest[..cols].
    // Only the populated part of each tile enters the result.
    fn update(
        &mut self,
        mut panel: MatMut<'_, f64>,
        l: MatRef<'_, f64>,
        start: usize,
        dest: &[usize],
        cols: usize,
    ) {
        let depth = l.ncols();
        let input = l.get(start.., ..);
        let right = &mut self.right[..cols.div_ceil(COLS) * depth];

        for (j, chunk) in right.chunks_exact_mut(depth).enumerate() {
            let j = j * COLS;
            let n = (cols - j).min(COLS);

            for (k, b) in chunk.iter_mut().enumerate() {
                for c in 0..n {
                    b[c] = input[(j + c, k)];
                }
            }
        }
        let left = &mut self.scaled[..depth];

        for i in (0..dest.len()).step_by(ROWS) {
            let m = ROWS.min(dest.len() - i);

            for (k, a) in left.iter_mut().enumerate() {
                let diag = l[(k, k)];

                for r in 0..m {
                    a[r] = input[(i + r, k)] * diag;
                }
            }
            for (j, chunk) in right
                .chunks_exact(depth)
                .take((i + m).div_ceil(COLS))
                .enumerate()
            {
                let out = product(left, chunk);
                let j = j * COLS;

                for (c, values) in out.iter().take(cols - j).enumerate() {
                    let column = dest[j + c];

                    for r in (j + c).saturating_sub(i)..m {
                        panel[(dest[i + r], column)] -= values[r];
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use faer::perm::PermRef;
    use faer::sparse::Triplet;
    use faer::sparse::linalg::cholesky::SymmetricOrdering;

    #[test]
    fn refactors_permuted_dense_blocks_with_partial_tiles() {
        let n = 263;
        let order: Vec<_> = (129..n).chain(0..129).collect();

        let mut inverse = vec![0; n];

        for (i, &j) in order.iter().enumerate() {
            inverse[j] = i;
        }
        let perm = PermRef::new_checked(&order, &inverse, n);
        let mut entries = Vec::new();

        // The two groups couple only through the 129 leading rows.
        for j in 0..n {
            for i in 0..=j {
                if (129..196).contains(&i) && j >= 196
                    || i < 129 && j >= 129 && i % 5 == usize::from(j >= 196)
                {
                    continue;
                }
                let a = if i == j {
                    4.
                } else {
                    ((i * 3 + j) % 17) as f64 / 2048.
                };
                entries.push(Triplet::new(i, j, a));
            }
        }
        let mut matrix = SparseColMat::try_new_from_triplets(n, n, &entries).unwrap();
        let symbolic =
            Factorization::symbolic(&matrix, n * n, SymmetricOrdering::Custom(perm)).unwrap();
        let (mut factor, blocks) = Blocks::allocate(symbolic, &matrix);
        let mut blocks = blocks.unwrap();
        let x: Vec<_> = (0..n).map(|i| (i % 7) as f64 - 3.).collect();

        for scale in [1., -0.5] {
            let mut rhs = vec![0.; n];

            for j in 0..n {
                for slot in matrix.col_range(j) {
                    let i = matrix.row_idx()[slot];

                    if i != j {
                        matrix.val_mut()[slot] *= scale;
                        rhs[j] += matrix.val()[slot] * x[i];
                    }
                    rhs[i] += matrix.val()[slot] * x[j];
                }
            }

            blocks.refactor(&mut factor, &matrix).unwrap();
            factor.solve_in_place(&mut rhs);

            for (actual, expected) in rhs.iter().zip(&x) {
                assert!((actual - expected).abs() < 1e-11);
            }
        }

        matrix.val_mut().fill(0.);
        assert!(blocks.refactor(&mut factor, &matrix).is_none());
    }
}
