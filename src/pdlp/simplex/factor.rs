//! Sparse basis solves. Both triangular solves and subsequent basis
//! exchanges are products of single-column transformations.

use crate::Csr;

// Check the accumulated fill after this many basis exchanges.
const FILL_CHECK: usize = 24;

/// The identity with column `row` replaced by (diagonal, off-diagonal).
struct Eta {
    row: usize,
    diagonal: f64,
    entries: Entries,
}

impl Eta {
    fn solve<const GROUP: bool>(&self, x: &mut [f64]) {
        let mut t = x[self.row];

        if t != 0.0 {
            if self.diagonal != 1. {
                t /= self.diagonal;
                x[self.row] = t;
            }

            // Issue independent row and value loads together, keeping
            // all subtractions in the original order.
            let (blocks, tail) = if GROUP {
                self.entries.as_chunks::<4>()
            } else {
                (&[][..], self.entries.as_slice())
            };

            for &[(i, a), (j, b), (k, c), (l, d)] in blocks {
                x[i] -= t * a;
                x[j] -= t * b;
                x[k] -= t * c;
                x[l] -= t * d;
            }
            for &(i, v) in tail {
                x[i] -= t * v;
            }
        }
    }
}

// Both transposed triangular factors and basis updates are traversed
// in a fixed order and discarded together on rebuild.
// One transformation uses a single pivot row and at most one
// coefficient per row. Both fit the CSR index type. Offsets in the
// concatenation of all transformations still need the full word.
struct PackedEta {
    diagonal: f64,
    row: u32,
    len: u32,
    start: usize,
    // A dense update needs no index array. Its sentinel is outside
    // every possible offset into a vector of u32 row indices.
    indices: usize,
}

impl PackedEta {
    fn new(
        row: usize,
        diagonal: f64,
        range: std::ops::Range<usize>,
        indices: Option<usize>,
    ) -> Self {
        debug_assert!(u32::try_from(row).is_ok() && u32::try_from(range.len()).is_ok());
        Self {
            diagonal,
            row: row as u32,
            len: range.len() as u32,
            start: range.start,
            indices: indices.unwrap_or(usize::MAX),
        }
    }

    fn row(&self) -> usize {
        self.row as usize
    }

    fn len(&self) -> usize {
        self.len as usize
    }

    fn range(&self) -> std::ops::Range<usize> {
        self.start..self.start + self.len()
    }

    fn indices(&self) -> Option<usize> {
        (self.indices != usize::MAX).then_some(self.indices)
    }
}

#[derive(Default)]
struct PackedEtas {
    pivots: Vec<PackedEta>,
    rows: Vec<u32>,
    values: Vec<f64>,
}

impl PackedEtas {
    fn clear(&mut self) {
        self.pivots.clear();
        self.rows.clear();
        self.values.clear();
    }

    fn entries(&self, e: &PackedEta, start: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        self.rows[start..start + e.len()]
            .iter()
            .zip(&self.values[e.range()])
            .map(|(&i, &v)| (i as usize, v))
    }

    fn solve_transpose(&self, e: &PackedEta, x: &mut [f64]) {
        let mut t = x[e.row()];

        if let Some(first) = e.indices() {
            for (i, v) in self.entries(e, first) {
                t -= x[i] * v;
            }
        } else {
            for (&xi, &v) in x.iter().zip(&self.values[e.range()]) {
                t -= xi * v;
            }
        }
        x[e.row()] = t / e.diagonal;
    }

    fn solve(&self, start: usize, x: &mut [f64], support: Option<&mut Vec<usize>>) {
        self.part(&self.pivots[start..], x, support);
    }

    fn part(&self, pivots: &[PackedEta], x: &mut [f64], mut support: Option<&mut Vec<usize>>) {
        let limit = Factor::index_limit(x.len());

        for e in pivots {
            if x[e.row()] == 0. {
                continue;
            }

            let t = x[e.row()] / e.diagonal;
            x[e.row()] = t;
            let Some(first) = e.indices() else {
                if let Some(touched) = &mut support {
                    touched.clear();
                }

                for (xi, &v) in x.iter_mut().zip(&self.values[e.range()]) {
                    *xi -= t * v;
                }

                continue;
            };

            if let Some(touched) = &mut support {
                if !touched.is_empty() && touched.len() + e.len() <= limit {
                    touched.extend(
                        self.rows[first..first + e.len()]
                            .iter()
                            .map(|&i| i as usize),
                    );
                } else {
                    touched.clear();
                }
            }

            // Match the four-entry scatter used by the forward factors.
            let rows = &self.rows[first..first + e.len()];
            let values = &self.values[e.range()];
            let (row_blocks, tail_rows) = rows.as_chunks::<4>();
            let (value_blocks, tail_values) = values.as_chunks::<4>();

            for (&[i, j, k, l], &[u, v, w, z]) in row_blocks.iter().zip(value_blocks) {
                x[i as usize] -= t * u;
                x[j as usize] -= t * v;
                x[k as usize] -= t * w;
                x[l as usize] -= t * z;
            }
            for (&i, &v) in tail_rows.iter().zip(tail_values) {
                x[i as usize] -= t * v;
            }
        }
    }
}

#[derive(Default)]
pub(super) struct Factor {
    factors: Vec<Eta>,
    updates: PackedEtas,
    // Bit k marks an input of the transpose of update k, including
    // its diagonal. The update chain is rebuilt at most every 100 pivots.
    readers: Vec<u128>,
    transpose: PackedEtas,
    factor_nnz: usize,
    // Count actual entries, excluding dense padding, for the rebuild policy.
    update_nnz: usize,
    rebuild: Option<Box<Rebuild>>,
}

// Starting from an activity basis requires no elimination. Allocate
// the workspace at the first rebuild and keep its buffers thereafter.
#[derive(Default)]
struct Rebuild {
    elimination: Elimination,
    spare: Vec<Entries>,
    active: Vec<bool>,
    pivots: Entries,
    upper: Vec<Eta>,
}

// Summarize up to a word of consecutive blocks of triangular
// transformations. In reverse order, every destination already
// knows which later blocks it can reach. Include the source's
// later uses too. Cancellation can only remove work from this set.
fn dependencies<'a, T: 'a, I: Iterator<Item = usize>>(
    steps: &'a [T],
    index: &mut [usize],
    scatter: impl Fn(&'a T) -> (usize, I),
) {
    index.fill(0);

    let stride = steps.len().div_ceil(usize::BITS as usize);

    for (k, step) in steps.iter().enumerate().rev() {
        let (row, destinations) = scatter(step);
        let mut mask = index[row] | (1_usize << (k / stride));

        for i in destinations {
            mask |= index[i];
        }
        index[row] = mask;
    }
}

// Merge adjacent marked blocks and always preserve factor order.
// A scatter may clear the support to request dense updates. Compute
// the union before starting so that this never omits a later block.
fn reachable<T>(
    steps: &[T],
    index: &[usize],
    support: &mut Vec<usize>,
    mut apply: impl FnMut(&[T], &mut Vec<usize>),
) {
    let mut pending = support.iter().fold(0_usize, |mask, &i| mask | index[i]);
    let stride = steps.len().div_ceil(usize::BITS as usize);

    while pending != 0 {
        let at = pending.trailing_zeros() as usize;
        let end = at + (pending >> at).trailing_ones() as usize;
        apply(
            &steps[at * stride..(end * stride).min(steps.len())],
            support,
        );
        pending &= usize::MAX.checked_shl(end as u32).unwrap_or(0);
    }
}

impl Factor {
    // Keep short vectors contiguous. Above this size, abandon indexing once
    // the scatter reaches more than one in sixteen entries.
    pub(super) fn index_limit(n: usize) -> usize {
        if n < 2048 { 0 } else { n / 16 }
    }

    pub(super) fn solve(&self, x: &mut [f64]) {
        // Choose once per solve. For short columns the cost of splitting
        // each slice outweighs the benefit of grouping the loads. Require
        // at least two groups of four per transformation on average.
        if self.factor_nnz / 8 >= self.factors.len() {
            for eta in &self.factors {
                eta.solve::<true>(x);
            }
        } else {
            for eta in &self.factors {
                eta.solve::<false>(x);
            }
        }
        self.updates.solve(0, x, None);
    }

    pub(super) fn solve_transpose(&self, x: &mut [f64]) {
        for eta in self.updates.pivots.iter().rev() {
            self.updates.solve_transpose(eta, x);
        }
        self.transpose.solve(0, x, None);
    }

    // Solve B^T u = e_row and collect a superset of nonzero positions.
    // A transposed update writes only its pivot. A triangular scatter
    // reaches only the destinations of a nonzero source. Stop collecting
    // once the full scan will be cheaper, but always finish the solve.
    pub(super) fn unit_transpose(&self, row: usize, x: &mut [f64], touched: &mut Vec<usize>) {
        x[row] = 1.;
        touched.clear();
        let indexed = Self::index_limit(x.len()) != 0;

        if indexed {
            touched.push(row);
        }

        let updates = &self.updates.pivots;

        // For short solves keep the first scatter. Long solves use the
        // union of all reachable blocks after applying the updates.
        let index = self
            .rebuild
            .as_deref()
            .map_or(&[][..], |r| r.elimination.positions.as_slice());

        let (reach, first) = if indexed {
            (index, &[][..])
        } else {
            (&[][..], index)
        };

        let mut start = first.get(row).copied().unwrap_or(0);

        if self.readers.is_empty() || updates.len() > u128::BITS as usize {
            for e in updates.iter().rev() {
                self.updates.solve_transpose(e, x);

                if x[e.row()] != 0. {
                    start = 0;

                    if indexed {
                        touched.push(e.row());
                    }
                }
            }
        } else {
            // Each transpose writes only its pivot. Initially only row
            // can be read. A new nonzero enables only earlier updates.
            // Process the highest bit first to retain the dense sum order.
            // A dense column has direct row access. On tall systems a
            // sparse column can also be much longer than the list of
            // possible inputs. Visit each input once and in row order.
            let sorted = indexed || self.update_nnz > self.updates.rows.len();

            if sorted && !indexed {
                touched.push(row);
            }

            let mut pending = self.readers[row];

            while pending != 0 {
                let k = u128::BITS - 1 - pending.leading_zeros();
                let e = &updates[k as usize];
                let levels = usize::BITS - e.len().leading_zeros();

                // Charge two comparisons per level for indirect reads
                // during binary search.
                if let Some(first) = e.indices()
                    && sorted
                    && e.len() > touched.len() * 2 * levels as usize
                {
                    // A reader bit already tells us whether an entry
                    // exists. Only search for coefficients we need.
                    // The pivot has its own bit and no stored entry.
                    let indices = &self.updates.rows[first..first + e.len()];
                    let values = &self.updates.values[e.range()];
                    let mut t = x[e.row()];

                    for &i in touched.iter() {
                        if i != e.row() && self.readers[i] & (1u128 << k) != 0 {
                            let at = indices
                                .binary_search(&(i as u32))
                                .expect("row marked as an update input");
                            t -= x[i] * values[at];
                        }
                    }
                    x[e.row()] = t / e.diagonal;
                } else if e.indices().is_none() {
                    let values = &self.updates.values[e.range()];
                    let mut t = x[e.row()];

                    for &i in touched.iter() {
                        t -= x[i] * values[i];
                    }
                    x[e.row()] = t / e.diagonal;
                } else {
                    self.updates.solve_transpose(e, x);
                }

                if x[e.row()] != 0. {
                    if sorted && let Err(k) = touched.binary_search(&e.row()) {
                        touched.insert(k, e.row());
                    }
                    pending |= self.readers[e.row()];

                    if !first.is_empty() {
                        start = start.min(first[e.row()]);
                    }
                }
                pending &= (1u128 << k) - 1;
            }
        }

        if !indexed {
            touched.clear();
        }

        if reach.is_empty() {
            self.transpose.solve(start, x, indexed.then_some(touched));
        } else {
            reachable(&self.transpose.pivots, reach, touched, |part, active| {
                self.transpose.part(part, x, Some(active))
            });
        }

        if indexed {
            touched.sort_unstable();
            touched.dedup();
        }
    }

    pub(super) fn forward(&self, x: &mut [f64], touched: &mut Vec<usize>) {
        if touched.is_empty() {
            self.solve(x);
        } else {
            if let Some(rebuild) = &self.rebuild
                && Self::index_limit(x.len()) > 0
            {
                let reach = &rebuild.elimination.buckets.pos;
                reachable(&self.factors, reach, touched, |part, active| {
                    Self::scatter(part, x, active)
                });
            } else {
                Self::scatter(&self.factors, x, touched);
            }
            self.updates.solve(0, x, Some(touched));
            touched.sort_unstable();
            touched.dedup();
        }
    }

    fn scatter(factors: &[Eta], x: &mut [f64], touched: &mut Vec<usize>) {
        let limit = Self::index_limit(x.len());

        for e in factors {
            if x[e.row] != 0. {
                if touched.len() + e.entries.len() <= limit && !touched.is_empty() {
                    touched.extend(e.entries.iter().map(|&(i, _)| i));
                } else {
                    touched.clear();
                }
                e.solve::<true>(x);
            }
        }
    }

    // B' = B E where the replacement column of E is B⁻¹ a.
    pub(super) fn update(&mut self, row: usize, direction: &[f64], touched: &[usize]) {
        // Discard roundoff in update columns only. Rebuilds always use
        // the original scaled coefficients, including tiny entries.
        let scan = if touched.is_empty() {
            direction.len()
        } else {
            0
        };

        debug_assert!(u32::try_from(direction.len()).is_ok());
        debug_assert!(touched.windows(2).all(|pair| pair[0] < pair[1]));
        let start = self.updates.values.len();
        let k = self.updates.pivots.len();
        let diagonal = direction[row];
        let index = direction.len() >= 128
            && k < u128::BITS as usize
            && (k == 0 || !self.readers.is_empty())
            && diagonal.is_finite()
            && diagonal != 0.;

        let bit = if index {
            self.readers.resize(direction.len(), 0);

            let bit = 1u128 << k;
            self.readers[row] |= bit;
            bit
        } else {
            self.readers.clear();
            0
        };

        // A coefficient and its u32 index take 12 bytes. Above two
        // thirds fill, the full column needs less space and allows
        // direct reads on a sparse transpose solve. Directions supplied
        // with a short support never pay for a second scan.
        // Avoid padding a few long columns in an otherwise sparse
        // basis. For a tall system wait until the existing allocation
        // can hold a full batch up to the first fill check.
        let room = scan <= 1024 || scan <= self.updates.values.capacity() / FILL_CHECK;
        let dense =
            scan > 0 && room && direction.iter().filter(|v| v.abs() > 1e-13).count() * 3 > 2 * scan;

        let first = self.updates.rows.len();
        let mut finite = true;

        if dense {
            self.updates.values.extend(
                direction
                    .iter()
                    .map(|&v| if v.abs() > 1e-13 { v } else { 0. }),
            );
            self.updates.values[start + row] = 0.;
        }

        for (i, v) in direction[..scan]
            .iter()
            .copied()
            .enumerate()
            .chain(touched.iter().map(|&i| (i, direction[i])))
            .filter(|&(i, v)| i != row && v.abs() > 1e-13)
        {
            if !dense {
                self.updates.rows.push(i as u32);
                self.updates.values.push(v);
            }
            if index {
                self.readers[i] |= bit;
                finite &= v.is_finite();
            }
            self.update_nnz += 1;
        }

        if !finite {
            self.readers.clear();
        }
        let update = PackedEta::new(
            row,
            diagonal,
            start..self.updates.values.len(),
            (!dense).then_some(first),
        );
        self.updates.pivots.push(update);
    }

    pub(super) fn has_updates(&self) -> bool {
        !self.updates.pivots.is_empty()
    }

    // Limit both accumulated roundoff and the cost of applying a long
    // update chain. Narrow models have at most n structural basic columns.
    pub(super) fn needs_rebuild(&self, n: usize) -> bool {
        self.updates.pivots.len() >= n.clamp(32, 100)
            || (self.updates.pivots.len() >= FILL_CHECK
                && self.update_nnz > self.factor_nnz.max(n).saturating_mul(2))
    }

    // The row permutation is dead after both transposes are built.
    // Save the reordered parent columns and weights in its buffer.
    pub(super) fn save_probe(&mut self, basic: &[usize], weights: &[f64]) {
        let Some(scratch) = &mut self.rebuild else {
            return;
        };
        debug_assert!(self.updates.pivots.is_empty());
        debug_assert!(scratch.pivots.capacity() >= basic.len());
        debug_assert!(scratch.pivots.is_empty());
        scratch
            .pivots
            .extend(basic.iter().copied().zip(weights.iter().copied()));
    }

    // Undo the child's eta updates. A rebuild, including a failed
    // one, clears the saved permutation and requires a fresh factorization.
    pub(super) fn rewind_probe(&mut self, basic: &mut [usize], weights: &mut [f64]) -> bool {
        let Some(scratch) = &self.rebuild else {
            return false;
        };

        if scratch.pivots.is_empty() {
            return false;
        }
        debug_assert_eq!(scratch.pivots.len(), basic.len());
        for (i, &(j, w)) in scratch.pivots.iter().enumerate() {
            basic[i] = j;
            weights[i] = w;
        }

        self.updates.clear();
        self.update_nnz = 0;
        self.readers.clear();
        true
    }

    // Factor the current basis with threshold Markowitz pivoting. Store
    // the basic columns and their edge weights in pivot row order, so
    // forward and transpose solves need no explicit permutations.
    pub(super) fn rebuild(
        &mut self,
        columns: &Csr<f64>,
        basic: &mut [usize],
        weights: &mut [f64],
    ) -> bool {
        let m = basic.len();
        let n = columns.nrows();

        let scratch = self.rebuild.get_or_insert_default();
        let active = &mut scratch.active;
        active.clear();
        active.resize(m, true);

        for &j in basic.iter() {
            if j >= n {
                active[j - n] = false;
            }
        }

        let workspace = &mut scratch.spare;

        for mut e in self.factors.drain(..) {
            if e.entries.capacity() > 0 {
                e.entries.clear();
                workspace.push(e.entries);
            }
        }

        let mut buffers = ColumnBuffers::new(workspace);
        let matrix = &mut scratch.elimination;
        matrix.reset(m);
        matrix
            .columns
            .reserve_exact(active.iter().filter(|&&a| a).count());
        // Unit activity columns can be eliminated immediately. Their
        // rows contribute only to the upper triangular factor.
        let pivots = &mut scratch.pivots;
        pivots.clear();
        pivots.extend(basic.iter().copied().zip(weights.iter().copied()));

        for (j, weight) in pivots.drain(..) {
            if j >= n {
                basic[j - n] = j;
                weights[j - n] = weight;
            } else {
                matrix.add_column(columns, j, weight, active, &mut buffers);
            }
        }

        pivots.extend(
            active
                .iter()
                .enumerate()
                .filter_map(|(i, &v)| (!v).then_some((i, 1.0))),
        );

        let upper = &mut scratch.upper;
        upper.clear();
        upper.reserve(matrix.columns.len());

        self.updates.clear();
        self.update_nnz = 0;
        self.readers.clear();

        // The previous transpose is dead. Reuse its row storage for one
        // scratch column until fill justifies indexing every active column.
        let slots = &mut self.transpose.rows;
        slots.clear();

        let mut stride = 0;
        let mut factor_nnz = 0;

        for left in (1..=matrix.columns.len()).rev() {
            let Some((k, p)) = matrix.choose() else {
                pivots.clear();
                return false;
            };

            // The chosen column is shortest. At 25% density the index
            // costs at most as much as the active (row, value) pairs.
            // Cap it at 4 MiB and skip short tails.
            if stride == 0
                && (128..=1024).contains(&left)
                && matrix.columns[k].entries.len() * 4 >= left
            {
                stride = left;
                matrix.index_columns(slots, stride);
            }

            let col = &mut matrix.columns[k];
            let (row, diagonal) = col.entries.swap_remove(p);
            factor_nnz += col.entries.len() + col.upper.len();
            matrix.buckets.remove(k, col.entries.len() + 1);
            pivots.push((row, diagonal));
            basic[row] = col.variable;
            weights[row] = col.weight;

            if diagonal != 1.0 || !col.upper.is_empty() {
                upper.push(Eta {
                    row,
                    diagonal,
                    entries: std::mem::take(&mut col.upper),
                });
            }

            let mut below = std::mem::take(&mut col.entries);

            for (i, a) in &mut below {
                *a /= diagonal;
                remove_index(&mut matrix.rows[*i], k);
            }
            if slots.is_empty() && !below.is_empty() {
                slots.resize(m, u32::MAX);
            }
            // Elimination only writes rows below the pivot.
            for index in 0..matrix.rows[row].len() {
                let t = matrix.rows[row][index] as usize;

                if t == k {
                    continue;
                }
                if stride == 0 {
                    matrix.eliminate::<false>(t, row, &below, slots);
                } else {
                    let start = matrix.columns[t].offset;
                    matrix.eliminate::<true>(t, row, &below, &mut slots[start..start + stride]);
                }
            }

            if below.is_empty() {
                if below.capacity() > 0 {
                    workspace.push(below);
                }
            } else {
                self.factors.push(Eta {
                    row,
                    diagonal: 1.,
                    entries: below,
                });
            }
        }

        // Keep both orientations of LU. A unit right-hand side often
        // reaches few pivots. Scattering from nonzeros skips entire dot
        // products in BTRAN, including all entries in unreached rows.
        for col in matrix.columns.drain(..) {
            debug_assert!(col.upper.is_empty());
            if col.upper.capacity() > 0 {
                workspace.push(col.upper);
            }
        }

        self.factor_nnz = factor_nnz;
        self.transpose.clear();

        // When the factors are as large as the entire input, growing
        // each half independently can leave a second matrix worth of
        // unused capacity. Size for both halves and keep geometric growth.
        if factor_nnz >= columns.nnz() {
            fn reserve<T>(v: &mut Vec<T>, count: usize) {
                if count > v.capacity() {
                    v.reserve_exact(count.max(v.capacity() + v.capacity() / 2));
                }
            }

            reserve(&mut self.transpose.rows, factor_nnz);
            reserve(&mut self.transpose.values, factor_nnz);
        }

        transpose_into(
            upper,
            pivots.iter().copied(),
            &mut self.transpose,
            &mut matrix.positions,
        );
        transpose_into(
            &self.factors,
            pivots.iter().rev().map(|&(i, _)| (i, 1.0)),
            &mut self.transpose,
            &mut matrix.positions,
        );
        // A nonempty pivot buffer between rebuilds is reserved
        // for the original basis of a batch of probe LPs.
        pivots.clear();
        // Keep small reusable buffers. Discard excess capacity from
        // dense columns as soon as the new factors are complete.
        workspace.retain(|v| v.capacity() <= 32);
        // Once the last transpose has been scattered, its row cursors
        // can hold the transpose index for each unit vector.
        let first = &mut matrix.positions;

        self.factors.extend(upper.drain(..).rev());

        if Self::index_limit(m) > 0 {
            // The column buckets and row cursors are dead until the
            // next factorization. Store one reach mask per orientation.
            dependencies(&self.factors, &mut matrix.buckets.pos, |e| {
                (e.row, e.entries.iter().map(|&(i, _)| i))
            });
            dependencies(&self.transpose.pivots, first, |e| {
                (
                    e.row(),
                    self.transpose.rows[e.range()].iter().map(|&i| i as usize),
                )
            });
        } else if m >= 128 {
            first.fill(self.transpose.pivots.len());

            for (i, e) in self.transpose.pivots.iter().enumerate().rev() {
                first[e.row()] = i;
            }
        } else {
            first.clear();
        }
        true
    }
}

// Count each output row, assign contiguous ranges in solve order,
// then scatter in source order to preserve floating-point summation.
// Borrow the elimination position map until both factors are built.
fn transpose_into(
    columns: &[Eta],
    order: impl Iterator<Item = (usize, f64)>,
    target: &mut PackedEtas,
    cursor: &mut [usize],
) {
    cursor.fill(0);

    for e in columns {
        for &(i, _) in &e.entries {
            cursor[i] += 1;
        }
    }

    let mut end = target.rows.len();

    for (row, diagonal) in order {
        let start = end;
        end += cursor[row];
        cursor[row] = start;

        if diagonal != 1. || end != start {
            target
                .pivots
                .push(PackedEta::new(row, diagonal, start..end, Some(start)));
        }
    }
    target.rows.resize(end, 0);
    target.values.resize(end, 0.);

    for e in columns {
        for &(i, v) in &e.entries {
            let k = cursor[i];
            cursor[i] += 1;
            target.rows[k] = e.row as u32;
            target.values[k] = v;
        }
    }
}

type Entries = Vec<(usize, f64)>;

// The previous factors donate empty vectors in arbitrary size order.
// Let a long input column reuse a suitable buffer before a short one
// takes it. Each size class walks the pool backwards at most once per
// rebuild, including all requests for that size.
struct ColumnBuffers<'a> {
    spare: &'a mut Vec<Entries>,
    end: [usize; 8],
}

impl<'a> ColumnBuffers<'a> {
    fn new(spare: &'a mut Vec<Entries>) -> Self {
        Self {
            spare,
            end: [usize::MAX; 8],
        }
    }

    fn take(&mut self, length: usize) -> Entries {
        // A fresh nonempty vector already grows to four on the first push.
        if length <= 4 {
            return self.spare.pop().unwrap_or_default();
        }

        // Match the capacity that repeated pushes would reach. Requests
        // above 512 share the last cursor. Missing a fit only costs space.
        let capacity = length.next_power_of_two();
        let k = (capacity.ilog2() as usize - 3).min(self.end.len() - 1);
        let end = self.end[k].min(self.spare.len());

        if let Some(i) = self.spare[..end]
            .iter()
            .rposition(|v| v.capacity() >= length)
        {
            self.end[k] = i;
            return self.spare.swap_remove(i);
        }

        self.end[k] = 0;
        let mut v = self.spare.pop().unwrap_or_default();

        if v.capacity() < length {
            v.reserve_exact(capacity);
        }
        v
    }
}

struct Column {
    offset: usize,
    variable: usize,
    weight: f64,
    entries: Entries,
    upper: Entries,
}

// Sparse Schur complement. Columns hold the values, rows the indices
// of columns to update. Only the active entries participate in pricing.
#[derive(Default)]
struct Elimination {
    columns: Vec<Column>,
    // Active column numbers fit the CSR dimensions.
    rows: Vec<Vec<u32>>,
    buckets: Buckets,
    // Dense row numbering, transpose cursors, then the transpose index.
    positions: Vec<usize>,
}

impl Elimination {
    // A failed factorization can leave partially eliminated rows and
    // columns. Start each rebuild with empty adjacency and bucket lists.
    fn reset(&mut self, m: usize) {
        self.columns.clear();
        self.rows.resize_with(m, Vec::new);

        for row in &mut self.rows {
            // Reuse busy rows across similar bases. Drop large buffers
            // once less than half full so fill cannot accumulate.
            if row.capacity() > 64 && row.len() < row.capacity() / 2 {
                *row = Vec::new();
            }
            row.clear();
        }
        self.buckets.reset(m);
        self.positions.resize(m, 0);
    }

    fn add_column(
        &mut self,
        matrix: &Csr<f64>,
        variable: usize,
        weight: f64,
        active: &[bool],
        buffers: &mut ColumnBuffers<'_>,
    ) {
        let (ids, values) = matrix.row(variable);
        let mut lengths = [0; 2];

        if ids.len() > 4 {
            for (&i, &a) in ids.iter().zip(values) {
                lengths[usize::from(active[i as usize])] += usize::from(a != 0.);
            }
        }
        let mut col = Column {
            offset: 0,
            variable,
            weight,
            entries: buffers.take(lengths[1]),
            upper: buffers.take(lengths[0]),
        };

        let k = self.columns.len();

        for (&i, &a) in ids.iter().zip(values) {
            let i = i as usize;

            if a == 0.0 {
                continue;
            }
            if active[i] {
                self.rows[i].push(k as u32);
                col.entries.push((i, a));
            } else {
                col.upper.push((i, a));
            }
        }
        self.buckets.insert(k, col.entries.len());
        self.columns.push(col);
    }

    // Minimize estimated fill over a bounded sample of shortest columns.
    // Column length is constant in this sample, so only row length varies.
    fn choose(&mut self) -> Option<(usize, usize)> {
        let candidates = self.buckets.shortest()?;
        let mut best = None;
        let mut score = usize::MAX;

        for &k in candidates.iter().rev().take(6) {
            let entries = &self.columns[k].entries;
            let largest = entries.iter().map(|v| v.1.abs()).fold(0., f64::max);

            if !largest.is_finite() || largest == 0.0 {
                return None;
            }
            for (p, &(i, v)) in entries.iter().enumerate() {
                let cost = self.rows[i].len();

                if cost < score && v.abs() >= 0.1 * largest {
                    score = cost;
                    best = Some((k, p));

                    if score == 1 || entries.len() == 1 {
                        return best;
                    }
                }
            }
        }

        best
    }

    // Assign a compact row number on first encounter. Elimination
    // can create entries only in rows still present at this point.
    fn index_columns(&mut self, slots: &mut Vec<u32>, stride: usize) {
        slots.clear();
        self.positions.fill(usize::MAX);
        slots.reserve_exact(stride * stride);
        slots.resize(stride * stride, u32::MAX);

        let mut next = 0;

        for (k, col) in self
            .columns
            .iter_mut()
            .filter(|c| !c.entries.is_empty())
            .enumerate()
        {
            col.offset = k * stride;

            for (s, &(i, _)) in col.entries.iter().enumerate() {
                if self.positions[i] == usize::MAX {
                    self.positions[i] = next;
                    next += 1;
                }
                slots[col.offset + self.positions[i]] = s as u32;
            }
        }
        debug_assert!(next <= stride);
    }

    // Both paths make the same swaps, including after cancellation.
    // Preserving entry order keeps pivot ties and rounding identical.
    fn eliminate<const INDEXED: bool>(
        &mut self,
        k: usize,
        row: usize,
        below: &[(usize, f64)],
        pos: &mut [u32],
    ) {
        let col = &mut self.columns[k];
        let v = &mut col.entries;
        self.buckets.remove(k, v.len());
        let index = |i: usize| if INDEXED { self.positions[i] } else { i };

        if !INDEXED && below.is_empty() {
            let slot = v
                .iter()
                .position(|&(i, _)| i == row)
                .expect("active row points to a column containing it");
            col.upper.push(v.swap_remove(slot));
            self.buckets.insert(k, v.len());
            return;
        }

        if !INDEXED {
            for (s, &(i, _)) in v.iter().enumerate() {
                pos[i] = s as u32;
            }
        }
        let slot = pos[index(row)];
        pos[index(v.last().unwrap().0)] = slot;
        let (_, a) = v.swap_remove(slot as usize);
        col.upper.push((row, a));

        for &(i, l) in below {
            let r = index(i);
            let slot = pos[r];

            if slot == u32::MAX {
                let value = -a * l;

                if value != 0.0 {
                    self.rows[i].push(k as u32);

                    if INDEXED {
                        pos[r] = v.len() as u32;
                    }
                    v.push((i, value));
                }
            } else {
                let idx = slot as usize;
                v[idx].1 -= a * l;

                if v[idx].1 == 0.0 {
                    pos[index(v.last().unwrap().0)] = slot;
                    v.swap_remove(idx);
                    pos[r] = u32::MAX;
                    remove_index(&mut self.rows[i], k);
                }
            }
        }
        pos[index(row)] = u32::MAX;

        if !INDEXED {
            for &(i, _) in v.iter() {
                pos[i] = u32::MAX;
            }
        }
        self.buckets.insert(k, v.len());
    }
}

fn remove_index(row: &mut Vec<u32>, k: usize) {
    let slot = row
        .iter()
        .position(|&j| j as usize == k)
        .expect("active column has a matching row entry");
    row.swap_remove(slot);
}

// Constant-time changes of column length after each sparse update.
#[derive(Default)]
struct Buckets {
    ids: Vec<Vec<usize>>,
    pos: Vec<usize>,
    min: usize,
}

impl Buckets {
    fn reset(&mut self, m: usize) {
        self.ids.resize_with(m + 1, Vec::new);

        for bucket in &mut self.ids {
            bucket.clear();
        }
        self.pos.resize(m, 0);
        self.min = m;
    }

    fn insert(&mut self, k: usize, len: usize) {
        self.min = self.min.min(len);
        self.pos[k] = self.ids[len].len();
        self.ids[len].push(k);
    }

    fn remove(&mut self, k: usize, len: usize) {
        let ids = &mut self.ids[len];
        let pos = self.pos[k];
        ids.swap_remove(pos);

        if let Some(&moved) = ids.get(pos) {
            self.pos[moved] = pos;
        }
    }

    fn shortest(&mut self) -> Option<&[usize]> {
        while self.ids.get(self.min)?.is_empty() {
            self.min += 1;
        }
        (self.min > 0).then_some(&self.ids[self.min])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(target_pointer_width = "64")]
    #[test]
    fn packed_pivots_keep_full_offsets_and_separate_dense_columns() {
        let start = u32::MAX as usize + 10;
        let range = start..start + 21;

        for first in [Some(0), Some(start - 7), None] {
            let e = PackedEta::new(u32::MAX as usize - 1, 0.5, range.clone(), first);
            assert_eq!(e.row(), u32::MAX as usize - 1);
            assert_eq!(e.len(), 21);
            assert_eq!(e.range(), range);
            assert_eq!(e.indices(), first);
        }

        assert_eq!(size_of::<PackedEta>(), 32);
    }

    #[test]
    fn packed_and_unpacked_scatter_keep_order_across_blocks_and_tails() {
        // Repeated rows expose reordered arithmetic. Separate offsets
        // exercise sparse updates following a dense column.
        for len in 0..=17 {
            let entries: Vec<_> = (0..len)
                .map(|k| (1 + k % 3, [1e20, 2., -1e20, 1.][k % 4]))
                .collect();

            let eta = Eta {
                row: 0,
                diagonal: 2.,
                entries,
            };

            let mut packed = PackedEtas::default();
            packed.rows.push(3);
            packed
                .rows
                .extend(eta.entries.iter().map(|&(i, _)| i as u32));
            packed.values.extend([0.; 5]);
            packed.values.extend(eta.entries.iter().map(|&(_, v)| v));
            packed
                .pivots
                .push(PackedEta::new(0, 2., 5..5 + len, Some(1)));

            for pivot in [0., 2., -3.] {
                let mut expected = [pivot, 1., -2., 3.];
                let mut scalar = expected;
                let mut direct = expected;
                let mut stored = expected;

                expected[0] /= 2.;

                for &(i, value) in &eta.entries {
                    expected[i] -= expected[0] * value;
                }

                eta.solve::<false>(&mut scalar);
                eta.solve::<true>(&mut direct);
                packed.solve(0, &mut stored, None);
                assert_eq!(scalar, expected);
                assert_eq!(direct, expected);
                assert_eq!(stored, expected);
            }
        }
    }

    #[test]
    fn wide_columns_reuse_capacity_without_rescanning_rejected_buffers() {
        let mut spare = vec![
            Vec::with_capacity(16),
            Vec::with_capacity(128),
            Vec::with_capacity(4),
        ];
        let mut buffers = ColumnBuffers::new(&mut spare);
        assert_eq!(buffers.take(72).capacity(), 128);
        assert_eq!(buffers.take(15).capacity(), 16);
        assert_eq!(buffers.take(1).capacity(), 4);
        assert_eq!(buffers.take(0).capacity(), 0);
        // No available buffer fits. Both calls share a cursor and must
        // still supply enough capacity for the entire input.
        assert!(buffers.take(4097).capacity() >= 4097);
        assert!(buffers.take(900).capacity() >= 900);
    }

    #[test]
    fn split_columns_ignore_stored_zeros_when_sizing_their_two_parts() {
        let columns = Csr::from_raw_parts(
            1,
            16,
            vec![0, 16],
            (0..16).collect(),
            (0..16).map(|i| if i < 6 { 1. } else { 0. }).collect(),
        )
        .unwrap();

        let mut matrix = Elimination::default();
        matrix.reset(16);

        let mut active = [true; 16];
        active[0] = false;
        matrix.add_column(
            &columns,
            0,
            1.,
            &active,
            &mut ColumnBuffers::new(&mut Vec::new()),
        );
        let col = &matrix.columns[0];
        assert_eq!(col.entries, [(1, 1.), (2, 1.), (3, 1.), (4, 1.), (5, 1.)]);
        assert_eq!(col.upper, [(0, 1.)]);
        assert_eq!(col.entries.capacity(), 8);
    }

    #[test]
    fn indexed_and_sparse_columns_agree_after_cancellation_and_refill() {
        // Four active rows interleaved with unit activities. Cancel row
        // 3, move row 5 into its slot, then recreate row 3 as fill.
        let columns = Csr::from_triplets(
            4,
            8,
            [
                (0, 1, 2.),
                (0, 3, 4.),
                (0, 5, 6.),
                (0, 7, 8.),
                (1, 3, 1.),
                (2, 5, 1.),
                (3, 7, 1.),
            ],
        )
        .unwrap();

        let make = || {
            let mut matrix = Elimination::default();
            matrix.reset(8);

            for j in 0..4 {
                matrix.add_column(
                    &columns,
                    j,
                    1.,
                    &[true; 8],
                    &mut ColumnBuffers::new(&mut Vec::new()),
                );
            }
            matrix
        };
        let mut sparse = make();
        let mut indexed = make();
        let mut slots = vec![42; 32];
        indexed.index_columns(&mut slots, 4);

        let mut scratch = [u32::MAX; 8];

        for (row, below) in [
            (1, &[(3, 2.), (5, 1.)][..]),
            (7, &[(3, 0.5)][..]),
            (5, &[(3, -1.)][..]),
        ] {
            sparse.eliminate::<false>(0, row, below, &mut scratch);
            indexed.eliminate::<true>(0, row, below, &mut slots[..4]);
            assert_eq!(sparse.rows, indexed.rows);
            assert_eq!(sparse.columns[0].entries, indexed.columns[0].entries);
            assert_eq!(sparse.columns[0].upper, indexed.columns[0].upper);
            assert_eq!(sparse.choose(), indexed.choose());
            assert_eq!(scratch, [u32::MAX; 8]);
        }
        assert!(indexed.columns[0].entries.is_empty());
        assert_eq!(slots[..4], [u32::MAX; 4]);
    }

    #[test]
    fn probe_updates_rewind_until_a_successful_or_failed_refactor() {
        let columns =
            Csr::from_triplets(3, 2, [(0, 0, 1.), (1, 0, 2.), (2, 0, 1.), (2, 1, 2.)]).unwrap();

        let mut factor = Factor::default();

        for next in [[0, 2], [0, 1]] {
            let mut basic = [2, 0];
            let mut weights = [4., 7.];
            assert!(factor.rebuild(&columns, &mut basic, &mut weights));
            let original = (basic, weights);
            factor.save_probe(&basic, &weights);

            for _ in 0..2 {
                factor.update(0, &[2., 3.], &[0, 1]);
                assert!(factor.has_updates());
                basic.fill(3);
                weights.fill(1.);
                assert!(factor.rewind_probe(&mut basic, &mut weights));
                assert_eq!((basic, weights), original);
                assert!(!factor.has_updates());
                let mut rhs = [5., 6.];
                factor.solve(&mut rhs);
                assert_eq!(rhs, basic.map(|j| if j == 0 { 2. } else { 3. }));
            }

            basic = next;
            assert_eq!(
                factor.rebuild(&columns, &mut basic, &mut weights),
                next == [0, 2]
            );
            assert!(!factor.rewind_probe(&mut basic, &mut weights));
        }
    }

    #[test]
    fn rebuild_after_singular_basis_discards_old_indices_and_updates() {
        let columns =
            Csr::from_triplets(3, 2, [(0, 0, 1.), (1, 0, 2.), (2, 0, 1.), (2, 1, 2.)]).unwrap();

        let mut factor = Factor::default();
        let mut weights = [1.; 2];

        for _ in 0..2 {
            assert!(!factor.rebuild(&columns, &mut [0, 1], &mut weights));
            let mut basic = [0, 2];
            assert!(factor.rebuild(&columns, &mut basic, &mut weights));
            assert!(!factor.has_updates());
            let mut rhs = [5., 6.];
            factor.solve(&mut rhs);
            assert_eq!(rhs, basic.map(|j| if j == 0 { 2. } else { 3. }));
            let mut dual = basic.map(|j| if j == 0 { 2. } else { 8. });
            factor.solve_transpose(&mut dual);
            assert_eq!(dual, [2., 3.]);
            factor.update(0, &[2., 3.], &[0, 1]);
        }
    }

    #[test]
    fn dense_and_indexed_exchanges_agree_in_both_directions() {
        for n in [7, 13, 24, 127, 128, 167] {
            compare_exchanges(n);
        }
    }

    fn compare_exchanges(n: usize) {
        let mut dense = Factor::default();
        let mut sparse = Factor::default();
        let all: Vec<_> = (0..n).collect();
        let mut d: Vec<_> = all.iter().map(|&i| (i % 19) as f64 / 23.).collect();
        d[6] = 1e-14;

        for row in [4, n - 2, 3, n - 2] {
            dense.update(row, &d, &[]);
            sparse.update(row, &d, &all);
        }
        assert!(dense.updates.rows.is_empty());
        assert_eq!(dense.update_nnz, sparse.updates.rows.len());

        let mut x = d.clone();
        let mut y = d.clone();

        dense.solve(&mut x);
        sparse.solve(&mut y);
        assert_eq!(x, y);
        dense.solve_transpose(&mut x);
        sparse.solve_transpose(&mut y);
        assert_eq!(x, y);

        // At the rebuild threshold, padding must never count as fill.
        for _ in 4..24 {
            dense.update(4, &d, &[]);
            sparse.update(4, &d, &all);
        }
        let limit = sparse.updates.rows.len() / 2;

        for f in [&mut dense, &mut sparse] {
            f.factor_nnz = limit;
            assert!(!f.needs_rebuild(n));
            f.factor_nnz -= 1;
            assert!(f.needs_rebuild(n));
        }
    }

    #[test]
    fn an_isolated_dense_column_does_not_grow_the_value_buffer() {
        let n = 2048;
        let mut factor = Factor::default();

        let mut d = vec![0.; n];
        d[..3 * n / 4].fill(1.);
        factor.updates.values.reserve_exact(3 * n / 4);

        let cap = factor.updates.values.capacity();
        factor.update(0, &d, &[]);
        assert_eq!(factor.updates.values.capacity(), cap);
        assert!(factor.updates.pivots[0].indices().is_some());
    }

    #[test]
    fn unit_transpose_tracks_sorted_inputs_through_mixed_basis_updates() {
        for n in [167, 1024, 1025, 2047, 2048, 4097] {
            let mut factor = Factor::default();
            factor.updates.values.reserve_exact(n * FILL_CHECK);
            let mut d = vec![0.; n];
            let mut touched = Vec::new();

            for k in 0..36 {
                // A repeated pivot can be reached through several later updates.
                let pivot = [19, 0, n - 1, n / 2, 19, n / 3][k % 6];

                for (i, v) in d.iter_mut().enumerate() {
                    let step = [2, 101, 9, 3, 5, 1][k % 6];
                    *v = if (i + 3 * k) % step == 0 {
                        ((i + 7 * k) % 13) as f64 / 19. - 0.3
                    } else {
                        0.
                    };
                }
                d[pivot] = 1.25;
                factor.update(pivot, &d, &[]);
            }
            assert!(factor.updates.pivots.iter().any(|e| e.indices().is_none()));
            assert!(factor.updates.pivots.iter().any(|e| e.indices().is_some()));

            for j in [0, 1, 7, 19, 63, n / 3, n / 2, n - 2, n - 1] {
                let mut expected = vec![0.; n];
                expected[j] = 1.;
                factor.solve_transpose(&mut expected);
                let mut actual = vec![0.; n];
                factor.unit_transpose(j, &mut actual, &mut touched);
                assert_eq!(actual, expected, "row {j} of {n}");

                if Factor::index_limit(n) == 0 {
                    assert!(touched.is_empty());
                } else {
                    assert!(touched.windows(2).all(|p| p[0] < p[1]));
                    assert!(
                        actual
                            .iter()
                            .enumerate()
                            .all(|(i, &v)| v == 0. || touched.binary_search(&i).is_ok())
                    );
                }
            }
        }
    }

    #[test]
    fn fill_counts_only_retained_entries_on_both_sides_of_each_pivot() {
        let mut factor = Factor::default();

        for n in [64, 13, 96] {
            // A circulant with distant diagonals fills both triangular
            // factors. Replacing basic columns with slacks reduces fill.
            let columns = Csr::from_triplets(
                n,
                n,
                (0..n).flat_map(|i| {
                    [
                        (i, i, 8.),
                        (i, (i + 1) % n, -1.),
                        (i, (i + 7) % n, 2.),
                        (i, (i + 11) % n, 1.),
                    ]
                }),
            )
            .unwrap();

            for slacks in [0, n / 2, n] {
                let mut basic: Vec<_> =
                    (0..n).map(|i| if i < slacks { n + i } else { i }).collect();
                assert!(factor.rebuild(&columns, &mut basic, &mut vec![1.; n]));

                let count: usize = factor.factors.iter().map(|e| e.entries.len()).sum();
                assert_eq!(factor.factor_nnz, count);
                assert_eq!(factor.transpose.rows.len(), count);
                assert_eq!(factor.transpose.values.len(), count);

                if slacks == 0 && n >= 64 {
                    assert!(count > columns.nnz());
                }

                if slacks == n {
                    assert_eq!(count, 0);
                }
            }
        }
    }

    #[test]
    fn transpose_cursors_follow_changes_in_basis_size() {
        let mut factor = Factor::default();

        for n in [128, 9, 245, 127, 256] {
            let columns = Csr::from_triplets(
                n,
                n,
                (0..n).flat_map(|i| [(i, i, 1.), (i, (i + 1) % n, 0.25)]),
            )
            .unwrap();

            let mut basic: Vec<_> = (0..n).collect();

            assert!(factor.rebuild(&columns, &mut basic, &mut vec![1.; n]));

            for j in [0, n / 2, n - 1] {
                let mut expected = vec![0.; n];
                expected[j] = 1.;
                factor.solve_transpose(&mut expected);
                let mut actual = vec![0.; n];
                factor.unit_transpose(j, &mut actual, &mut Vec::new());
                assert_eq!(expected, actual);
            }
        }
    }

    #[test]
    fn unit_transpose_matches_full_chain_across_rebuilds() {
        let n = 256;
        let columns = Csr::from_triplets(
            n,
            n,
            (0..n).flat_map(|i| [(i, i, 2.), (i, (i + 1) % n, -0.25)]),
        )
        .unwrap();

        let mut basic = (0..n).collect::<Vec<_>>();

        let mut weights = vec![1.; n];
        let mut factor = Factor::default();

        for offset in [0, 83] {
            assert!(factor.rebuild(&columns, &mut basic, &mut weights));

            for k in 0..100 {
                let mut d = vec![0.; n];
                let j = offset + (k * 7) % 41;

                if k % 3 == 0 {
                    for (i, value) in d.iter_mut().enumerate() {
                        *value = ((i + k) % 17) as f64 / 256.;
                    }
                }

                d[j] = 1.;
                d[offset + (j - offset + 1) % 41] = -0.5;
                d[offset + (k * 13) % 41 + 41] = 0.25;
                factor.update(j, &d, &[]);
            }

            assert!(factor.update_nnz > factor.updates.rows.len());

            for j in 0..n {
                let mut dense = vec![0.; n];
                dense[j] = 1.;
                factor.solve_transpose(&mut dense);
                let mut actual = vec![0.; n];
                factor.unit_transpose(j, &mut actual, &mut Vec::new());
                assert_eq!(actual, dense);
            }
        }
    }

    #[test]
    fn forward_and_transpose_solves_track_permutations_and_exchanges() {
        // Three structural columns plus the unit activity column e_1.
        // Eliminating column 0 cancels an entry of column 1.
        let columns = Csr::from_triplets(
            3,
            4,
            [
                (0, 0, 1.),
                (0, 1, 3.),
                (0, 2, 1.),
                (1, 0, 1.),
                (1, 1, -2.),
                (1, 2, 1.),
                (1, 3, 1.),
                (2, 1, 1.),
                (2, 2, 1.),
                (2, 3, 2.),
            ],
        )
        .unwrap();

        let mut basic = [2, 0, 1, 4];
        let mut weights = [3., 1., 2., 5.];
        let mut factor = Factor::default();
        assert!(factor.rebuild(&columns, &mut basic, &mut weights));
        assert_eq!(weights, basic.map(|j| (j + 1) as f64));

        let check = |factor: &Factor, basic: [usize; 4]| {
            let x = [2., -5., 3., 1.];
            let mut bx = [0.; 4];
            let mut btx = [0.; 4];

            for (i, j) in basic.into_iter().enumerate() {
                if j < 3 {
                    let (rows, values) = columns.row(j);

                    for (&r, &v) in rows.iter().zip(values) {
                        bx[r as usize] += v * x[i];
                        btx[i] += v * x[r as usize];
                    }
                } else {
                    bx[j - 3] += x[i];
                    btx[i] = x[j - 3];
                }
            }
            factor.solve(&mut bx);
            factor.solve_transpose(&mut btx);

            for i in 0..4 {
                assert!((bx[i] - x[i]).abs() < 1e-12);
                assert!((btx[i] - x[i]).abs() < 1e-12);
            }
        };
        check(&factor, basic);

        let mut direction = [0., 0., 1., 0.];
        factor.solve(&mut direction);
        factor.update(1, &direction, &[]);
        basic[1] = 5;
        check(&factor, basic);
        assert!(factor.rebuild(&columns, &mut basic, &mut weights));
        check(&factor, basic);
    }

    #[test]
    fn block_reach_includes_later_reads_and_survives_dense_fallback() {
        let n = usize::BITS as usize;
        let mut steps = vec![(3, 4); n];
        steps[0] = (0, 1);
        steps[n / 2] = (0, 2);
        steps[n - 1] = (1, 4);
        let mut masks = [0; 5];
        dependencies(&steps, &mut masks, |&(i, j)| (i, std::iter::once(j)));

        let mut visited = Vec::new();
        reachable(&steps, &masks, &mut vec![0], |part, support| {
            visited.extend_from_slice(part);
            support.clear();
        });
        assert_eq!(visited, [(0, 1), (0, 2), (1, 4)]);
        assert_eq!(masks[4], 0);

        let mut lengths = Vec::new();
        reachable(&steps, &masks, &mut vec![3, 0], |part, _| {
            lengths.push(part.len())
        });
        assert_eq!(lengths, [n]);
    }

    #[test]
    fn indexed_basis_matches_full_solves_across_blocks_and_rebuilds() {
        let mut factor = Factor::default();

        for n in [2051, 180, 4096] {
            let columns = Csr::from_triplets(
                n,
                n,
                (0..n).flat_map(|i| {
                    [
                        (i, i, 2.),
                        (i, (i + 17) % n, -0.5),
                        (i, (i + 34) % n, 0.125),
                    ]
                }),
            )
            .unwrap();

            let mut basic = (0..n).collect::<Vec<_>>();
            assert!(factor.rebuild(&columns, &mut basic, &mut vec![1.; n]));

            let mut d = vec![0.; n];
            d[0] = 1.;
            d[n / 2] = -1.;
            d[n - 1] = 0.5;
            factor.update(0, &d, &[]);

            for i in [0, 1, n / 2, n - 1] {
                let mut dense = vec![0.; n];
                dense[i] = 1.;
                factor.solve_transpose(&mut dense);
                let mut x = vec![0.; n];
                let mut support = Vec::new();
                factor.unit_transpose(i, &mut x, &mut support);
                assert_eq!(x, dense);

                let j = (i + 1) % n;

                support.clear();
                support.extend([i, j]);
                x.fill(0.);
                x[i] = 1.;
                x[j] = -1.;
                dense.copy_from_slice(&x);
                factor.solve(&mut dense);
                factor.forward(&mut x, &mut support);
                assert_eq!(x, dense);
                assert!(support.windows(2).all(|w| w[0] < w[1]));
                assert!(
                    support.is_empty()
                        || x.iter()
                            .enumerate()
                            .all(|(k, &v)| v == 0. || support.contains(&k))
                );
            }
        }
    }

    #[test]
    fn unit_support_matches_dense_transpose_after_exchanges_and_cancellation() {
        let mut factor = Factor::default();
        let n = 4096;

        // Two update pivots feed the same destination with opposite signs.
        for row in [3, 7] {
            let mut d = vec![0.; n];
            d[row] = 2.;
            d[1] = 1.;
            factor.update(row, &d, &[]);
        }

        factor.transpose = PackedEtas {
            pivots: vec![
                PackedEta::new(3, 1., 0..2, Some(0)),
                PackedEta::new(7, 1., 2..3, Some(2)),
                PackedEta::new(11, 2., 3..4, Some(3)),
            ],
            rows: vec![4, 11, 4, 14],
            values: vec![1., 1., -1., 0.5],
        };

        let mut support = Vec::new();

        for row in [1, 3, 7, 11, 14, 4095] {
            let mut dense = vec![0.; n];
            dense[row] = 1.;
            factor.solve_transpose(&mut dense);
            let mut actual = vec![0.; n];
            factor.unit_transpose(row, &mut actual, &mut support);
            assert_eq!(actual, dense);
            assert!(support.windows(2).all(|v| v[0] < v[1]));
            assert!(
                actual
                    .iter()
                    .enumerate()
                    .all(|(i, &v)| v == 0. || support.contains(&i))
            );
        }
    }

    #[test]
    fn forward_scatter_tracks_repeated_destinations_and_dense_fallback() {
        let mut f = Factor::default();
        let m = 4096;

        for i in [3, 9, 12] {
            let mut column = vec![0.; m];
            column[i] = 2.;
            column[i + 1] = -1.;
            column[30] = 1.;

            if i == 12 {
                column[100..600].fill(1.);
            }
            f.update(i, &column, &[]);
        }

        for j in [9, 12] {
            let mut indices = vec![3, j];

            let mut x = vec![0.; m];
            x[3] = 1.;
            x[j] = -1.;
            let mut dense = x.clone();
            f.solve(&mut dense);
            f.forward(&mut x, &mut indices);
            assert_eq!(x, dense);

            if j == 9 {
                assert_eq!(indices, [3, 4, 9, 10, 30]);
            } else {
                assert!(indices.is_empty());
            }
        }
    }

    #[test]
    fn rejects_a_column_that_vanishes_during_elimination() {
        let columns =
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 2.), (1, 0, 2.), (1, 1, 4.)]).unwrap();
        assert!(!Factor::default().rebuild(&columns, &mut [0, 1], &mut [1.; 2]));
    }
}
