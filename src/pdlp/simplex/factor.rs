//! Sparse basis solves. Both triangular solves and subsequent basis
//! exchanges are products of single-column transformations.

use crate::Csr;

/// The identity with column `row` replaced by (diagonal, off-diagonal).
struct Eta {
    row: usize,
    diagonal: f64,
    entries: Entries,
}

impl Eta {
    fn solve(&self, x: &mut [f64]) {
        let t = x[self.row];

        if t != 0.0 {
            let t = t / self.diagonal;
            x[self.row] = t;

            for &(i, v) in &self.entries {
                x[i] -= t * v;
            }
        }
    }
}

// Both transposed triangular factors and basis updates are traversed
// in a fixed order and discarded together on rebuild.
// Keep the row indices and coefficients contiguous across pivots. A row
// fits in the CSR index type, but cumulative offsets can exceed u32.
struct PackedEta {
    row: usize,
    diagonal: f64,
    range: std::ops::Range<usize>,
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

    fn entries(&self, e: &PackedEta) -> impl Iterator<Item = (usize, f64)> + '_ {
        self.rows[e.range.clone()]
            .iter()
            .zip(&self.values[e.range.clone()])
            .map(|(&i, &v)| (i as usize, v))
    }

    fn solve_transpose(&self, e: &PackedEta, x: &mut [f64]) {
        let mut t = x[e.row];

        for (i, v) in self.entries(e) {
            t -= x[i] * v;
        }
        x[e.row] = t / e.diagonal;
    }

    fn solve(&self, start: usize, x: &mut [f64], mut support: Option<&mut Vec<usize>>) {
        let limit = Factor::index_limit(x.len());

        for e in &self.pivots[start..] {
            if x[e.row] == 0. {
                continue;
            }

            if let Some(touched) = &mut support {
                if !touched.is_empty() && touched.len() + e.range.len() <= limit {
                    touched.extend(self.rows[e.range.clone()].iter().map(|&i| i as usize));
                } else {
                    touched.clear();
                }
            }

            let t = x[e.row] / e.diagonal;
            x[e.row] = t;

            for (i, v) in self.entries(e) {
                x[i] -= t * v;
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
    // First triangular scatter using each row as a source.
    first: Vec<usize>,
    transpose: PackedEtas,
    factor_nnz: usize,
    elimination: Elimination,
    spare: Vec<Entries>,
}

impl Factor {
    // Keep short vectors contiguous. Above this size, abandon indexing once
    // the scatter reaches more than one in sixteen entries.
    pub(super) fn index_limit(n: usize) -> usize {
        if n < 2048 { 0 } else { n / 16 }
    }

    pub(super) fn solve(&self, x: &mut [f64]) {
        for eta in &self.factors {
            eta.solve(x);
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

        let mut start = self.first.get(row).copied().unwrap_or(0);

        if self.readers.is_empty() || updates.len() > u128::BITS as usize {
            for e in updates.iter().rev() {
                self.updates.solve_transpose(e, x);

                if x[e.row] != 0. {
                    start = 0;

                    if indexed {
                        touched.push(e.row);
                    }
                }
            }
        } else {
            // Each transpose writes only its pivot. Initially only row
            // can be read. A new nonzero enables only earlier updates.
            // Process the highest bit first to retain the dense sum order.
            let mut pending = self.readers[row];

            while pending != 0 {
                let k = u128::BITS - 1 - pending.leading_zeros();
                let e = &updates[k as usize];
                self.updates.solve_transpose(e, x);

                if x[e.row] != 0. {
                    pending |= self.readers[e.row];

                    if !self.first.is_empty() {
                        start = start.min(self.first[e.row]);
                    }

                    if indexed {
                        touched.push(e.row);
                    }
                }
                pending &= (1u128 << k) - 1;
            }
        }

        // All earlier triangular transformations have a zero source.
        self.transpose.solve(start, x, indexed.then_some(touched));

        if indexed {
            touched.sort_unstable();
            touched.dedup();
        }
    }

    pub(super) fn forward(&self, x: &mut [f64], touched: &mut Vec<usize>) {
        if touched.is_empty() {
            self.solve(x);
        } else {
            Self::scatter(&self.factors, x, touched);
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
                e.solve(x);
            }
        }
    }

    // B' = B E where the replacement column of E is B⁻¹ a.
    pub(super) fn update(&mut self, row: usize, direction: &[f64], touched: &[usize]) {
        // Discard roundoff in update columns only. Rebuilds always use
        // the original scaled coefficients, including tiny entries.
        let dense = if touched.is_empty() {
            direction.len()
        } else {
            0
        };

        debug_assert!(u32::try_from(direction.len()).is_ok());
        let start = self.updates.rows.len();

        for (i, v) in direction[..dense]
            .iter()
            .copied()
            .enumerate()
            .chain(touched.iter().map(|&i| (i, direction[i])))
            .filter(|&(i, v)| i != row && v.abs() > 1e-13)
        {
            self.updates.rows.push(i as u32);
            self.updates.values.push(v);
        }
        let update = PackedEta {
            row,
            diagonal: direction[row],
            range: start..self.updates.rows.len(),
        };

        if !direction[row].is_finite() || direction[row] == 0. {
            self.readers.clear();
        } else if direction.len() >= 128
            && self.updates.pivots.len() < u128::BITS as usize
            && (self.updates.pivots.is_empty() || !self.readers.is_empty())
        {
            self.readers.resize(direction.len(), 0);
            let bit = 1u128 << self.updates.pivots.len();
            self.readers[row] |= bit;

            for (i, value) in self.updates.entries(&update) {
                if !value.is_finite() {
                    self.readers.clear();
                    break;
                }
                self.readers[i] |= bit;
            }
        }
        self.updates.pivots.push(update);
    }

    pub(super) fn has_updates(&self) -> bool {
        !self.updates.pivots.is_empty()
    }

    // Limit both accumulated roundoff and the cost of applying a long
    // update chain. Narrow models have at most n structural basic columns.
    pub(super) fn needs_rebuild(&self, n: usize) -> bool {
        self.updates.pivots.len() >= n.clamp(32, 100)
            || (self.updates.pivots.len() >= 24
                && self.updates.rows.len() > self.factor_nnz.max(n).saturating_mul(2))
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

        let mut active = vec![true; m];

        for &j in basic.iter() {
            if j >= n {
                active[j - n] = false;
            }
        }

        let workspace = &mut self.spare;

        for mut e in self.factors.drain(..) {
            if e.entries.capacity() > 0 {
                e.entries.clear();
                workspace.push(e.entries);
            }
        }

        let matrix = &mut self.elimination;
        matrix.reset(m);
        matrix
            .columns
            .reserve_exact(active.iter().filter(|&&a| a).count());
        // Unit activity columns can be eliminated immediately. Their
        // rows contribute only to the upper triangular factor.
        let mut pivots: Vec<_> = basic.iter().copied().zip(weights.iter().copied()).collect();

        for (j, weight) in pivots.drain(..) {
            if j >= n {
                basic[j - n] = j;
                weights[j - n] = weight;
            } else {
                matrix.add_column(columns, j, weight, &active, workspace);
            }
        }

        pivots.extend(
            active
                .iter()
                .enumerate()
                .filter_map(|(i, &v)| (!v).then_some((i, 1.0))),
        );

        let mut upper = Vec::with_capacity(matrix.columns.len());

        self.updates.clear();
        self.readers.clear();

        for _ in 0..matrix.columns.len() {
            let Some((k, p)) = matrix.choose() else {
                return false;
            };
            let col = &mut matrix.columns[k];
            let (row, diagonal) = col.entries.swap_remove(p);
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
            // Elimination only writes rows below the pivot.
            for index in 0..matrix.rows[row].len() {
                let t = matrix.rows[row][index];

                if t != k {
                    matrix.eliminate(t, row, &below);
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

        self.transpose.clear();
        transpose_into(
            &upper,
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
        // Keep small reusable buffers. Discard excess capacity from
        // dense columns as soon as the new factors are complete.
        workspace.retain(|v| v.capacity() <= 32);
        self.first.clear();

        if m >= 128 {
            self.first.resize(m, self.transpose.pivots.len());

            for (i, e) in self.transpose.pivots.iter().enumerate().rev() {
                self.first[e.row] = i;
            }
        }
        self.factors.extend(upper.into_iter().rev());
        self.factor_nnz = self.factors.iter().map(|e| e.entries.len()).sum();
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
            target.pivots.push(PackedEta {
                row,
                diagonal,
                range: start..end,
            });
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

struct Column {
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
    rows: Vec<Vec<usize>>,
    buckets: Buckets,
    positions: Vec<usize>,
}

impl Elimination {
    // A failed factorization can leave partially eliminated rows and
    // columns. Start each rebuild with empty adjacency and bucket lists.
    fn reset(&mut self, m: usize) {
        self.columns.clear();
        self.rows.resize_with(m, Vec::new);

        for row in &mut self.rows {
            row.clear();

            // Avoid accumulating a dense high-water mark on every row
            // when successive bases concentrate fill in different rows.
            if row.capacity() > 64 {
                *row = Vec::new();
            }
        }
        self.buckets.reset(m);
        self.positions.clear();
        self.positions.resize(m, usize::MAX);
    }

    fn add_column(
        &mut self,
        matrix: &Csr<f64>,
        variable: usize,
        weight: f64,
        active: &[bool],
        workspace: &mut Vec<Entries>,
    ) {
        let (ids, values) = matrix.row(variable);
        let mut col = Column {
            variable,
            weight,
            entries: workspace.pop().unwrap_or_default(),
            upper: workspace.pop().unwrap_or_default(),
        };

        let k = self.columns.len();

        for (&i, &a) in ids.iter().zip(values) {
            let i = i as usize;

            if a == 0.0 {
                continue;
            }
            if active[i] {
                self.rows[i].push(k);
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

    fn eliminate(&mut self, k: usize, row: usize, below: &[(usize, f64)]) {
        let col = &mut self.columns[k];
        let v = &mut col.entries;
        self.buckets.remove(k, v.len());
        let slot = v
            .iter()
            .position(|&(i, _)| i == row)
            .expect("active row points to a column containing it");
        let (_, a) = v.swap_remove(slot);
        col.upper.push((row, a));

        if !below.is_empty() {
            let pos = &mut self.positions;

            for (s, &(i, _)) in v.iter().enumerate() {
                pos[i] = s;
            }
            // Each index of the pivot column occurs once. Appended
            // entries therefore need no lookup until the next column.
            for &(i, l) in below {
                let s = pos[i];

                if s == usize::MAX {
                    let value = -a * l;

                    if value != 0.0 {
                        self.rows[i].push(k);
                        v.push((i, value));
                    }
                } else {
                    v[s].1 -= a * l;

                    if v[s].1 == 0.0 {
                        pos[v[v.len() - 1].0] = s;
                        v.swap_remove(s);
                        pos[i] = usize::MAX;
                        remove_index(&mut self.rows[i], k);
                    }
                }
            }
            for &(i, _) in v.iter() {
                pos[i] = usize::MAX;
            }
        }
        self.buckets.insert(k, v.len());
    }
}

fn remove_index(row: &mut Vec<usize>, k: usize) {
    let slot = row
        .iter()
        .position(|&j| j == k)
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
                d[j] = 1.;
                d[offset + (j - offset + 1) % 41] = -0.5;
                d[offset + (k * 13) % 41 + 41] = 0.25;
                factor.update(j, &d, &[]);
            }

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
                PackedEta {
                    row: 3,
                    diagonal: 1.,
                    range: 0..2,
                },
                PackedEta {
                    row: 7,
                    diagonal: 1.,
                    range: 2..3,
                },
                PackedEta {
                    row: 11,
                    diagonal: 2.,
                    range: 3..4,
                },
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
