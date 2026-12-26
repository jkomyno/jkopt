//! Reuse the rows of a simplicial LDLᵀ factor during Newton steps.
//! Only the diagonal and the cone scaling blocks change between steps.

use super::super::{MemBuffer, PIVOT_DELTA, PIVOT_EPSILON, Par, SymbolicCholesky};
use super::{Factorization, SparseColMat};
use faer::sparse::linalg::cholesky::SymbolicCholeskyRaw;

// A variable has at most two bound rows, and a row has at most two
// sides. Three times the system limit fits in 21 bits. A simplicial
// column and its later neighbors form a clique, so a 4097-wide column
// alone would require more than 8,388,608 factor slots. Check both limits
// before packing, leaving 30 bits for the input or fill and one pair bit.
const COLUMN_BITS: u32 = 21;
const OFFSET_BITS: u32 = 12;
const COLUMN_LIMIT: usize = 1 << COLUMN_BITS;
const OFFSET_LIMIT: usize = 1 << OFFSET_BITS;
const INPUT_SHIFT: u32 = COLUMN_BITS + OFFSET_BITS;
const PAIR: u64 = 1 << 63;
const FILL: usize = ((PAIR - 1) >> INPUT_SHIFT) as usize;

#[derive(Clone, Copy, Default)]
struct Entry(u64);

impl Entry {
    fn new(column: usize, offset: usize) -> Self {
        debug_assert!(column < COLUMN_LIMIT && offset < OFFSET_LIMIT);
        Self(((FILL as u64) << INPUT_SHIFT) | ((offset as u64) << COLUMN_BITS) | column as u64)
    }

    fn column(&self) -> usize {
        self.0 as usize & (COLUMN_LIMIT - 1)
    }

    fn offset(&self) -> usize {
        (self.0 >> COLUMN_BITS) as usize & (OFFSET_LIMIT - 1)
    }

    fn input(&self) -> usize {
        (self.0 >> INPUT_SHIFT) as usize & FILL
    }

    fn set_input(&mut self, index: usize) -> Option<()> {
        if self.input() != FILL || index >= FILL {
            return None;
        }
        self.0 = (self.0 & !((FILL as u64) << INPUT_SHIFT)) | ((index as u64) << INPUT_SHIFT);
        Some(())
    }
}

// If the ordinary plan does not fit, omit sources for fill. A short
// record uses the same column bits, a nine-bit offset and two flags.
const PRESENT: u32 = 1 << 30;
const PAIRED: u32 = 1 << 31;
const SHORT_LIMIT: usize = (PRESENT >> COLUMN_BITS) as usize;

#[derive(Clone, Copy, Default)]
struct Short(u32);

impl From<Entry> for Short {
    fn from(entry: Entry) -> Self {
        debug_assert!(entry.offset() < SHORT_LIMIT);
        let location = entry.0 as u32 & (PRESENT - 1);
        Self(location | if entry.0 & PAIR == 0 { 0 } else { PAIRED })
    }
}

impl From<Short> for Entry {
    fn from(entry: Short) -> Self {
        let location = u64::from(entry.0 & (PRESENT - 1));
        Self(location | if entry.0 & PAIRED == 0 { 0 } else { PAIR })
    }
}

enum Storage {
    Packed(Vec<Entry>),
    Compact(Vec<Short>, Vec<u32>),
}

pub(in crate::pdlp::direct) struct Pattern {
    ends: Vec<u32>,
    entries: Storage,
}

impl Pattern {
    pub(super) fn new(
        factor: &Factorization,
        matrix: &SparseColMat<usize, f64>,
        spare: usize,
    ) -> Option<Self> {
        let fill = factor.values.len();

        if fill > 262_144 || spare < 2 * fill - matrix.ncols() {
            return None;
        }

        Self::build(&factor.symbolic, matrix, spare, || false)
    }

    pub(in crate::pdlp::direct) fn for_cones(
        symbolic: SymbolicCholesky<u32>,
        matrix: &SparseColMat<u32, f64>,
        max_values: usize,
        stop: impl Fn() -> bool,
    ) -> Option<(Factorization<u32>, Option<Self>)> {
        // The row plan refactors into the fixed pattern with the Newton
        // step as scratch. It only needs faer's triangular solve workspace.
        // Credit the bytes released from the default numeric workspace,
        // rounding down. The factor itself must still fit the original cap.
        let fill = symbolic.len_val();
        let spare = max_values.checked_sub(fill)?;

        if stop() {
            return None;
        }

        let solve = symbolic.solve_in_place_scratch::<f64>(1, Par::Seq);
        let numeric = symbolic.factorize_numeric_ldlt_scratch::<f64>(Par::Seq, Default::default());
        let full = solve.or(numeric);
        let released = (full.size_bytes() - solve.size_bytes()) / size_of::<f64>();
        let plan = Self::build(&symbolic, matrix, spare.saturating_add(released), &stop);

        if stop() {
            return None;
        }

        let workspace = MemBuffer::new(if plan.is_some() { solve } else { full });
        let factor = Factorization {
            symbolic,
            values: vec![0.; fill],
            workspace,
        };

        Some((factor, plan))
    }

    fn build<I: faer::Index>(
        symbolic: &SymbolicCholesky<I>,
        matrix: &SparseColMat<I, f64>,
        spare: usize,
        stop: impl Fn() -> bool,
    ) -> Option<Self> {
        let SymbolicCholeskyRaw::Simplicial(l) = symbolic.raw() else {
            return None;
        };

        let n = matrix.ncols();
        let fill = symbolic.len_val();

        let nnz = matrix.val().len();

        if n > COLUMN_LIMIT || nnz > FILL || fill > 16 * n {
            return None;
        }

        // Keep the ordinary layout whenever its complete map fits.
        // The alternative has one u32 per factor entry, including
        // the row end, and one per off-diagonal matrix coefficient.
        let compact = fill - n + n.div_ceil(2) > spare;
        let inputs = nnz.checked_sub(n)?;

        if compact && (fill + inputs).div_ceil(2) > spare {
            return None;
        }

        let limit = if compact { SHORT_LIMIT } else { OFFSET_LIMIT };
        let (order, inverse) = symbolic.perm()?.arrays();
        let rows = l.row_idx();
        let ptr = l.col_ptr();

        let mut ends = vec![0_u32; n];

        for j in 0..n {
            if j.is_multiple_of(4096) && stop() {
                return None;
            }

            let column = &rows[ptr[j].zx() + 1..ptr[j + 1].zx()];

            if column.len() > limit {
                return None;
            }

            for &r in column {
                ends[r.zx()] += 1;
            }
        }

        // Turn counts into write cursors. Inserting in elimination order
        // leaves sorted predecessors and the exclusive end of every row.
        let mut total = 0;

        for end in &mut ends {
            let count = *end;
            *end = total;
            total += count;
        }

        if compact {
            let mut entries = Self::positions::<I, Short>(&mut ends, ptr, rows, &stop)?;
            let mut sources = Vec::with_capacity(inputs);
            let mut begin = 0;

            for (i, (&r, &end)) in order.iter().zip(&ends).enumerate() {
                if i.is_multiple_of(4096) && stop() {
                    return None;
                }

                // Visit the predecessor list in order so that explicit
                // inputs can be read sequentially on every later step.
                for e in &mut entries[begin..end as usize] {
                    let c = order[Entry::from(*e).column()];
                    let column = matrix.col_range(c.max(r).zx());
                    let ids = &matrix.row_idx()[column.clone()];

                    if let Ok(pos) = ids.binary_search(&c.min(r)) {
                        if sources.len() == inputs {
                            return None;
                        }

                        e.0 |= PRESENT;
                        sources.push((column.start + pos) as u32);
                    }
                }

                begin = end as usize;
            }

            return (sources.len() == inputs).then_some(Self {
                ends,
                entries: Storage::Compact(entries, sources),
            });
        }

        let mut entries = Self::positions::<I, Entry>(&mut ends, ptr, rows, &stop)?;

        // A missing input denotes fill. Other entries read the current
        // coefficient, including cone blocks that change between steps.
        for (j, &b) in inverse.iter().enumerate() {
            if j.is_multiple_of(4096) && stop() {
                return None;
            }

            let b = b.zx();
            let column = matrix.col_range(j);

            for k in column {
                let original = matrix.row_idx()[k].zx();
                let a = inverse[original].zx();

                if a != b {
                    // The larger of two distinct indices is at least one.
                    let i = a.max(b);
                    let row = &mut entries[ends[i - 1] as usize..ends[i] as usize];
                    let pos = row.binary_search_by_key(&a.min(b), Entry::column).ok()?;

                    row[pos].set_input(k)?;
                }
            }
        }

        Some(Self {
            ends,
            entries: Storage::Packed(entries),
        })
    }

    fn positions<I: faer::Index, T: From<Entry> + Default + Copy>(
        ends: &mut [u32],
        ptr: &[I],
        rows: &[I],
        stop: &impl Fn() -> bool,
    ) -> Option<Vec<T>> {
        let n = ends.len();
        let mut entries = vec![T::default(); rows.len() - n];

        for j in 0..n {
            if j.is_multiple_of(4096) && stop() {
                return None;
            }

            let column = &rows[ptr[j].zx() + 1..ptr[j + 1].zx()];

            // The next column starts with its diagonal. Equal lists
            // guarantee that every later row has both predecessors in
            // sequence and that their updates target the same entries.
            let paired = j + 1 < n && column == &rows[ptr[j + 1].zx()..ptr[j + 2].zx()];

            for (offset, &i) in column.iter().enumerate() {
                let end = &mut ends[i.zx()];
                let mut entry = Entry::new(j, offset);

                if paired && offset > 0 {
                    entry.0 |= PAIR;
                }

                entries[*end as usize] = entry.into();
                *end += 1;
            }
        }

        Some(entries)
    }

    pub(super) fn factor(
        &self,
        factor: &mut Factorization,
        matrix: &SparseColMat<usize, f64>,
        primal: usize,
        x: &mut [f64],
    ) -> Option<()> {
        self.refactor(factor, matrix, |j| if j < primal { 1. } else { -1. }, x)
    }

    pub(in crate::pdlp::direct) fn factor_cones(
        &self,
        factor: &mut Factorization<u32>,
        matrix: &SparseColMat<u32, f64>,
        signs: &[i8],
        x: &mut [f64],
    ) -> Option<()> {
        self.refactor(factor, matrix, |j| f64::from(signs[j]), x)
    }

    fn refactor<I: faer::Index>(
        &self,
        factor: &mut Factorization<I>,
        matrix: &SparseColMat<I, f64>,
        sign: impl Fn(usize) -> f64,
        x: &mut [f64],
    ) -> Option<()> {
        match &self.entries {
            Storage::Packed(entries) => {
                self.refactor_rows(factor, matrix, sign, x, entries, |e| Some(e.input()))
            }
            Storage::Compact(entries, sources) => {
                let mut next = sources.iter();
                self.refactor_rows(factor, matrix, sign, x, entries, |e| {
                    if e.0 & PRESENT == 0 {
                        Some(FILL)
                    } else {
                        next.next().map(|&k| k as usize)
                    }
                })
            }
        }
    }

    fn refactor_rows<I: faer::Index, T: Into<Entry> + Copy>(
        &self,
        factor: &mut Factorization<I>,
        matrix: &SparseColMat<I, f64>,
        sign: impl Fn(usize) -> f64,
        x: &mut [f64],
        entries: &[T],
        mut input: impl FnMut(T) -> Option<usize>,
    ) -> Option<()> {
        let SymbolicCholeskyRaw::Simplicial(l) = factor.symbolic.raw() else {
            return None;
        };

        let (order, _) = factor.symbolic.perm()?.arrays();
        let ptr = l.col_ptr();
        let rows = l.row_idx();
        let values = &mut factor.values;

        debug_assert_eq!(x.len(), order.len());

        let mut begin = 0;

        for (i, (&original, &end)) in order.iter().zip(&self.ends).enumerate() {
            let mut d = matrix.val()[matrix.col_range(original.zx()).end - 1];
            let row = &entries[begin..end as usize];
            begin = end as usize;

            for &e in row {
                x[e.into().column()] = matrix.val().get(input(e)?).copied().unwrap_or(0.);
            }

            let mut predecessors = row.iter().copied().map(Into::<Entry>::into);

            while let Some(e) = predecessors.next() {
                let j = e.column();
                let weighted = x[j];
                let coefficient = weighted * values[ptr[j].zx()].recip();

                let start = ptr[j].zx() + 1;
                let slot = start + e.offset();

                if e.0 & PAIR != 0 {
                    let next = predecessors.next()?;
                    debug_assert_eq!(next.column(), j + 1);
                    let diagonal = ptr[j + 1].zx();
                    let second = diagonal + 1 + next.offset();
                    let w = x[j + 1] - values[start] * weighted;
                    let c = w * values[diagonal].recip();

                    // Apply both updates in the same arithmetic order as
                    // two scalar pivots, reading each row and target once.
                    update_pair(
                        x,
                        &rows[start + 1..slot],
                        weighted,
                        &values[start + 1..slot],
                        w,
                        &values[diagonal + 1..second],
                    );
                    d -= coefficient * weighted;
                    d -= c * w;
                    values[slot] = coefficient;
                    values[second] = c;
                    continue;
                }

                // Sparse Cholesky rows are strictly increasing in each
                // column. For a consecutive run the two endpoints suffice
                // to prove we can update a dense slice without scattering.
                let (indices, tail) = rows[start..slot].as_chunks::<8>();
                let (groups, rest) = values[start..slot].as_chunks::<8>();

                for (ids, group) in indices.iter().zip(groups) {
                    let head = ids[0].zx();

                    if ids[7].zx() == head + 7 {
                        for (r, &v) in x[head..head + 8].iter_mut().zip(group) {
                            *r -= v * weighted;
                        }
                    } else {
                        for (&row, &v) in ids.iter().zip(group) {
                            x[row.zx()] -= v * weighted;
                        }
                    }
                }

                for (&row, &v) in tail.iter().zip(rest) {
                    x[row.zx()] -= v * weighted;
                }

                d -= coefficient * weighted;
                values[slot] = coefficient;
            }

            if !d.is_finite() {
                return None;
            }

            // Same signed pivot policy as Factorization::refactor.
            let sign = sign(original.zx());
            values[ptr[i].zx()] = if sign * d <= PIVOT_EPSILON {
                sign * PIVOT_DELTA
            } else {
                d
            };
        }
        Some(())
    }
}

#[inline]
fn update_pair<I: faer::Index>(
    x: &mut [f64],
    rows: &[I],
    a: f64,
    first: &[f64],
    b: f64,
    second: &[f64],
) {
    let (indices, tail) = rows.as_chunks::<8>();
    let (left, l) = first.as_chunks::<8>();
    let (right, r) = second.as_chunks::<8>();

    for ((ids, p), q) in indices.iter().zip(left).zip(right) {
        let head = ids[0].zx();

        if ids[7].zx() == head + 7 {
            for ((target, &u), &v) in x[head..head + 8].iter_mut().zip(p).zip(q) {
                *target = (*target - u * a) - v * b;
            }
        } else {
            for ((&row, &u), &v) in ids.iter().zip(p).zip(q) {
                let target = &mut x[row.zx()];
                *target = (*target - u * a) - v * b;
            }
        }
    }

    for ((&row, &u), &v) in tail.iter().zip(l).zip(r) {
        let target = &mut x[row.zx()];
        *target = (*target - u * a) - v * b;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::direct::{SymmetricOrdering, Upper};

    fn plan_bytes(plan: &Pattern) -> usize {
        size_of_val(plan.ends.as_slice())
            + match &plan.entries {
                Storage::Packed(entries) => size_of_val(entries.as_slice()),
                Storage::Compact(entries, inputs) => {
                    size_of_val(entries.as_slice()) + size_of_val(inputs.as_slice())
                }
            }
    }

    fn symbolic(matrix: &SparseColMat<u32, f64>) -> SymbolicCholesky<u32> {
        Factorization::symbolic(matrix, usize::MAX, SymmetricOrdering::Amd).unwrap()
    }

    fn cached(matrix: &SparseColMat<u32, f64>) -> (Factorization<u32>, Pattern) {
        let symbolic = symbolic(matrix);
        let limit = symbolic.len_val();
        let (factor, plan) = Pattern::for_cones(symbolic, matrix, limit, || false).unwrap();
        (factor, plan.unwrap())
    }

    #[test]
    fn cached_rows_use_only_the_scratch_released_by_the_factor() {
        let mut upper = Upper::<u32>::new(64, 63);
        upper.diagonal(2.);

        for i in 0..63 {
            upper.push(i, -1.);
            upper.diagonal(2.);
        }

        let a = upper.finish();
        let full = Factorization::allocate(symbolic(&a));
        let fill = full.values.len();
        assert!(Pattern::for_cones(symbolic(&a), &a, fill - 1, || false).is_none());
        let (factor, plan) = cached(&a);
        let bytes = plan_bytes(&plan);
        assert_eq!(factor.values.len(), fill);
        assert!(factor.workspace.len() + bytes <= full.workspace.len());

        let checks = core::cell::Cell::new(0);
        let stop = || {
            checks.set(checks.get() + 1);
            checks.get() >= 3
        };
        assert!(Pattern::for_cones(symbolic(&a), &a, fill, stop).is_none());
    }

    #[test]
    fn dense_factors_retain_the_default_numeric_workspace() {
        let n = 40;
        let mut upper = Upper::<u32>::new(n, n * (n - 1) / 2);

        let mut rhs = vec![2.; n];

        for j in 0..n {
            for i in 0..j {
                let v = 1. / 64.;
                upper.push(i, v);
                rhs[i] += v;
                rhs[j] += v;
            }

            upper.diagonal(2.);
        }

        let a = upper.finish();
        let (mut factor, plan) = Pattern::for_cones(symbolic(&a), &a, n * n, || false).unwrap();
        assert!(plan.is_none());
        factor.refactor(&a, None).unwrap();
        factor.solve_in_place(&mut rhs);
        assert!(rhs.iter().all(|v| (v - 1.).abs() < 1e-12));
    }

    #[test]
    fn small_pivots_preserve_primal_and_dual_signs() {
        let mut upper = Upper::new(32, 0);

        for _ in 0..32 {
            upper.diagonal(0.);
        }
        let a = upper.finish();
        let mut factor = Factorization::analyze(&a, usize::MAX).unwrap();
        assert!(Pattern::new(&factor, &a, 31).is_none());
        let plan = Pattern::new(&factor, &a, 32).unwrap();
        plan.factor(&mut factor, &a, 16, &mut [f64::NAN; 32])
            .unwrap();

        let mut x = [PIVOT_DELTA; 32];
        factor.solve_in_place(&mut x);

        for (i, v) in x.into_iter().enumerate() {
            let expected = if i < 16 { 1. } else { -1. };
            assert!((v - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn cone_pattern_needs_whole_slots_for_the_last_index() {
        let mut upper = Upper::<u32>::new(5, 4);
        upper.diagonal(2.);

        for i in 0..4 {
            upper.push(i, -1.);
            upper.diagonal(2.);
        }

        let a = upper.finish();
        let (factor, plan) = cached(&a);
        let bytes = plan_bytes(&plan);
        assert_eq!(
            bytes,
            (2 * (factor.values.len() - 5) + 5) * size_of::<u32>()
        );
        let slots = bytes.div_ceil(size_of::<f64>());
        assert!(Pattern::build(&factor.symbolic, &a, slots - 1, || false).is_none());
        assert!(Pattern::build(&factor.symbolic, &a, slots, || false).is_some());
    }

    #[test]
    fn predecessor_limits_preserve_the_position_and_reject_duplicate_sources() {
        let mut entry = Entry::new(COLUMN_LIMIT - 1, OFFSET_LIMIT - 1);
        assert_eq!(entry.0 & PAIR, 0);
        entry.0 |= PAIR;
        assert_eq!(entry.input(), FILL);
        assert!(entry.set_input(FILL).is_none());
        entry.set_input(FILL - 1).unwrap();
        assert_eq!(entry.column(), COLUMN_LIMIT - 1);
        assert_eq!(entry.offset(), OFFSET_LIMIT - 1);
        assert_eq!(entry.input(), FILL - 1);
        assert!(entry.set_input(0).is_none());
        assert_eq!(entry.input(), FILL - 1);
        assert_ne!(entry.0 & PAIR, 0);
    }

    #[test]
    fn short_positions_keep_the_pair_flag_separate_from_the_input() {
        for paired in [false, true] {
            let mut entry = Entry::new(COLUMN_LIMIT - 1, SHORT_LIMIT - 1);

            if paired {
                entry.0 |= PAIR;
            }

            let mut short = Short::from(entry);
            assert_eq!(short.0 & PRESENT, 0);
            short.0 |= PRESENT;

            let location = Entry::from(short);
            assert_eq!(location.column(), entry.column());
            assert_eq!(location.offset(), entry.offset());
            assert_eq!(location.0 & PAIR, entry.0 & PAIR);
        }
    }

    #[test]
    fn changing_cone_blocks_solve_the_original_signed_system() {
        let mut upper = Upper::<u32>::new(6, 8);

        for _ in 0..3 {
            upper.diagonal(-0.25);
        }
        upper.push(0, 1.);
        upper.diagonal(2.);
        upper.push(1, -2.);
        upper.push(3, 0.);
        upper.diagonal(3.);
        upper.push(0, 0.5);
        upper.push(2, 1.);
        upper.push(3, 0.);
        upper.push(4, 0.);
        upper.diagonal(1.);

        let mut a = upper.finish();
        let (mut factor, plan) = cached(&a);
        let signs = [-1, -1, -1, 1, 1, 1];
        let expected = [1., -2., 3., 1., 0.25, -0.5];

        for shift in [0., 0.5, -0.75, 0.] {
            let b = a.col_range(4).end;
            let c = a.col_range(5).end;
            a.val_mut()[b - 2] = shift;
            a.val_mut()[c - 3] = shift * 0.5;
            a.val_mut()[c - 2] = -shift;
            a.val_mut()[c - 1] = 1. + shift * shift;

            let mut rhs = [0.; 6];

            for j in 0..6 {
                for k in a.col_range(j) {
                    let i = a.row_idx()[k] as usize;
                    rhs[i] += a.val()[k] * expected[j];

                    if i != j {
                        rhs[j] += a.val()[k] * expected[i];
                    }
                }
            }

            plan.factor_cones(&mut factor, &a, &signs, &mut [f64::NAN; 6])
                .unwrap();
            factor.solve_in_place(&mut rhs);

            for (x, y) in rhs.into_iter().zip(expected) {
                assert!(
                    (x - y).abs() < 1e-12,
                    "shift {shift}, got {x}, expected {y}"
                );
            }
        }
    }

    #[test]
    fn wide_signed_factors_handle_contiguous_and_gapped_rows() {
        const N: usize = 23;

        let mut signs = [-1; N];
        signs[N / 2..].fill(1);

        let x: [f64; N] = std::array::from_fn(|j| (j % 7) as f64 - 2.);

        for gaps in [false, true] {
            let mut upper = Upper::<u32>::new(N, N * (N - 1) / 2);
            let mut rhs = [0.; N];

            for j in 0..N {
                for i in 0..j {
                    if gaps && (i + 2 * j) % 5 == 0 {
                        continue;
                    }

                    let a = ((i + 3 * j) % 11 + 1) as f64 / 256.;
                    upper.push(i, a);
                    rhs[i] += a * x[j];
                    rhs[j] += a * x[i];
                }

                let d = 2. * f64::from(signs[j]);
                upper.diagonal(d);
                rhs[j] += d * x[j];
            }

            let a = upper.finish();
            let symbolic = symbolic(&a);
            let (mut factor, plan) = Pattern::for_cones(symbolic, &a, N * N * 2, || false).unwrap();
            let mut plan = plan.unwrap();
            plan.factor_cones(&mut factor, &a, &signs, &mut [f64::NAN; N])
                .unwrap();
            let together = factor.values.clone();

            if gaps {
                let words = factor.values.len() + a.val().len() - N;
                let compact =
                    Pattern::build(&factor.symbolic, &a, words.div_ceil(2), || false).unwrap();

                let Storage::Compact(short, _) = &compact.entries else {
                    panic!("the gapped system has fill");
                };
                assert!(short.iter().any(|e| e.0 & PAIRED != 0));
                factor.values.fill(f64::NAN);
                compact
                    .factor_cones(&mut factor, &a, &signs, &mut [f64::NAN; N])
                    .unwrap();
                assert_eq!(factor.values, together);
            }

            let Storage::Packed(entries) = &mut plan.entries else {
                panic!("the complete map fits");
            };

            if !gaps {
                assert!(entries.iter().any(|entry| entry.0 & PAIR != 0));
            }

            for entry in entries {
                entry.0 &= !PAIR;
            }

            factor.values.fill(f64::NAN);
            plan.factor_cones(&mut factor, &a, &signs, &mut [f64::NAN; N])
                .unwrap();
            assert_eq!(together, factor.values);
            factor.solve_in_place(&mut rhs);

            for (actual, expected) in rhs.into_iter().zip(x) {
                assert!((actual - expected).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn compact_rows_reuse_changed_inputs_only_under_the_smaller_budget() {
        // A cycle requires fill even after a minimum-degree ordering.
        const N: usize = 48;
        let mut upper = Upper::<u32>::new(N, N);

        for j in 0..N {
            if j == N - 1 {
                upper.push(0, -0.5);
            }

            if j > 0 {
                upper.push(j - 1, 0.25);
            }

            upper.diagonal(2.);
        }

        let mut a = upper.finish();
        let (mut factor, complete) = cached(&a);
        let fill = factor.values.len();
        let words = fill + a.val().len() - N;
        let slots = words.div_ceil(2);
        assert!(slots * size_of::<f64>() < plan_bytes(&complete));
        assert!(matches!(complete.entries, Storage::Packed(_)));
        assert!(Pattern::build(&factor.symbolic, &a, slots - 1, || false).is_none());
        let compact = Pattern::build(&factor.symbolic, &a, slots, || false).unwrap();
        assert_eq!(plan_bytes(&compact), words * size_of::<u32>());
        assert!(matches!(compact.entries, Storage::Compact(_, _)));

        let checks = core::cell::Cell::new(0);
        let expired = || {
            checks.set(checks.get() + 1);
            checks.get() == 3
        };
        assert!(Pattern::build(&factor.symbolic, &a, slots, expired).is_none());
        let mut scratch = vec![f64::NAN; N];

        for shift in [0., -0.125, 0.25] {
            let k = a.col_range(N - 1).start;
            a.val_mut()[k] = shift;
            complete
                .factor_cones(&mut factor, &a, &[1; N], &mut scratch)
                .unwrap();
            let expected = factor.values.clone();
            factor.values.fill(f64::NAN);
            scratch.fill(f64::NAN);
            compact
                .factor_cones(&mut factor, &a, &[1; N], &mut scratch)
                .unwrap();
            assert_eq!(factor.values, expected);
        }
    }

    #[test]
    fn changing_diagonals_match_full_refactor() {
        let n = 120;
        let mut upper = Upper::new(2 * n, 4 * n);

        for j in 0..n {
            if j > 0 {
                upper.push(j - 1, -0.5);
            }
            upper.diagonal(2.);
        }
        for j in 0..n {
            upper.push(j, 1.);

            if j + 3 < n {
                upper.push(j + 3, -0.25);
            }
            upper.diagonal(-1.);
        }
        let mut a = upper.finish();
        let mut factor = Factorization::analyze(&a, usize::MAX).unwrap();
        let storage = 2 * factor.values.len() - a.ncols();
        assert!(Pattern::new(&factor, &a, storage - 1).is_none());
        let plan = Pattern::new(&factor, &a, storage).unwrap();

        let mut signs = vec![1; 2 * n];
        signs[n..].fill(-1);

        for shift in [1e-8_f64, 0.1, 1., 1e5] {
            for j in 0..n {
                let k = a.col_range(j).end - 1;
                a.val_mut()[k] = 2. + shift.min(1.) * (j % 3) as f64;
            }

            for j in n..2 * n {
                let k = a.col_range(j).end - 1;
                a.val_mut()[k] = -shift * (1 + j % 5) as f64;
            }

            let mut reference: Vec<_> = (0..2 * n).map(|i| (i % 7) as f64 - 2.).collect();
            let mut result = reference.clone();

            factor.refactor(&a, Some(&signs)).unwrap();
            factor.solve_in_place(&mut reference);
            factor.values.fill(f64::NAN);
            let mut work = vec![f64::NAN; 2 * n];
            plan.factor(&mut factor, &a, n, &mut work).unwrap();
            assert!(factor.values.iter().all(|v| v.is_finite()));
            factor.solve_in_place(&mut result);

            for (x, y) in reference.into_iter().zip(result) {
                assert!((x - y).abs() <= 1e-9 * (1. + x.abs()), "{x} {y}");
            }
        }
    }
}
