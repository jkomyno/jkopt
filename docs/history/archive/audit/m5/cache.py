Archived from .audit/m5/cache.py (2026-12-11).

from pathlib import Path
p=Path('src/pdlp/direct.rs')
s=p.read_text().replace('impl Factorization {','''// Keep optional refinements from allocating a dense triangle on large LPs.
const MAX_REFINEMENT_VALUES: usize = 8 * 1024 * 1024;

impl Factorization {''').replace('        // Optional refinement must not reserve an unbounded dense factor.\n        Self::with_fill_limit(size, entries, 8 * 1024 * 1024)','        Self::with_fill_limit(size, entries, MAX_REFINEMENT_VALUES)').replace('        let symbolic = factorize_symbolic_cholesky(','''        let mut factor = Self::analyze(&matrix, max_values)?;
        factor.refactor(&matrix)?;
        Ok(factor)
    }

    fn analyze(matrix: &SparseColMat<usize, f64>, max_values: usize) -> Result<Self, SettingsError> {
        let symbolic = factorize_symbolic_cholesky(''')
s=s[:s.index('        let mut values = vec![0.0; symbolic')]+'''        let values = vec![0.0; symbolic.len_val()];
        let workspace = MemBuffer::new(symbolic.solve_in_place_scratch::<f64>(1, Par::Seq));
        Ok(Self { symbolic, values, workspace })
    }

    fn refactor(&mut self, matrix: &SparseColMat<usize, f64>) -> Result<(), SettingsError> {
        let mut scratch = MemBuffer::new(
            self.symbolic.factorize_numeric_ldlt_scratch::<f64>(Par::Seq, Default::default()),
        );
        self.symbolic
            .factorize_numeric_ldlt(
                &mut self.values,
                matrix.as_ref(),
                Side::Upper,
                LdltRegularization::default(),
                Par::Seq,
                MemStack::new(&mut scratch),
                Default::default(),
            )
            .map_err(|_| SettingsError::DirectFactorization)?;
        Ok(())
    }

'''+s[s.index('    pub(super) fn solve_in_place'):]
p.write_text(s)
p=Path('src/pdlp/direct/interior.rs')
s=p.read_text().replace('use faer::sparse::Triplet;', 'use faer::sparse::{SparseColMat, Triplet};')
s=s.replace('                let equality =', '''                // A fixed row has a free multiplier. In Phase I the shared
                // violation variable turns it into two distinct inequalities.
                let equality =''').replace('        // Both sides must have positive slack and multiplier even where\n        // the current face sets one of them to zero.', '        // Start each inequality strictly inside the positive orthant.')
s=s.replace('            fixed: self.fixed.clone(),','').replace('    pub(in crate::pdlp) fixed: Vec<bool>,','')
s=s[:s.index('impl Iterate {')]+'''/// The Newton matrix changes only on its dual diagonal between steps.
/// Retain the sparse ordering, symbolic factorization and storage.
pub(in crate::pdlp) struct NewtonSystem<'a> {
    problem: &'a Inequalities,
    upper: SparseColMat<usize, f64>,
    factor: Factorization,
    dual_shift: f64,
    inequalities: usize,
}

impl<'a> NewtonSystem<'a> {
    pub(in crate::pdlp) fn new(problem: &'a Inequalities, primal_shift: f64, dual_shift: f64) -> Option<Self> {
        let matrix = &problem.matrix;
        let (n, m) = (matrix.ncols(), matrix.nrows());
        let inequalities = problem.fixed.iter().filter(|&&eq| !eq).count();
        if inequalities == 0 {
            return None;
        }
        let mut entries = Vec::with_capacity(n + m + matrix.nnz());
        for j in 0..n {
            entries.push(Triplet::new(j, j, primal_shift));
        }
        for i in 0..m {
            let (indices, values) = matrix.row(i);
            for (&col, &a) in indices.iter().zip(values) {
                entries.push(Triplet::new(col as usize, n + i, -a));
            }
            entries.push(Triplet::new(n + i, n + i, -dual_shift));
        }
        let upper = SparseColMat::try_new_from_triplets(n + m, n + m, &entries).ok()?;
        let factor = Factorization::analyze(&upper, super::MAX_REFINEMENT_VALUES).ok()?;
        Some(Self { problem, upper, factor, dual_shift, inequalities })
    }

    /// Returns mean complementarity over inequalities before the step.
    pub(in crate::pdlp) fn step(
        &mut self,
        state: &mut Iterate,
        objective: &[f64],
    ) -> Option<f64> {
        let Inequalities { matrix, bounds, fixed, .. } = self.problem;
        let (n, m) = (matrix.ncols(), matrix.nrows());
        let Iterate { x, slack, y } = state;
        let mut rhs = vec![0.0; n + m];
        for (j, &cost) in objective.iter().enumerate() {
            rhs[j] = -cost;
        }
'''+s[s.index('        let mut mu = 0.0;'):]
s=s.replace('                entries.push(Triplet::new(col as usize, n + i, -a));\n                rhs', '                rhs').replace('            entries.push(Triplet::new(n + i, n + i, -ratio - dual));','''            // The diagonal is last in each sorted upper-triangular column.
            let diagonal = self.upper.col_range(n+i).end - 1;
            self.upper.val_mut()[diagonal] = -ratio - self.dual_shift;''').replace('let count = fixed.iter().filter(|&&eq| !eq).count() as f64;', 'let count = self.inequalities as f64;').replace('        let mut factor = Factorization::factor(n + m, &entries).ok()?;', '''        let factor = &mut self.factor;
        factor.refactor(&self.upper).ok()?;''').replace('                        (rhs[n + i] - base[n + i])','''                        // Near an active bound, forming A dx + Ax - b - s
                        // loses the small slack. Use S dy + Y ds instead.
                        (rhs[n + i] - base[n + i])''')
p.write_text(s)
p=Path('src/pdlp/boost.rs')
s=p.read_text().replace('interior::{Inequalities, Mode}', 'interior::{Inequalities, Mode, NewtonSystem}').replace('    let mut iterate = system.warm_start(x, &prices);','    let mut iterate = system.warm_start(x, &prices);\n    let mut newton = NewtonSystem::new(&system, 1e-7, 1e-9)?;').replace('|| iterate\n                .step(&system.matrix, &system.bounds, &objective, (1e-7, 1e-9))\n                .is_none()', '|| newton.step(&mut iterate, &objective).is_none()')
p.write_text(s)
p=Path('src/pdlp/phase1.rs')
s=p.read_text().replace('Inequalities, Iterate, Mode','Inequalities, Iterate, Mode, NewtonSystem').replace('        fixed: vec![false; m],\n','').replace('    for _ in 0..MAX_STEPS {','    let mut newton = NewtonSystem::new(&system, primal_shift, 1e-7)?;\n    for _ in 0..MAX_STEPS {')
s=s[:s.index('        let mu = state.step(')]+'''        let mu = newton.step(&mut state, &objective)?;
'''+s[s.index('        let ray = system.multipliers'):]
p.write_text(s)
