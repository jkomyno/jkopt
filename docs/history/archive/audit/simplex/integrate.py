Archived from .audit/simplex/integrate.py (2026-12-12).

from pathlib import Path
p=Path('src/pdlp/mod.rs')
s=p.read_text().replace('mod scaling;','mod scaling;\nmod simplex;').replace('pub use certificate::Certificate;', 'pub use certificate::Certificate;\npub use simplex::BasisStatus;')
s=s.replace('    /// The direct solver was requested', '''    /// Simplex needs a linear program on one CPU thread in double precision.
    UnsupportedSimplexProblem,
    /// The dense simplex tableau would exceed 64 MiB.
    SimplexTooLarge,
    /// The direct solver was requested''')
s=s.replace('            Self::DirectUnavailable =>', '''            Self::UnsupportedSimplexProblem => f.write_str("simplex needs a linear program, one CPU thread and f64"),
            Self::SimplexTooLarge => f.write_str("simplex tableau exceeds 64 MiB, use PDHG for larger LPs"),
            Self::DirectUnavailable =>''')
s=s.replace('    /// The iteration produced a non-finite value. The solver state was reset.', '    /// The iteration produced a non-finite value or simplex could not verify\n    /// the final basis or certificate. The solver state was reset.')
s=s.replace('    Pdhg(Pdhg),','    Pdhg(Pdhg),\n    Simplex(simplex::Simplex),')
s=s.replace('    /// Prepares a cached sparse direct solver', '''    /// Prepares bounded-variable primal and dual simplex for a small LP.
    ///
    /// The session retains a dense tableau across changes to bounds and costs.
    /// A pivot or a move to the opposite bound counts as one iteration.
    /// The solver checks the original LP before reporting optimality.
    ///
    /// # Errors
    ///
    /// Rejects invalid settings, non-linear models, devices other than a
    /// single CPU thread in `f64`, and tableaux above 64 MiB. For `m` rows
    /// and `n` variables the tableau takes `8 * m * (n + m)` bytes.
    ///
    /// # Examples
    ///
    /// ```
    /// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
    /// let a = Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)])?;
    /// let lp = Problem::maximize(vec![2., 1.], a,
    ///     Bounds::at_most(vec![3.])?, Bounds::nonnegative(2))?;
    /// let mut solver = Solver::new_simplex(&lp, Settings::default())?;
    /// assert_eq!(solver.solve().status, Status::Optimal);
    /// solver.set_var_bounds(Bounds::new(vec![0., 0.], vec![1., 3.])?)?;
    /// let child = solver.solve();
    /// assert_eq!(child.x, [1., 2.]);
    /// assert_eq!(child.iterations, 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new_simplex(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        validate_settings(&settings)?;
        if settings.device != Device::Cpu || settings.precision != Precision::F64
            || settings.threads != 1 || problem.quadratic().is_some() || !problem.cones().is_empty(){
            return Err(SettingsError::UnsupportedSimplexProblem);
        }
        let simplex = simplex::Simplex::new(problem)?;
        Ok(Self { problem:problem.clone(), settings, center:Point::zero(problem), backend:Backend::Simplex(simplex) })
    }

    /// Returns the current simplex basis in variable and row order.
    /// Other methods return `None`. After edits, the next solve reconciles
    /// the nonbasic positions with the new bounds.
    ///
    /// # Examples
    ///
    /// ```
    /// use jkopt::{BasisStatus, Bounds, Csr, Problem, Settings, Solver};
    /// let a = Csr::from_triplets(1, 1, [(0, 0, 1.)])?;
    /// let lp = Problem::maximize(vec![1.], a,
    ///     Bounds::at_most(vec![3.])?, Bounds::nonnegative(1))?;
    /// let mut solver = Solver::new_simplex(&lp, Settings::default())?;
    /// solver.solve();
    /// let (variables, rows) = solver.basis().unwrap();
    /// assert_eq!(variables, [BasisStatus::Basic]);
    /// assert_eq!(rows, [BasisStatus::Upper]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use]
    pub fn basis(&self) -> Option<(&[BasisStatus], &[BasisStatus])> {
        match &self.backend {
            Backend::Simplex(simplex) => Some(simplex.basis()),
            _ => None,
        }
    }

    /// Prepares a cached sparse direct solver''')
s=s.replace('    /// conventions of [`Solution`].','''    /// conventions of [`Solution`]. Simplex retains its basic columns and
    /// selects the nearest finite bounds for nonbasic variables and row
    /// activities using `x`. It recomputes prices from the basis.''')
s=s.replace('        self.center.x.copy_from_slice(x);','''        if let Backend::Simplex(simplex) = &mut self.backend {
            simplex.warm_start(&self.problem,x);
            return Ok(());
        }
        self.center.x.copy_from_slice(x);''')
s=s.replace('    /// starts. A start that is already optimal returns without iterating.', '''    /// starts. Simplex retains its basis instead. A starting point or basis
    /// that is already optimal returns without iterating.''')
s=s.replace('            Backend::Pdhg(pdhg) => {','''            Backend::Simplex(simplex) => simplex.solve(&self.problem, &self.settings),
            Backend::Pdhg(pdhg) => {''')
p.write_text(s)
p=Path('src/lib.rs')
p.write_text(p.read_text().replace('pub use pdlp::{Certificate','pub use pdlp::{BasisStatus, Certificate'))
p=Path('src/main.rs')
s=p.read_text().replace('--method <pdhg|direct>   Solver method', '--method <pdhg|direct|simplex>  Solver method').replace('let mut direct = false;','let mut method = Solver::new;').replace('direct = match value()', 'method = match value()').replace('"pdhg" => false,','"pdhg" => Solver::new,').replace('"direct" => true,','"direct" => Solver::new_direct,\n                    "simplex" => Solver::new_simplex,')
s=s[:s.index('    let solver = if direct')]+'''    let solver = method(problem,settings);
'''+s[s.index('    let mut solver = solver.map_err'):]
p.write_text(s)
