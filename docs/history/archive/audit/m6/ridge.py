Archived from .audit/m6/ridge.py (2026-12-11).

from pathlib import Path
p=Path('src/pdlp/direct/interior.rs')
s=Path('.audit/m6/early/interior.rs').read_text().replace('    dual_shift: f64,\n    inequalities:', '    primal_shift: f64,\n    dual_shift: f64,\n    inequalities:').replace('            dual_shift,\n            inequalities,','            primal_shift,dual_shift,\n            inequalities,').replace('            rhs[j] = -cost;','''            rhs[j] = -cost;
            if !self.problem.phase_one {
                let diagonal=self.upper.col_range(j).end-1;
                self.upper.val_mut()[diagonal]=self.primal_shift/(1.0+x[j].abs()).powi(2);
            }''').replace('            self.upper.val_mut()[diagonal] = -ratio - self.dual_shift;', '''            self.upper.val_mut()[diagonal] = -ratio - if self.problem.phase_one {self.dual_shift} else { self.dual_shift / (1.0+y[i].abs()).powi(2) };''')
p.write_text(s)
p=Path('src/pdlp/boost.rs')
s=Path('.audit/m6/early/boost.rs').read_text().replace('    for _ in 0..MAX_RELAX_STEPS {','    for it in 0..MAX_RELAX_STEPS {').replace('        if !error.is_finite() {','        eprintln!("step {it} {error:.2e} obj {:.10e} x {:.1e} y {:.1e}", kkt::evaluate(problem,&point.x,&point.y,&mut scratch).primal_objective,iterate.x.iter().copied().fold(0.,f64::max), iterate.y.iter().copied().fold(0.,f64::max));\n        if !error.is_finite() {')
p.write_text(s)
