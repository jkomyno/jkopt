Archived from .audit/m6/fast.py (2026-12-11).

from pathlib import Path
p=Path('src/pdlp/direct/interior.rs')
s=Path('.audit/m6/both/interior.rs').read_text()
s=s.replace('only on its dual diagonal', 'only on its diagonal')
s=s.replace('''            let (indices, values) = matrix.row(i);
            for (&col, &a) in indices.iter().zip(values) {
                rhs[col as usize] += a * y[i];
            }''','''            let (indices, values) = matrix.row(i);
            let mut activity = 0.0;
            for (&col, &a) in indices.iter().zip(values) {
                let j = col as usize;
                rhs[j] += a * y[i];
                activity += a * x[j];
            }''').replace('rhs[n + i] = matrix.row_dot(i, x) - bounds[i];','rhs[n + i] = activity - bounds[i];')
s=s.replace('''                    for (&col, &a) in indices.iter().zip(values) {
                        residual[col as usize] += a * dy[i];
                    }
                    residual[n + i] += matrix.row_dot(i, dx)''','''                    let mut activity = 0.0;
                    for (&col, &a) in indices.iter().zip(values) {
                        let j = col as usize;
                        residual[j] += a * dy[i];
                        activity += a * dx[j];
                    }
                    residual[n + i] += activity''')
s=s.replace('        let mut direction = |base: &[f64]| {','''        let refinements = if self.problem.phase_one { 2 } else { 1 };
        let mut direction = |base: &[f64]| {''').replace('for _ in 0..2 {','for _ in 0..refinements {')
p.write_text(s)
