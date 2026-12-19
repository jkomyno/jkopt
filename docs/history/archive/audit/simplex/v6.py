Archived from .audit/simplex/v6.py (2026-12-12).

from pathlib import Path
p=Path('src/pdlp/simplex.rs')
s=Path('.audit/simplex/v4.rs').read_text()
i=s.index('            if violation.abs() > eps')
j=s.index('        if let Some((row, sign))',i)
s=s[:i]+'''            if violation.abs() <= eps {continue;}
            // Dual steepest edge. The activity columns are B⁻¹, so the
            // norm of this row is the length of the price direction.
            let weight=self.row(i)[self.status.len()-self.basic.len()..].iter().map(|a|a*a).sum::<f64>();
            let score=violation.powi(2)/weight;
            if leaving.is_none_or(|(k,_):(usize,f64)|if bland{j<self.basic[k]}else{score>largest}){
                leaving=Some((i,violation.signum()));
                largest=score;
            }
        }
'''+s[j:]
p.write_text(s)
