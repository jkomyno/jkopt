Archived from .audit/simplex/v9.py (2026-12-12).

from pathlib import Path
p=Path('src/pdlp/simplex.rs')
s=Path('.audit/simplex/v8.rs').read_text()
i=s.index('                    let y: Vec<_> = self.row(row)')
j=s.index('                Step::Unbounded',i)
s=s[:i]+'''                    self.separate(problem,settings,start,state,row,sign)
                }
'''+s[j:]
s=s.replace('    // Correct the final basis', '''    // A blocked dual pivot supplies a combination of rows whose minimum
    // over the box is positive, contradicting Mz=0. Small roundoff on a
    // basic column can still select an infinite endpoint. Try an interior
    // price on one-sided basic columns before giving up on the witness.
    fn separate(&self,problem:&Problem,settings:&Settings,start:Instant,state:&State,row:usize,sign:f64)->Option<Certificate> {
        let n=problem.num_vars();
        let y: Vec<_> = self.row(row)[n..].iter().zip(&self.scale[n..]).map(|(a,d)|a*sign/d).collect();
        let vars=problem.var_bounds();
        if let Some(proof)=certificate::farkas(problem,vars,y.clone()){return Some(proof);}
        let expired=||settings.time_limit.is_some_and(|t|start.elapsed()>=t);
        let reduction=presolve::propagate(problem,None,expired);
        let bounds=match &reduction{
            presolve::Reduction::Conflict(ray)=>return certificate::farkas(problem,vars,ray.clone()),
            presolve::Reduction::Tightened(b)=>b,
            presolve::Reduction::Unchanged=>vars,
        };
        if let presolve::Reduction::Tightened(_)=reduction && let Some(proof)=certificate::farkas(problem,bounds,y.clone()){return Some(proof);}
        // Since T_B is the identity, a signed sum of other tableau rows
        // prices each basic column independently. Verify the perturbed ray
        // on the unmodified model, including every nonbasic column.
        let mut shift=vec![0.0;y.len()];
        for (i,&j) in self.basic.iter().enumerate(){
            let b=state.bounds[j];
            if i==row || b.lo.is_finite()==b.hi.is_finite(){continue;}
            let side=if b.lo.is_finite(){1.0}else{-1.0};
            for (v,a) in shift.iter_mut().zip(&self.row(i)[n..]){*v+=side*a;}
        }
        let shifted=y.iter().zip(shift).zip(&self.scale[n..]).map(|((&a,b),d)|a+1e-9*b/d).collect();
        let proof=certificate::farkas(problem,bounds,shifted);
        #[cfg(feature="direct")]
        let proof=proof.or_else(||super::phase1::recover(problem,settings,start));
        proof
    }

    // Correct the final basis''')
p.write_text(s)
