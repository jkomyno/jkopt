Archived from .audit/m6/face.py (2026-12-11).

from pathlib import Path
p=Path('src/pdlp/direct/interior.rs')
s=Path('.audit/m6/base/interior.rs').read_text().replace('    pub(in crate::pdlp) fn multipliers(','''    pub(in crate::pdlp) fn active<'a>(&'a self, it: &'a Iterate) -> impl Iterator<Item=(usize,bool)> + 'a {
        self.prices.iter().enumerate().filter_map(move |(i,&(j,side))| {
            (self.fixed[i] || it.slack[i] < it.y[i]).then_some((j, side>0.))
        })
    }

    pub(in crate::pdlp) fn multipliers(''')
p.write_text(s)
p=Path('src/pdlp/boost.rs')
s=Path('.audit/m6/boost.long').read_text().replace('fn relax_face(',Path('.audit/m6/face.rs').read_text()+'\nfn relax_face(').replace('    for _ in 0..MAX_RELAX_STEPS {','    let mut attempts=0;\n    for _ in 0..MAX_RELAX_STEPS {').replace('            best=Some(point);','''            if attempts==0 || (attempts==1 && error<=1e-11) {
                attempts+=1;
                let m=problem.num_rows();
                let mut face=vec![Side::Free;m+problem.num_vars()];
                for (j,lower) in system.active(&iterate){
                    let index=if j<m {problem.num_vars()+j} else {j-m};
                    face[index]=if lower {Side::Lower} else {Side::Upper};
                }
                if let Some(mut refined)=refine(problem,Point{x:point.x.clone(),y:point.y.clone()},&face,error){
                    let polished=kkt::evaluate(problem,&refined.x,&refined.y,&mut scratch).worst();
                    if polished<1e-13 {return Some(refined);}
                    best_error=polished;
                    best=Some(refined);
                    continue;
                }
            }
            best=Some(point);''').replace('Some(mut refined)','Some(refined)')
p.write_text(s)
