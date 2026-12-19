Archived from .audit/m6/ref.py (2026-12-11).

from pathlib import Path
p=Path("src/pdlp/certificate.rs")
s=p.read_text().replace("struct Dot {","pub(super) struct Dot {").replace("    fn add(&mut self, a:", "    pub(super) fn add(&mut self, a:").replace("    fn value(self)", "    pub(super) fn value(self)")
p.write_text(s)
p=Path("src/pdlp/mod.rs")
s=p.read_text().replace("struct Point {","#[derive(Clone)]\nstruct Point {")
p.write_text(s)
p=Path("src/pdlp/direct/interior.rs")
s=p.read_text().replace("    factor: Factorization,", "    factor: Factorization,\n    signs: Option<Vec<i8>>,")
s=s.replace("            primal_shift,dual_shift,", """            primal_shift,
            dual_shift,
            signs: (!problem.phase_one).then(|| {
                let mut signs=vec![1;n+m];
                signs[n..].fill(-1);
                signs
            }),""")
s=s.replace("            if !self.problem.phase_one {\n                let diagonal", """            // A constant shift can stall progress on large coordinates.
            // Regularize the relative step, retaining a small absolute floor.
            if !self.problem.phase_one {
                let diagonal""")
s=s.replace("        let signs=(!self.problem.phase_one).then(|| {let mut signs=vec![1;n+m];signs[n..].fill(-1);signs});","        let signs=self.signs.as_deref();").replace(",signs.as_deref()",",signs").replace("if factor.refactor(&self.upper,signs).is_err(){","""if factor.refactor(&self.upper,signs).is_err(){
            // Retry an unstable relative step with the original uniform shift.
            signs?;""")
p.write_text(s)
p=Path("src/pdlp/boost.rs")
s=p.read_text().replace("use super::direct", "use super::certificate::Dot;\nuse super::direct")
s=s.replace('const REGULARIZATION: f64 = 1e-4;', 'const REGULARIZATION: f64 = 1e-6;\nconst MAX_CORRECTIONS: usize = 7;')
s=s[:s.index('        newton_step(')]+'''        refine(problem, candidate, &self.previous, settings.tolerance, settings, start)
            .map(|(_, point)| point)
    }
}

// Fix the variables on their bounds and zero the inactive multipliers.
// For the remaining submatrix B, solve B dx = b - Ax and Bᵀ dy = c - Aᵀy
// independently with one regularized [δI Bᵀ; B -δI] factor. A joint solve
// can amplify inconsistent residuals by 1/δ on a rank-deficient face.
fn refine(
    problem: &Problem,
    candidate: &Point,
    face: &[Side],
    mut error: f64,
    settings: &Settings,
    start: Instant,
) -> Option<(f64,Point)> {
    let mut point=candidate.clone();
'''+s[s.index('    let (vars,rows)'):]
s=s.replace('    let delta=1e-6;', '    let delta=REGULARIZATION;')
s=s.replace('    let mut factor=Factorization', '''    if size>MAX_ORDER && problem.num_vars()+problem.num_rows()>MAX_RELAX_ORDER {return None;}
    let mut factor=Factorization''')
s=s.replace('    for _ in 0..8 {','''    let mut costs=vec![Dot::default();n];
    for step in 0..=MAX_CORRECTIONS {''').replace('best=Some(Point{x:point.x.clone(),y:point.y.clone()});','best=Some((err,point.clone()));')
s=s[:s.index('        primal[..n]')]+'''        if step==MAX_CORRECTIONS || error==0.0 || settings.time_limit.is_some_and(|limit| start.elapsed()>=limit) { break; }
        primal[..n].fill(0.);
        dual[n..].fill(0.);
        // Accumulate both remainders so cancellation in b - Ax and c - Aᵀy
        // does not erase the correction when close to a solution.
        costs.fill(Dot::default());
        for (j,c) in free.iter().enumerate(){
            if let Some(c)=c {costs[*c].add(problem.sense().sign(),problem.objective()[j]);}
        }
        for (k,&(i,b)) in active.iter().enumerate(){
            let mut residual=Dot::default();
            residual.add(1.,b);
            let (indices, values)=problem.constraints().row(i);
            for (&j,&a) in indices.iter().zip(values){
                let j=j as usize;
                residual.add(-a,point.x[j]);
                if let Some(c)=free[j]{costs[c].add(-a,point.y[i]);}
            }
            primal[n+k]=residual.value();
        }
        for (v,cost) in dual.iter_mut().zip(&costs) { *v=cost.value(); }
'''+s[s.index('        factor.solve_in_place(&mut primal)'):]
s=s.replace('if let Some(refined)=refine(problem,Point{x:point.x.clone(),y:point.y.clone()},&face,error){\n                    let polished=kkt::evaluate(problem,&refined.x,&refined.y,&mut scratch).worst();', 'if let Some((polished,refined))=refine(problem,&point,&face,error,settings,start){')
p.write_text(s)
