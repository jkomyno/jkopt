Archived from .audit/simplex/improve.py (2026-12-12).

from pathlib import Path
p=Path('src/pdlp/simplex.rs')
s=Path('.audit/simplex/v9.rs').read_text()
s=s.replace('//! whose last m entries are the original row prices in minimization form.', '//! whose last m entries are row prices in minimization form. Internally\n//! each z coordinate is divided by its power-of-two scale.')
s=s.replace('        let mut table = vec![0.0; len];','''        let mut simplex=Self{table:vec![0.0;len],scale,basic:vec![0;m],status:vec![Basic;width]};
        simplex.reset(problem);
        Ok(simplex)
    }

    fn reset(&mut self,problem:&Problem) {
        let (n,m)=(problem.num_vars(),problem.num_rows());
        let width=n+m;
        for (j,b) in intervals(problem).enumerate(){
            self.status[j]=if j<n {b.nearest(0.0)}else{Basic};
        }
        for (i,j) in self.basic.iter_mut().enumerate(){
            *j=n+i;
        }
        let table=&mut self.table;
        let scale=&self.scale;''')
i=s.index('        let status = intervals(problem)')
j=s.index('    pub(super) fn basis',i)
s=s[:i]+'''    }

'''+s[j:]
s=s.replace('            *self = Self::new(problem).expect("the problem dimensions have not changed");','            self.table.fill(0.0);\n            self.reset(problem);')
s=s.replace('fn next(&self, state: &State, eps: f64, bland: bool)', 'fn next(&self, state: &State, eps: f64, dual_eps:f64, bland: bool)').replace('            if r.abs() > eps','            if r.abs() > dual_eps')
s=s.replace('        let mut checkpoint = Vec::new();','''        // Preserve the sign of an improving direction even when the
        // entire objective is smaller than the feasibility tolerance.
        let dual_eps=eps*problem.objective().iter().map(|c|c.abs()).fold(0.0,f64::max).min(1.0);
        let mut checkpoint = Vec::new();''').replace('let step = self.next(state, eps, bland);','let step = self.next(state, eps, dual_eps, bland);')
s=s.replace('            self.primal_step(state, column, if bland { 0.0 } else { eps * 0.5 })','''            self.primal_step(state, column, -reduced[column].signum(), if bland { 0.0 } else { eps * 0.5 })''')
s=s.replace('            Step::Optimal\n        }\n    }\n\n    fn dual_step', '''            // A free nonbasic variable at zero can lie inside an optimal
            // face. Move to an endpoint if one exists. A line has none.
            for (j,&side) in self.status.iter().enumerate(){
                if side==Free && reduced[j]==0.0 {
                    for sign in [1.0,-1.0] {
                        if let step @ Step::Pivot{..}=self.primal_step(state,j,sign,0.0) {return step;}
                    }
                }
            }
            Step::Optimal
        }
    }

    fn dual_step''')
s=s.replace('fn primal_step(&self, state: &State, column: usize, margin: f64) -> Step {\n        let sign = -state.reduced[column].signum();','fn primal_step(&self, state: &State, column: usize, sign:f64, margin: f64) -> Step {')
s=s.replace('v.log2().round().clamp(-40., 40.).exp2()', 'v.log2().round().clamp(-40.0, 40.0).exp2()').replace('.fold(0., f64::max)', '.fold(0.0, f64::max)').replace('= 1. / unit(*d);','= 1.0 / unit(*d);')
p.write_text(s)
