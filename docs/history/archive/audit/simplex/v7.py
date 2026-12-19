Archived from .audit/simplex/v7.py (2026-12-12).

from pathlib import Path
p=Path("src/pdlp/simplex.rs")
s=Path(".audit/simplex/v6.rs").read_text()
s=s.replace('        let n = problem.num_vars();\n        loop {','''        let n = problem.num_vars();
        let mut checkpoint=Vec::new();
        loop {''')
s=s.replace('            let step = self.next(state, eps, bland);','''            // A repeated basis under least-index pivoting indicates a
            // numerical cycle. Compare at doubling intervals in O(m+n) space.
            if bland {
                if self.status == checkpoint {return (Status::NumericalError,None);}
                if checkpoint.is_empty() || iterations.is_power_of_two() {
                    checkpoint.clone_from(&self.status);
                }
            }
            let step = self.next(state, eps, bland);''')
s=s.replace('    pub(super) fn solve(&mut self, problem:', '''    // Correct the final basis against the original sparse matrix. The last
    // m tableau columns give B⁻¹ for the primal solve and B⁻ᵀ for prices.
    fn correct(&self,problem:&Problem,activity:&[f64],products:&kkt::Products,x:&mut [f64],y:&mut [f64]) {
        let n=x.len();
        let units=&self.scale[n..];
        let residual:Vec<_>=products.activity.iter().zip(units).zip(activity)
            .map(|((&ax,&scale),&value)|ax/scale-value).collect();
        for (i,&j) in self.basic.iter().enumerate(){
            if j>=n {continue;}
            let inverse=&self.row(i)[n..];
            x[j]+=self.scale[j]*inverse.iter().zip(&residual).map(|(a,b)|a*b).sum::<f64>();
            let price=(problem.sense().sign()*problem.objective()[j]-products.aty[j])*self.scale[j];
            for ((v,&a),&scale) in y.iter_mut().zip(inverse).zip(units){
                *v-=price*a/scale;
            }
        }
    }

    pub(super) fn solve(&mut self, problem:''')
s=s.replace('        let mut x = state.z;\n        x.truncate(problem.num_vars());','        let mut x = state.z;\n        let activity=x.split_off(problem.num_vars());')
s=s.replace('        let kkt = kkt::evaluate(problem, &x, &y, &mut kkt::Products::default());','''        let mut products=kkt::Products::default();
        let mut kkt=kkt::evaluate(problem,&x,&y,&mut products);
        if status==Status::Optimal && kkt.worst()>1e-13 && settings.time_limit.is_none_or(|t|start.elapsed()<t) {
            let (mut trial_x,mut trial_y)=(x.clone(),y.clone());
            self.correct(problem,&activity,&products,&mut trial_x,&mut trial_y);
            let refined=kkt::evaluate(problem,&trial_x,&trial_y,&mut products);
            if refined.worst()<kkt.worst(){ (x,y,kkt)=(trial_x,trial_y,refined); }
        }''')
s=s.replace('if !kkt.worst().is_finite()\n            || (status == Status::Optimal && kkt.worst() > settings.tolerance)','if certificate.is_none() && (!kkt.worst().is_finite()\n            || (status == Status::Optimal && kkt.worst() > settings.tolerance))')
p.write_text(s)
