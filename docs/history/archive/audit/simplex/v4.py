Archived from .audit/simplex/v4.py (2026-12-12).

from pathlib import Path
p=Path('src/pdlp/simplex.rs')
s=Path('.audit/simplex/v3.rs').read_text()
s=s.replace('self.primal_step(state, column)','self.primal_step(state, column, if bland {0.0} else {eps*0.5})')
s=s.replace('fn primal_step(&self, state: &State, column: usize)', 'fn primal_step(&self, state: &State, column: usize, margin:f64)')
i=s.index('        let mut distance =')
j=s.index('    fn move_column',i)
s=s[:i]+'''        let distance = (state.bounds[column].endpoint(to) - state.z[column]).abs();
        // Harris ratio test. First bound the step with a little feasibility
        // slack, then pick the largest pivot among the close constraints.
        let candidates=self.basic.iter().enumerate().filter_map(|(i,&j)|{
            let rate=-self.row(i)[column]*sign;
            if rate.abs()<=PIVOT_TOLERANCE {return None;}
            let side=if rate>0.0{Upper}else{Lower};
            let limit=((state.bounds[j].endpoint(side)-state.z[j])/rate).max(0.0);
            limit.is_finite().then_some((i,j,side,limit,rate.abs()))
        });
        let max_step=candidates.clone().fold(distance,|max,(_,_,_,limit,pivot)|max.min(limit+margin/pivot));
        let mut best=if distance.is_finite(){Step::Flip{column,to}}else{Step::Unbounded{column,sign}};
        let mut first=if distance<=max_step {column} else {usize::MAX};
        let mut largest=0.0;
        for (i,j,side,limit,pivot) in candidates {
            if limit<=max_step && if margin==0.0 {j<first} else {pivot>largest}{
                first=j;
                largest=pivot;
                best=Step::Pivot{row:i,column,to:side};
            }
        }
        best
    }

'''+s[j:]
s=s.replace('settings.tolerance.min(1e-9)','settings.tolerance.min(1e-7)')
p.write_text(s)
