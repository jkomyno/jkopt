Archived from .audit/simplex/v3.py (2026-12-12).

from pathlib import Path
p=Path('src/pdlp/simplex.rs')
s=Path('.audit/simplex/v2.rs').read_text()
s=s.replace('    table: Vec<f64>,','    table: Vec<f64>,\n    scale: Vec<f64>,')
s=s.replace('        let mut table = vec![0.0; len];','''        // Equilibrate once using powers of two to keep endpoint changes exact.
        let mut scale=vec![0.0_f64;width];
        let unit=|v:f64| if v==0.0 {1.0} else {v.log2().round().clamp(-40.,40.).exp2()};
        for i in 0..m {
            let (indices,values)=problem.constraints().row(i);
            let largest=values.iter().map(|v|v.abs()).fold(0.,f64::max);
            scale[n+i]=unit(largest);
            for (&j,&v) in indices.iter().zip(values){
                let j=j as usize;
                scale[j]=scale[j].max(v.abs()/scale[n+i]);
            }
        }
        for d in &mut scale[..n]{*d=1./unit(*d);}
        let mut table = vec![0.0; len];''')
s=s.replace('table[i * width + j as usize] = -v;','table[i * width + j as usize] = -v * scale[j as usize] / scale[n+i];')
s=s.replace('            table,','            table,\n            scale,')
s=s.replace('let bounds: Vec<_> = intervals(problem).collect();','''let bounds: Vec<_> = intervals(problem).zip(&self.scale).map(|(b,&d)|Interval{lo:b.lo/d,hi:b.hi/d}).collect();''').replace('.map(|&v| v * problem.sense().sign())','.zip(&self.scale).map(|(&v,&d)| v * d * problem.sense().sign())')
s=s.replace('let y = self.row(row)[n..].iter().map(|a| a * sign).collect();','let y = self.row(row)[n..].iter().zip(&self.scale[n..]).map(|(a,d)| a * sign / d).collect();')
s=s.replace('                    direction.truncate(n);','                    direction.truncate(n);\n                    for (a,d) in direction.iter_mut().zip(&self.scale){*a*=d;}').replace('feasible: state.z[..n].to_vec(),','feasible: state.z[..n].iter().zip(&self.scale).map(|(v,d)|v*d).collect(),')
s=s.replace('        let kkt = kkt::evaluate','''        for (v,d) in x.iter_mut().zip(&self.scale){*v*=d;}
        for (v,d) in y.iter_mut().zip(&self.scale[problem.num_vars()..]){*v/=d;}
        let kkt = kkt::evaluate''')
p.write_text(s)
