Archived from .audit/m4/boost-transform.py (2026-12-11).

from pathlib import Path
s=Path('../boost-phase1.rs').read_text()
s=s[:s.index('pub fn recover')].replace('use super::{Problem,Certificate};','use super::{Problem,Point,Products,kkt,scaling::Scaling};') + '''
pub(super) fn attempt(p:&Problem, candidate:&Point, products:&Products, eps:f64)->Option<Point>{
    let (scaling,matrix)=Scaling::new(p.constraints(),p.row_bounds(),p.objective(),&[]);
    let sign=p.sense().sign();
    let mut x=scaling.vars(candidate.x.iter().copied());
    let mut full_y=scaling.duals(candidate.y.iter().copied());
    full_y.extend(scaling.objective(p.objective().iter().zip(&products.aty).map(|(c,a)|sign*c-a)));
    let c=scaling.objective(p.objective().iter().map(|v|sign*v));
    let lo=scaling.rows(p.row_bounds().lower().iter().copied());
    let hi=scaling.rows(p.row_bounds().upper().iter().copied());
    let xl=scaling.vars(p.var_bounds().lower().iter().copied());
    let xu=scaling.vars(p.var_bounds().upper().iter().copied());
    let mut bounds=vec![];let mut prices=vec![];let mut triplets=vec![];
    let mut y=vec![];let mut s=vec![];
    let n=p.num_vars();
    for (i,(&l,&u)) in lo.iter().chain(&xl).zip(hi.iter().chain(&xu)).enumerate(){
        for (sign,target) in [(1.,l),(-1.,u)]{
            if !target.is_finite(){continue;}
            let row=bounds.len();
            bounds.push(sign*target);
            y.push((sign*full_y[i]).max(eps));
            let a=if i < p.num_rows(){
                let (indices,values)=matrix.row(i);
                for (&j,&a) in indices.iter().zip(values){triplets.push((row,j as usize,sign*a));}
                prices.push((i,sign));
                matrix.row_dot(i,&x)
            }else{
                triplets.push((row,i-p.num_rows(),sign));
                x[i-p.num_rows()]
            };
            s.push((sign*(a-target)).max(eps));
        }
    }
    let m=bounds.len();
    let matrix=Csr::from_triplets(m,n,triplets).ok()?;
    let mut entries=Vec::new();
    let reg=1e-7;
    let refinements=2;
''' + s[s.index('    for j in 0..n {entries.push'):s.index('        let mut ray=vec!')]
s=s[:s.index('        rhs[n-1]=-1.;')]+'''        for (r,&v) in rhs.iter_mut().zip(&c){*r=-v;}
'''+s[s.index('        let mut mu=0.;'):]
s+='''
        let mut point=Point{x:x.clone(),y:vec![0.;p.num_rows()]};
        for (&(i,a),&v) in prices.iter().zip(&y) {point.y[i]+=a*v;}
        scaling.to_original(&mut point.x,&mut point.y);
        let measured=kkt::evaluate(p,&point.x,&point.y,&mut Products::default());
        eprintln!("  #{k} p={:.2e} d={:.2e} g={:.2e} obj={:.6e}",measured.primal,measured.dual,measured.gap,measured.primal_objective);
        if measured.worst()<1e-4{return Some(point);}
    }
    None
}
'''
Path('src/pdlp/boost.rs').write_text(s)
p=Path('src/pdlp/mod.rs')
s=p.read_text().replace('for idx in [14,15,16,17,18]', 'for idx in [17]').replace('for eps in [0.01]', 'for eps in [1e-4,1e-6]')
p.write_text(s)
