Archived from .audit/m6/green.py (2026-12-11).

import sys, numpy as np, highspy
h=highspy.Highs();h.silent();h.setOptionValue("threads",1)
h.readModel('.cache/benchmarks/netlib/greenbea.mps')
h.run(); l=h.getLp(); s=h.getSolution()
arr=np.array([float(v.split('\t')[1]) for v in open('.audit/m6/x/greenbea.tsv').read().splitlines()[1:]])
c=np.asarray(l.col_cost_); n=len(c); x=arr[:n]; y=arr[n:]
xs=np.array(s.col_value);ys=np.array(s.row_dual); a=l.a_matrix_; col=np.repeat(np.arange(n),np.diff(a.start_));row=np.array(a.index_)
rc=c-np.bincount(col,y[row]*a.value_,minlength=n)
print(np.max(np.abs(xs)),np.max(abs(x)),np.linalg.norm(c),np.linalg.norm(y))
for i in np.argsort(-np.abs((xs-x)*rc))[:12]:
 print(l.col_names_[i],*[round(z,9) for z in [xs[i],x[i],rc[i],(xs[i]-x[i])*rc[i],s.col_dual[i]]])
