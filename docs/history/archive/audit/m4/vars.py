Archived from .audit/m4/vars.py (2026-12-11).

exec(open('.audit/m4/pang.py').read().split('print(len')[0])
from math import inf,isfinite
from collections import defaultdict
r=defaultdict(dict)
for c,col in a.items():
 for row,v in col.items():r[row][c]=v
typ={}
rhs=defaultdict(float)
l=defaultdict(float)
u=defaultdict(lambda: inf)
for line in Path('.cache/benchmarks/infeasible/pang.mps').read_text().splitlines():
 t=line.split()
 if line[0]!=' ':
    mode=t[0]
    continue
 if mode=='ROWS':typ[t[1]]=t[0]
 if mode=='RHS':
    for key,v in zip(t[1::2],t[2::2]):rhs[key]=float(v)
 if mode=='BOUNDS':
    if t[0]=='FR':l[t[2]]=-inf
    if t[0] in ('UP','FX'):u[t[2]]=float(t[3])
    if t[0] in ('LO','FX'):l[t[2]]=float(t[3])
for k in range(20):
 for row,d in r.items():
    for sign in ([1,-1] if typ[row]=='E' else [1 if typ[row]=='G' else -1]):
     for c,v in d.items():
        oth=sum(sign*b*(u[j] if sign*b>0 else l[j]) for j,b in d.items() if j!=c)
        if not isfinite(oth):continue
        implied=(sign*rhs[row]-oth)/(sign*v)
        if sign*v>0:l[c]=max(l[c],implied)
        else:u[c]=min(u[c],implied)
 if k in (0,2,7,19): print(k,[(c,l[c],u[c]) for c in free if c[:2]=='1A'])
