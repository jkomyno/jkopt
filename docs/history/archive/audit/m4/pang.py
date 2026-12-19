Archived from .audit/m4/pang.py (2026-12-11).

from pathlib import Path
from fractions import Fraction as F
import sys
from collections import defaultdict
y = list(map(float, Path(sys.argv[1]).read_text().splitlines()))
mx=max(map(abs,y))
y=[v if abs(v)>1e-12*mx else 0. for v in y]
a=defaultdict(dict)
rows={}
free=set()
finite=set()
for line in Path('.cache/benchmarks/infeasible/pang.mps').read_text().splitlines():
    t=line.split()
    if line[0]!=' ':
        mode=t[0]
        continue
    if mode=='ROWS' and t[0]!='N': rows[t[1]]=y[len(rows)]
    if mode=='COLUMNS':
        for r,v in zip(t[1::2],t[2::2]):
            if r in rows:a[t[0]][r]=float(v)
    if mode=='BOUNDS':
        if t[0]=='FR':free.add(t[2])
        if t[0] in ('UP','FX'):finite.add(t[2])
print(len(rows),sum(v!=0 for v in y))
for c,entries in a.items():
    if c in finite:continue
    bad=sum(F(v)*F(rows[r]) for r,v in entries.items())
    if bad!=0 and (c in free or bad>0):
        print(c, 'free' if c in free else '', float(bad),[(r,v,rows[r]) for r,v in entries.items() if rows[r]!=0][:6])
