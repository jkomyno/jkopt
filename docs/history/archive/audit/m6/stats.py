Archived from .audit/m6/stats.py (2026-12-11).

import sys, csv,statistics as st
def read(path,solver):
 return {r['name']:r for r in csv.DictReader(open(path), delimiter='\t') if r['solver']==solver and r['round']=='1'}
def err(r): return max(float(r[k]) for k in ('primal','dual','gap'))
highs,default=[read('.cache/runs/m5-netlib.tsv',s) for s in ('highs','highs-default')]
for fn in sys.argv[1:]:
 r=read('.audit/m6/'+fn+'.tsv','jkopt')
 if not r:continue
 print(fn,len(r),'median', '%.2e'%st.median(map(err,r.values())), 'win/tie',[(sum(err(r[k])<err(h[k]) for k in r),sum(err(r[k])==err(h[k]) for k in r)) for h in (highs,default)],'obj pass',sum(float(v['objective_error'])<1e-4 for v in r.values()))
 print([(t,sum(err(x)<=t for x in r.values())) for t in (0,1e-16,1e-15,1e-14,1e-13,1e-10,1e-8)])
 print('worst',[(v['name'],'%.2g'%err(v),'%.2g'%float(v['objective_error'])) for v in sorted(r.values(),key=err,reverse=True)[:9]])
