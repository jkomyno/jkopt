Archived from .audit/m6/record.py (2026-12-11).

import csv,math,statistics as st
from collections import defaultdict
from pathlib import Path
by=defaultdict(lambda:defaultdict(dict))
for r in csv.DictReader(open('.audit/m6/final.tsv'),delimiter='\t'):
 assert r['verified']=='True' and r['device']=='cpu' and r['limit']=='10.0' and r['tolerance']=='0.0001'
 assert r['name'] not in by[r['solver']][r['round']]
 r['worst']=max(float(r[x]) for x in ('primal','dual','gap'))
 by[r['solver']][r['round']][r['name']]=r
assert len(by)==3
times={};metrics=('seconds','objective_error','worst');meds={}
for solver,rounds in by.items():
 assert len(rounds)==5 and all(len(round_)==91 for round_ in rounds.values())
 times[solver]=[10*math.expm1(st.mean(math.log1p(float(r['seconds'])/10) for r in round_.values())) for round_ in rounds.values()]
 meds[solver]={name:{k:st.median(float(rows[name][k]) for rows in rounds.values()) for k in metrics} for name in rounds['1']}
 print(solver,'counts', [sum(float(r['objective_error'])<=1e-4 for r in rows.values()) for rows in rounds.values()])
 print('Time',st.median(times[solver]), min(times[solver]),max(times[solver]),'totals',[round(sum(float(v['seconds']) for v in rr.values()),3) for rr in rounds.values()])
 print('Worst error',max((float(r['objective_error']),r['name']) for rows in rounds.values() for r in rows.values()))
 print('worst residual',max((r['worst'],r['name']) for rows in rounds.values() for r in rows.values()))
 print('per LP median residual percentiles 50/90/95/99',[sorted(r['worst'] for r in meds[solver].values())[math.ceil(91*p)-1] for p in [.5,.90,.95,.99]])
 print('solved to 1e-8',sum(r['worst']<=1e-8 for r in meds[solver].values()))
for solver in ['highs','highs-default']:
 ratios=[j/h for j,h in zip(times['jkopt'],times[solver])]
 a,b=meds['jkopt'],meds[solver]
 print(solver,'paired ratio',st.median(ratios),'win count',sum(a[k]['seconds']<b[k]['seconds'] for k in a))
 print('biggest differences',sorted((round(a[k]['seconds']-b[k]['seconds'],3),k) for k in a)[:4])
 print('residual wins 1x/2x/10x vs losses',[(sum(a[k]['worst']*t<b[k]['worst'] for k in a),sum(a[k]['worst']>b[k]['worst']*t for k in a)) for t in (1,2,10)])
 print('residual wins and losses treating <1e-12 as tied',[(sum(max(a[k]['worst'],t)<max(b[k]['worst'],t) for k in a),sum(max(a[k]['worst'],t)>max(b[k]['worst'],t) for k in a)) for t in [1e-12]])
 for name in ['dfl001','pilot87','greenbea']:
  print(name, a[name], b[name])
with open('.cache/runs/m6-medians.tsv','w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n')
 w.writerow(['name',*[solver+'_'+k for k in metrics for solver in by]])
 for name in meds['jkopt']:
  w.writerow([name,*[meds[solver][name][k] for k in metrics for solver in by]])
