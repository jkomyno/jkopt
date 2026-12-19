Archived from .audit/m5/record.py (2026-12-11).

import csv,math,statistics as st
from collections import defaultdict
from pathlib import Path
by=defaultdict(lambda:defaultdict(dict))
for r in csv.DictReader(open('.audit/m5/final.tsv'), delimiter='\t'):
 assert r['verified']=='True' and r['device']=='cpu' and r['limit']=='10.0' and r['tolerance']=='0.0001'
 assert r['name'] not in by[r['solver']][r['round']]
 by[r['solver']][r['round']][r['name']]=r
assert len(by)==3
times={};meds={}
for solver,rounds in by.items():
 assert len(rounds)==5 and all(len(round_)==91 for round_ in rounds.values())
 times[solver]=[10*math.expm1(st.mean(math.log1p(float(r['seconds'])/10) for r in round_.values())) for round_ in rounds.values()]
 meds[solver]={name:st.median(float(rows[name]['seconds']) for rows in rounds.values()) for name in rounds['1']}
 print(solver,'counts', [sum(float(r['objective_error'])<=1e-4 for r in rows.values()) for rows in rounds.values()])
 print('Time',st.median(times[solver]), min(times[solver]),max(times[solver]))
 print('Worst error',max((float(r['objective_error']),r['name']) for rows in rounds.values() for r in rows.values()))
for solver in ['highs','highs-default']:
 ratios=[j/h for j,h in zip(times['jkopt'],times[solver])]
 print(solver,'paired ratio',st.median(ratios),'win count',sum(meds['jkopt'][k]<meds[solver][k] for k in meds['jkopt']))
 print('biggest differences',sorted((round(meds['jkopt'][k]-meds[solver][k],3),k) for k in meds['jkopt'])[:4])
with open('.cache/runs/m5-medians.tsv','w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n')
 w.writerow(['name', *[solver+'_seconds' for solver in by], *[solver+'_objective_error' for solver in by]])
 for name in meds['jkopt']:
  w.writerow([name,*[meds[solver][name] for solver in by], *[st.median(float(rows[name]['objective_error']) for rows in rounds.values()) for rounds in by.values()]])
