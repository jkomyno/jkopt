Archived from .audit/m5/report.py (2026-12-11).

import csv,math,statistics as st,sys
from collections import defaultdict
by=defaultdict(lambda:defaultdict(dict))
for file in sys.argv[1:]:
 for r in csv.DictReader(open(file),delimiter='\t'):
  by[r['solver']][r['round']][r['name']]=r
def charged(r):return float(r['seconds'] if r['verified']=='True' else r['limit'])
def sgm(rows):return 10*math.expm1(st.mean(math.log1p(charged(r)/10) for r in rows.values()))
means={}; timings={}
for name,rounds in by.items():
 print(name,[(len(rows),sum(r['verified']=='True' for r in rows.values()),round(sgm(rows),6)) for rows in rounds.values()])
 means[name]=[sgm(rows) for rows in rounds.values() if len(rows)==91]
 if not means[name]:continue
 print('median', st.median(means[name]))
 timings[name]={k:st.median(charged(rows[k]) for rows in rounds.values() if len(rows)==91) for k in rounds['1']}
 print('worst objectives',sorted((float(r['objective_error']),r['name']) for r in rounds['1'].values() if r['verified']=='True')[-3:])
 print('within 1e-4',sum(float(r['objective_error'])<=1e-4 and r['verified']=='True' for r in rounds['1'].values()))
for other in list(timings)[1:]:
 t=timings['jkopt']
 print('jkopt vs',other,'ratio', st.median(a/b for a,b in zip(means['jkopt'],means[other])), 'wins',sum(t[k]<timings[other][k] for k in t))
 print(sorted((round(t[k]-timings[other][k],3),k) for k in t)[:3],sorted((round(t[k]-timings[other][k],3),k) for k in t)[-3:])
