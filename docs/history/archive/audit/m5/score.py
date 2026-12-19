Archived from .audit/m5/score.py (2026-12-11).

from scripts.compare_netlib import *
from types import SimpleNamespace
options = SimpleNamespace(time_limit=10.0,tolerance=1e-4)
times=[]
statuses = {r['name']:r['status'] for r in csv.DictReader(open('.audit/m5/base.tsv'),delimiter='\t')}
for case in csv.DictReader(open('benchmarks/netlib.tsv'),delimiter='\t'):
 s,lp=load(case)
 name=case['name']
 res=score(lp,case,(statuses[name], *read_point(Path('.audit/m5/base')/f'{name}.tsv',lp)),options)
 print(name,*res,sep='\t')
 times.append(res[1] if res[-1] else 10)
print(sum(t < 10 for t in times),10*math.expm1(sum(math.log1p(t/10) for t in times)/len(times)),file=sys.stderr)
