"""Check saved comparisons against the pinned repository and report paired results."""
from fractions import Fraction as F
from pathlib import Path
from statistics import median,mean
import csv
if not __debug__:
    raise RuntimeError('Enable assertions')
here=Path(__file__).resolve().parent
def read(name):
    with (here/'results'/(name+'.csv')).open() as stream:
        return list(csv.DictReader(stream))
def index(name):
    rows=read(name)
    idx={(r['kind'],int(r['n']),r['sample']):r for r in rows}
    assert len(idx)==len(rows)
    return idx
p=index('planner')
a=index('overlap')
m=index('mesh')
r=index('rounded')
assert len(p)==141 and p.keys()==a.keys()==m.keys()==r.keys()
for k in p:
    assert 0<F(p[k]['direct'])<=F(p[k]['planner'])<=1
    assert 0<F(a[k]['overlap'])<=1
    for v in (m,r):
        assert 0<=F(v[k]['lower'])<=F(v[k]['upper'])<=1
        if v[k]['method']=='unreachable': assert F(v[k]['upper'])==0
with (here.parent/'benchmarks/results.csv').open() as f:
    for v in csv.DictReader(f):
        key=v['kind'],int(v['n']),v['sample']
        assert F(v['finer_search'])==F(p[key]['planner'])
with (here.parent/'replay.csv').open() as f:
    for v in csv.DictReader(f):
        key=v['dataset'],int(v['nodes']),v['snapshot']
        assert F(v['planned'])==F(p[key]['planner'])
        assert F(v['relay_fraction'])==F(p[key]['relay_share'])
def pct(v): return f'{float(v)*100:.2f}'
print('Family n count | median % direct, overlap, fixed mesh, planner, rounded | planner wins, losses vs rounded')
for family in ['balanced','fresh','heavy','tilted','uniform']:
    for n in (16,32,64):
        keys=[k for k in p if k[:2]==(family,n)]
        scores=[(F(p[k]['direct']),F(a[k]['overlap']),F(m[k]['lower']),F(p[k]['planner']),F(r[k]['lower'])) for k in keys]
        wins=sum(F(p[k]['planner'])>F(r[k]['upper']) for k in keys)
        losses=sum(F(p[k]['planner'])<F(r[k]['lower']) for k in keys)
        assert wins+losses==len(keys)
        print(family,n,len(keys),*(pct(median(x)) for x in zip(*scores)),wins,losses)
for desc,t in [('mesh',m),('rounded',r)]:
    print(desc,'largest fixed-topology uncertainty in percentage points',
          max(float(F(v['upper'])-F(v['lower'])) for v in t.values())*100)
    print('unreachable',sum(x['method']=='unreachable' for x in t.values()))
for family in ['Abilene','GEANT']:
    first=index('wan')
    local=index('remote')
    assert len(first)==len(local)==48 and first.keys()==local.keys()
    keys=[k for k in p if k[0]==family]
    for k in keys:
        assert F(first[k]['rate'])==F(p[k]['planner'])==F(local[k]['planner'])==F(local[k]['fixed_rate'])==1
    for mode,group1,group2,col1,col2 in [('original',first,p,'relay_share','relay_share'),('remote',local,local,'fixed_share','planner_share')]:
        fixed=mean(F(group1[k][col1]) for k in keys)
        planned=mean(F(group2[k][col2]) for k in keys)
        print(family,mode,'mean relayed % fixed/planner',pct(fixed),pct(planned),
              'relative reduction in mean relay share %',pct(1-planned/fixed))
rows=read('exact_three')
assert len(rows)==6253
gaps=[F(v['optimum'])-F(v['planner']) for v in rows]
assert min(gaps)==0 and max(gaps)==F(1,5)
print('Three nodes',len(rows),'ties',gaps.count(0),'mean % planner, optimum',
      *(pct(mean(F(v[key]) for v in rows)) for key in ('planner','optimum')))
