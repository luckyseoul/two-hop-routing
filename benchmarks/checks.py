"""Exact arithmetic checks and one schedule regression. Run python3 -I checks.py PATH_TO_REPO."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from pathlib import Path
import sys, runpy, random, csv
from types import SimpleNamespace
if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(sys.argv[1])
plan = SimpleNamespace(**runpy.run_path(str(root/'plan.py')))
dispatch = SimpleNamespace(**runpy.run_path(str(root/'dispatch.py')))
a, delta, gamma = F('1.4045'), F('.013'), F('.8090007')
f = lambda q: q-a*q*q+a*q**3/4
df = lambda q: 1-2*a*q+3*a*q*q/4
q = F('.43')
assert gamma < 1 and gamma > 2*(a-1)
assert 1/(4*a)+delta < 1-gamma
assert df(q)+delta == F('-.0001009625')
assert f(q)-(1-q)*delta-q*(df(q)+delta)==F('.19085825925')<1-gamma
q = F('.6')
assert a*q*q <= (2-q)*(a-1) and df(q)<0
assert f(q)+delta == F('.183223')<1-gamma
assert 8*(a-1)-3 == F('.236')
assert 2*gamma+2-a == F('2.2135014')
# Independently enumerate both Bernoulli outcomes, including threshold cases.
def reserve(p,ell):
    r = min(delta,(a-1)*p) if p<=1/a else F(0)
    v = max(F(0),1+ell-a*(p+ell))
    lo = 1-(p*v+r)/(1-p)
    hi = 1+v
    assert lo>=0 and 0<=hi-lo<=1
    assert hi*p+lo*(1-p)==1-r
    assert 0<=1+ell-lo<=a*(p+ell) and 0<=2+ell-hi<=a*(p+ell)
    return r,[(p,hi),(1-p,lo)]
points = [F(k,64) for k in range(64)] + [1/a,delta/(a-1),1/a+F(1,1000000),F('.43'),F('.215')]
cases = [reserve(p,ell) for p in points for ell in (0,1,4)]
for r,X in cases:
    for s,Y in cases:
        overlap = sum(px*py*min(x,y) for px,x in X for py,y in Y)
        assert overlap >= gamma-2*min(r,s)
print('Reserve constants and',len(cases)**2,'two-cell tests passed')
getcontext().prec=55
def w(n): return (2*D(n)*D(2*n).ln()).sqrt()
def old(n): return D('1.4')*(n-2-4*w(n))/(2*n-1)
for k,x in [(195,D(0)),(30769,D(5)/8),(180663,D(2)/3)]:
    assert old(k-1)<x<old(k)
margin=lambda n: D('.0008')*n-D('2.2016')-5*w(n)
assert margin(1715318945)<0<margin(1715318946)
bound = lambda n: F((2*n-3)**2,(2*n-1)*(3*n-5))
assert bound(13)<F(5,8)<bound(14)==F(625,999)
print('Original threshold checks passed')
# In the uniform matrix, make the missing slot in every row a loop.
# Use all remaining capacity for the two-hop portions of the self-demands.
for n in (3,16,32,64):
    d=2*n-1
    wgt=[[1]*n for _ in range(n)]
    cap=[[2-int(i==j) for j in range(n)] for i in range(n)]
    cert=dict(degree=d, capacity=cap,slots=list(plan.decompose(cap)),units=n+1,
              multiplier=2*n, direct=[[n+1 if i==j else 2*n for j in range(n)] for i in range(n)],
              routes=[[i,h,i,1] for i in range(n) for h in range(n) if i!=h],
              rate=str(F(2*n*n,(n+1)*d)),best_direct=str(F(n,d)))
    dispatch.simulate(wgt,cert,dispatch.build(wgt,cert))
print('Uniform optimal schedules passed')
# Reproduce the nonmonotone packing example independently of the CSV.
n,seed=64,8
rng=random.Random(20261213+1000*n+seed)
wgt=[[1]*n for _ in range(n)]
for _ in range(3*n):
    order=list(range(n))
    rng.shuffle(order)
    weight=rng.randint(1,100)
    for i,j in enumerate(order):
        wgt[i][j]+=weight
T=plan.peak(wgt)
d=2*n-1
z=plan.solve(wgt,d,coarse=True)
assert F(z['rate'])==F(115207,153416)
assert plan.pack(wgt,d,T,90) is None and plan.pack(wgt,d,T,91) is None
choice=plan.pack(wgt,d,T,92)
assert choice is not None
alt=plan.realize(wgt,d,T,choice,F(z['best_direct'])*d)
assert F(alt['rate'])==F(23,25)
assert F(plan.solve(wgt,d)['rate'])==F(23,25)
dispatch.simulate(wgt,alt,dispatch.build(wgt,alt))
print('64-node sample 8: 90% and 91% fail greedy packing, 92% schedule verified')
with Path(__file__).with_name('results.csv').open() as stream:
    rows=list(csv.DictReader(stream))
assert len(rows)==63
for kind,count in [('balanced',26),('tilted',23),('uniform',2)]:
    group=[r for r in rows if r['kind']==kind]
    assert len(group)==(3 if kind=='uniform' else 30)
    assert sum(F(r['finer_search'])>F(r['rate']) for r in group)==count
    for r in group:
        assert F(r['direct'])<F(r['rate'])<=F(r['finer_search'])<=F(r['upper_bound'] or 1)
print('Results table passed')
