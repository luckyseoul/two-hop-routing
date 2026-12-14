"""Run python3 -I audit.py PATH_TO_TWO_HOP_ROUTING > results.csv (standard library)."""
from fractions import Fraction as F
import sys, random, runpy, csv
from pathlib import Path
from types import SimpleNamespace
from statistics import median
root = Path(sys.argv[1])
plan = SimpleNamespace(**runpy.run_path(str(root/'plan.py')))
dispatch = SimpleNamespace(**runpy.run_path(str(root/'dispatch.py')))
verify = dispatch.verify

def instance(n, seed, kind):
    w = [[1]*n for _ in range(n)]
    if kind == 'uniform':
        return w
    rnd = random.Random(20261213 + 1000*n + seed)
    for _ in range(3*n):
        perm = list(range(n))
        rnd.shuffle(perm)
        a = rnd.randint(1,100)
        for i,j in enumerate(perm):
            w[i][j] += a
    T = plan.peak(w)
    assert all(sum(line) == T for line in plan.lines(w))
    if kind == 'tilted':
        w = [[v*rnd.randint(80,100) for v in row] for row in w]
    return w

def balanced_cap(w,T,d):
    # For a rate x with demand a=d*x*w/T in a row, the best d integral
    # direct slots cover all floor(a) and the largest remaining fractions.
    # Each uncovered unit must consume at least one additional arc.
    n = len(w)
    def floor_loss(rows, p, q):
        z = 0
        for row in rows:
            full, tails = zip(*(divmod(p*v, q) for v in row))
            z += sum(sorted(tails,reverse=True)[d-sum(full):])
        return z
    def impossible(k):
        p,q = k*d,10**6*T
        slack = n*d*(10**6-k)*T
        return max(floor_loss(w,p,q),floor_loss(zip(*w),p,q)) > slack
    lo,hi=0,10**6
    if not impossible(hi):
        return F(1)
    while hi-lo>1:
        m=(hi+lo)//2
        if impossible(m): hi=m
        else: lo=m
    return F(hi,10**6)

def probe(w,kind):
    n = len(w)
    T = plan.peak(w)
    d = 2*n-1
    z = plan.solve(w,d,coarse=True)
    verify(w,z)
    dispatch.simulate(w,z,dispatch.build(w,z))
    base = F(z['best_direct'])*d
    raw = plan.dense(w,d,T,False)
    cert = plan.realize(w,d,T,raw,base)
    verify(w,cert)
    bound = max(raw[0],plan.short(w,d,T)[0])/d
    assert F(z['rate'])>=bound
    cap = balanced_cap(w,T,d) if kind != 'tilted' else None
    if kind == 'uniform':
        cap = F(2*n*n,(n+1)*d)
    if cap is not None:
        assert F(z['rate']) <= cap
    alt = plan.solve(w,d)
    verify(w,alt)
    dispatch.simulate(w,alt,dispatch.build(w,alt))
    fine = F(alt['rate'])
    assert fine>=F(z['rate']) and (not cap or fine<=cap)
    return [base/d,bound,F(z['candidates']['uniform']),F(z['candidates']['digits']),z['method'],F(z['rate']),cap,fine]

out = csv.writer(sys.stdout,lineterminator='\n')
out.writerow(['n','kind','sample','direct','theorem1','uniform_tuned','debruijn','chosen','rate','upper_bound','finer_search'])
for n in (16,32,64):
    for kind in ('uniform','balanced','tilted'):
        rows = []
        for seed in range(1 if kind=='uniform' else 10):
            row = probe(instance(n,seed,kind),kind)
            rows.append(row)
            out.writerow([n,kind,seed]+row)
            sys.stdout.flush()
        print(n,kind,[round(float(median(r[k] for r in rows))*100,3) if rows[0][k] else None for k in (0,1,2,3,5,6,7)],'wins',sum(r[1]>r[0] for r in rows),[r[4] for r in rows],file=sys.stderr)
