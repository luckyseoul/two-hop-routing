"""Require exact full service on an unchanged, demand-oblivious biased mesh."""
import csv,sys,runpy
from fractions import Fraction as F
from math import lcm
from types import SimpleNamespace
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
here=Path(__file__).resolve().parent
lp=SimpleNamespace(**runpy.run_path(str(here/'flow_lp.py')))
plan,dispatch=lp.load(here.parent)
matrices=runpy.run_path(str(here.parent/'replay.py'))['matrices']

def full(w,remote=False):
    n=len(w); N=n*n; T=plan.peak(w); d=2*n-1
    g=2*np.ones((n,n),dtype=np.int64)-np.eye(n,dtype=np.int64)
    if remote:
        np.fill_diagonal(g,0)
        g[np.arange(n),(np.arange(n)+1)%n]+=1
    i,h,j=lp.paths(w,g)
    k=np.arange(len(i))
    second=h>=0
    row=np.r_[i*n+j,N+i*n+np.where(second,h,j),N+h[second]*n+j[second]]
    col=np.r_[k,k,k[second]]
    mat=coo_matrix((np.ones(len(row)),(row,col)),shape=(2*N,len(k))).tocsc()
    demand=d*np.asarray(w).ravel()
    # Minimize two-hop volume subject to full delivery. Scale by T first
    # so that one unit of measurement in the source trace is integral.
    sol=linprog(second.astype(float),A_ub=mat[N:],b_ub=T*g.ravel(),
                A_eq=mat[:N],b_eq=demand,method='highs-ds')
    if not sol.success:
        raise ValueError(sol.message)
    f=[F(float(x)).limit_denominator(1000) for x in sol.x]
    scale=lcm(*(x.denominator for x in f))
    direct=plan.zeros(n); routes=[]
    for a,r,b,v in zip(i,h,j,f):
        if not v: continue
        z=int(v*scale)
        if r<0: direct[a][b]=z
        else: routes.append([int(a),int(r),int(b),z])
    base=plan.threshold(w,d,F(0),d)[0]
    z=dict(degree=d,capacity=g.tolist(),slots=list(plan.decompose(g.tolist())),
           units=T*scale,multiplier=d*scale,direct=direct,routes=routes,
           rate='1',best_direct=str(base/d))
    dispatch.simulate(w,z,dispatch.build(w,z))
    total=d*sum(map(sum,w))
    actual=F(sum(route[3] for route in routes),scale*total)
    # Direct capacity per pair gives an unavoidable relay share.
    floor=F(sum(max(0,d*w[i][j]-T*int(g[i,j])) for i in range(n) for j in range(n)),total)
    assert actual>=floor
    if actual>floor:
        # A nonnegative capacity price yields a lower bound on relay cost.
        # Each path pays its price plus one unit if relayed.
        prices=[max(F(0),F(-float(v)).limit_denominator(1000)) for v in sol.ineqlin.marginals]
        least=[None]*N
        for a,r,b in zip(i,h,j):
            k=int(a*n+b)
            cost=prices[k] if r<0 else 1+prices[a*n+r]+prices[r*n+b]
            if least[k] is None or cost<least[k]: least[k]=cost
        bill=sum((cost or 0)*int(v) for cost,v in zip(least,demand))
        cover=T*sum(int(c)*p for c,p in zip(g.ravel(),prices))
        assert actual==(bill-cover)/total
    return actual

if __name__=='__main__':
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['kind','n','sample','rate','relay_share'])
    for kind,seed,w in matrices(Path(sys.argv[1]),False):
        out.writerow([kind,len(w),seed,1,full(w)])
        sys.stdout.flush()
