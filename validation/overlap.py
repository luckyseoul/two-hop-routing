"""Finite implementation of Bentert, Avin & Schmid §3 with eight dependent
roundings and per-instance scaling. Not the authors' software.
Usage: python3 -I validation/overlap.py CACHE > overlap.csv
"""
import csv
from fractions import Fraction as F
from pathlib import Path
import random
import runpy
import sys
import numpy as np

here=Path(__file__).resolve().parent
suite=runpy.run_path(str(here/'workloads.py'))
plan=suite['plan']
dispatch=suite['dispatch']

def round_cycle(w,T,rng):
    """Dependent rounding on a bipartite graph with integral line totals.
    Alternate signs around a cycle of fractional edges, preserving both
    margins and each edge's conditional mean. Eliminate at least one edge.
    """
    n=len(w)
    c=[[x*(n-1)//T+1 for x in row] for row in w]
    r=[[x*(n-1)%T for x in row] for row in w]
    neighbors=[set() for _ in range(2*n)]
    for i,row in enumerate(r):
        for j,x in enumerate(row):
            if x:
                neighbors[i].add(j+n)
                neighbors[j+n].add(i)
    for start in range(n):
        while neighbors[start]:
            walk=[start]
            seen={start:0}
            while True:
                options=sorted(neighbors[walk[-1]])
                if len(walk)>1:
                    options.remove(walk[-2])
                v=rng.choice(options)
                if v in seen:
                    walk=walk[seen[v]:]+[v]
                    break
                seen[v]=len(walk)
                walk.append(v)
            edges=[(min(i,j),max(i,j)-n,1-2*(k%2)) for k,(i,j) in enumerate(zip(walk,walk[1:]))]
            up=min(T-r[i][j] if s==1 else r[i][j] for i,j,s in edges)
            down=min(r[i][j] if s==1 else T-r[i][j] for i,j,s in edges)
            step=up if rng.randrange(up+down)<down else -down
            for i,j,s in edges:
                r[i][j]+=step*s
                if r[i][j] in (0,T):
                    neighbors[i].remove(j+n)
                    neighbors[j+n].remove(i)
                    c[i][j]+=r[i][j]//T
    assert all(sum(row)==2*n-1 for row in plan.lines(c))
    return c

def score(w,c,T):
    # Keep all capacity freed by discarding dummy demand. Endpoints are
    # included in the overlap rule, then redundant loop hops collapse.
    n=len(w)
    m=np.asarray(w)/T
    spare=np.asarray(c)-(n-1)*m
    eta=np.minimum(spare,1)
    z=np.minimum(eta[:,:,None],eta[None,:,:])
    share=z*(m/z.sum(axis=1))[:,None,:]
    usage=share.sum(axis=2)+share.sum(axis=0)
    idx=np.arange(n)
    usage[idx,idx]-=share[idx,idx,:].sum(axis=1)+share[:,idx,idx].sum(axis=0)
    usage[idx,idx]+=share[idx,idx,idx]
    return min(float(n),np.min(spare[usage>0]/usage[usage>0]))

def certify(w,c,T,extra,base):
    # Integer apportionment of each pair's extra service in proportion
    # to the two-leg overlap. Increase units if rounding costs capacity.
    n=len(w); d=2*n-1
    eta=[[min(T,c[i][j]*T-(n-1)*w[i][j]) for j in range(n)] for i in range(n)]
    scale=10**9
    a=int(extra*scale)
    mult=(n-1)*scale+a
    direct=[[v*(n-1)*scale for v in row] for row in w]
    loads=[row[:] for row in direct]
    routes=[]
    for i in range(n):
        for j in range(n):
            if not w[i][j]: continue
            weights=[min(eta[i][h],eta[h][j]) for h in range(n)]
            total=sum(weights)
            rem=0
            for h,weight in enumerate(weights):
                part,rem=divmod(a*w[i][j]*weight+rem,total)
                if not part:continue
                if h in (i,j):
                    direct[i][j]+=part
                    loads[i][j]+=part
                else:
                    routes.append([i,h,j,part])
                    loads[i][h]+=part
                    loads[h][j]+=part
            assert rem==0
    units=max(scale*T,max((s+v-1)//v for row,cap in zip(loads,c) for s,v in zip(row,cap)))
    z=dict(degree=d,capacity=c,slots=list(plan.decompose(c)),units=units,multiplier=mult,
           direct=direct,routes=routes,rate=str(F(mult*T,units*d)),best_direct=str(base/d))
    dispatch.simulate(w,z,dispatch.build(w,z))
    assert abs(float(F(z['rate']))-(n-1+extra)/d)<1.e-6
    return z

def run(kind,seed,w):
    n=len(w)
    T=plan.peak(w)
    padded=plan.pad(w,T)
    rng=random.Random(f'bas-8/{kind}/{n}/{seed}')
    options=[]
    for _ in range(8):
        g=round_cycle(padded,T,rng)
        options.append((score(w,g,T),g))
    extra,c=max(options,key=lambda v:v[0])
    base=plan.threshold(w,2*n-1,F(0),2*n-1)[0]
    return certify(w,c,T,extra,base)['rate']

if __name__=='__main__':
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['kind','n','sample','overlap'])
    for kind,seed,w in suite['cases'](sys.argv[1]):
        out.writerow([kind,len(w),seed,run(kind,seed,w)])
        sys.stdout.flush()
