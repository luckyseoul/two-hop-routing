"""Run fixed-topology LP and certify rates using only integer checks after solving."""
from fractions import Fraction as F
import runpy
from time import perf_counter as clock
from types import SimpleNamespace
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

def topology(w,d,T):
    """Round d*W/T to integral margins by weighted bipartite b-matching."""
    n = len(w)
    low, rem = np.divmod(d*np.asarray(w,dtype=np.int64),T)
    i,j = np.indices((n,n)).reshape(2,-1)
    c = np.arange(n*n)
    M = coo_matrix((np.ones(2*n*n),(np.r_[i,n+j],np.r_[c,c])),shape=(2*n,n*n)).tocsc()
    residual = d - np.r_[low.sum(1),low.sum(0)]
    sol = linprog(-rem.ravel(), A_eq=M, b_eq=residual, bounds=(0,1),method="highs-ds")
    if not sol.success: raise RuntimeError(sol.message)
    g = low + np.rint(sol.x).astype(np.int64).reshape(n,n)
    assert np.all((g==low)|((g==low+1)&(rem>0)))
    assert np.all(g.sum(0)==d) and np.all(g.sum(1)==d)
    return g

def paths(w,g):
    n = len(w)
    i,j = np.nonzero((g>0) & (np.asarray(w)>0))
    ii,h,jj = np.nonzero((g[:,:,None]>0) & (g[None,:,:]>0))
    keep = (ii != h) & (h != jj) & (np.asarray(w)[ii,jj]>0)
    return np.r_[i,ii[keep]], np.r_[i*0-1,h[keep]], np.r_[j,jj[keep]]

def optimize(w,g,d,T,method="highs-ds"):
    i,h,j = paths(w,g)
    return solve_paths(w,g,d,T,i,h,j,method)

def solve_paths(w,g,d,T,i,h,j,method):
    n=len(w); N=n*n
    k = np.arange(len(i))
    second = h>=0
    row = np.r_[i*n+j, N+i*n+np.where(second,h,j), N+h[second]*n+j[second], np.arange(N)]
    col = np.r_[k,k,k[second],np.full(N,len(i))]
    vals = np.r_[np.ones(2*len(k)+second.sum()), -d*np.asarray(w).ravel()/T]
    mat = coo_matrix((vals,(row,col)),shape=(2*N,len(k)+1)).tocsc()
    cost = np.r_[np.zeros(len(k)),-1.]
    st=clock()
    sol = linprog(cost,A_ub=mat[N:],b_ub=g.ravel(),A_eq=mat[:N],b_eq=np.zeros(N),method=method)
    if not sol.success: raise RuntimeError(sol.message)
    t = clock()-st
    return (i,h,j,sol.x[:-1]),-sol.ineqlin.marginals.reshape(n,n),t,len(k),sol.nit

def dual_bound(w,g,d,T,prices):
    # Assign a nonnegative integer price to each existing edge.
    # Every admissible path must pay at least its commodity's minimum cost.
    scale = 10**11
    p = np.rint(np.maximum(0,prices)*scale/max(np.max(prices),1e-30)).astype(np.int64)
    p[g==0] = 4*scale
    distance = p.copy()
    for h in range(len(g)):
        np.minimum(distance,p[:,[h]]+p[[h],:],out=distance)
    value = sum(int(x)*int(y) for x,y in zip(p.flat,g.flat))
    weight = sum(int(x)*int(y) for x,y in zip(distance.flat,np.asarray(w).flat))
    if weight==0: return F(1)
    return min(F(1),F(value*T,weight*d))

def certify(w,g,d,T,flow,plan,dispatch):
    # Round all positive path amounts to integers and trim each commodity
    # to the largest common integer multiplier these integers can support.
    n=len(w)
    i,h,j,x=flow
    unit=10**15
    buckets=[[[] for _ in range(n)] for _ in range(n)]
    for k in np.flatnonzero(x>0):
        buckets[i[k]][j[k]].append((int(h[k]),round(float(x[k])*unit)))
    m = min(sum(z for _,z in buckets[a][b])//w[a][b] for a in range(n) for b in range(n) if w[a][b])
    loads=[[0]*n for _ in range(n)]
    direct=[[0]*n for _ in range(n)]
    routes=[]
    for a in range(n):
        for b in range(n):
            left=m*w[a][b]
            for r,z in buckets[a][b]:
                z=min(z,left)
                if not z: continue
                left-=z
                if r<0:
                    direct[a][b]+=z; loads[a][b]+=z
                else:
                    routes.append([a,r,b,z])
                    loads[a][r]+=z; loads[r][b]+=z
            assert left==0
    G=g.tolist()
    units=max((s+t-1)//t for row,cap in zip(loads,G) for s,t in zip(row,cap) if t)
    base=plan.threshold(w,d,F(0),d)[0]
    cert=dict(degree=d,capacity=G,slots=list(plan.decompose(G)),units=units,multiplier=m,
              direct=direct,routes=routes,rate=str(F(m*T,d*units)),best_direct=str(base/d))
    dispatch.simulate(w,cert,dispatch.build(w,cert))
    return cert

def load(repo):
    plan=SimpleNamespace(**runpy.run_path(str(repo/'plan.py')))
    dispatch=SimpleNamespace(**runpy.run_path(str(repo/'dispatch.py')))
    return plan,dispatch
