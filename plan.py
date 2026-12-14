#!/usr/bin/env python3
"""Exact offline plans for equal-duration permutation switches. Python 3.10+."""
import argparse
import json
from collections import deque
from fractions import Fraction as F
from math import isqrt, lcm
from heapq import heapify, heapreplace


def zeros(n):
    return [[0]*n for _ in range(n)]


def lines(a):
    yield from a
    yield from zip(*a)


def peak(a):
    return max(map(sum, lines(a)))


def pad(a, target):
    out=[row[:] for row in a]
    n=len(out)
    available=[target-sum(col) for col in zip(*out)]
    j=0
    for row in out:
        gap=target-sum(row)
        if gap<0: raise ValueError("negative padding")
        while gap:
            while not available[j]: j+=1
            if available[j]<0: raise ValueError("negative padding")
            add=min(gap,available[j])
            row[j]+=add
            available[j]-=add
            gap-=add
    if any(available): raise ValueError("unbalanced")
    return out


def decompose(cap):
    """Bipartite multigraph to permutations by augmenting paths."""
    n=len(cap)
    c=[{j:v for j,v in enumerate(row) if v} for row in cap]
    while c[0]:
        mate=[-1]*n
        owner=[-1]*n
        for root in range(n):
            for j in c[root]:
                if owner[j]<0:
                    mate[root]=j
                    owner[j]=root
                    break
            if mate[root]>=0: continue
            q=deque([root])
            prev=[-1]*n
            end=-1
            while q and end<0:
                i=q.popleft()
                for j in c[i]:
                    if prev[j]>=0: continue
                    prev[j]=i
                    if owner[j]<0:
                        end=j
                        break
                    q.append(owner[j])
            if end<0: raise ArithmeticError("missing matching")
            while end>=0:
                i=prev[end]
                owner[end]=i
                mate[i],end=end,mate[i]
        multiplicity=min(c[i][j] for i,j in enumerate(mate))
        for i,j in enumerate(mate):
            c[i][j]-=multiplicity
            if not c[i][j]: del c[i][j]
        for _ in range(multiplicity): yield mate[:]


class UnitFlow:
    """Layered unit-capacity blocking flow, with an iterative DFS."""
    def __init__(self):
        self.graph=[]
        self.to=[]
        self.cap=[]
    def node(self):
        self.graph.append([])
        return len(self.graph)-1
    def arc(self,u,v):
        e=len(self.to)
        self.to.extend((v,u))
        self.cap.extend((1,0))
        self.graph[u].append(e)
        self.graph[v].append(e+1)
        return e
    def solve(self,source,sink):
        val=0
        while True:
            dist=[-1]*len(self.graph)
            dist[source]=0
            q=deque([source])
            while q:
                u=q.popleft()
                for e in self.graph[u]:
                    v=self.to[e]
                    if self.cap[e] and dist[v]<0:
                        dist[v]=dist[u]+1
                        if v!=sink: q.append(v)
            if dist[sink]<0: return val
            cur=[0]*len(dist)
            path=[]
            u=source
            while True:
                if u==sink:
                    val+=1
                    for e in path:
                        self.cap[e]=0
                        self.cap[e^1]=1
                    u=source
                    path=[]
                adj=self.graph[u]
                while cur[u]<len(adj):
                    e=adj[cur[u]]
                    cur[u]+=1
                    if self.cap[e] and dist[self.to[e]]==dist[u]+1:
                        path.append(e)
                        u=self.to[e]
                        break
                else:
                    if not path: break
                    u=self.to[path.pop()^1]


def prefix_round(w,b,T):
    """Round b*w/T on both axes. Unit slots see only intersecting cells."""
    n=len(w)
    r=[[b*v//T for v in row] for row in w]
    f=[[b*v%T for v in row] for row in w]
    net=UnitFlow()
    S,Z=net.node(),net.node()
    edges={}
    for i in range(n):
        for j in range(n):
            if f[i][j]:
                a,c=net.node(),net.node()
                edges[i,j]=(a,c,net.arc(a,c))
    count=0
    for axis in (0,1):
        for v in range(n):
            pairs=[(v,l) if axis==0 else (l,v) for l in range(n)]
            pairs.sort(key=lambda e:-f[e[0]][e[1]])
            pos=0
            for i,j in pairs:
                size=f[i][j]
                if not size: break
                a,c,_=edges[i,j]
                while size:
                    if pos==0:
                        slot=net.node()
                        if axis==0:
                            net.arc(S,slot)
                            count+=1
                        else: net.arc(slot,Z)
                    if axis==0: net.arc(slot,a)
                    else: net.arc(c,slot)
                    take=min(T-pos,size)
                    pos=(pos+take)%T
                    size-=take
            if pos: raise ArithmeticError("incomplete bucket")
    if net.solve(S,Z)!=count: raise ArithmeticError("rounding failed")
    for (i,j),(_,_,e) in edges.items(): r[i][j]+=1-net.cap[e]
    return r


def threshold(w, budget, free, limit):
    """Maximize flow t*w/T using budget dedicated slots plus free per pair.
    Each line buys the next smallest breakpoint while it has slots left.
    """
    T=peak(w)
    best=F(limit,T)
    for row in lines(w):
        h=[(free/v,j) for j,v in enumerate(row) if v]
        if not h: continue
        heapify(h)
        for _ in range(budget):
            z,j=h[0]
            if z>=best: break
            heapreplace(h,(z+F(1,row[j]),j))
        best=min(best,h[0][0])
    c=[[max(0,-((free-best*v)//1)) for v in row] for row in w]
    return best*T, pad(c,budget)


def dense_bound(n,d):
    b=d-n
    return F((d-2)**2,d+n-4), F(2*(n-2),b+2*(n-2))


def dense(w,d,T,polish=True):
    n=len(w)
    r=prefix_round(pad(w,T),d-n,T)
    c=[[1+v for v in row] for row in r]
    t,s=dense_bound(n,d)
    if polish:
        # For each reserve check all prefixes ordered by (cap - reserve)/demand.
        for u in [F(k,8) for k in range(9)]+[s]:
            top=F(d,T)
            a,b=u.numerator,u.denominator
            for row,cap in zip(lines(w),lines(c)):
                pairs=[(z*b-a,v) for z,v in zip(cap,row) if v]
                pairs.sort(key=lambda p:F(*p))
                mass=0
                base=n*a
                for num,vol in pairs:
                    mass+=vol
                    base+=2*num
                    if base*top.denominator<2*b*mass*top.numerator:
                        top=F(base,2*b*mass)
                if top*T<=t: break
            if top*T>t: t,s=top*T,u
    return (t,"uniform",c,s)


def short(w,d,T):
    """Strict improvement over the direct universal bound, all n >= 3."""
    n=len(w)
    den=2*n-1
    eps=n-2
    k=d-n+1
    t=F(k*den+eps,den)
    a=pad(w,T)
    z=[[(v*(k*den+eps)+T)//(T*den) for v in row] for row in a]
    h=[[v*(k*den+eps)-T*den*b for v,b in zip(row,rowz)]
       for row,rowz in zip(a,z)]
    rows=[i for i,r in enumerate(z) if sum(r)==k]
    cols=[j for j,r in enumerate(zip(*z)) if sum(r)==k]
    c=[[1+v for v in row] for row in z]
    flip=len(rows)<len(cols)
    if flip: rows,cols=cols,rows
    def index(i,j): return (j,i) if flip else (i,j)
    def deficit(i,j):
        a,b=index(i,j)
        return h[a][b]
    def drop(i,j):
        a,b=index(i,j)
        c[a][b]-=1
    if len(rows)==len(cols)==1 and deficit(rows[0],cols[0])>eps*T:
        a,b=rows[0],cols[0]
        drop(a,min(range(n),key=lambda j:deficit(a,j)))
        drop(min(range(n),key=lambda i:deficit(i,b)),b)
    else:
        taken={}
        # Each smaller-side vertex forbids at most one larger-side neighbor.
        for j in cols:
            left=[i for i in rows if i not in taken]
            ok=[i for i in left if deficit(i,j)<=eps*T]
            if ok: taken[ok[0]]=j
            else:
                i=left[0]
                prev=next(iter(taken))
                taken[i],taken[prev]=taken[prev],j
        used=set(taken.values())
        for i in rows:
            if i not in taken:
                j=next(j for j in range(n) if j not in used and deficit(i,j)<=eps*T)
                used.add(j)
                taken[i]=j
        for i,j in taken.items(): drop(i,j)
    return t,"matching",pad(c,d),None


def two(w,d,T):
    t=F(2*d-1,2)
    a=pad(w,T)
    k=int(d-t*a[0][1]/T)
    return t,"two",[[k,d-k],[d-k,k]],None


def backbone(w,d):
    """Generalized de Bruijn overlay plus direct service for the excess."""
    n=len(w)
    k=isqrt(n-1)+1
    free=F(1,2*k)
    t,c=threshold(w,d-k,free,d)
    for i in range(n):
        for l in range(k): c[i][(k*i+l)%n]+=1
    return (t,"digits",c,k)


def pack(w,d,T,level=100,avoid_loops=True):
    """Fit fractional tails through spare arcs. Feasibility is checked exactly.
    Failure is inconclusive. No binary search relies on monotonicity here.
    """
    n=len(w)
    scale=F(level*d,100*T)
    u,m=scale.denominator,scale.numerator
    c=[[m*v//u for v in row] for row in w]
    outgoing=[d-sum(r) for r in c]
    incoming=[d-sum(col) for col in zip(*c)]
    r=[[m*v%u for v in row] for row in w]
    extra=zeros(n)
    direct=[[m*v for v in row] for row in w]
    routes=[]
    pending=[]
    tails=sorted(((r[i][j],i,j) for i in range(n) for j in range(n) if r[i][j]), reverse=True)
    if avoid_loops: tails.sort(key=lambda edge:edge[1]==edge[2])
    for rem,i,j in tails:
        if outgoing[i] and incoming[j]:
            c[i][j]+=1
            extra[i][j]=u-rem
            outgoing[i]-=1
            incoming[j]-=1
        else:
            direct[i][j]-=rem
            pending.append((rem,i,j))
    # A missing direct tail uses a via vertex with spare ingress and egress.
    # Prefer two already reserved legs, then a larger common free amount.
    pending.sort(key=lambda edge:(bool(outgoing[edge[1]])+bool(incoming[edge[2]]),-edge[0]))
    for rem,i,j in pending:
        while rem:
            best=None
            for h in range(n):
                if h==i or h==j: continue
                a=extra[i][h]
                b=extra[h][j]
                add1=outgoing[i]>0 and incoming[h]>0
                add2=outgoing[h]>0 and incoming[j]>0
                if (not a and not add1) or (not b and not add2): continue
                both=min(a,b)
                volume=min(rem, a+u*add1, b+u*add2)
                option=(min(rem,both),volume,-(int(volume>a)+int(volume>b)),
                        min(outgoing[h],incoming[h]),h)
                if best is None or option>best: best=option
            if best is None: return None
            common,volume,_,_,h=best
            z=common or volume
            for v,l in ((i,h),(h,j)):
                if extra[v][l]<z:
                    c[v][l]+=1
                    outgoing[v]-=1
                    incoming[l]-=1
                    extra[v][l]+=u
                extra[v][l]-=z
            rem-=z
            routes.append([i,h,j,z])
    return F(level*d,100),"pack",pad(c,d),(direct,routes)


def realize(w,d,T,choice,base):
    t,method,c,param=choice
    n=len(w)
    scale=t/T
    units=scale.denominator
    if method=="uniform": units=lcm(units,param.denominator)*n
    if method=="matching": units*=n-2
    if method=="digits": units=lcm(units,2*param)
    mult=int(units*scale)
    direct=zeros(n)
    routes=[]
    for i,row in enumerate(w if method!="pack" else []):
        for j,v in enumerate(row):
            amount=v*mult
            if not amount: continue
            if method=="digits":
                k=param
                spill=min(amount,units//(2*k))
                code=(j-k*k*i)%n
                h=(k*i+code//k)%n
                hops=[h]
            elif method=="uniform":
                spill=max(0,amount-c[i][j]*units+int(param*units))
                hops=range(n)
            else:
                spill=max(0,amount-c[i][j]*units)
                hops=[h for h in range(n) if h not in (i,j)]
                if method=="matching": hops=hops[:n-2]
            direct[i][j]=amount-spill
            if spill:
                if not hops or spill%len(hops): raise ArithmeticError("bad division")
                z=spill//len(hops)
                for h in hops:
                    if h in (i,j): direct[i][j]+=z
                    else: routes.append([i,h,j,z])
    if method=="pack":
        direct,routes=param
        param=None
    return dict(degree=d,capacity=c,slots=list(decompose(c)),units=units,
                multiplier=mult,direct=direct,routes=routes,rate=str(t/d),
                best_direct=str(base/d),method=method,parameter=str(param))


def solve(w,d=None,polish=True,coarse=False,optimize=False):
    if type(w)!=list or len(w)<2: raise ValueError("at least two nodes")
    n=len(w)
    if any(type(r)!=list or len(r)!=n or any(type(v)!=int or v<0 for v in r)
           for r in w): raise ValueError("need square matrix of nonnegative integers")
    T=peak(w)
    if d is None: d=2*n-1
    if type(d)!=int or d<=n or T<=0: raise ValueError("need d>n and positive peak")
    base,g=threshold(w,d,F(0),d)
    choices=[(base,'direct',g,None)]
    if n==2:
        choices.append(two(w,d,T))
    else:
        choices.extend([short(w,d,T),dense(w,d,T,polish)])
    choices.append(backbone(w,d))
    best=max(choices,key=lambda e:e[0])
    if best[0]<d:
        # Bounded effort. The proven candidates remain available if this fails.
        levels = [100,99,98,95,90,85,80,75] if n<=32 else [100,95,90]
        for level in (levels if coarse else range(100,74,-1)):
            if level*d<=100*best[0]: break
            trial=pack(w,d,T,level)
            if trial is not None:
                choices.append(trial)
                best=trial
                break
    plan=realize(w,d,T,best,base)
    plan["candidates"]={e[1]:str(e[0]/d) for e in choices}
    if optimize:
        if best[0]==d:
            plan['optimization']='already full'
            return plan
        from pathlib import Path
        import runpy
        try:
            candidate=runpy.run_path(str(Path(__file__).resolve().with_name('optimize.py')))['candidate']
            alt=candidate(w,d,T)
        except (ImportError,ArithmeticError,RuntimeError,ValueError,AssertionError) as exc:
            plan['optimization']=f'fallback: {type(exc).__name__}: {exc}'
            return plan
        if alt is None:
            plan['optimization']='unreachable pair'
            return plan
        plan['candidates']['rounded']=alt['rate']
        if F(alt['rate'])>F(plan['rate']):
            alt['candidates']=plan['candidates']
            plan=alt
        plan['optimization']=alt['parameter']
    return plan


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',help='JSON square integer demand matrix')
    ap.add_argument('--degree',type=int,help='slot count (default 2n-1)')
    ap.add_argument('--no-polish',action='store_true',help='skip extra reserve search')
    ap.add_argument('--summary',action='store_true',help='omit allocation and route arrays')
    ap.add_argument('--coarse',action='store_true',help='use the original shorter list of packing attempts')
    ap.add_argument('--optimize',action='store_true',help='also try weighted rounding and two-hop optimization (NumPy/SciPy)')
    args=ap.parse_args()
    with open(args.input,encoding="utf8") as f: plan=solve(json.load(f),args.degree,not args.no_polish,args.coarse,args.optimize)
    if args.summary:
        plan={k:plan[k] for k in ['degree','method','rate','best_direct','candidates','optimization'] if k in plan}
    print(json.dumps(plan,separators=(',',':')))
