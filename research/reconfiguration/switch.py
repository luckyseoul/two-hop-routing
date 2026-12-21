"""Steady-state certificates for one reconfigurable optical switch. Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt
import argparse
import json


def floor_count(n):
    """Least d with d+d*d >= n-1."""
    if n < 4:
        raise ValueError("Use n >= 4")
    d = isqrt(n-1)
    return d + int(d*d+d < n-1)


def bound(weights, delay):
    """Lower bound against unrestricted two-hop calendars."""
    if delay < 0 or min(weights) <= 0:
        raise ValueError("Need positive off-diagonal traffic and nonnegative delay")
    w = sorted(weights, reverse=True)
    d = floor_count(len(w)+1)
    return sum(w) + d*delay + sum(min(x,delay) for x in w[d:])


def select(weights, delay, core):
    return set(core) | {s for s,w in weights.items() if w > delay}


def generic(group, identity, compose, weights, chosen):
    """Construct the full allocation. Multiplication is in traversal order."""
    if set(group)-{identity} != set(weights) or not chosen <= set(weights):
        raise ValueError("Inconsistent group labels")
    modes = sorted(chosen)
    perms = [[compose(x,s) for x in group] for s in modes]
    paths = {}
    for i,s in enumerate(modes):
        for j,t in enumerate(modes):
            paths.setdefault(compose(s,t), (i,j))
    paths.update({s:(i,) for i,s in enumerate(modes)})
    duration = [0]*len(modes)
    demand, routes = {}, []
    for s,w in weights.items():
        if s not in paths:
            raise ValueError("A nonidentity label cannot be reached in two steps")
        for i in paths[s]:
            duration[i] += w
        for x in group:
            y = compose(x,s)
            demand[x,y] = w
            routes.append((x,y,w,paths[s]))
    return group, perms, duration, demand, routes


def check(plan):
    """Verify actual source-destination volumes, permutations and per-arc loads."""
    group, perms, duration, demand, routes = plan
    n = len(group)
    rank = {x:i for i,x in enumerate(group)}
    assert len(rank) == n and len(perms)==len(duration) >= 2
    assert len({tuple(p) for p in perms}) == len(perms)
    assert all(len(p)==n and set(p)==set(group) for p in perms)
    assert len(demand)==n*(n-1) and min(demand.values())>0
    load, delivered = Counter(), Counter()
    for x,y,w,path in routes:
        assert 1 <= len(path) <= 2 and w>0 and x != y
        z = x
        for i in path:
            assert 0 <= i < len(perms)
            load[i,z] += w
            z = perms[i][rank[z]]
        assert z==y
        delivered[x,y] += w
    assert delivered==demand
    assert all(0 < max(load[i,x] for x in group) <= t for i,t in enumerate(duration))
    return sum(duration), len(duration)


def radix(n):
    r = floor_count(n)
    m = r+1
    return set(range(1,m)) | set(range(m,n,m))


def cyclic(weights, chosen):
    n = len(weights)+1
    return generic(list(range(n)), 0, lambda a,b:(a+b)%n,
                   dict(enumerate(weights,1)), chosen)


def cyclic_choice(weights, delay):
    n = len(weights)+1
    lb = bound(weights, delay)
    r = floor_count(n)
    priority = sorted(range(1,n),key=lambda j:-weights[j-1])
    k = max(r,sum(x>delay for x in weights))
    top = set(priority[:k])
    candidates = [select(dict(enumerate(weights,1)), delay, radix(n))]
    if len(({0}|top|{(s+t)%n for s in top for t in top})) == n:
        candidates.append(top)
    if n==64:
        candidates.append(select(dict(enumerate(weights,1)), delay, CORE64))
    def price(chosen):
        return 2*sum(weights) - sum(weights[j-1] for j in chosen) + len(chosen)*delay
    chosen=min(candidates,key=lambda s:(price(s),len(s)))
    assert lb <= price(chosen) <= 2*lb
    return chosen,lb


CORE64 = {1,20,14,33,28,61,8,54,29,30,38,16}


def square_hot(q,h):
    """n=q^2. Demand 1 to each other node plus h units to successor."""
    assert q>=2 and h>=0
    # Euler circuit through every directed edge (loops included) of K_q.
    edges=[list(range(q)) for _ in range(q)]
    stack=[0]
    seq=[]
    while stack:
        if edges[stack[-1]]:
            stack.append(edges[stack[-1]].pop())
        else:
            seq.append(stack.pop())
    vertices=list(zip(seq, seq[1:]))
    n=q*q
    if q==8:
        # This transition has a single orbit and avoids the reversal state.
        vertices=[]
        a=b=0
        for _ in range(n):
            vertices.append((a,b))
            a,b=b,(a+1)%q if b else [4,3,1,2,5,6,7,0][a]
        assert a==b==0
    pos={v:i for i,v in enumerate(vertices)}
    assert len(pos)==n and seq[-1]==seq[0]
    sigma={(a,b):vertices[(i+1)%n][1] for i,(a,b) in enumerate(vertices)}
    perms=[[pos[b,(sigma[a,b]+t)%q] for a,b in vertices] for t in range(q)]
    if q==8:
        # Factor the remaining q-2 regular bipartite graphs after taking
        # the successor and the reversal. A simple augmenting path suffices.
        perms=perms[:1]+[[pos[b,a] for a,b in vertices]]
        for _ in range(2,q):
            match={}
            def augment(x,seen):
                a,b=vertices[x]
                for c in range(q):
                    y=pos[b,c]
                    if y in seen or any(p[x]==y for p in perms):
                        continue
                    seen.add(y)
                    if y not in match or augment(match[y],seen):
                        match[y]=x
                        return True
                return False
            for x in range(n):
                if not augment(x,set()):
                    raise ValueError("No augmenting path")
            slot=[0]*n
            for y,x in match.items():
                slot[x]=y
            perms.append(slot)
    assert perms[0]==[(x+1)%n for x in range(n)]
    mode={(i,j):t for t,p in enumerate(perms) for i,j in enumerate(p)}
    routes=[]
    demand={}
    for i,(a,b) in enumerate(vertices):
        for j,(c,d) in enumerate(vertices):
            if i==j:
                continue
            demand[i,j]=1+(h if j==(i+1)%n else 0)
            mid=pos[b,c]
            path=(mode[i,j],) if mid in (i,j) else (mode[i,mid],mode[mid,j])
            routes.append((i,j,1,path))
        if h:
            routes.append((i,(i+1)%n,h,(0,)))
    # Eliminate self hops and use tight durations.
    load=Counter()
    for i,j,w,path in routes:
        for t in path:
            load[t,i]+=w
            i=perms[t][i]
    durations=[max(load[t,i] for i in range(n)) for t in range(q)]
    assert sum(durations)<=h+2*q*q
    return list(range(n)),perms,durations,demand,routes


def affine_prime(q):
    """Build all ordered labels with generator block first."""
    assert q>=3 and all(q%j for j in range(2,isqrt(q)+1))
    G=list(product(range(1,q),range(q)))
    e=(1,0)
    S=[(a,1) for a in range(1,q)]
    def compose(u,v):
        a,b=u
        c,d=v
        return a*c%q,(a*d+b)%q
    labels=S+[u for u in G if u!=e and u not in S]
    return G,e,compose,labels


def export(plan, path):
    group,perms,duration,demand,routes=plan
    assert group==list(range(len(group)))
    with open(path,'w', encoding='utf8') as out:
        json.dump(dict(permutations=perms,durations=list(map(str,duration)),
                       routes=[[i,j,str(x),m] for i,j,x,m in routes]),out)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('matrix',help='full circulant JSON matrix, zero diagonal')
    parser.add_argument('delay',type=F,help='nonnegative duration e.g. 3/2')
    parser.add_argument('--export',help='optional output calendar JSON')
    args=parser.parse_args()
    with open(args.matrix,encoding='utf8') as f:
        matrix=json.load(f,parse_float=F)
    n=len(matrix)
    if not (n>=4 and all(len(row)==n for row in matrix) and
            matrix[0][0]==0 and all(matrix[i][j]==matrix[0][(j-i)%n]
                                     for i,j in product(range(n),repeat=2))):
        parser.error('requires a circulant square matrix, zero diagonal and n>=4')
    weights=matrix[0][1:]
    chosen,lb=cyclic_choice(weights,args.delay)
    p=cyclic(weights,chosen)
    a,k=check(p)
    q=isqrt(n)
    if q*q==n and set(weights[1:])=={1} and weights[0]>=1:
        alt=square_hot(q,weights[0]-1)
        b,l=check(alt)
        if b+l*args.delay < a+k*args.delay:
            a,k,p=b,l,alt
    assert all(matrix[i][j]==x for (i,j),x in p[3].items())
    print(json.dumps(dict(active=str(a), states=k, period=str(a+k*args.delay),
          lower_bound=str(lb), ratio=str(F(a+k*args.delay,lb)))))
    if args.export:
        export(p,args.export)


if __name__=='__main__':
    main()
