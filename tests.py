"""Exact regression tests, including every binary matrix through n=3."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import random
import runpy
from copy import deepcopy

here=Path(__file__).resolve().parent
p=runpy.run_path(str(here/'plan.py'))
verify=runpy.run_path(str(here/'check.py'))['verify']
counts={}

def need(cond):
    if not cond: raise AssertionError("test failure")


def trial(w,d,polish=True):
    n,T=len(w),p['peak'](w)
    base,g=p['threshold'](w,d,F(0),d)
    allchoices=[(base,'direct',g,None),p['backbone'](w,d)]
    if n==2:
        allchoices.append(p['two'](w,d,T))
    else:
        a=p['pad'](w,T)
        r=p['prefix_round'](a,d-n,T)
        for line,rr in zip(p['lines'](a),p['lines'](r)):
            need(sum(rr)==d-n)
            diff=0
            for j in sorted(range(n),key=lambda j:-((d-n)*line[j]%T)):
                diff+=(d-n)*line[j]-T*rr[j]
                need(abs(diff)<T)
        allchoices.extend([p['short'](w,d,T),p['dense'](w,d,T,False)])
        if polish: allchoices.append(p['dense'](w,d,T,True))
        need(allchoices[-1][0]>=p['dense_bound'](n,d)[0])
    for c in allchoices:
        z=p['realize'](w,d,T,c,base)
        need(verify(w,z))
        counts[c[1]]=counts.get(c[1],0)+1
    t=p["pack"](w,d,T)
    if t is not None:
        need(verify(w,p["realize"](w,d,T,t,base)))
        counts["pack"]=counts.get("pack",0)+1
    need(max(c[0] for c in allchoices)>d-n+1)


def tests():
    rng=random.Random(20111989)
    for n,k in ((2,4),(3,2)):
        for a in product(range(k),repeat=n*n):
            if not any(a): continue
            w=[list(a[i:i+n]) for i in range(0,n*n,n)]
            for d in sorted({n+1,2*n-1,2*n+4}):
                trial(w,d)
    for n in range(3,14):
        for _ in range(48):
            w=[[rng.choice([0,1,rng.randrange(50),rng.randrange(100000)]) for _ in range(n)] for _ in range(n)]
            if not p['peak'](w): w[0][0]=1
            trial(w,rng.randint(n+1,4*n))
    for n in (3,5,9,16,32,64):
        for style in range(3):
            w=[[int(i==j)*10**8 + (rng.randint(0,3) if style else 1)
                if style<2 else rng.randrange(2**70) for j in range(n)] for i in range(n)]
            trial(w,2*n-1)
    print("PASS",sum(counts.values()),"candidate certificates",counts)
    w=[[0 if i==j else (3906 if (j-i)%8==1 else 1) for j in range(8)] for i in range(8)]
    good=p["solve"](w)
    need(verify(w,good))
    def broken(x):
        try: verify(w,x)
        except ValueError: return
        raise AssertionError('fault accepted')
    for key in ['units','degree','multiplier']:
        x=deepcopy(good)
        x[key]+=1
        broken(x)
    for key in ['rate','best_direct']:
        x=deepcopy(good)
        x[key]='1/2'
        broken(x)
    for key in ['direct','capacity','slots']:
        x=deepcopy(good)
        x[key][0][0]+=1
        broken(x)
    x=deepcopy(good)
    x['routes'][0][-1]+=1
    broken(x)
    print('PASS rejected nine deliberately corrupted plans')


if __name__=='__main__': tests()
