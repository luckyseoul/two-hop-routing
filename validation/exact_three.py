"""Joint topology and routing optimum for n=3,d=5 via checked certificates.

Usage: python3 -I exact_three.py REPO > exact_three.csv
Requires NumPy and SciPy. No optimization solver status is accepted as a proof.
For each nonnegative arc price vector p, define m_ij as the cheapest allowed
path from i to j. Any feasible request multiplier x satisfies
x * sum(m_ij W_ij) <= sum(p_ij G_ij). Try prices across all 231 topologies,
adding LP-suggested prices as necessary. On exit every possible topology
has an upper bound <= the best verified schedule for that demand matrix.
"""
import csv
import runpy
import sys
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

root = Path(sys.argv[1])
planner = runpy.run_path(str(root/'plan.py'))
dispatch = runpy.run_path(str(root/'dispatch.py'))
if not __debug__:
    raise RuntimeError('Assertions are required')

def regular(m):
    rows = [(a,b,m-a-b) for a in range(m+1) for b in range(m-a+1)]
    for x,y in product(rows, repeat=2):
        z = tuple(m-a-b for a,b in zip(x,y))
        if min(z)>=0:
            yield x+y+z

def matrix(a):
    return [list(map(int,a[j:j+3])) for j in (0,3,6)]

# The first nine path variables are direct. A relay at either endpoint can
# always be replaced by a direct path, including in the self-demand case.
relays = [(i,h,j) for i,h,j in product(range(3), repeat=3) if h not in (i,j)]
size = 9+len(relays)+1
loads = np.eye(9,size)
delivery = np.eye(9,size)
for k,(i,h,j) in enumerate(relays,9):
    loads[3*i+h,k]=loads[3*h+j,k]=delivery[3*i+j,k]=1
cost = np.zeros(size)
cost[-1] = -1
topologies = np.array(list(regular(5)),dtype=np.int64)
assert topologies.shape == (231,9)

def price(p):
    m = list(p)
    for i,h,j in relays:
        m[3*i+j] = min(m[3*i+j], p[3*i+h]+p[3*h+j])
    return list(p),m

def integers(values):
    f = [F(float(x)).limit_denominator(1000000) for x in values]
    den = lcm(*(x.denominator for x in f))
    return [int(x*den) for x in f],den

# All binary prices, plus all-ones, row and column prices included in those.
initial = [price(p) for p in product(range(2),repeat=9) if any(p)]
prices,metrics = (np.array(a,dtype=np.int64) for a in zip(*initial))
caps = prices @ topologies.T

def exact(w):
    global caps,metrics
    W = matrix(w)
    peak = planner['peak'](W)
    candidate = planner['solve'](W)
    dispatch['verify'](W,candidate)
    best = F(candidate['rate'])*5/peak
    delivery[:,-1] = [-x for x in w]
    while True:
        # Eliminate topology G if any valid price proves it can't improve.
        # Check worst-case products before using vectorized signed arithmetic.
        demand = metrics @ w
        assert min(w)>=0 and max(w)<=10 and max(best.numerator,best.denominator)<10**8
        # Each price <=10^6, each capacity cost <=15*10^6 and each
        # metric is bounded by its direct price. Both products fit int64.
        active = demand>0
        ids = np.flatnonzero((caps[active]*best.denominator >
                              demand[active,None]*best.numerator).all(axis=0))
        if not len(ids):
            return candidate,best*peak/5
        # Floats only choose the order in which the remaining cases are tried.
        idx = ids[(caps[active][:,ids]/demand[active,None]).min(axis=0).argmax()]
        g = topologies[idx]
        lp = linprog(cost, A_ub=loads,b_ub=g,A_eq=delivery,b_eq=np.zeros(9),
                     method='highs-ds')
        assert lp.success
        u,units = integers(lp.x)
        value = F(u[-1],units)
        p,_ = integers(-lp.ineqlin.marginals)
        assert min(p)>=0 and max(p)<=10**6
        _,m = price(p)
        rhs = sum(a*b for a,b in zip(m,w))
        lhs = sum(a*int(b) for a,b in zip(p,g))
        assert rhs>0 and F(lhs,rhs)==value
        if value>best:
            c = matrix(g)
            z = dict(degree=5,capacity=c,slots=list(planner['decompose'](c)),
                     units=units,multiplier=u[-1],direct=matrix(u[:9]),
                     routes=[[*r,v] for r,v in zip(relays,u[9:-1]) if v],
                     best_direct=candidate['best_direct'],rate=str(value*peak/5))
            dispatch['simulate'](W,z,dispatch['build'](W,z))
            best=value
        else:
            metrics = np.vstack([metrics,m])
            caps = np.vstack([caps,np.array(p,dtype=np.int64) @ topologies.T])

def instances():
    for w in product(range(2), repeat=9):
        if any(w):
            yield 'binary',w
    for m in range(2,11):
        for w in regular(m):
            if max(w)>1 and gcd(*w)==1:
                yield 'balanced',w

out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow(['group','matrix_row_major','direct','planner','optimum'])
for group,w in instances():
    z,rate=exact(w)
    out.writerow([group,' '.join(map(str,w)),z['best_direct'],z['rate'],rate])
