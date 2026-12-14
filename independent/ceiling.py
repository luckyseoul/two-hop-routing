"""Exact direct-volume ceiling P(t) and the ceiling u (companion paper, Section 2), written independently.
P(t) = max over integer G with all line sums d of sum_ij min(G_ij, t M_ij).
Solved as a max-cost transportation problem with concave per-cell value, via networkx min-cost flow
on integer-scaled costs. Exact rationals for the value."""
from fractions import Fraction as F
import math, networkx as nx

def cell_increments(x):
    """marginal value of the 1st,2nd,... unit of capacity on a cell with demand x: 1 (floor x times), frac, 0..."""
    fl = math.floor(x); fr = x - fl
    return fl, fr

def P(M, t, d):
    n = len(M)
    X = [[t*M[i][j] for j in range(n)] for i in range(n)]
    den = 1
    for i in range(n):
        for j in range(n):
            den = den*X[i][j].denominator//math.gcd(den, X[i][j].denominator)
    G = nx.DiGraph()
    G.add_node('s', demand=-n*d); G.add_node('t', demand=n*d)
    for i in range(n):
        G.add_edge('s', ('r', i), capacity=d, weight=0)
        G.add_edge(('c', i), 't', capacity=d, weight=0)
        for j in range(n):
            fl, fr = cell_increments(X[i][j])
            a, b, c = ('r', i), ('c', j), ('m', i, j)
            # three parallel options through helper nodes: full units (value 1), one fractional unit, free units (value 0)
            G.add_edge(a, ('u1', i, j), capacity=fl, weight=-den) if fl > 0 else None
            if fl > 0: G.add_edge(('u1', i, j), b, capacity=fl, weight=0)
            if fr > 0:
                G.add_edge(a, ('uf', i, j), capacity=1, weight=-int(fr*den)); G.add_edge(('uf', i, j), b, capacity=1, weight=0)
            G.add_edge(a, ('u0', i, j), capacity=n*d, weight=0); G.add_edge(('u0', i, j), b, capacity=n*d, weight=0)
    flow = nx.min_cost_flow(G)
    val = F(0); g = [[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for k in ('u1', 'uf', 'u0'):
                if (k, i, j) in flow:
                    g[i][j] += flow[(k, i, j)][('c', j)]
    for i in range(n):
        for j in range(n):
            val += min(F(g[i][j]), X[i][j])
    return val, g

def ceiling(M, d, iters=200):
    """unique u with 2Nu - P(u) = Nd, by bisection + exact reconstruction from the maximizing topology."""
    n = len(M)
    lo, hi = F(0), F(d)
    B = 1
    for row in M:
        for x in row: B = B*x.denominator//math.gcd(B, x.denominator)
    for _ in range(iters):
        mid = (lo+hi)/2
        v, g = P(M, mid, d)
        if 2*n*mid - v <= n*d: lo = mid
        else: hi = mid
        if hi - lo < F(1, (2*n*B)**2): break
    # reconstruct: on the maximizing topology at lo, P is a + (b/B) t on a neighbourhood; solve exactly
    for cand_t in (lo, hi):
        v, g = P(M, cand_t, d)
        a_ = sum(F(g[i][j]) for i in range(n) for j in range(n) if g[i][j] <= cand_t*M[i][j])
        slope = sum(M[i][j] for i in range(n) for j in range(n) if g[i][j] > cand_t*M[i][j])
        u = (n*d + a_)/(2*n - slope)
        vu, _ = P(M, u, d)
        if 2*n*u - vu == n*d:
            return u
    raise RuntimeError("reconstruction failed")
