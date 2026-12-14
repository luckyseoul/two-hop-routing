"""Exact-ish MILP optimum of demand-aware throughput over all d-regular directed multigraphs
(loops and parallel arcs allowed, unit capacity), for small n.  Self-demand must use >= 1 arc.
mode='unrestricted': arc-flow per commodity, any path length.  mode='twohop': paths of <= 2 arcs."""
import numpy as np, itertools
from fractions import Fraction as F
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def optimum(M, d, mode='unrestricted'):
    n = len(M); Mf = [[float(x) for x in r] for r in M]
    arcs = [(u, v) for u in range(n) for v in range(n)]
    ai = {e: q for q, e in enumerate(arcs)}
    names = []; idx = {}
    def var(key):
        idx[key] = len(names); names.append(key)
    for e in arcs: var(('c', e))
    var(('theta',))
    coms = [(s, t) for s in range(n) for t in range(n) if Mf[s][t] > 0]
    if mode == 'unrestricted':
        for k in coms:
            for e in arcs: var(('x', k, e))
            for v in range(n): var(('w', k, v))
    else:
        for k in coms:
            s, t = k
            var(('p', k, None))                 # direct
            for h in range(n): var(('p', k, h))  # s->h->t
    nv = len(names); rows = []; lo = []; hi = []
    A = lil_matrix((10000, nv)); r = 0
    def row(coefs, l, h):
        nonlocal r
        for key, c in coefs: A[r, idx[key]] += c
        lo.append(l); hi.append(h); r += 1
    for u in range(n):
        row([(('c', (u, v)), 1) for v in range(n)], d, d)
        row([(('c', (v, u)), 1) for v in range(n)], d, d)
    if mode == 'unrestricted':
        for k in coms:
            s, t = k; D = d*Mf[s][t]
            row([(('w', k, v), 1) for v in range(n)] + [(('theta',), -D)], 0, 0)
            for v in range(n):
                co = [(('x', k, (u, v)), 1) for u in range(n)] + [(('w', k, v), 1)] + [(('x', k, (v, x)), -1) for x in range(n)]
                if v == t: co.append((('theta',), -D))
                row(co, 0, 0)
        for (u, v) in arcs:
            co = [(('x', k, (u, v)), 1) for k in coms] + [(('w', k, v), 1) for k in coms if k[0] == u] + [(('c', (u, v)), -1)]
            row(co, -np.inf, 0)
    else:
        load = {e: [] for e in arcs}
        for k in coms:
            s, t = k; D = d*Mf[s][t]
            row([(('p', k, None), 1)] + [(('p', k, h), 1) for h in range(n)] + [(('theta',), -D)], 0, 0)
            load[(s, t)].append(('p', k, None))
            for h in range(n):
                load[(s, h)].append(('p', k, h)); load[(h, t)].append(('p', k, h))
        for e in arcs:
            row([(key, 1) for key in load[e]] + [(('c', e), -1)], -np.inf, 0)
    A = A[:r].tocsr()
    c = np.zeros(nv); c[idx[('theta',)]] = -1
    integ = np.zeros(nv); ub = np.full(nv, np.inf)
    for e in arcs: integ[idx[('c', e)]] = 1; ub[idx[('c', e)]] = d
    res = milp(c, constraints=LinearConstraint(A, lo, hi), integrality=integ, bounds=Bounds(np.zeros(nv), ub),
               options={'mip_rel_gap': 1e-9})
    assert res.success, res.message
    cap = {e: round(res.x[idx[('c', e)]]) for e in arcs}
    return -res.fun, cap
