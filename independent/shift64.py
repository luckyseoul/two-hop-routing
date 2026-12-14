"""Independent check of the 64-node certificate (two-hop paper p.6; companion corollary).
Builds the schedule from the paper's description, checks every arc load exactly, and
computes the unrestricted ceiling with an independent max-cost-flow implementation of P(t)."""
import sys
from fractions import Fraction as F
sys.path.insert(0, __import__('os').path.dirname(__file__))
from ceiling import P, ceiling

n, d = 64, 127
M = [[F(0)]*n for _ in range(n)]
for i in range(n):
    for j in range(n):
        if j == (i+1) % n: M[i][j] = F(63, 64)
        elif j != i: M[i][j] = F(1, 3968)
assert all(sum(r) == 1 for r in M) and all(sum(M[i][j] for i in range(n)) == 1 for j in range(n))

theta = F(20, 21); t = d*theta
# topology: 119 successor arcs + generalized de Bruijn overlay with k=8
k = 8
cap = {}
def add(i, j, c=1): cap[(i, j)] = cap.get((i, j), 0) + c
for i in range(n):
    add(i, (i+1) % n, 119)
    for a in range(k): add(i, (k*i+a) % n)
out = [sum(c for (i, j), c in cap.items() if i == v) for v in range(n)]
inn = [sum(c for (i, j), c in cap.items() if j == v) for v in range(n)]
assert set(out) == {d} and set(inn) == {d}, (set(out), set(inn))
load = {e: F(0) for e in cap}
for i in range(n):
    for j in range(n):
        x = t*M[i][j]
        if x == 0: continue
        direct = min(x, F(119)) if j == (i+1) % n else F(0)
        load[(i, j)] = load.get((i, j), F(0)) + direct
        rest = x - direct
        assert rest <= F(1, 2*k), (i, j, rest)
        v = (j - k*k*i) % n; a, b = divmod(v, k)
        h = (k*i+a) % n
        assert (k*h+b) % n == j
        load[(i, h)] += rest; load[(h, j)] += rest
viol = [e for e in cap if load[e] > cap[e]]
print(f"rate {theta}: schedule arcs feasible: {not viol}; max load/cap = {float(max(load[e]/cap[e] for e in cap)):.6f}")

tstar = F(127*3968, 4027)
v, g = P(M, tstar, d)
print(f"P(t*) = {v} ; 2Nt*-Nd = {2*n*tstar - n*d} ; equal: {v == 2*n*tstar - n*d}")
u = ceiling(M, d)
print(f"ceiling u/d = {u/d}  (paper: 3968/4027) ; certified fraction = {theta/(u/d)} = {float(theta/(u/d))*100:.4f}%")
# Optional: best two-hop rate available on this very topology, by LP
try:
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix
    pairs = [(i, j) for i in range(n) for j in range(n) if M[i][j] > 0]
    arcs = list(cap); aidx = {e: q for q, e in enumerate(arcs)}
    var = []  # (pair index, path arcs)
    for p, (i, j) in enumerate(pairs):
        if (i, j) in cap: var.append((p, [(i, j)]))
        for h in range(n):
            if (i, h) in cap and (h, j) in cap and h not in (i, j): var.append((p, [(i, h), (h, j)]))
    nv = len(var) + 1
    Aeq = lil_matrix((len(pairs), nv)); beq = np.zeros(len(pairs))
    Aub = lil_matrix((len(arcs), nv)); bub = np.array([cap[e] for e in arcs], float)
    for q, (p, path) in enumerate(var):
        Aeq[p, q] = 1
        for e in path: Aub[aidx[e], q] += 1
    for p, (i, j) in enumerate(pairs): Aeq[p, nv-1] = -d*float(M[i][j])
    c = np.zeros(nv); c[-1] = -1
    res = linprog(c, A_ub=Aub.tocsr(), b_ub=bub, A_eq=Aeq.tocsr(), b_eq=beq, bounds=[(0, None)]*nv, method='highs')
    print(f"LP: best two-hop rate on this topology = {-res.fun:.6f} (schedule uses {float(theta):.6f})")
except ImportError:
    pass
