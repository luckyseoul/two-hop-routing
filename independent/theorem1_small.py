"""Two-hop paper, Theorem 1: compare the guaranteed rate with the true two-hop optimum (MILP over all
d-regular topologies) on random and structured doubly stochastic matrices for small n, and check n=2 sharpness."""
import sys, os, random
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(__file__))
from milp import optimum

def bound(n, d):
    if n == 2: return 1 - F(1, 2*d)
    return max(F((d-2)**2, d+n-4), d-n+1+F(n-2, 2*n-1))/d

def rand_ds(n, rng, k=6, den=60):
    M = [[F(0)]*n for _ in range(n)]
    ws = [rng.randint(1, 20) for _ in range(k)]; tot = sum(ws)
    for w in ws:
        p = list(range(n)); rng.shuffle(p)
        for i in range(n): M[i][p[i]] += F(w, tot)
    return M

rng = random.Random(7); worst = {}
for n in (3, 4):
    for d in range(n+1, n+5):
        b = bound(n, d); mn = 9
        for trial in range(6 if n == 3 else 3):
            M = rand_ds(n, rng, k=rng.choice([1, 2, 3, 6]))
            t, _ = optimum(M, d, 'twohop'); mn = min(mn, t)
            assert t >= float(b) - 1e-9, (n, d, M, t, b)
        print(f"n={n} d={d}: bound {float(b):.5f}  min two-hop optimum over samples {mn:.5f}")
# n = 2: worst case over M = [[a,1-a],[1-a,a]] on a grid; paper says 1 - 1/(2d) is sharp
for d in (3, 4, 5, 7):
    mn, arg = 9, None
    for q in range(0, 241):
        a = F(q, 240)
        t, _ = optimum([[a, 1-a], [1-a, a]], d, 'twohop')
        if t < mn: mn, arg = t, a
    print(f"n=2 d={d}: guarantee {float(1-F(1,2*d)):.6f}  min over grid {mn:.6f} at a={arg}")
