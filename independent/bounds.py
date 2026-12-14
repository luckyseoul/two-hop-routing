"""Independent arithmetic checks for 'Two-hop routing on reconfigurable switches'.
Exact rational arithmetic throughout; no code shared with the author's repositories."""
from fractions import Fraction as F
from math import comb
import itertools

def first(n, d):  return F((d-2)**2, (d+n-4)) / d
def second(n, d): return (d-n+1 + F(n-2, 2*n-1)) / d
def thm1(n, d):   return max(first(n, d), second(n, d)) if n >= 3 else 1 - F(1, 2*d)
def obl(n):       return F(n, 2*n-1)

out = []
P = out.append
# Table on page 1
for n in [3, 8, 16, 32, 64, 128]:
    d = 2*n-1
    P(f"n={n:4d} d={d:4d} oblivious={float(obl(n))*100:6.2f}% thm1={float(thm1(n,d))*100:6.2f}% "
      f"first={float(first(n,d))*100:6.2f}% second={float(second(n,d))*100:6.2f}%")
# strict improvement for every n>=2 at d=2n-1, and second - n/d == (n-2)/d^2
for n in range(2, 5001):
    d = 2*n-1
    assert thm1(n, d) > obl(n), n
    if n >= 3:
        assert second(n, d) - obl(n) == F(n-2, d*d)
P("strict improvement over n/(2n-1) checked for 2<=n<=5000; second-minus-oblivious identity exact")
# first bound exceeds 5/8 exactly from n=14 on (checked to 10^5 plus asymptotics)
fails = [n for n in range(3, 100001) if first(n, 2*n-1) <= F(5, 8)]
P(f"first bound <= 5/8 for n in {fails[:3]}...{fails[-1]} ; >5/8 for all 14<=n<=100000: {max(fails) == 13}")
# first bound is increasing in n at d=2n-1 (so >5/8 for all n>=14) -- check derivative sign symbolically
import sympy as sp
x = sp.symbols('x', positive=True)
expr = (2*x-3)**2/((3*x-5)*(2*x-1))
num = sp.factor(sp.numer(sp.together(sp.diff(expr, x))))
P(f"d/dn of first bound has numerator {num}; limit {sp.limit(expr, x, sp.oo)}")
# n=64: smallest d with first bound >= 2/3
d0 = next(d for d in range(65, 1000) if first(64, d) >= F(2, 3))
P(f"n=64: smallest d with first bound >= 2/3 is {d0}; value {first(64,d0)} = {float(first(64,d0)):.6f}")
# algebra of the uniform-reserve construction
n_, d_ = sp.symbols('n d', positive=True)
s = 2*(n_-2)/(d_+n_-4); u = 1-s; a = s**2/(4*u); b = d_-n_
assert sp.simplify((1+a)*b - (d_-2)**2/(d_+n_-4)) == 0
assert sp.simplify(a*b + s - n_*s/2) == 0
f_, uu = sp.symbols('f u', positive=True)
aa = (1-uu)**2/(4*uu)
assert sp.simplify(aa*f_**2 - (1-f_)*(f_-uu) - ((1+uu)*f_-2*uu)**2/(4*uu)) == 0
P("uniform-reserve identities (1+a)b=(d-2)^2/(d+n-4), ab+s=ns/2, and the square identity: OK")
# second construction: e+ns<1 and 1-e-(n-1)s = 2s
for n in range(3, 200):
    s1 = F(1, 2*n-1); e = (n-2)*s1
    assert e + n*s1 < 1 and 1 - e - (n-1)*s1 == 2*s1
P("second construction: e+ns<1 and tight-row spare 2s: OK for 3<=n<200")
# n=2 sharpness numbers
for d in range(2, 50):
    t = d - F(1, 2); eps = F(1, 2*d-1)
    assert t*(1-eps) == d-1 and t*eps == F(1, 2)
P("n=2: at theta=1-1/(2d) the extremal matrix sits exactly on both thresholds (d-1 and 1/2): OK")

# ---- 70.225% section ----
a = F(14045, 10000); delta = F(13, 1000); gamma = F(8090007, 10**7)
P(f"1/(4a)+delta = {1/(4*a)+delta} = {float(1/(4*a)+delta):.10f}; 1-gamma = {float(1-gamma):.10f}; holds: {1/(4*a)+delta < 1-gamma}")
P(f"exact fraction check 1/(4a)+delta == 536517/2809000: {1/(4*a)+delta == F(536517,2809000)}")
def fpoly(q): return q - a*q*q + a*q**3/4
def g(q): return fpoly(q) - (1-q)*delta
def gp(q): return 1 - 2*a*q + 3*a*q*q/4 + delta
q0 = F(43, 100)
slope = gp(q0); icpt = g(q0) - slope*q0
P(f"tangent at 0.43: slope={slope} ({float(slope):.10f}), intercept={icpt} ({float(icpt):.11f})")
P(f"f(0.6)+delta = {float(fpoly(F(3,5))+delta):.6f}")
P(f"a q^2 <= (2-q)(a-1) at q=0.6: {a*F(9,25) <= (2-F(3,5))*(a-1)}")
# f decreasing on [0.6, 1/a]
def fp(q): return 1 - 2*a*q + 3*a*q*q/4
P(f"f' on [0.6,1/a] endpoints: {float(fp(F(3,5))):.4f}, {float(fp(1/a)):.4f} (f' convex, so negative throughout)")
# concavity of g on [0, 1/a]: g'' = a(3q/2 - 2) < 0
P(f"g'' at 1/a = {float(a*(F(3,2)/a - 2)):.4f} < 0")
# slack identities
nS, wS = sp.symbols('n w', positive=True)
A_, G_ = sp.Rational(14045, 10000), sp.Rational(8090007, 10**7)
b1 = nS-2-4*wS; t1 = A_*b1
P(f"slack (b=n-2-4w, t=ab): {sp.expand(G_*(nS-2) - wS - 2*(t1-b1+wS))}")
b2 = nS-1-wS; t2 = sp.Rational(70225, 100000)*(2*nS-1)
P(f"t-ab for b=n-1-w, t=0.70225d: {sp.expand(t2 - A_*b2)}")
P(f"slack (b=n-1-w, t=0.70225d): {sp.expand(G_*(nS-2) - wS - 2*(t2-b2+wS))}")
# rough size where the last condition starts to hold
import math
n = 10
from decimal import Decimal as Dm, getcontext
getcontext().prec = 50
def _ok(m): return Dm(7)/Dm(10**7)*m >= Dm('2.2135014') + 5*(2*m*(2*m).ln()).sqrt()
lo_, hi_ = 10**10, 10**17
while hi_ - lo_ > 1:
    mid = (lo_ + hi_)//2
    if _ok(Dm(mid)): hi_ = mid
    else: lo_ = mid
assert all(_ok(Dm(hi_)*k) for k in (1, 2, 10, 1000))
P(f"0.0000007n >= 2.2135014+5w (natural log) holds from n = {hi_} = {hi_:.4e}; paper states n >= 3.73e15: {hi_ <= 373*10**13}")

# ---- exact check of the overlap lemma on a grid (all l, rational p,q) ----
def reserve(p, l):
    """two-point law of C for a cell with y=l+p (p in [0,1)) using the paper's definitions"""
    y = l + p
    v = max(F(0), 1 + l - a*y)
    r = min(delta, (a-1)*p) if p <= 1/a else F(0)
    if p == 0:
        return [(F(1), F(1))], r
    A = (p*v + r)/(1-p)
    return [(p, 1+v), (1-p, 1-A)], r
worst = F(-10)
grid = [F(k, 400) for k in range(400)]
for p in grid:
    for q in grid:
        for lp, lq in [(0, 0), (0, 1), (1, 0), (2, 3)]:
            Cp, rp = reserve(p, lp); Cq, rq = reserve(q, lq)
            Emin = sum(wp*wq*min(cp, cq) for wp, cp in Cp for wq, cq in Cq)
            slack = Emin - (gamma - 2*min(rp, rq))
            if worst == F(-10) or slack < worst: worst, arg = slack, (p, q, lp, lq)
P(f"overlap lemma on 400x400 grid, several integer parts: min[E min(Cp,Cq) - (gamma - 2 min(rp,rq))] = {float(worst):.3e} at p,q,l={tuple(map(str,arg))}")
# also basic properties: direct traffic in [0, a y], C>=0, range of C <=1, E C = 1-r
for p in grid[1:]:
    for l in range(4):
        (wp, hi), (wl, lo) = reserve(p, l)[0]
        r = reserve(p, l)[1]
        assert lo >= 0 and hi - lo <= 1 and wp*hi + wl*lo == 1 - r
        y = l + p
        up_direct = (l + 2) - hi; dn_direct = (l + 1) - lo
        assert 0 <= dn_direct <= up_direct <= a*y + F(0) and up_direct - dn_direct <= 1
P("reserve properties C>=0, range<=1, E C=1-r, 0<=direct<=ay: OK on grid")
print("\n".join(out))
