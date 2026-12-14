"""Verify the numerical inequalities from pp.4–5 and bracket the size thresholds."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
if not __debug__: raise ValueError('Enable assertions')
a,delta,gamma=map(F,['1.4045','0.013','0.8090007'])
z=F(1,4)/a+delta
assert z==F(536517,2809000) and 1-gamma-z==F(337,28090000000)
f=lambda q:q-a*q*q+a*q**3/4
der=lambda q:1-2*a*q+3*a*q*q/4
q=F('0.43')
assert der(q)+delta==F('-0.0001009625')
assert f(q)-delta*(1-q)-q*(der(q)+delta)==F('0.19085825925')<1-gamma
q=F('0.6')
assert der(q)<0 and a*q*q<=(2-q)*(a-1) and f(q)+delta==F('0.183223')<1-gamma
assert 8*(a-1)-3==F('0.236')
assert gamma-2*(a-1)==F('0.0000007')
assert 2*gamma+2-a==F('2.2135014')
# Check the finite formula and separate sufficient condition directly.
getcontext().prec=80
def w(n): return (D(2*n)*D(2*n).ln()).sqrt()
def finite(n): return D('1.4045')*(n-2-4*w(n))/(2*n-1)
for n,rate in [(195,D(0)),(29037,D(5)/8),(157883,D(2)/3),(57878505,D('.7'))]:
    assert finite(n-1)<rate<finite(n)
    print('Finite expression crosses',rate,'at',n)
def slack(n): return D('.0000007')*n-D('2.2135014')-5*w(n)
n=3729405350503848
assert slack(n-1)<0<slack(n)
print('Separate sufficient inequality for 70.225% crosses at',n)
