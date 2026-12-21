"""Exact regression checks. Run python3 verify.py with assertions enabled."""
from itertools import combinations, product, permutations
from random import Random
from fractions import Fraction as F
from switch import (affine_prime, generic, bound, floor_count, check, cyclic,
                    cyclic_choice, square_hot, CORE64, radix)


def brute_four():
    # Every unordered pair of switch states and positive integer durations.
    # A shortest route uses no self hops. Test all integer flow splits.
    n=4
    requests=[(i,(i+d)%n,w) for i in range(n)
              for d,w in enumerate([3,2,1],1)]
    def feasible(P,Q,a,b):
        cap=[[a*(P[i]==j)+b*(Q[i]==j) for j in range(n)] for i in range(n)]
        def visit(z):
            if z==len(requests):
                return True
            i,j,w=requests[z]
            u,v=sorted(set(range(n))-{i,j})
            for x in range(min(w,cap[i][j])+1):
                for y in range(min(w-x,cap[i][u],cap[u][j])+1):
                    h=w-x-y
                    if h>min(cap[i][v],cap[v][j]):
                        continue
                    updates=[(i,j,x),(i,u,y),(u,j,y),(i,v,h),(v,j,h)]
                    for r,c,l in updates:
                        cap[r][c]-=l
                    if visit(z+1):
                        return True
                    for r,c,l in updates:
                        cap[r][c]+=l
            return False
        return visit(0)
    for t in range(2,8):
        hits=sum(feasible(P,Q,a,t-a) for P,Q in combinations(permutations(range(n)),2)
                 for a in range(1,t))
        assert (hits>0)==(t==7)
    assert check(cyclic([3,2,1],{1,2,3}))==(6,3)
    print('n=4  integer (active,changes) frontier [(6,3),(7,2)]')


def affine_tests():
    count=0
    for q in [3,5,7]:
        G,e,compose,L=affine_prime(q)
        n=len(G)
        assert floor_count(n)==q-1
        w=list(range(n-1,0,-1))
        curve=[]
        for k in range(q-1,n):
            plan=generic(G,e,compose,dict(zip(L,w)),set(L[:k]))
            a,b=check(plan)
            assert b==k and a==sum(w)+sum(w[k:])
            curve.append((a,b))
            count+=1
        for i in range(2*n+1):
            delta=F(i,2)
            assert min(a+b*delta for a,b in curve)==bound(w,delta)
        if q==3:
            assert curve==[(21,2),(18,3),(16,4),(15,5)]
            print('n=6  affine (active,changes)',curve,'at delay 5/2 winner (18,3)')
    print('Explicit affine calendars checked:',count)


def cyclic_tests():
    rng=Random(1701)
    count=0
    for n in range(4,65):
        core=radix(n)
        assert len(core)<=2*floor_count(n)
        assert {0}|core|{(s+t)%n for s in core for t in core}==set(range(n))
        w=[rng.randint(1,12) for _ in range(n-1)]
        for d in [0,F(5,2),6,12,30]:
            chosen,lb=cyclic_choice(w,d)
            a,k=check(cyclic(w,chosen))
            assert lb<=a+k*d<=2*lb
            count+=1
    print('Full circulant calendars checked:',count)
    for n in range(4,10):
        for w in product((1,3),repeat=n-1):
            for d in [0,1,2,3,5]:
                C,lb=cyclic_choice(w,d)
                a=2*sum(w)-sum(w[j-1] for j in C)
                assert lb<=a+len(C)*d<=2*lb
    print('All weights in {1,3}, n=4..9, five delays: passed')


def shift_tests():
    for q in range(2,10):
        a,k=check(square_hot(q,17))
        assert a<=17+2*q*q and k==q
    w=[3906]+[1]*62
    small=square_hot(8,3905)
    a,k=check(small)
    assert (a,k)==(4031,8)
    assert all(x==w[(j-i)%64-1] for (i,j),x in small[3].items())
    print('shift64  eight-state durations',small[2])
    lines=[check(cyclic(w,set(range(1,64)))),check(cyclic(w,CORE64)),(a,k)]
    assert lines==[(3968,63),(4019,12),(4031,8)]
    print('shift64  delay,states,period,lower_bound,relative_gap')
    for d in [0,1,2,3,10,100]:
        lb=bound(w,d)
        v,k=min((a+d*k,k) for a,k in lines)
        assert lb<=v<=lb*F(4055,4047)
        print(d,k,v,lb,f'{100*(v-lb)/lb:.5f}%',sep=',')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Run without -O so all checks are enabled")
    brute_four()
    affine_tests()
    cyclic_tests()
    shift_tests()
