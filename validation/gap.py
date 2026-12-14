"""Verify the 70% versus 90% case with standard Python. Run python3 -I gap.py REPO."""
import runpy
import sys
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

root = Path(sys.argv[1])
planner = runpy.run_path(str(root / 'plan.py'))
dispatch = runpy.run_path(str(root / 'dispatch.py'))
W = [[7,3,0],[0,4,6],[3,3,4]]
opt = dict(degree=5, rate='9/10', best_direct='2/3', units=20, multiplier=9,
           capacity=[[3,1,1],[0,2,3],[2,2,1]], direct=[[60,20,0],[0,36,54],[27,27,20]],
           slots=[[0,1,2],[2,1,0],[0,2,1],[0,2,1],[1,2,0]],
           routes=[[0,2,0,3],[0,2,1,7],[2,0,2,10],[2,1,2,6]])
candidate = planner['solve'](W)
for z in (candidate,opt):
    dispatch['simulate'](W,z,dispatch['build'](W,z))
print('Verified planner',candidate['rate'],'and witness',opt['rate'])

# Every slot is a permutation. Ordering cannot change total arc capacities.
# For price vector p, let d[i,j] be the cheapest one- or two-hop path.
# At rate theta, demand theta*W/2 costs at least theta*sum(W*d)/2.
# If the capacity value sum(p*G) is <= 9*sum(W*d)/20, theta <= 9/10.
V = range(3)
prices = []
for p in product((0,1),repeat=9):
    cost = 0
    for i,j in product(V,repeat=2):
        via = min(p[3*i+h]+p[3*h+j] for h in V)
        cost += W[i][j]*min(p[3*i+j],via)
    if cost:
        prices.append((p,cost))
count = 0
for slots in combinations_with_replacement(permutations(V),5):
    arcs = [3*i+s[i] for s in slots for i in V]
    if not any(20*sum(p[k] for k in arcs)<=9*cost for p,cost in prices):
        raise ValueError('Uncertified topology',slots)
    count += 1
print('Certified 90% upper bound across all',count,'slot multisets.')
