"""Convert an exact plan to transmissions for one steady-state cycle."""
import json
import runpy
import argparse
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict, deque

verify=runpy.run_path(str(Path(__file__).resolve().with_name("check.py")))["verify"]


def build(w,plan):
    verify(w,plan)
    n=len(w)
    u=plan['units']
    buckets=defaultdict(deque)
    entering=[0]*n
    for i,h,j,z in plan['routes']:
        buckets[h,j].append(('forward',i,j,z))
        entering[h]+=z
    for i,row in enumerate(plan['direct']):
        for j,z in enumerate(row):
            if z: buckets[i,j].append(('direct',i,j,z))
    for i,h,j,z in plan['routes']:
        if z: buckets[i,h].append(('stage',i,j,z))
    slots=[]
    for perm in plan['slots']:
        slot=[]
        for i,j in enumerate(perm):
            remaining=u
            q=buckets[i,j]
            while remaining and q:
                phase,src,dst,left=q.popleft()
                z=min(remaining,left)
                if z:
                    slot.append([i,j,phase,src,dst,z])
                if left>z: q.appendleft((phase,src,dst,left-z))
                remaining-=z
        slots.append(slot)
    if any(buckets.values()): raise ArithmeticError("unallocated transmissions")
    return {'units':u, 'slots':slots, 'relay_double_buffer': [2*x for x in entering]}


def simulate(w,plan,calendar):
    """One fill cycle, one steady-state cycle, then one drain cycle."""
    verify(w,plan)
    u=plan['units']
    if len(calendar['slots'])!=plan['degree'] or calendar['units']!=u:
        raise ValueError('inconsistent calendar')
    staged=defaultdict(int)
    delivered=defaultdict(int)
    n=len(w)
    for cycle in range(3):
        for perm,tasks in zip(plan['slots'],calendar['slots']):
            used=[0]*n
            for i,j,kind,src,dst,z in tasks:
                if type(z)!=int or z<=0 or perm[i]!=j: raise ValueError("wrong physical assignment")
                used[i]+=z
                if used[i]>u: raise ValueError("slot overflow")
                if kind=='forward':
                    if cycle==0: continue
                    key=cycle-1,src,i,dst
                    staged[key]-=z
                    if j!=dst or staged[key]<0: raise ValueError('relay underflow')
                    delivered[cycle-1,src,dst]+=z
                elif kind=='stage':
                    if cycle==2: continue
                    if src!=i: raise ValueError('wrong first hop')
                    staged[cycle,src,j,dst]+=z
                elif kind=='direct':
                    if cycle==2: continue
                    if (src,dst)!=(i,j): raise ValueError('wrong direct path')
                    delivered[cycle,i,j]+=z
                else: raise ValueError("unknown action")
        if any(v for (t,*_),v in staged.items() if t<cycle):
            raise ValueError("late relay traffic")
    for t in (0,1):
        for i,row in enumerate(w):
            for j,v in enumerate(row):
                if delivered[t,i,j]!=v*plan['multiplier']: raise ValueError("wrong delivery")
    return True


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input')
    ap.add_argument('plan')
    ap.add_argument('output')
    args=ap.parse_args()
    w=json.loads(Path(args.input).read_text())
    a=json.loads(Path(args.plan).read_text())
    c=build(w,a)
    simulate(w,a,c)
    Path(args.output).write_text(json.dumps(c,separators=(',',':'))+'\n')
    print('PASS two batches delivered in three cycles. Largest relay double buffer in slot units:',
          F(max(c['relay_double_buffer']),c['units']))
