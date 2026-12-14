"""Check the released planner unchanged. Includes the actual relayed fraction."""
from pathlib import Path
from fractions import Fraction as F
import csv,runpy,sys
suite=runpy.run_path(str(Path(__file__).resolve().with_name('workloads.py')))
plan=suite['plan']
dispatch=suite['dispatch']
out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow('kind,n,sample,direct,planner,method,relay_share'.split(','))
for kind,seed,w in suite['cases'](sys.argv[1]):
    z=plan.solve(w)
    dispatch.simulate(w,z,dispatch.build(w,z))
    share=F(sum(route[3] for route in z['routes']),z['multiplier']*sum(map(sum,w)))
    out.writerow([kind,len(w),seed,z['best_direct'],z['rate'],z['method'],share])
    sys.stdout.flush()
