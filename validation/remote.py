"""Sensitivity check. Treat all self traffic as local before normalization."""
import csv,sys,runpy
from pathlib import Path
from fractions import Fraction as F
from types import SimpleNamespace
m=SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name('wan.py'))))
out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow(['kind','n','sample','direct','planner','planner_share','fixed_rate','fixed_share'])
for name,t,w in m.matrices(Path(sys.argv[1]),False):
    for i,row in enumerate(w): row[i]=0
    z=m.plan.solve(w)
    m.dispatch.simulate(w,z,m.dispatch.build(w,z))
    share=F(sum(r[-1] for r in z['routes']),z['multiplier']*sum(map(sum,w)))
    fixed=m.full(w,remote=True)
    out.writerow([name,len(w),t,z['best_direct'],z['rate'],share,1,fixed])
