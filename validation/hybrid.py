"""Revalidate the integrated planner on the pinned inputs."""
import csv,runpy,sys
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
here=Path(__file__).resolve().parent
suite=runpy.run_path(str(here/'workloads.py'))

def evaluate(case):
    kind,seed,w=case
    z=suite['plan'].solve(w,optimize=True)
    msg=z['optimization']
    if msg.startswith('fallback'): raise RuntimeError((kind,seed,msg))
    dispatch=suite['dispatch']
    dispatch.simulate(w,z,dispatch.build(w,z))
    return kind,len(w),seed,z['rate'],z['method'],msg

if __name__=='__main__':
    with (here/'results/planner.csv').open() as f: old=list(csv.DictReader(f))
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('kind,n,sample,rate,method,optimization'.split(','))
    cases=list(suite['cases'](sys.argv[1]))
    assert len(cases)==len(old)==141
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv)>2 else 1) as pool:
        for v,ref in zip(pool.map(evaluate,cases),old):
            assert v[:3]==(ref['kind'],int(ref['n']),ref['sample'])
            assert F(v[3])>=F(ref['planner'])
            out.writerow(v)
            sys.stdout.flush()
