"""Optional demand-aware topology and routing candidate for plan.py."""
from pathlib import Path
import runpy
from types import SimpleNamespace
import numpy as np

here = Path(__file__).resolve().parent
lp = SimpleNamespace(**runpy.run_path(str(here/'validation/flow_lp.py')))
scale = runpy.run_path(str(here/'validation/fit.py'))['scaling']
plan, dispatch = lp.load(here)


def restricted(w,g,d,T):
    # Estimate the saturation point accounting for unused loops and extra hops.
    n=len(w)
    m=np.asarray(w,dtype=float)*d/T
    lo,hi=0.,1.
    for _ in range(48):
        x=(lo+hi)/2
        gap=x*m-g
        if np.maximum(0,gap).sum()+np.maximum(0,-gap.diagonal()).sum()+x*m.sum()<=n*d:
            lo=x
        else:
            hi=x
    over=m*lo>g+1.e-10
    spare=(g>0)&~over
    np.fill_diagonal(spare,False)
    ii,hh,jj=np.nonzero(spare[:,:,None]&spare[None,:,:]&over[:,None,:])
    x,y=np.nonzero((g>0)&(np.asarray(w)>0))
    i,h,j=np.r_[x,ii],np.r_[-np.ones_like(x),hh],np.r_[y,jj]
    return lp.solve_paths(w,g,d,T,i,h,j,'highs-ipm')[0]


def candidate(w,d,T):
    n=len(w)
    if d*T>2**53-1:
        raise OverflowError("d times peak exceeds exact binary64 integer range")
    g=lp.topology(plan.pad(w,T),d,T)
    has=(g>0).astype(np.int64)
    if np.any(((has+has@has)==0)&(np.asarray(w)>0)):
        return None
    flow=None
    if n>=48:
        if any(sum(line)!=T for line in plan.lines(w)):
            flow=restricted(w,g,d,T)
            mode='restricted'
        else:
            result=scale(w,g,d,T,800)
            if result is not None and result[2]<800:
                flow=result[0]
                mode='scaled'
    if flow is None:
        flow=lp.optimize(w,g,d,T,'highs-ds' if n<32 else 'highs-ipm')[0]
        mode='all_paths'
    z=lp.certify(w,g,d,T,flow,plan,dispatch)
    z.update(method='rounded',parameter=mode)
    return z
