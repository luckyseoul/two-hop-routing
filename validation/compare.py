"""Use fewer LP columns at n=64. The upper certificate covers ALL paths."""
from pathlib import Path
from fractions import Fraction as F
from types import SimpleNamespace
import csv,runpy,sys,time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
here=Path(__file__).resolve().parent
lp=SimpleNamespace(**runpy.run_path(str(here/'flow_lp.py')))
suite=runpy.run_path(str(here/'workloads.py'))
plan,dispatch=lp.load(here.parent)
scale=runpy.run_path(str(here/'fit.py'))['scaling']

def upper_guess(w,g,d,T):
    # Each extra hop consumes one extra arc. Loops can always be removed
    # except a direct self-delivery, so any unused loops are unavailable.
    n=len(g)
    m=np.array(w,dtype=float)*d/T
    lo,hi=0.,1.
    for _ in range(48):
        x=(lo+hi)/2
        gap=x*m-g
        if np.maximum(0,gap).sum()+np.maximum(0,-gap.diagonal()).sum()+x*m.sum()<=n*d:
            lo=x
        else: hi=x
    over=m*lo>g+1.e-10
    price=np.ones_like(g)
    np.fill_diagonal(price,0)
    price[over]=2
    return over, price

def potential(w,g,d,T):
    # Fit nonnegative arc prices between 1+phi_i-phi_j and 2+phi_i-phi_j,
    # except that a diagonal lower bound is zero. Normalize d*M*prices=1.
    n=len(g); N=n*n
    i,j=np.indices((n,n)).reshape(2,N)
    k=np.arange(N)
    row=np.tile(np.r_[k,N+k],4)
    col=np.r_[k,k, N+i,N+i,N+j,N+j,np.full(2*N,N+n)]
    u=np.ones(N); b=np.r_[u,-u]
    data=np.r_[b,-b,b,-2*u,(i!=j)*u]
    mat=coo_matrix((data,(row,col)),shape=(2*N,N+n+1)).tocsc()
    obj=np.r_[g.ravel(),np.zeros(n+1)]
    eq=np.r_[np.asarray(w).ravel()*d/T,np.zeros(n+1)]
    x=linprog(obj,A_ub=mat,b_ub=np.zeros(2*N),A_eq=eq[None,:],b_eq=[1],method='highs-ds')
    if not x.success: return F(1)
    return lp.dual_bound(w,g,d,T,x.x[:N].reshape(n,n))
def run(w,mesh,kind):
    n=len(w);d=2*n-1;T=plan.peak(w)
    g=(2*np.ones((n,n),dtype=np.int64)-np.eye(n,dtype=np.int64)
       if mesh else lp.topology(plan.pad(w,T),d,T))
    has=(g>0).astype(np.int64)
    if np.any(((has+has@has)==0)&(np.asarray(w)>0)):
        return 0.,0.,'unreachable'
    ub=F(1)
    if n<64 or (not mesh and kind in ('heavy','uniform')):
        method='highs-ds' if n<32 and not mesh else 'highs-ipm'
        flow,p,*_=lp.optimize(w,g,d,T,method)
        mode='all_paths'
    elif (mesh and kind=='heavy') or (not mesh and kind=='tilted'):
        # Restrict relay choices only. Prices still test unrestricted paths.
        over,prices=upper_guess(w,g,d,T)
        ub=lp.dual_bound(w,g,d,T,prices)
        spare=(g>0)&~over
        np.fill_diagonal(spare,False)
        ii,hh,jj=np.nonzero(spare[:,:,None]&spare[None,:,:]&over[:,None,:])
        x,y=np.nonzero((g>0)&(np.array(w)>0))
        i,h,j=np.r_[x,ii],np.r_[-np.ones_like(x),hh],np.r_[y,jj]
        flow,p,*_=lp.solve_paths(w,g,d,T,i,h,j,'highs-ipm')
        ub=min(ub,potential(w,g,d,T))
        mode='restricted'
    else:
        flow,p,_=scale(w,g,d,T,800)
        mode='scaled'
    ub=min(ub,lp.dual_bound(w,g,d,T,p))
    cert=lp.certify(w,g,d,T,flow,plan,dispatch)
    lb=F(cert['rate'])
    assert lb<=ub
    return float(lb),float(ub),mode

if __name__=='__main__':
    if not __debug__ or sys.argv[1] not in ['mesh','rounded']:
        raise ValueError('Use python3 -I compare.py mesh|rounded CACHE [sizes...]')
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('kind,n,sample,lower,upper,method'.split(','))
    ns=list(map(int,sys.argv[3:]))
    for kind,seed,w in suite['cases'](sys.argv[2]):
        if not ns or len(w) in ns:
            out.writerow([kind,len(w),seed]+list(run(w,sys.argv[1]=='mesh',kind)))
            sys.stdout.flush()
