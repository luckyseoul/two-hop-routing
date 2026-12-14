import numpy as np
def scaling(w,g,d,T,iterations=600):
    """Try to attain total extra-hop capacity bound with iterative scaling."""
    n=len(w); N=n*n
    A=d*np.asarray(w)/T
    sign=np.sign(np.asarray(w).sum(axis=1)-np.asarray(w).sum(axis=0))
    base=2+sign[:,None]-sign[None,:]
    np.fill_diagonal(base,0)
    lo,hi=0.,1.
    for _ in range(55):
        mid=(lo+hi)/2
        z=g-A*mid
        if (z*base).sum()+2*np.minimum(z,0).sum()+2*np.minimum(z.diagonal(),0).sum()>=0:
            lo=mid
        else:
            hi=mid
    target=A*lo
    P=base+2*(g<target)
    P[np.diag_indices(n)]*=2
    direct=np.minimum(g,target)
    R=(target-direct).ravel()
    S=g-direct
    np.fill_diagonal(S,0)
    if sign.any():
        gap=target.sum(axis=0)-target.sum(axis=1)
        row=np.maximum(gap,0)
        col=np.maximum(-gap,0)
        free=S*(P==0)
    S=S.ravel()
    a,b=np.nonzero(direct)
    i,h,j=np.nonzero((S.reshape(n,n)[:,:,None]>0)&(S.reshape(n,n)[None,:,:]>0)&(R.reshape(n,n)[:,None,:]>0))
    ij=i*n+j;ih=i*n+h;hj=h*n+j
    x=R[ij].copy()
    if np.any((R>0)&(np.bincount(ij,minlength=N)==0)):
        return None
    x *= S[ih]*S[hj]
    for k in range(iterations):
        # Match per-commodity spill exactly.
        x *= (R / np.maximum(1.e-100,np.bincount(ij,x,minlength=N)))[ij]
        usage=np.bincount(ih,x,minlength=N)+np.bincount(hj,x,minlength=N)
        if sign.any():
            free *= (row / np.maximum(1.e-100, free.sum(axis=1)))[:,None]
            free *= (col / np.maximum(1.e-100, free.sum(axis=0)))[None,:]
            usage += free.ravel()
        if (usage-S).max()<1.e-10:
            break
        # Each variable spends two arcs, so scale by the geometric mean.
        if k+1<iterations:
            weight=np.sqrt(S / np.maximum(1.e-100,usage))

            x *= weight[ih]*weight[hj]
            if sign.any():
                free *= weight.reshape(n,n)
    out=(np.r_[a,i],np.r_[a*0-1,h],np.r_[b,j],np.r_[direct[a,b],x])
    return out,P,k+1
