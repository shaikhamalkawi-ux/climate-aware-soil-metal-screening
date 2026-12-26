"""Reusable rank-only batch design + randomized finite-frame recall audit.
Only observed panels may be passed to exploitation() and cutoffs(); unknown rows
must be NaN. No private data required. Python >=3.10, numpy, scipy.
"""
from math import ceil
from functools import lru_cache
import numpy as np
from scipy.stats import hypergeom
STAGES=(.1,.25,.4,.6,.8,1.)
Q=(.25,.1)
F=(.1,.25,.5,.75,1.)
def k_for(n,b):return min(n,max(1,int(np.floor(n*b+.5))))
def h_for(n,q):return int(ceil(n*q-1e-12))
def rank_order(mag):return np.argsort(-np.asarray(mag,float),kind='stable')
def pilot(order):
    return np.array([band[(len(band)-1)//2] for band in np.array_split(order,k_for(len(order),.05))],int)
def exploitation(mag,observed,b,adaptive=True):
    """Returns b new row indices, exclusively using observed full panels."""
    y=np.asarray(observed,float); n,m=y.shape
    complete=np.isfinite(y).all(1); assert ((np.isfinite(y).sum(1)==0)|complete).all()
    order=rank_order(mag); rem=order[~complete[order]]
    assert 0<=b<=len(rem)
    if not adaptive or not complete.any():return rem[:b].copy()
    if not b:return np.array([],int)
    rank=np.empty(n);rank[order]=np.linspace(0,1,n)
    sel=np.flatnonzero(complete);z=y[sel]
    h=h_for(len(sel),.25);th=np.sort(z,axis=0)[-h]
    B=(z>=th).astype(float)
    w=np.exp(-.5*((rank[rem,None]-rank[sel][None,:])/.15)**2)
    p=.8*((w@B+.5)/(w.sum(1)[:,None]+1))+.2*(1-rank[rem,None])
    hits=B.sum(0); chosen=[]; live=np.ones(len(rem),bool)
    for _ in range(b):
        scores=hits[None,:]+p
        a=scores.min(1);mean=scores.mean(1)
        # Tie order deterministic: max minimum, max mean, descending mag stable.
        a[~live]=-np.inf; best=np.flatnonzero(a>=a.max()-1e-12)
        i=best[np.argmax(mean[best])]; chosen.append(rem[i]);hits+=p[i];live[i]=False
    return np.array(chosen,int)
@lru_cache(maxsize=200000)
def hg_bounds(N,a,x,alpha):
    """Inversion of equal-tail exact hypergeometric tests; integer interval."""
    assert 0<=x<=a<=N
    # Feasible totals from support. Find lowest with Pr(X>=x)>=alpha.
    lo=x;hi=N-a+x
    if x:
        while lo<hi:
            mid=(lo+hi)//2
            if hypergeom.sf(x-1,N,mid,a)>=alpha:hi=mid
            else:lo=mid+1
    lower=lo
    lo=x;hi=N-a+x
    if x<a:
        while lo<hi:
            mid=(lo+hi+1)//2
            if hypergeom.cdf(x,N,mid,a)>=alpha:lo=mid
            else:hi=mid-1
    else:lo=hi
    return lower,lo
def cutoffs(observed):
    y=np.asarray(observed,float);seen=np.isfinite(y).all(1)
    z=np.sort(y[seen],axis=0)[::-1];assert len(z)>0
    return z[[h_for(len(z),f)-1 for f in F]]
def certificate(n,before,audit_values,alpha=.05):
    """Before: full masked n x m array prior to fresh random audit.
    audit_values: complete panels of a SRS without replacement of unseen rows.
    Returns per q x target lower recall bounds, plus sufficient-count records.
    """
    y=np.asarray(before,float);seen=np.isfinite(y).all(1);m=y.shape[1]
    v=np.asarray(audit_values,float).reshape(-1,m);N=n-int(seen.sum());a=len(v)
    assert n==len(y) and a<=N and np.isfinite(v).all()
    tail=alpha/(2*5*len(F)*m)
    cert=np.array([[max(0.,1-(N-a)/h_for(n,q))]*m for q in Q])
    rows=[]
    if not a:return cert,rows
    for j,t in enumerate(cutoffs(y)):
        prior=(y[seen]>=t).sum(0);x=(v>=t).sum(0)
        for z in range(m):
            L,U=hg_bounds(N,a,int(x[z]),tail)
            rows.append((j,z,float(t[z]),int(prior[z]),int(x[z]),L,U,N,a,tail))
            for i,q in enumerate(Q):
                h=h_for(n,q)
                if prior[z]+L>=h:
                    cert[i,z]=max(cert[i,z],max(0.,1-(U-x[z])/h))
    return cert,rows
def next_batch(mag,observed,planned_total,adaptive=True,audit=False):
    """Plan exploitation and separate audit count. Uniform random audit must
    be drawn AFTER exploitation has been revealed. No chemistry of unseen rows."""
    observed=np.asarray(observed,float)
    n=len(observed);s=int(np.isfinite(observed).all(1).sum())
    if not s: return pilot(rank_order(mag))[:planned_total],0
    delta=int(planned_total)-s;assert 0<=delta<=n-s
    a=int(ceil(delta/3)) if audit and planned_total<n else 0
    return exploitation(mag,observed,delta-a,adaptive),a
