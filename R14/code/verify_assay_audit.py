"""Independent exact integer arithmetic and exhaustive tiny-frame checks."""
from fractions import Fraction
from itertools import combinations,product
from math import comb
import json
from pathlib import Path
import numpy as np
from assay_audit import hg_bounds,certificate,Q,h_for,exploitation,rank_order,pilot,next_batch
def prob(N,K,a,x):
    return Fraction(comb(K,x)*comb(N-K,a-x),comb(N,a)) if 0<=x<=K and 0<=a-x<=N-K else Fraction(0)
def small_counts():
    checks=0;coverage=0
    for N in range(1,13):
        for a in range(1,N+1):
            for alpha in [Fraction(1,100),Fraction(1,20),Fraction(1,1000)]:
                exact={}
                for x in range(a+1):
                    feasible=[K for K in range(x,N-a+x+1) if sum(prob(N,K,a,j) for j in range(x,a+1))>=alpha and sum(prob(N,K,a,j) for j in range(x+1))>=alpha]
                    L,U=hg_bounds(N,a,x,float(alpha))
                    # equality at machine floating boundary can differ; require exact
                    # interval containment except a point with exactly tail-alpha,
                    # and independently verify exact coverage of returned intervals.
                    assert feasible
                    if (L,U)!=(min(feasible),max(feasible)):
                        assert abs(L-min(feasible))<=1 and abs(U-max(feasible))<=1
                        for K in set(feasible)^set(range(L,U+1)):
                            assert min(sum(prob(N,K,a,j) for j in range(x,a+1)),sum(prob(N,K,a,j) for j in range(x+1)))==alpha
                    exact[x]=(L,U);checks+=1
                for K in range(N+1):
                    covered=sum(prob(N,K,a,x) for x in range(a+1) if exact[x][0]<=K<=exact[x][1])
                    assert covered>=1-2*alpha,(N,a,K,alpha,covered);coverage+=1
    return checks,coverage
def tiny_frames():
    count=0;conditional=0;tie_checks=0;n=5
    for vals in product([1.,2.,3.],repeat=n):
        y=np.array(vals).reshape(n,1)
        Bs=[(y>=np.sort(y,axis=0)[-h_for(n,q)]) for q in Q]
        for s in [1,2,3]:
            for S in combinations(range(n),s):
                rem=np.array([i for i in range(n) if i not in S]);S=np.array(S);before=np.full_like(y,np.nan);before[S]=y[S]
                for a in range(1,n-s+1):
                    for A in combinations(rem,a):
                        A=np.array(A);cert,rows=certificate(n,before,y[A]);count+=1
                        allcovered=all(L<=int((y[rem,z]>=t).sum())<=U for jj,z,t,p,x,L,U,N,aa,tail in rows)
                        if allcovered:
                            jj=np.r_[S,A]
                            for qi,B in enumerate(Bs):assert cert[qi,0]<=B[jj].sum()/B.sum()+1e-12;conditional+=1
                        # all steps' deterministic baseline is unconditional
                        for q,B in zip(Q,Bs):
                            assert max(0,1-(n-s-a)/h_for(n,q))<=B[np.r_[S,A]].sum()/B.sum()+1e-12;tie_checks+=1
    return count,conditional,tie_checks
def mask_checks():
    # Same disclosed panels under completely different undisclosed truths.
    rng=np.random.default_rng(1401);n=31;m=4;mag=rng.normal(size=n);a=rng.uniform(.1,100,(n,m));b=a.copy()
    S=pilot(rank_order(mag));U=np.setdiff1d(np.arange(n),S);b[U]=rng.uniform(1000,2000,(len(U),m));x=np.full_like(a,np.nan);z=x.copy();x[S]=a[S];z[S]=b[S]
    assert np.array_equal(x,z,equal_nan=True)
    count=0
    for k in range(len(S),n+1):
        for adaptive in (True,False):
            for audit in (True,False):
                aa,ac=next_batch(mag,x,k,adaptive,audit);bb,bc=next_batch(mag,z,k,adaptive,audit);assert ac==bc and np.array_equal(aa,bb);count+=1
    return count
if __name__=='__main__':
    a,b=small_counts();c,d,e=tiny_frames();f=mask_checks()
    data=dict(exact_interval_comparisons=a,exact_coverage_checks=b,tiny_frame_audit_configurations=c,conditional_recall_checks=d,deterministic_recall_checks=e,masked_truth_invariance_checks=f,pass_all=True)
    print(json.dumps(data,indent=2));Path(__file__).resolve().parents[1].joinpath('results/independent_qa.json').write_text(json.dumps(data,indent=2))
