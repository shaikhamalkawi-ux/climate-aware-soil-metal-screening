"""Independent exact breakpoint test including ties and overlapping intervals."""
import sys,itertools,math,json
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'R17'
from audit_finalize import toints,best,AS,B0,input_frame
def partition_min(v,P,T,k,qlo,qhi):
 # independent implementation of the partition lower bound: enumerate admissible counts.
 return min(best(v,P,q)+best(v,T,k-q) for q in range(qlo,qhi+1))
def recompute():
 files=sorted((R/'audit').glob('breakpoint_*.csv'));total=excluded=impossible=0;exact=set();aud=[]
 for p in files:
  q=pd.read_csv(p,dtype=str);ix=int(q['index'].iloc[0]);r=B0.loc[ix];f=r.frame;k=int(r.k);t=Q(AS.loc[ix,'threshold']);d,ms,L,U=input_frame(f);n=len(d)
  y=toints(d[r.metal]);dy=sum(sorted(y,reverse=True)[:k]);c=[v if r.direction=='min' else -v for v in y]
  for metal,g in q.groupby('metal'):
   ints=toints(list(L[metal])+list(U[metal]));l=ints[:n];u=ints[n:];assert sorted(g.breakpoint.astype(object).map(int))==sorted(set(l+u))
   ub=int(g[g.reason=='exact_lagrange'].cutoff.iloc[0]);bounds=[];ex=0
   for z in g.to_dict('records'):
    lam=int(z['breakpoint']);P=[i for i in range(n) if l[i]<=lam<u[i]];T=[i for i in range(n) if i not in P];B={i for i in range(n) if l[i]<lam<=u[i]}
    low=max(0,k-len(T),sum(v>lam for v in u)-k);high=min(k,len(P),sum(v>=lam for v in u)-k+len(set(P)-B))
    total+=1
    if low>high:
     assert z['reason']=='count_infeasible' and z['excluded']=='True';impossible+=1;ex+=1;continue
    assert z['reason']=='exact_lagrange' and low==int(float(z['qlo'])) and high==int(float(z['qhi']))
    assert int(z['cutoff'])==ub and int(z['objective_den'])==dy
    cheap=partition_min(c,P,T,k,low,high)
    ww=[t.denominator*l[j]+t.numerator*(max(0,u[j]-lam)-max(0,l[j]-lam)) for j in range(n)]
    rhs=t.numerator*(k*lam+sum(max(0,v-lam) for v in u));dw=t.denominator*sum(sorted(u,reverse=True)[:k])
    a=Q(float(z['multiplier'])).limit_denominator(1000000)*Q(dy,dw)
    v=[ci-a*wi for ci,wi in zip(c,ww)];bd=max(Q(cheap),partition_min(v,P,T,k,low,high)+a*rhs)
    assert bd==Q(int(z['bound_num']),int(z['bound_den'])),(ix,metal,lam,bd,z)
    ex1=math.ceil(bd)>ub;assert ex1==(z['excluded']=='True')
    ex+=ex1;bounds.append(math.ceil(bd))
   if min(bounds)>=ub:exact.add(ix)
   excluded+=ex;aud.append(dict(index=ix,metal=metal,breakpoints=len(g),excluded=ex,exact_proof=min(bounds)>=ub))
 pd.DataFrame(aud).to_csv(R/'audit/independent_breakpoint_audit.csv',index=False)
 return dict(breakpoint_bounds_verified=total,breakpoint_exclusions_verified=excluded,breakpoint_count_impossible=impossible,breakpoint_exact_indices=sorted(exact))
def synthetic():
 rng=np.random.default_rng(1717);ct=0;feasible=0
 for trial in range(140):
  n=int(rng.integers(4,10));k=int(rng.integers(1,n));l=list(map(int,rng.integers(1,25,n)));u=[x+int(rng.integers(0,22)) for x in l];c=list(map(int,rng.integers(-10,25,n)));t=Q(int(rng.integers(1,10)),10);a=Q(int(rng.integers(0,9)),9)
  for s in itertools.combinations(range(n),k):
   S=set(s);v=[l[i] if i in S else u[i] for i in range(n)];D=sum(sorted(v,reverse=True)[:k]);lam=sorted(v,reverse=True)[k-1];N=sum(l[i] for i in S)
   P={i for i in range(n) if l[i]<=lam<u[i]};T=set(range(n))-P;B={i for i in range(n) if l[i]<lam<=u[i]}
   low=max(0,k-len(T),sum(z>lam for z in u)-k);high=min(k,len(P),sum(z>=lam for z in u)-k+len(P-B))
   assert low<=len(P&S)<=high and sum(z>lam for z in v)<=k<=sum(z>=lam for z in v)
   assert k*lam+sum(max(0,z-lam) for z in v)==D
   w=[t.denominator*l[j]+t.numerator*(max(0,u[j]-lam)-max(0,l[j]-lam)) for j in range(n)]
   rhs=t.numerator*(k*lam+sum(max(0,z-lam) for z in u))
   assert (N>=t*D)==(sum(w[i] for i in S)>=rhs);ct+=1
   if N>=t*D:
    bd=partition_min([c[i]-a*w[i] for i in range(n)],P,T,k,low,high)+a*rhs
    assert bd<=sum(c[i] for i in S);feasible+=1
 return dict(overlap_synthetic_subset_checks=ct,overlap_synthetic_feasible_bounds=feasible)
if __name__=='__main__':print(json.dumps(recompute()|synthetic(),indent=2))
