"""Prediction-interval maximin retention. Only positive endpoints, k in 1..n.
All solver bounds numerical; fixed-list ratio evaluated directly, not a probability."""
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.stats import rankdata
def top(a,k):
 return np.lexsort((np.arange(len(a)),-np.asarray(a)))[:k]
def norm(p):
 p=np.asarray(p,float);assert p.ndim==2 and np.isfinite(p).all() and (p>0).all()
 return p/p.max(0)
def denom(v,k):return np.partition(v,len(v)-k,axis=0)[-k:].sum(0)
def ratios(v,j):
 return v[j].sum(0)/denom(v,len(j))
def robust_ratios(l,u,j):
 v=u.copy();v[j]=l[j]
 return l[j].sum(0)/denom(v,len(j))
def loose(l,u,j):return l[j].sum(0)/denom(u,len(j))
def nominal(p,k,limit=.7):
 p=norm(p);n,m=p.shape;d=denom(p,k)
 candidates=[top((p/d).mean(1),k),top(rankdata(p,axis=0).mean(1),k)]+[top(p[:,i],k) for i in range(m)]
 j=max(candidates,key=lambda x:ratios(p,x).min())
 M=np.vstack([np.r_[np.ones(n),0],np.c_[p.T/d[:,None],-np.ones(m)]])
 sol=milp(np.r_[np.zeros(n),-1.],integrality=np.r_[np.ones(n),0],bounds=Bounds(0,1),constraints=LinearConstraint(M,np.r_[k,np.zeros(m)],np.r_[k,np.full(m,np.inf)]),options={'mip_rel_gap':1e-5,'time_limit':limit})
 if sol.x is not None:
  w=np.flatnonzero(sol.x[:n]>.5)
  if len(w)==k and ratios(p,w).min()>ratios(p,j).min():j=w
 lb=float(ratios(p,j).min());ub=float(min(1,max(lb,-getattr(sol,'mip_dual_bound',-1)))) if getattr(sol,'mip_dual_bound',None) is not None else 1.
 return np.sort(j),lb,ub,int(sol.status)
def robust_opt(p,l,u,k,seed_lists=(),tol=.006,max_iter=14,limit=.7):
 p=norm(p);l=np.asarray(l,float);u=np.asarray(u,float)
 n,m=p.shape;assert l.shape==u.shape==p.shape and (l>0).all() and (u>=l).all()
 # scale each column, preserving all ratios, stability
 scale=u.max(0);l=l/scale;u=u/scale
 seeds=list(seed_lists)+[top((l/denom(u,k)).mean(1),k),top(rankdata(p,axis=0).mean(1),k)]+[top(p[:,i],k) for i in range(m)]
 def value(x):return float(robust_ratios(l,u,x).min())
 j=max(seeds,key=value);lb=value(j)
 # For multiplicative homogeneous boxes, selecting k largest per target maximizes each target's worst-case ratio.
 # If non-homogeneous, retain conservative 1-only upper bound.
 uniform=np.allclose(u/l,(u/l)[0],rtol=1e-9,atol=1e-12) and np.allclose(l/p,(l/p)[0],rtol=1e-9,atol=1e-12)
 ub=float(min(robust_ratios(l,u,top(p[:,i],k))[i] for i in range(m))) if uniform else 1.
 ub=max(lb,ub);cuts=set()
 def add(s):
  v=u.copy();v[s]=l[s]
  for i in range(m):cuts.add((i,tuple(sorted(top(v[:,i],k)))))
 for s in seeds:add(s)
 stages=0;solves=0;status='initial_bound'
 while ub-lb>tol and stages<max_iter:
  t=(lb+ub)/2;stages+=1;decided=False
  for inner in range(12):
   A=[np.ones(n)];b=[k]
   for a,T in sorted(cuts):
    ix=np.asarray(T);row=l[:,a].copy();row[ix]+=t*(u[ix,a]-l[ix,a]);A.append(row);b.append(t*u[ix,a].sum())
   S=milp(-np.mean(l/denom(u,k),axis=1),integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(np.stack(A),np.asarray(b),np.r_[k,np.full(len(b)-1,np.inf)]),options={'time_limit':limit,'mip_rel_gap':.001})
   solves+=1
   if S.status==2:ub=t;status='threshold_numerical_infeasible';decided=True;break
   if S.x is None:status='timeout_no_witness';break
   s=np.flatnonzero(S.x>.5)
   if len(s)!=k:status='invalid_witness';break
   q=value(s)
   if q>lb:lb=q;j=s
   if q>=t-1e-9:status='checked_feasible';decided=True;break
   old=len(cuts);add(s)
   if len(cuts)==old:status='numerical_stall';break
  if not decided:break
  ub=max(lb,ub)
 return np.sort(j),lb,ub,status,stages,solves,len(cuts)
