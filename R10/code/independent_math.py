"""Data-free independent checks of Propositions 4–6; fixed RNG seed.
P5 uses normalized top-k regime enumeration (LP, no MILP binary representation)."""
import itertools as it, sys,json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
W=Path(__file__).resolve().parents[2];sys.path.insert(0,str(W/'R08/code'))
from worst_target import sharp
rng=np.random.default_rng(310);counts={'submodular_marginals':0,'supports':0,'fractional_supports':0,'boundary_target_inequalities':0,'direct_regime_LPs':0,'direct_cases':0};err=0.
def top(y,k):return np.sort(y,axis=0)[-k:].sum(0)
def rval(L,U,S,k):
 v=U.copy();v[list(S)]=L[list(S)];return L[list(S)].sum(0)/top(v,k)
for n in (3,4,5,6):
 for k in (1,n//2,n):
  L=rng.uniform(.1,3,n);U=L+rng.uniform(0,4,n);sub=[tuple(i for i in range(n) if mask>>i&1) for mask in range(2**n)]
  f={S:float(top(np.where(np.isin(np.arange(n),S),L,U),k)) for S in sub};a0=f[()]
  for A in sub:
   for B in sub:
    if not set(A)<=set(B):continue
    for i in set(range(n))-set(B):
     a=tuple(sorted((*A,i)));b=tuple(sorted((*B,i)));assert f[a]-f[A]>=f[b]-f[B]-1e-10;counts['submodular_marginals']+=1
  for p in it.permutations(range(n)):
   d=np.zeros(n)
   for j,i in enumerate(p):d[i]=f[tuple(sorted(p[:j+1]))]-f[tuple(sorted(p[:j]))]
   for S in sub:assert a0+d[list(S)].sum()<=f[S]+1e-10;counts['supports']+=1
   x=rng.random(n);order=np.argsort(-x);g=np.zeros(n)
   for j,i in enumerate(order):g[i]=f[tuple(sorted(order[:j+1]))]-f[tuple(sorted(order[:j]))]
   assert a0+g@x>=max(a0+d@x,top(U+(L-U)*x,k))-1e-10;counts['fractional_supports']+=1
for _ in range(40):
 n=6;k=int(rng.integers(1,n));m=3;B=tuple(range(k));L=rng.uniform(.1,1,(n,m));L[:k]+=2;U=L+rng.uniform(0,.5,(n,m));P=L+rng.uniform(0,.5,(n,m))
 if _%5==0:L[:]=U[:]=P[:]=1
 r=rval(L,U,B,k);p=P[list(B)].sum(0)/top(P,k)
 for S in it.combinations(range(n),k):
  assert np.all(r>=rval(L,U,S,k)-1e-10) and np.all(p>=P[list(S)].sum(0)/top(P,k)-1e-10);counts['boundary_target_inequalities']+=2*m
for case in range(12):
 n=3+case%2;k=1+case%2;m=1+case%3;L=rng.uniform(.3,2,(n,m));U=L+rng.uniform(0,2,(n,m));S=np.arange(k);B=np.arange(1,k+1);Z=L.copy();Z[B]=U[B];bs=Z[B].sum(0)/top(Z,k);mins=[]
 for a in range(m):
  C=min(np.delete(bs,a)) if m>1 else 1.;c=np.zeros(n+2);c[-1]=1;sa=np.isin(np.arange(n),S).astype(float);ba=np.isin(np.arange(n),B).astype(float)
  for T in it.combinations(range(n),k):
   rows=[];rhs=[];eq=np.zeros(n+2);eq[list(T)]=1
   for i in range(n):
    v=np.zeros(n+2);v[i]=1;v[n]=-U[i,a];rows.append(v);rhs.append(0);v=np.zeros(n+2);v[i]=-1;v[n]=L[i,a];rows.append(v);rhs.append(0)
   for i in T:
    for j in set(range(n))-set(T):
     v=np.zeros(n+2);v[i]=-1;v[j]=1;rows.append(v);rhs.append(0)
   rows.extend([np.r_[sa-ba,0,-1],np.r_[sa,0,-1]]);rhs.extend([0,C])
   res=linprog(c,A_ub=rows,b_ub=rhs,A_eq=[eq],b_eq=[1],bounds=[(0,1)]*n+[(1/top(U[:,a],k),1/top(L[:,a],k)),(-1,1)],method='highs');counts['direct_regime_LPs']+=1
   if res.success:mins.append(res.fun)
   else:assert res.status==2,res.message
 lo,hi,Z,st=sharp(L,U,S,B,limit=3.);v=min(mins);assert lo-1e-6<=v<=hi+1e-6 and hi-lo<2e-6,(case,lo,v,hi,st);err=max(err,abs(v-hi));counts['direct_cases']+=1
counts['max_direct_LP_witness_error']=err;print(json.dumps(counts,indent=2))
if '--no-write' not in sys.argv:(W/'R10/results/independent_math.json').write_text(json.dumps(counts,indent=2))
