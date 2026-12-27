"""R15: fixed-threshold targeted refinement, exact rational German certificates.
No retraining or threshold change. Paths use existing extracted release ancestry."""
import os
for k0 in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k0]='1'
from pathlib import Path
from fractions import Fraction as Q
import pandas as pd,numpy as np,time,json,sys
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,lil_matrix
from scipy.optimize._highspy import _core as hi
ROOT=Path(__file__).resolve().parents[2]; OUT=ROOT/'R15'
B=ROOT/'R10/R10/results'; F=ROOT/'R07/R06/results/forecast_private.csv'; D=ROOT/'R07/R06/private/GEMAS.csv'
KEY=['frame','budget','slack_relative','metal','direction']
# String representations are treated as the exact finite-decimal reference input.
A=pd.read_csv(B/'robust_brackets.csv'); AS=pd.read_csv(B/'robust_brackets.csv',dtype=str)
W=pd.read_csv(B/'robust_witnesses_private.csv',dtype={'selected_ids':str})
assert A[KEY].equals(W[KEY])
FS=pd.read_csv(F,dtype=str); DS=pd.read_csv(D,dtype=str)
TOP=A.nlargest(10,'gap').index.tolist()
def input_frame(f):
 p=FS[FS.frame==f]; d=DS[DS.COUNTRY==f].set_index('ID'); ms=p.metal.unique().tolist()
 def pivot(c):return p.pivot(index='id',columns='metal',values=c).reindex(index=d.index,columns=ms)
 return d,ms,pivot('lower'),pivot('upper')
def score(L,U,j,k):
 z=U.copy();z[j]=L[j];return float((L[j].sum(0)/np.sort(z,axis=0)[-k:].sum(0)).min())
def exact_rat(L,U,S,k):
 return sum(L[i] for i in S)/sum(sorted([L[i] if i in S else U[i] for i in range(len(L))],reverse=True)[:k])
def exact_group(f,k,t):
 d,ms,LL,UU=input_frame(f)
 # Monotonic L and U in common order + strict boundary.
 # Among non-top-k selections, the boundary-exchange list maximizes score.
 for m in ms:
  l=list(map(Q,LL[m]));u=list(map(Q,UU[m]));n=len(l)
  order=sorted(range(n),key=lambda i:(-l[i],-u[i],i))
  if not all(u[a]>=u[b] for a,b in zip(order,order[1:])):continue
  if not l[order[k-1]]>l[order[k]]:continue
  s=set(order[:k]);alt=set(order[:k-1]+[order[k]])
  best=exact_rat(l,u,s,k);second=exact_rat(l,u,alt,k)
  if not second<t<=best:continue
  vals={m2:exact_rat(list(map(Q,LL[m2])),list(map(Q,UU[m2])),s,k) for m2 in ms}
  if min(vals.values())<t:continue
  cert=dict(frame=f,k=k,threshold=str(t),locking_metal=m,top_ratio=str(best),best_non_top_ratio=str(second),top_margin=float(best-t),exclusion_margin=float(t-second),all_targets_min_score=str(min(vals.values())),same_order=True,selected_count=k)
  return np.array(sorted(s)),cert,vals
 return None
def refine_germany():
 rs=[];ws=[];certs=[]
 for (f,b,s),g in A.loc[TOP].groupby(KEY[:3]):
  k=int(g.k.iloc[0]);t=Q(AS.loc[g.index[0],'threshold']);print('Group',f,b,'k',k,'threshold',float(t),flush=True)
  z=exact_group(f,k,t)
  if z is None:continue
  j,cert,vs=z;certs.append(cert);d,ms,L,U=input_frame(f)
  # Same family has a single feasible list, so min AND max for every metal close.
  # Report target ten separately; all same-family cases are logical consequences.
  group=A[(A.frame==f)&(A.budget==b)&(A.slack_relative==s)]
  for i,r in group.iterrows():
   y=list(map(Q,d[r.metal]));obj=sum(y[i] for i in j)/sum(sorted(y,reverse=True)[:k]);v=float(obj)
   sig=1 if r.direction=='min' else -1
   assert sig*v>=sig*r.outer_bound-1e-7 and sig*v<=sig*r.witness+1e-7
   row={c:r[c] for c in KEY};row.update(index=int(i),target_top10=i in TOP,k=k,threshold=float(t),old_bound=r.outer_bound,old_witness=r.witness,old_gap=r.gap,outer_bound=v,witness=v,gap=0.,conditional_score=float(min(vs.values())),method='exact_rational_unique_family',exact_objective=str(obj))
   rs.append(row);ws.append(dict(**{c:r[c] for c in KEY},selected_ids=';'.join(d.index[j])))
  print('CERTIFIED',f,b,cert['locking_metal'],'margin',cert['exclusion_margin'],len(group),'objectives',flush=True)
 pd.DataFrame(rs).to_csv(OUT/'results/exact_group_brackets.csv',index=False);pd.DataFrame(ws).to_csv(OUT/'private/exact_group_witnesses.csv',index=False)
 (OUT/'results/exact_group_certificates.json').write_text(json.dumps(certs,indent=2))
if __name__=='__main__':refine_germany()
