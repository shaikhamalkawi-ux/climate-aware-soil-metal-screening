"""Independent replay of all selected witnesses; exact top-set disjunction for small synthetic cases."""
from pathlib import Path
import numpy as np,pandas as pd,json,sys,hashlib,itertools,zipfile
from scipy.optimize import linprog
W=Path(__file__).resolve().parents[2];P=W/'R08';O=P/'results';sys.path.insert(0,str(P/'code'))
from worst_target import sharp
from tighten import math_check
r=pd.read_csv(O/'tightened_robust.csv');n=pd.read_csv(O/'tightened_nominal.csv');assert len(r)==len(n)==648
f=pd.read_csv(W/'R06/results/forecast_private.csv',dtype={'id':str});d0=pd.read_csv(W/'R06/private/GEMAS.csv',dtype={'ID':str});checks=0
for typ,a,w,key,ob,pw in [('robust',r,pd.read_csv(O/'tightened_robust_witnesses_private.csv'),'slack_relative','prior_bound','prior_witness'),('nominal',n,pd.read_csv(O/'tightened_nominal_witnesses_private.csv'),'slack','prior_outer_bound','prior_witness')]:
 kk=['frame','budget',key,'metal','direction'];assert a[kk].equals(w[kk])
 for (frame,budget,slack),g in a.groupby(['frame','budget',key]):
  d=d0[d0.COUNTRY==frame].set_index('ID');z=f[f.frame==frame];m=z.metal.unique().tolist()
  pv=lambda field:z.pivot(index='id',columns='metal',values=field).reindex(index=d.index,columns=m).to_numpy()
  Y=d[m].to_numpy();k=int(g.k.iloc[0]);scale=np.sort(Y,axis=0)[-k:].sum(0)
  for i,row in g.iterrows():
   js=d.index.get_indexer(w.loc[i,'selected_ids'].split(';'));assert len(js)==len(set(js))==k and js.min()>=0
   if typ=='robust':
    L,U=pv('lower'),pv('upper');v=U.copy();v[js]=L[js];v0=(L[js].sum(0)/np.sort(v,axis=0)[-k:].sum(0)).min()
   else:
    V=pv('predicted_score');v0=(V[js].sum(0)/np.sort(V,axis=0)[-k:].sum(0)).min()
   j=m.index(row.metal);actual=Y[js,j].sum()/scale[j];sgn=1 if row.direction=='min' else -1
   assert abs(actual-row.witness)<1e-8 and v0>=row.threshold-1e-8 and sgn*row.outer_bound<=sgn*row.witness+1e-9
   assert sgn*row.outer_bound>=sgn*row[ob]-1e-8 and sgn*row.witness<=sgn*row[pw]+1e-8 and row.gap<=row.prior_gap+1e-8
   checks+=1
# Independent direct enumeration of top-k normalized polytopes, no MIP indicator coding.
rng=np.random.default_rng(411);lpchecks=0;cases=0
for _ in range(8):
 N=5;k=2;M=3;L=rng.uniform(.1,2,(N,M));U=L*rng.uniform(1,3,(N,M));S=np.array([0,2]);B=np.array([1,2])
 lb,ub,_,_=sharp(L,U,S,B)
 bestB=np.where(np.isin(np.arange(N),B)[:,None],U,L);C=bestB[B].sum(0)/np.sort(bestB,axis=0)[-k:].sum(0);best=np.inf
 for a in range(M):
  cap=np.delete(C,a).min();l=L[:,a];u=U[:,a]
  for T in itertools.combinations(range(N),k):
   # variable normalized w, tau, q. top-set region sum w_T=1, w_i>=w_j.
   A=[];b=[];I=np.eye(N+2)
   for i in range(N):
    A.extend([I[i]-u[i]*I[N],-I[i]+l[i]*I[N]]);b.extend([0,0])
   for i in T:
    for j in set(range(N))-set(T):A.append(I[j]-I[i]);b.append(0)
   A.append(I[S].sum(0)-I[B].sum(0)-I[-1]);b.append(0)
   A.append(I[S].sum(0)-I[-1]);b.append(cap)
   ans=linprog(I[-1],A_ub=A,b_ub=b,A_eq=[I[list(T)].sum(0)],b_eq=[1],bounds=[(0,1)]*N+[(0,None),(-1,1)],method='highs')
   if ans.success:best=min(best,ans.fun)
   lpchecks+=1
 assert abs(best-lb)<1e-6 and abs(best-ub)<1e-6,(best,lb,ub);cases+=1
a=pd.read_csv(O/'worst_target_delta.csv');w=pd.read_csv(O/'worst_target_witnesses_private.csv',dtype={'id':str});l=pd.read_csv(O/'campaign_lists_private.csv');ww=0
for row in a.itertuples():
 g=w[(w.frame==row.frame)&(w.budget==row.budget)];j=l[(l.frame==row.frame)&(l.budget==row.budget)&(l.alpha==.2)].iloc[0]
 assert (g.witness>=g.lower-1e-6).all() and (g.witness<=g.upper+1e-6).all()
 y=g.pivot(index='id',columns='metal',values='witness');S=j.candidate_ids.split(';');B=j.baseline_ids.split(';');den=np.sort(y.to_numpy(),axis=0)[-row.k:].sum(0);v=(y.loc[S].sum(0)/den).min()-(y.loc[B].sum(0)/den).min()
 assert abs(v-row.feasible_witness)<1e-8;ww+=1
q={'witness_replay_rows':checks,'independent_enumerated_topset_LP_jobs':lpchecks,'independent_worst_target_cases':cases,'full_box_witness_replays':ww,'source_archive_sha256':hashlib.sha256((W/'R07_INPUT.zip').read_bytes()).hexdigest()}
(O/'verification_r08.json').write_text(json.dumps(q,indent=2));print(q)
