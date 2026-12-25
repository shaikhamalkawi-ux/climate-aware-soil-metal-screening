"""Recompute chemistry envelopes for R06 forecast-qualified portfolios. Retrospective only."""
from pathlib import Path
import os,time
import numpy as np,pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint,linprog
W=Path(__file__).resolve().parents[2];O=W/'R07/results';P=W/'R06'
f=pd.read_csv(P/'results/forecast_private.csv',dtype={'id':str})
s=pd.read_csv(P/'results/frozen_lists_private.csv',dtype={'selected_ids':str})
d=pd.read_csv(P/'private/GEMAS.csv',dtype={'ID':str})
cert=pd.read_csv(P/'results/certificates.csv')
def top(a,k):return np.sort(a,axis=0)[-k:].sum(0)
rows=[];witnesses=[]
for frame in ['FRA','SPA','GER','ITA']:
 v=d[d.COUNTRY==frame].set_index('ID');g=f[f.frame==frame];met=g.metal.unique().tolist()
 p=g.pivot(index='id',columns='metal',values='predicted_score').reindex(index=v.index,columns=met).to_numpy()
 y=v[met].to_numpy();n=len(v)
 for frac in [.1,.25,.4]:
  q=s[(s.frame==frame)&(s.budget==frac)&(s.policy=='nominal')].iloc[0];k=int(q.k);j0=np.array([v.index.get_loc(i) for i in q.selected_ids.split(';')]);H=p/top(p,k);Y=y/top(y,k)
  base=H[j0].sum(0).min();cb=cert[(cert.frame==frame)&(cert.budget==frac)&(cert.policy=='nominal')].iloc[0];assert abs(base-cb.lower)<1e-8
  for slack in [0,.01,.05]:
   t=max(0,base-slack-1e-9);A=np.vstack([np.ones(n),H.T]);con=LinearConstraint(A,np.r_[k,np.full(len(met),t)],np.r_[k,np.full(len(met),np.inf)])
   for z,m in enumerate(met):
    for direction in ['min','max']:
     sign=1 if direction=='min' else -1;c=sign*Y[:,z];lp=linprog(c,A_ub=-H.T,b_ub=np.full(len(met),-t),A_eq=np.ones((1,n)),b_eq=[k],bounds=(0,1),method='highs')
     assert lp.success
     rr=milp(c,integrality=np.ones(n),bounds=Bounds(0,1),constraints=con,options={'node_limit':120,'time_limit':.35,'mip_rel_gap':1e-5})
     js=j0
     if rr.x is not None:
      a=np.flatnonzero(rr.x>.5)
      if len(a)==k and H[a].sum(0).min()>=t-1e-8 and c[a].sum()<c[js].sum()+1e-10:js=a
     witness=float(Y[js,z].sum());pred=float(H[js].sum(0).min())
     bound=float(sign*lp.fun);dual=getattr(rr,'mip_dual_bound',None)
     if dual is not None and np.isfinite(dual):
      b2=float(sign*dual);bound=max(bound,b2) if sign==1 else min(bound,b2)
     bound=min(bound,witness) if sign==1 else max(bound,witness);bound=np.clip(bound,0,1)
     rows.append(dict(frame=frame,budget=frac,k=k,slack=slack,threshold=t,base_score=base,base_upper=cb.upper,metal=m,direction=direction,outer_bound=bound,witness=witness,predicted_min=pred,gap=abs(bound-witness),status=rr.status))
     witnesses.append(dict(frame=frame,budget=frac,slack=slack,metal=m,direction=direction,selected_ids=';'.join(v.index[js])))
   pd.DataFrame(rows).to_csv(O/'nearopt_envelopes.csv',index=False);pd.DataFrame(witnesses).to_csv(O/'nearopt_witnesses_private.csv',index=False)
   print(frame,frac,slack,'completed',len(rows),flush=True)
print('completed',len(rows),flush=True)
