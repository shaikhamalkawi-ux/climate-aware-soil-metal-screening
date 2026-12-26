from pathlib import Path
import pandas as pd,numpy as np,sys,json
from scipy.optimize import milp,Bounds,LinearConstraint
W=Path(__file__).resolve().parents[2];P=W/'R08';O=P/'results';sys.path.insert(0,str(W/'R07/code'))
from paired import pair_lower
fc=pd.read_csv(O/'new_transfer/forecast_private.csv',dtype={'id':str});li=pd.read_csv(O/'new_transfer/frozen_lists_private.csv',dtype={'selected_ids':str});pol=pd.read_csv(O/'new_transfer/policies.csv');out=[];pairs=[];wits=[]
for f,g in fc.groupby('frame'):
 d=pd.read_csv(P/'private'/f'{f}.csv',dtype={'id':str}).set_index('id');m=g.metal.unique().tolist();Y=d[m].to_numpy();n=len(d);L=g.pivot(index='id',columns='metal',values='lower').reindex(index=d.index,columns=m).to_numpy();U=g.pivot(index='id',columns='metal',values='upper').reindex(index=d.index,columns=m).to_numpy()
 for budget in [.1,.25,.4]:
  z=li[(li.frame==f)&(li.budget==budget)];base=z[z.policy=='magnetic'].iloc[0];B=d.index.get_indexer(base.selected_ids.split(';'));k=len(B);h=Y/np.sort(Y,axis=0)[-k:].sum(0)
  c=np.r_[np.zeros(n),-1];A=np.vstack([np.r_[np.ones(n),0],np.c_[h.T,-np.ones(len(m))]])
  ans=milp(c,integrality=np.r_[np.ones(n),0],bounds=Bounds(0,1),constraints=LinearConstraint(A,np.r_[k,np.zeros(len(m))],np.r_[k,np.full(len(m),np.inf)]),options={'time_limit':3.,'mip_rel_gap':1e-9})
  j=B
  if ans.x is not None:
   q=np.flatnonzero(ans.x[:n]>.5)
   if len(q)==k and h[q].sum(0).min()>h[j].sum(0).min():j=q
  w=float(h[j].sum(0).min());b=getattr(ans,'mip_dual_bound',None);u=max(w,min(1.,-b+2e-8)) if b is not None and np.isfinite(b) else 1.
  out.append(dict(frame=f,budget=budget,n=n,k=k,magnetic=h[B].sum(0).min(),oracle=w,oracle_upper=u,headroom=w-h[B].sum(0).min(),gap=u-w,status=ans.status));wits.append(dict(frame=f,budget=budget,ids=';'.join(d.index[j])))
  for p in ['nominal','robust']:
   S=d.index.get_indexer(z[z.policy==p].iloc[0].selected_ids.split(';'));assert len(S)==k
   for a,t in enumerate(m):
    lb=pair_lower(L[:,a].copy(),U[:,a].copy(),S,B)[0];ub=-pair_lower(L[:,a].copy(),U[:,a].copy(),B,S)[0];actual=h[S,a].sum()-h[B,a].sum()
    # Interval containment of actual is not guaranteed unless forecast box covers truth.
    pairs.append(dict(frame=f,budget=budget,policy=p,metal=t,lower=lb,upper=ub,actual=actual,identical=set(S)==set(B)))
pd.DataFrame(out).to_csv(O/'oracle_headroom.csv',index=False);pd.DataFrame(wits).to_csv(O/'oracle_witnesses_private.csv',index=False);pd.DataFrame(pairs).to_csv(O/'new_paired.csv',index=False)
print('headroom',len(out),'pairs',len(pairs))
