"""Exploratory post-R08 descriptives: leave-location-out and empirical top quartile recall.
No claim of regulatory exceedance or prospective independence."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib
W=Path(__file__).resolve().parents[2];P=W/'R08';O=P/'results';lo=pd.read_csv(O/'new_source_ledger.csv');f=pd.read_csv(O/'new_transfer/frozen_lists_private.csv',dtype={'selected_ids':str});o=pd.read_csv(O/'oracle_witnesses_private.csv',dtype={'ids':str});r=[];hot=[]
for name in lo.frame:
 d=pd.read_csv(P/'private'/f'{name}.csv',dtype={'id':str}).set_index('id');m=[x for x in d.columns if x not in ['group','mag']];Y=d[m].to_numpy();n=len(d)
 for frac in [.1,.25,.4]:
  g=f[(f.frame==name)&(f.budget==frac)&f.policy.isin(['magnetic','nominal','robust'])]
  k=int(g.k.iloc[0]);h=max(1,int(np.ceil(n*.25)))
  # Stable ties: include all samples tied at empirical top-quartile boundary; denominator may exceed h.
  mask=Y>=np.sort(Y,axis=0)[-h,:];rec=lambda j:(mask[j].sum(0)/mask.sum(0))
  rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f'{name}|{frac}|r08_hotspot'.encode()).digest()[:4],'little'))
  J=np.array([rng.choice(n,k,False) for _ in range(10000)]);u=rec(J) if False else (mask[J].sum(1)/mask.sum(0))
  for a in g.itertuples():
   j=d.index.get_indexer(a.selected_ids.split(';'));z=rec(j)
   hot.append(dict(frame=name,budget=frac,k=k,policy=a.policy,min_recall=z.min(),mean_recall=z.mean(),max_recall=z.max()))
  j=d.index.get_indexer(o[(o.frame==name)&(o.budget==frac)].iloc[0].ids.split(';'));z=rec(j);hot.append(dict(frame=name,budget=frac,k=k,policy='concentration_oracle',min_recall=z.min(),mean_recall=z.mean(),max_recall=z.max()))
  hot.append(dict(frame=name,budget=frac,k=k,policy='random_mean',min_recall=u.min(1).mean(),mean_recall=u.mean(1).mean(),max_recall=u.max(1).mean()))
  for group in d.group.unique():
   q=d[d.group!=group];nn=len(q)
   if nn<5:continue
   kk=max(1,min(nn-1,int(np.floor(nn*frac+.5))));A=q[m].to_numpy();D=np.sort(A,axis=0)[-kk:].sum(0);j=np.argsort(-q.mag.to_numpy(),kind='stable')[:kk];rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f'{name}|{frac}|{group}|r08_delete'.encode()).digest()[:4],'little'))
   J=np.array([rng.choice(nn,kk,False) for _ in range(2000)]);a=float((A[j].sum(0)/D).min());b=(A[J].sum(1)/D).min(1)
   r.append(dict(frame=name,budget=frac,removed_group=group,n=nn,k=kk,magnetic=a,random_mean=b.mean(),random_better=float(np.mean(b>a+1e-12)),delta=a-b.mean()))
pd.DataFrame(r).to_csv(O/'leave_group_out.csv',index=False);pd.DataFrame(hot).to_csv(O/'empirical_hotspot_recall.csv',index=False)
print('leave-group cases',len(r),'hotspot cases',len(hot))
