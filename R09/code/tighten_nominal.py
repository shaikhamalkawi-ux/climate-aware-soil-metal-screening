"""R09 improve only R08 nonclosed nominal jobs; unchanged closed rows retained."""
from pathlib import Path
import pandas as pd, numpy as np,json
from scipy.optimize import milp, Bounds,LinearConstraint
W=Path(__file__).resolve().parents[2];R=W/'R08/results';O=W/'R09/results';P=W/'R06'
f=pd.read_csv(P/'results/forecast_private.csv',dtype={'id':str});d=pd.read_csv(P/'private/GEMAS.csv',dtype={'ID':str})
a=pd.read_csv(R/'tightened_nominal.csv');b=pd.read_csv(R/'tightened_nominal_witnesses_private.csv');assert len(a)==len(b)==648
for c in ['gap','outer_bound','witness','status']:a['prior_'+c]=a[c]
a['attempted']=False
for i,row in a[a.gap>1e-5].iterrows():
 v=d[d.COUNTRY==row.frame].set_index('ID');g=f[f.frame==row.frame];m=g.metal.unique().tolist();p=g.pivot(index='id',columns='metal',values='predicted_score').reindex(index=v.index,columns=m).to_numpy();y=v[m].to_numpy();k=int(row.k);n=len(v);h=p/np.sort(p,axis=0)[-k:].sum(0);Y=y/np.sort(y,axis=0)[-k:].sum(0);t=row.threshold;sign=1 if row.direction=='min' else -1;c=sign*Y[:,m.index(row.metal)]
 A=np.vstack([np.ones(n),h.T]);con=LinearConstraint(A,np.r_[k,np.full(len(m),t)],np.r_[k,np.full(len(m),np.inf)])
 r=milp(c,integrality=np.ones(n),bounds=Bounds(0,1),constraints=con,options={'node_limit':100000,'time_limit':10,'mip_rel_gap':1e-8})
 j=np.array([v.index.get_loc(x) for x in b.loc[i,'selected_ids'].split(';')]);assert len(j)==k and h[j].sum(0).min()>=t-1e-8
 if r.x is not None:
  q=np.flatnonzero(r.x>.5)
  if len(q)==k and h[q].sum(0).min()>=t-1e-8 and c[q].sum()<c[j].sum():j=q
 w=float(sign*c[j].sum());ob=row.outer_bound;db=getattr(r,'mip_dual_bound',None)
 if db is not None and np.isfinite(db):
  b2=sign*(db-2e-8);ob=max(ob,b2) if sign==1 else min(ob,b2)
 ob=min(ob,w) if sign==1 else max(ob,w);gap=abs(w-ob)
 assert gap<=row.gap+1e-7
 a.loc[i,['outer_bound','witness','predicted_min','gap','status','attempted']]=[ob,w,h[j].sum(0).min(),gap,r.status,True];b.loc[i,'selected_ids']=';'.join(v.index[j])
 print(i,row.frame,row.budget,row.slack,row.metal,row.direction,round(row.gap,8),round(gap,8),flush=True)
a.to_csv(O/'tightened_nominal.csv',index=False);b.to_csv(O/'tightened_nominal_witnesses_private.csv',index=False)
(O/'nominal_qa.json').write_text(json.dumps({'jobs':len(a),'retried':int(a.attempted.sum()),'closed_prior':int((a.prior_gap<=1e-5).sum()),'closed_new':int((a.gap<=1e-5).sum()),'mean_gap_prior':float(a.prior_gap.mean()),'mean_gap_new':float(a.gap.mean())},indent=2))
