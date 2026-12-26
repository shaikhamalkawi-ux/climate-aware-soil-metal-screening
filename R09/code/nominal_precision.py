"""Resolve last nominal gap by tightening solver feasibility tolerance.
Original-threshold bounds only; inward perturbations supply feasible witnesses only."""
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint
W=Path(__file__).resolve().parents[2];O=W/'R09/results';S=W/'R06';A=pd.read_csv(O/'tightened_nominal.csv');B=pd.read_csv(O/'tightened_nominal_witnesses_private.csv',dtype={'selected_ids':str});F=pd.read_csv(S/'results/forecast_private.csv',dtype={'id':str});D=pd.read_csv(S/'private/GEMAS.csv',dtype={'ID':str});log=[]
for i,r in A[A.gap>1e-5].iterrows():
 d=D[D.COUNTRY==r.frame].set_index('ID');p=F[F.frame==r.frame];m=p.metal.unique().tolist();H=p.pivot(index='id',columns='metal',values='predicted_score').reindex(index=d.index,columns=m).to_numpy();k=int(r.k);n=len(d);H/=np.sort(H,axis=0)[-k:].sum(0);Y=d[m].to_numpy();Y/=np.sort(Y,axis=0)[-k:].sum(0);sig=1 if r.direction=='min' else -1;c=sig*Y[:,m.index(r.metal)];t=r.threshold;j=d.index.get_indexer(B.loc[i,'selected_ids'].split(';'));wit=float(c[j].sum());bd=sig*r.outer_bound
 for eps in [0,1e-7,1e-6]:
  z=milp(c,integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(np.vstack([np.ones(n),H.T]),np.r_[k,np.full(len(m),t+eps)],np.r_[k,np.full(len(m),np.inf)]),options={'time_limit':15,'mip_rel_gap':1e-8,'mip_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9,'threads':1})
  q=None if z.x is None else np.flatnonzero(z.x>.5);score=None if q is None else float(H[q].sum(0).min());obj=None if q is None else float(c[q].sum())
  if q is not None and len(q)==k and score>=t-1e-8 and obj<wit:j=q;wit=obj
  db=getattr(z,'mip_dual_bound',None)
  if eps==0 and db is not None and np.isfinite(db):bd=max(bd,min(wit,float(db)-2e-8))
  log.append(dict(index=int(i),eps=eps,status=int(z.status),score=score,threshold=t,objective=obj,dual=db,gap=wit-min(wit,bd)));print(log[-1],flush=True)
  if wit-bd<=1e-5:break
 bd=min(bd,wit);assert H[j].sum(0).min()>=t-1e-8 and wit-bd<=r.gap+1e-7;A.loc[i,['outer_bound','witness','predicted_min','gap']]=[sig*bd,sig*wit,H[j].sum(0).min(),wit-bd];B.loc[i,'selected_ids']=';'.join(d.index[j])
A.to_csv(O/'tightened_nominal.csv',index=False);B.to_csv(O/'tightened_nominal_witnesses_private.csv',index=False);pd.DataFrame(log).to_csv(O/'nominal_precision.csv',index=False)
qa=json.loads((O/'nominal_qa.json').read_text());qa.update(precision_retried=len(set(q['index'] for q in log)),closed_new=int((A.gap<=1e-5).sum()),mean_gap_new=float(A.gap.mean()));(O/'nominal_qa.json').write_text(json.dumps(qa,indent=2))
