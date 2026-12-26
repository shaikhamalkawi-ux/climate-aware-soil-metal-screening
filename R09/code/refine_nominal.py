"""Second pass for only three remaining nominal objectives; feasible swap and longer MIP."""
import sys,time,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import pandas as pd,numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
W=Path(__file__).resolve().parents[2];O=W/'R09/results';S=W/'R06';F=pd.read_csv(S/'results/forecast_private.csv',dtype={'id':str});D=pd.read_csv(S/'private/GEMAS.csv',dtype={'ID':str});A=pd.read_csv(O/'nominal_pass1.csv');B=pd.read_csv(O/'nominal_pass1_witnesses_private.csv',dtype={'selected_ids':str})
def solve(i):
 r=A.loc[i];d=D[D.COUNTRY==r.frame].set_index('ID');p=F[F.frame==r.frame];m=p.metal.unique().tolist();h=p.pivot(index='id',columns='metal',values='predicted_score').reindex(index=d.index,columns=m).to_numpy();k=int(r.k);n=len(d);h/=np.sort(h,axis=0)[-k:].sum(0);Y=d[m].to_numpy();Y/=np.sort(Y,axis=0)[-k:].sum(0);t=r.threshold;sig=1 if r.direction=='min' else -1;c=sig*Y[:,m.index(r.metal)]
 j=d.index.get_indexer(B.loc[i,'selected_ids'].split(';'));assert h[j].sum(0).min()>=t-1e-8;old=float(c[j].sum());moves=0
 for _ in range(40):
  oo=np.setdiff1d(np.arange(n),j);ds=c[oo][None,:]-c[j][:,None];H=h[j].sum(0)[None,None,:]-h[j][:,None,:]+h[oo][None,:,:];ok=(H.min(2)>=t-1e-10)&(ds< -1e-12)
  if not ok.any():break
  a,b=np.unravel_index(np.where(ok,ds,np.inf).argmin(),ds.shape);j[a]=oo[b];moves+=1
 bnd=sig*r.outer_bound;wit=float(c[j].sum())
 con=LinearConstraint(np.vstack([np.ones(n),h.T]),np.r_[k,np.full(len(m),t)],np.r_[k,np.full(len(m),np.inf)])
 z=milp(c,integrality=np.ones(n),bounds=Bounds(0,1),constraints=con,options={'time_limit':30,'node_limit':1000000,'mip_rel_gap':1e-8,'threads':1})
 if z.x is not None:
  u=np.flatnonzero(z.x>.5)
  if len(u)==k and h[u].sum(0).min()>=t-1e-8 and c[u].sum()<wit:j=u;wit=float(c[j].sum())
 db=getattr(z,'mip_dual_bound',None)
 if db is not None and np.isfinite(db):bnd=max(bnd,min(wit,float(db)-2e-8))
 bnd=min(wit,bnd);assert wit<=old+1e-8 and h[j].sum(0).min()>=t-1e-8 and wit-bnd<=r.gap+1e-7
 print(i,r.frame,r.metal,r.direction,r.gap,wit-bnd,moves,z.status,flush=True)
 return i,dict(outer_bound=sig*bnd,witness=sig*wit,predicted_min=h[j].sum(0).min(),gap=wit-bnd,status=z.status,pass2_attempted=True),';'.join(d.index[j])
if __name__=='__main__':
 A['pass1_gap']=A.gap;A['pass2_attempted']=False
 with ProcessPoolExecutor(max_workers=3) as e:
  for i,x,j in e.map(solve,A.index[A.gap>1e-5]):
   for k,v in x.items():A.loc[i,k]=v
   B.loc[i,'selected_ids']=j
 A.to_csv(O/'tightened_nominal.csv',index=False);B.to_csv(O/'tightened_nominal_witnesses_private.csv',index=False)
 (O/'nominal_qa.json').write_text(json.dumps(dict(jobs=len(A),retried=6,pass2_retried=int(A.pass2_attempted.sum()),closed_prior=int((A.prior_gap<=1e-5).sum()),closed_new=int((A.gap<=1e-5).sum()),mean_gap_prior=float(A.prior_gap.mean()),mean_gap_new=float(A.gap.mean())),indent=2))
