from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint,linprog
from paired import family_matrix,robust_ratios
W=Path(__file__).resolve().parents[2];P=W/'R06';O=W/'R07/results'
f=pd.read_csv(P/'results/forecast_private.csv',dtype={'id':str});s=pd.read_csv(P/'results/frozen_lists_private.csv',dtype={'selected_ids':str});d=pd.read_csv(P/'private/GEMAS.csv',dtype={'ID':str})
rows=[];wits=[]
for frame in ['FRA','SPA','GER','ITA']:
 v=d[d.COUNTRY==frame].set_index('ID');g=f[f.frame==frame];met=g.metal.unique().tolist()
 pivot=lambda var:g.pivot(index='id',columns='metal',values=var).reindex(index=v.index,columns=met).to_numpy()
 L,U=pivot('lower'),pivot('upper');Y=v[met].to_numpy();n=len(v)
 for frac in [.1,.25,.4]:
  q=s[(s.frame==frame)&(s.budget==frac)&(s.policy=='robust')].iloc[0];k=int(q.k);j0=np.array([v.index.get_loc(i) for i in q.selected_ids.split(';')])
  Ynorm=Y/np.sort(Y,axis=0)[-k:].sum(0);base=robust_ratios(L,U,j0).min()
  for slack in [0,.10,.25]:
   t=max(0,base*(1-slack)-1e-9);A,lb,ub,hi=family_matrix(L,U,k,t);N=A.shape[1];con=LinearConstraint(A,lb,ub);integ=np.r_[np.ones(n),np.zeros(N-n)]
   for j,m in enumerate(met):
    for direction in ['min','max']:
     sign=1 if direction=='min' else -1;c=np.r_[sign*Ynorm[:,j],np.zeros(N-n)]
     # LP (continuous relaxation) is a global bound for family.
     lp=linprog(c,A_ub=A[1:],b_ub=ub[1:],A_eq=A[:1],b_eq=[k],bounds=list(zip(np.zeros(N),hi)),method='highs');assert lp.success
     rr=milp(c,integrality=integ,bounds=Bounds(0,hi),constraints=con,options={'node_limit':50,'time_limit':.20,'mip_rel_gap':1e-5})
     js=j0
     if rr.x is not None:
      a=np.flatnonzero(rr.x[:n]>.5)
      if len(a)==k and robust_ratios(L,U,a).min()>=t-1e-8 and c[a].sum()<c[js].sum()+1e-10:js=a
     wit=float(Ynorm[js,j].sum());bound=float(sign*lp.fun);dual=getattr(rr,'mip_dual_bound',None)
     if dual is not None and np.isfinite(dual):
      nb=float(sign*dual);bound=max(bound,nb) if sign==1 else min(bound,nb)
     bound=min(bound,wit) if sign==1 else max(bound,wit);bound=np.clip(bound,0,1)
     rows.append(dict(frame=frame,budget=frac,slack_relative=slack,threshold=t,k=k,base_score=base,metal=m,direction=direction,outer_bound=bound,witness=wit,conditional_score=robust_ratios(L,U,js).min(),gap=abs(bound-wit),status=rr.status));wits.append(dict(frame=frame,budget=frac,slack_relative=slack,metal=m,direction=direction,selected_ids=';'.join(v.index[js])))
   pd.DataFrame(rows).to_csv(O/'robust_envelopes.csv',index=False);pd.DataFrame(wits).to_csv(O/'robust_envelope_witnesses_private.csv',index=False);print(frame,frac,slack,len(rows),flush=True)
