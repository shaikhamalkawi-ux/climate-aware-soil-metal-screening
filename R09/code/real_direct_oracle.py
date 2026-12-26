"""Measured-data only forensic stress diagnostic; not a forecast-time decision rule.
All real new campaign list comparisons are fixed before this test; no cherry-picking."""
from pathlib import Path
import sys,itertools,json
import numpy as np,pandas as pd
W=Path(__file__).resolve().parents[2];O=W/'R09/results';sys.path[:0]=[str(W/'R09/code'),str(W/'R08/code')]
from theory_pilot import D,R,corner,cheap
from worst_target import sharp
d=pd.read_csv(W/'R09/private/HatchPointSurface.csv',dtype={'id':str}).set_index('id');m=[c for c in d.columns if c not in ['group','mag']];Y=d[m].to_numpy(float);n=len(d)
li=pd.read_csv(O/'new_transfer/frozen_lists_private.csv',dtype={'selected_ids':str});rows=[];oracle=[]
for frac,g in li.groupby('budget'):
 q={r.policy:d.index.get_indexer(r.selected_ids.split(';')) for r in g.itertuples()};b=q['magnetic'];k=len(b)
 # exact finite enumeration independent of MILP and concentration-sum oracle.
 enum=np.array(list(itertools.combinations(range(n),k)),dtype=np.int16);v=Y[enum].sum(1)/D(Y,k);idx=int(v.min(1).argmax());best=float(v[idx].min());ref=float(R(Y,b).min())
 oracle.append(dict(frame='HatchPointSurface',budget=frac,k=k,subsets=len(enum),magnetic=ref,oracle=best,headroom=best-ref))
 for pol in ['nom_rank_rf','nom_rank_ridge','robust']:
  a=q[pol];actual=float(R(Y,a).min()-R(Y,b).min())
  for uncertainty in [.01,.05,.10,.20]:
   L=Y*(1-uncertainty);U=Y*(1+uncertainty)
   if set(a)==set(b):lb=ub=pl=dl=0.;st=[0]*len(m)
   else:
    pl,dl,_,_=cheap(L,U,a,b,True);lb,ub,_,st=sharp(L,U,a,b,2.0);assert lb>=dl-1e-6 and lb<=ub+1e-6
   rows.append(dict(frame='HatchPointSurface',budget=frac,k=k,policy=pol,relative_box=uncertainty,actual=actual,paired_lower=pl,analytic_direct_lower=dl,sharp_lower=lb,sharp_upper=ub,gap=ub-lb,solver_statuses=';'.join(map(str,st)),scope='post-assay measurement-box sensitivity only'))
pd.DataFrame(rows).to_csv(O/'real_direct_sensitivity.csv',index=False);pd.DataFrame(oracle).to_csv(O/'hatch_oracle.csv',index=False);print(pd.DataFrame(oracle).to_string(index=False));print(pd.DataFrame(rows).query("policy=='nom_rank_rf' and budget==0.1").to_string(index=False))
