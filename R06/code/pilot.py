from pathlib import Path
import math,json,hashlib,os
import numpy as np,pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.stats import rankdata
from sklearn.linear_model import Ridge
from robust import top,denom,ratios,robust_ratios,loose
P=Path(__file__).resolve().parents[1];O=P/'results';D=P/'private'
def optimize(weights,oracle,k,pilot):
 n,m=weights.shape; w=weights/oracle
 ub=np.ones(n+1);lb=np.zeros(n+1);lb[pilot]=1;ub[-1]=1.
 A=np.vstack([np.r_[np.ones(n),0],np.c_[w.T,-np.ones(m)]])
 r=milp(np.r_[np.zeros(n),-1.],integrality=np.r_[np.ones(n),0],bounds=Bounds(lb,ub),constraints=LinearConstraint(A,np.r_[k,np.zeros(m)],np.r_[k,np.full(m,np.inf)]),options={'node_limit':100,'mip_rel_gap':1e-5})
 j0=np.r_[pilot, [i for i in top(w.mean(1),n) if i not in set(pilot)][:k-len(pilot)]]
 j=np.flatnonzero(r.x[:n]>.5) if r.x is not None else j0
 if len(j)!=k or not set(pilot).issubset(j):j=j0
 return j,int(r.status)
def policies(mag,prior,width,k,pilot,pilotY):
 n=len(mag);r=(rankdata(mag)-.5)/n;X=np.c_[2*r-1,(2*r-1)**2];y=np.log(pilotY)
 pred=np.exp(np.log(prior)+Ridge(alpha=1).fit(X[pilot],y-np.log(prior[pilot])).predict(X));pred[pilot]=pilotY
 local=np.exp(Ridge(alpha=1).fit(X[pilot],y).predict(X));local[pilot]=pilotY
 L=pred*np.exp(-width);U=pred*np.exp(width);L[pilot]=U[pilot]=pilotY
 pm=np.r_[pilot,[i for i in top(mag,n) if i not in set(pilot)][:k-len(pilot)]]
 a,sa=optimize(pred,denom(pred,k),k,pilot);b,sb=optimize(L,denom(U,k),k,pilot);c,sc=optimize(local,denom(local,k),k,pilot)
 return {'pilot_magnetic':(pm,0),'pilot_nominal':(a,sa),'pilot_lower':(b,sb),'pilot_local_only':(c,sc)},pred,L,U
if __name__=='__main__':
 fc=pd.read_csv(O/'forecast_private.csv',dtype={'id':str});p=pd.read_csv(O/'policies.csv');rows=[];lists=[];checks=0;list_matches=0
 for f,g in fc.groupby('frame'):
  if os.environ.get('ONLY_FRAME') and f!=os.environ['ONLY_FRAME']:continue
  d=pd.read_csv(D/('GEMAS.csv' if f in ['FRA','SPA','GER','ITA'] else f+'.csv'),dtype={'id':str})
  if f in ['FRA','SPA','GER','ITA']:d=d[d.COUNTRY==f].copy();d['id']=d.ID.astype(str)
  d=d.set_index('id');ms=d.mag.to_numpy();m=list(g.metal.unique());n=len(d)
  pivot=lambda col:g.pivot(index='id',columns='metal',values=col).reindex(index=d.index,columns=m).to_numpy()
  prior=pivot('predicted_score');width=np.log(pivot('upper')/prior)[0]
  for frac in [.1,.25,.4]:
   k=max(1,min(n-1,int(np.floor(n*frac+.5))))
   if k<6:continue
   h=min(k-1,max(4,math.ceil(k/3)));order=top(ms,n);pil=order[np.rint(np.linspace(0,n-1,h)).astype(int)];assert len(set(pil))==h
   # The only chemical observations disclosed to the selector.
   pilotY=d.iloc[pil][m].to_numpy(float)
   ps,pred,L,U=policies(ms,prior,width,k,pil,pilotY)
   # independent outcome perturbation test: modify everything not disclosed, with identical pilot.
   Y=d[m].to_numpy(float);pert=Y.copy();pert[np.setdiff1d(np.arange(n),pil)]*=17
   ps2,p2,L2,U2=policies(ms,prior,width,k,pil,pert[pil]);assert np.array_equal(pred,p2) and np.array_equal(L,L2) and np.array_equal(U,U2);checks+=1;list_matches+=int(all(np.array_equal(np.sort(ps[a][0]),np.sort(ps2[a][0])) for a in ps))
   for name,(j,st) in ps.items():
    assert len(j)==k and len(set(j))==k and set(pil).issubset(j)
    lists.append(dict(frame=f,budget=frac,policy=name,k=k,pilot_count=h,pilot_ids=';'.join(d.index[pil]),selected_ids=';'.join(d.index[j])))
    v=ratios(Y,j);ref=p[(p.frame==f)&(p.budget==frac)&(p.policy=='magnetic')].actual_min.iloc[0];nom=p[(p.frame==f)&(p.budget==frac)&(p.policy=='nominal')].actual_min.iloc[0]
    cov=((Y>=L)&(Y<=U));rows.append(dict(frame=f,budget=frac,n=n,k=k,pilot_count=h,policy=name,actual_min=float(v.min()),actual_mean=float(v.mean()),delta_vs_mag=float(v.min()-ref),delta_vs_stage1_nominal=float(v.min()-nom),conditional_box=float(robust_ratios(L,U,j).min()),loose=float(loose(L,U,j).min()),cell_coverage=float(cov.mean()),whole_box=bool(cov.all()),solver_status=st))
  print('pilot',f,flush=True)
 out=Path(os.environ.get('PILOT_RESULTS_DIR',O));out.mkdir(parents=True,exist_ok=True)
 pd.DataFrame(rows).to_csv(out/'pilot_results.csv',index=False);pd.DataFrame(lists).to_csv(out/'pilot_lists_private.csv',index=False)
 (out/'pilot_qa.json').write_text(json.dumps(dict(chemistry_perturbation_checks=checks,identical_solver_list_replays=list_matches,policy_lists=len(lists)),indent=2))
