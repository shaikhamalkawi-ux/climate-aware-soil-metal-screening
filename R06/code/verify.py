"""Independent finite enumeration and audit of released evidence."""
from pathlib import Path
from itertools import combinations,product
import json,hashlib
import numpy as np,pandas as pd
from robust import robust_opt,nominal,robust_ratios
P=Path(__file__).resolve().parents[1];O=P/'results';D=P/'private'
def oracle(v,k):return np.sort(v,axis=0)[-k:].sum(0)
def value(y,j):return y[list(j)].sum(0)/oracle(y,len(j))
def brute():
 rng=np.random.default_rng(6612);pc=0;corners=0;certs=0;domchecks=0
 for n in (5,6,7,8):
  for k in (1,n//2,n-1):
   for uniform in [True,False]:
    p=rng.uniform(.2,5,(n,3));w=rng.uniform(.1,.8,(1 if uniform else n,3));l=p*np.exp(-w);u=p*np.exp(w)
    sets=list(combinations(range(n),k));N=len(sets);C=np.array(list(product([0,1],repeat=n)))
    brutev=np.zeros((N,3));brutev[:]=np.inf
    for a in range(3):
     Y=np.where(C,u[:,a],l[:,a]);Ds=np.sort(Y,axis=1)[:,-k:].sum(1)
     for r,j in enumerate(sets):
      brutev[r,a]=min(Y[:,list(j)].sum(1)/Ds)
      corner=u[:,a].copy();corner[list(j)]=l[list(j),a]
      calc=l[list(j),a].sum()/sum(sorted(corner)[-k:])
      assert abs(calc-brutev[r,a])<1e-12;pc+=1;corners+=len(C)
    opt=float(brutev.min(1).max())
    j,lb,ub,st,_,_,_=robust_opt(p,l,u,k,tol=.00001,max_iter=25,limit=2)
    assert lb<=opt+1e-8 and ub>=opt-1e-8 and abs(robust_ratios(l,u,j).min()-lb)<1e-10
    assert ub-lb<=.000011 or st in ['timeout_no_witness','numerical_stall'];certs+=1
    # Independent exhaustive paired numerator check for arbitrary portfolios, each target.
    a,b=sets[0],sets[-1]
    for m in range(3):
     Y=np.where(C,u[:,m],l[:,m]);ext=Y[:,list(a)].sum(1)-Y[:,list(b)].sum(1)
     assert abs(ext.min()-(l[list(set(a)-set(b)),m].sum()-u[list(set(b)-set(a)),m].sum()))<1e-11;domchecks+=1
 return dict(fixed_list_target_checks=pc,corner_ratios= corners,small_optimization_checks=certs,paired_difference_checks=domchecks)
def audit():
 data=pd.read_csv(O/'frozen_lists_private.csv',dtype={'selected_ids':str})
 p=pd.read_csv(O/'policies.csv');met=pd.read_csv(O/'metals.csv')
 fc=pd.read_csv(O/'forecast_private.csv',dtype={'id':str});c=pd.read_csv(O/'certificates.csv');n=0;mn=0;boxchecks=0;gates=[]
 for (f,b),g in data.groupby(['frame','budget']):
  d=pd.read_csv(D/('GEMAS.csv' if f in ['FRA','SPA','GER','ITA'] else f+'.csv'))
  if f in ['FRA','SPA','GER','ITA']:d=d[d.COUNTRY==f].copy();d['id']=d.ID.astype(str)
  else:d['id']=d.id.astype(str)
  d=d.set_index('id');ff=fc[fc.frame==f];mm=list(ff.metal.unique())
  Y=d[mm].to_numpy();pivot=lambda col:ff.pivot(index='id',columns='metal',values=col).reindex(index=d.index,columns=mm).to_numpy()
  pr,L,U=pivot('predicted_score'),pivot('lower'),pivot('upper')
  assert np.isfinite(pr).all() and (L>0).all() and (U>=L).all()
  js={}
  for _,r in g.iterrows():
   ids=r.selected_ids.split(';');assert len(ids)==r.k and len(set(ids))==r.k
   assert hashlib.sha256('\n'.join(ids).encode()).hexdigest()==r.ids_sha
   j=d.index.get_indexer(ids);assert (j>=0).all();js[r.policy]=j
   a=value(Y,j);p0=p[(p.frame==f)&(p.budget==b)&(p.policy==r.policy)].iloc[0]
   assert abs(a.min()-p0.actual_min)<1e-10 and abs(a.mean()-p0.actual_mean)<1e-10
   v=U.copy();v[j]=L[j];rr=L[j].sum(0)/oracle(v,len(j));ll=L[j].sum(0)/oracle(U,len(j))
   assert abs(rr.min()-p0.box_min)<1e-10 and abs(ll.min()-p0.loose_min)<1e-10;boxchecks+=1
   for i,m in enumerate(mm):
    v0=met[(met.frame==f)&(met.budget==b)&(met.policy==r.policy)&(met.metal==m)].iloc[0];assert abs(a[i]-v0.retention)<1e-10;mn+=1
   n+=1
  # Exploratory paired dominance gate (post-design; no test labels used in choosing).
  # Compare to fixed magnetic candidate, exact per-metal lower on numerator difference.
  base=js['magnetic'];ada=[]
  for name in ['nominal','robust']:
   j=js[name];plus=list(set(j)-set(base));minus=list(set(base)-set(j))
   margin=L[plus].sum(0)-U[minus].sum(0);passed=bool((margin>=-1e-12).all()) and bool((margin>1e-12).any())
   robust_val=float((L[j].sum(0)/oracle(np.where(np.isin(np.arange(len(Y)),j)[:,None],L,U),len(j))).min())
   ada.append((name,passed,robust_val,float(np.min(margin/oracle(U,len(j))))))
  choice=max([v for v in ada if v[1]],key=lambda v:v[2])[0] if any(v[1] for v in ada) else 'magnetic'
  for name,pas,rv,margin in ada:
   gates.append(dict(frame=f,budget=b,candidate=name,dominates_all_targets=pas,minimum_scaled_numerator_margin=margin,chosen=choice,actual_chosen=float(value(Y,js[choice]).min()),actual_magnetic=float(value(Y,base).min())))
 pd.DataFrame(gates).to_csv(O/'paired_gate.csv',index=False)
 assert (c.upper+1e-10>=c.lower).all()
 return dict(list_replay=n,metal_replay=mn,box_replay=boxchecks,paired_gate_rows=len(gates),checked_solver_intervals=len(c))
if __name__=='__main__':
 d=brute();print(d,flush=True);
 if "--math-only" in __import__("sys").argv: raise SystemExit(0)
 d.update(audit());(O/'qa.json').write_text(json.dumps(d,indent=2));print(d,flush=True)
