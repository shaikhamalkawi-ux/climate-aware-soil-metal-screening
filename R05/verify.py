"""Independent replay; no input from analysis module; chemistry used after policy freeze."""
from pathlib import Path
from fractions import Fraction
import math,json
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
P=Path(__file__).resolve().parent;D=P/'data';O=P/'results'
M=['CD','CO','CR','CU','FE','MN','NI','PB','ZN']
S=pd.read_csv(D/'sites.csv').set_index('ID');F=pd.read_csv(O/'predictions.csv');POLS=pd.read_csv(O/'policies.csv');R=pd.read_csv(O/'retention.csv');E=pd.read_csv(O/'envelopes.csv');C=pd.read_csv(O/'certificates.csv');L=pd.read_csv(O/'split_ledger.csv')
def ids(x):return list(map(int,str(x).split(',')))
def oracle(mat,k):return np.partition(mat,mat.shape[0]-k,axis=0)[-k:].sum(0)
fixed=env=0;trans=[];quant=[];min_buffer=1e20;min_outer=1e20
for c in ['FRA','SPA','GER','ITA']:
 a=F[(F.country==c)&(F.model=='joint')]
 W=a.pivot(index='ID',columns='metal',values='integer_score').loc[:,M].sort_index()
 pred=a.pivot(index='ID',columns='metal',values='predicted').loc[W.index,M]
 Y=S.loc[W.index,M].to_numpy(float);WW=W.to_numpy(np.int64);assert np.array_equal(WW,np.maximum(1,np.rint(pred/pred.max()*10000)).to_numpy(np.int64))
 ii=list(W.index)
 for z in L[L.country==c].itertuples():
  tr,va=ids(z.fold_train_ids),ids(z.fold_validation_ids)
  assert not (set(tr)&set(va)) and set(S.loc[tr,'COUNTRY']) <= set(['PTG','FRA','SPA','ITA','GER'])-{c}
  assert set(S.loc[tr,'block']).isdisjoint(S.loc[va,'block'])
  b=cdist(S.loc[tr,['XLAEA','YLAEA']],S.loc[va,['XLAEA','YLAEA']]).min()
  bo=cdist(S.loc[tr,['XLAEA','YLAEA']],S.loc[ii,['XLAEA','YLAEA']]).min()
  assert b>=100000-1e-6 and bo>=100000-1e-6;min_buffer=min(min_buffer,b);min_outer=min(min_outer,bo)
 for (f,k),p in POLS[POLS.country==c].groupby(['fraction','k']):
  d=oracle(WW,k);o=oracle(Y,k);assert (d>0).all() and (o>0).all()
  cer=C[(C.country==c)&(C.k==k)&(C.model=='joint')].iloc[0];q=Fraction(int(cer.q_num),int(cer.q_den))
  for z in p.itertuples():
   j=[ii.index(x) for x in ids(z.selected_ids)]
   assert len(j)==len(set(j))==k
   a=WW[j].sum(0)/d;b=Y[j].sum(0)/o
   assert abs(a.min()-z.predicted_min)<1e-12 and abs(b.min()-z.actual_min)<1e-12
   rr=R[(R.country==c)&(R.k==k)&(R.rule==z.rule)].set_index('metal').loc[M]
   assert np.allclose(a,rr.predicted_retention,rtol=0,atol=1e-12) and np.allclose(b,rr.actual_retention,rtol=0,atol=1e-12)
   if z.rule=='joint':assert min(Fraction(int(x),int(y)) for x,y in zip(WW[j].sum(0),d))==q
   fixed+=len(M)
  for z in E[(E.country==c)&(E.k==k)].itertuples():
   t=max(Fraction(0),q-Fraction(str(z.slack)));lb=np.array([-((-t.numerator*int(v))//t.denominator) for v in d]);m=M.index(z.metal)
   for key in ['min','max']:
    jj=[ii.index(x) for x in ids(getattr(z,key+'_ids'))];assert len(set(jj))==len(jj)==k
    assert (WW[jj].sum(0)>=lb).all()
    assert abs(Y[jj,m].sum()/o[m]-getattr(z,key+'_witness'))<1e-10
    env+=1
   if z.sharp_numerical:assert z.min_status==0 and z.max_status==0 and z.q_certified
  # Sharp signed discrepancy envelope for all k-subsets: sort per-site differences.
  dis=Y/o-WW/d
  lo=np.sort(dis,axis=0)[:k].sum(0);hi=np.sort(dis,axis=0)[-k:].sum(0)
  a=p[p.rule=='joint'].iloc[0]
  for m,l,h in zip(M,lo,hi):
   trans.append({'country':c,'fraction':f,'k':k,'metal':m,'delta_lower':l,'delta_upper':h,'bound_joint_actual':max(0,float(q)+l)})
  bound=max(0,float(q)+min(lo));assert a.actual_min>=bound-1e-10
  raw=pred.to_numpy();raw=raw/raw.max(0)*10000;dr=oracle(raw,k)
  j=[ii.index(x) for x in ids(a.selected_ids)]; exactmin=float(np.min(raw[j].sum(0)/dr))
  quant.append({'country':c,'k':k,'predicted_integer_min':float(q),'predicted_unquantized_min':exactmin,'absolute_difference':abs(exactmin-float(q)),'posthoc_uniform_lower_bound':bound})
pd.DataFrame(trans).to_csv(O/'transfer_discrepancy.csv',index=False);pd.DataFrame(quant).to_csv(O/'quantization_audit.csv',index=False)
qa={'status':'PASS','fixed_rule_target_cells_replayed':fixed,'envelope_witnesses_replayed':env,'spatial_fold_checks':len(L),'min_fold_distance_km':min_buffer/1000,'min_outer_distance_km':min_outer/1000,'discrepancy_bounds_replayed':len(trans),'max_quantization_abs_error':max(x['absolute_difference'] for x in quant)}
(O/'independent_replay.json').write_text(json.dumps(qa,indent=2));print(qa)
