"""Check all retained robust/nominal witnesses from sorted top-k sums, without solver.
Standalone frozen-input checks are supplied separately."""
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
W=Path(__file__).resolve().parents[2];O=W/'R10/results';P=W/'R09/results';F=pd.read_csv(W/'R06/results/forecast_private.csv',dtype={'id':str});D=pd.read_csv(W/'R06/private/GEMAS.csv',dtype={'ID':str});result={};groups=[]
for fam,fn,wfn,sf in [('robust','robust_brackets.csv','robust_witnesses_private.csv','slack_relative'),('nominal','tightened_nominal.csv','tightened_nominal_witnesses_private.csv','slack')]:
 key=['frame','budget',sf,'metal','direction'];old=pd.read_csv(P/fn).set_index(key);a=pd.read_csv((O if fam=='robust' else P)/fn).set_index(key);w=pd.read_csv((O if fam=='robust' else P)/wfn,dtype={'selected_ids':str}).set_index(key)
 assert len(a)==len(w)==len(old)==648 and a.index.is_unique and w.index.is_unique and set(a.index)==set(old.index)==set(w.index)
 a=a.join(old[['gap','outer_bound','witness','threshold','k']],rsuffix='_R09').join(w[['selected_ids']]);max_obj=max_def=0.
 for f,g in a.groupby(level=0):
  p=F[F.frame==f];d=D[D.COUNTRY==f].set_index('ID');met=p.metal.unique().tolist();pivot=lambda c:p.pivot(index='id',columns='metal',values=c).reindex(index=d.index,columns=met).to_numpy();L,U,H=pivot('lower'),pivot('upper'),pivot('predicted_score');Y=d[met].to_numpy(float)
  for idx,r in g.iterrows():
   j=d.index.get_indexer(r.selected_ids.split(';'));k=int(r.k);assert len(j)==len(set(j))==k and min(j)>=0 and k==r.k_R09 and abs(r.threshold-r.threshold_R09)<1e-12
   sig=1 if idx[-1]=='min' else -1;v=Y[j].sum(0)/np.sort(Y,axis=0)[-k:].sum(0);obj=float(v[met.index(idx[-2])]);max_obj=max(max_obj,abs(obj-r.witness));assert abs(obj-r.witness)<1e-8
   if fam=='robust':
    z=U.copy();z[j]=L[j];score=float((L[j].sum(0)/np.sort(z,axis=0)[-k:].sum(0)).min())
   else:score=float((H[j].sum(0)/np.sort(H,axis=0)[-k:].sum(0)).min())
   max_def=max(max_def,max(0,r.threshold-score));assert score>=r.threshold-1e-8
   assert sig*r.outer_bound>=sig*r.outer_bound_R09-1e-7 and sig*r.witness<=sig*r.witness_R09+1e-7 and r.gap<=r.gap_R09+1e-7 and abs(r.gap-sig*(r.witness-r.outer_bound))<1e-8
 result[fam]=dict(jobs=len(a),attempted=int((a.gap_R09>1e-5).sum()),closed_before=int((a.gap_R09<=1e-5).sum()),closed_after=int((a.gap<=1e-5).sum()),mean_before_pp=float(100*a.gap_R09.mean()),mean_after_pp=float(100*a.gap.mean()),median_before_pp=float(100*a.gap_R09.median()),median_after_pp=float(100*a.gap.median()),max_before_pp=float(100*a.gap_R09.max()),max_after_pp=float(100*a.gap.max()),improved=int((a.gap<a.gap_R09-1e-7).sum()),max_witness_recompute_error=max_obj,max_threshold_deficiency=max_def)
 if fam=='robust':
  for (f,b,s),g in a.groupby(level=[0,1,2]):
   groups.append(dict(frame=f,budget=b,slack_relative=s,n=len(g),closed_before=int((g.gap_R09<=1e-5).sum()),closed_after=int((g.gap<=1e-5).sum()),mean_before_pp=100*g.gap_R09.mean(),mean_after_pp=100*g.gap.mean(),max_pp=100*g.gap.max()))
print(json.dumps(result,indent=2));(O/'verified_gaps.json').write_text(json.dumps(result,indent=2));pd.DataFrame(groups).to_csv(O/'group_brackets.csv',index=False)
