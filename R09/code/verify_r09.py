"""Independent verification of all numerical witnesses and retained bounds.
Lexicographic key alignment, sorted top-k sums (not partition solver routines)."""
from pathlib import Path
import pandas as pd,numpy as np,json
W=Path(__file__).resolve().parents[2];O=W/'R09/results';P=W/'R08/results';F=pd.read_csv(W/'R06/results/forecast_private.csv',dtype={'id':str});D=pd.read_csv(W/'R06/private/GEMAS.csv',dtype={'ID':str});out={}
for fam,fn,wfn,sf in [('robust','robust_brackets.csv','robust_witnesses_private.csv','slack_relative'),('nominal','tightened_nominal.csv','tightened_nominal_witnesses_private.csv','slack')]:
 key=['frame','budget',sf,'metal','direction'];old=pd.read_csv(P/('tightened_'+fam+'.csv')).set_index(key);a=pd.read_csv(O/fn).set_index(key);w=pd.read_csv(O/wfn,dtype={'selected_ids':str}).set_index(key)
 assert len(a)==len(w)==len(old)==648 and a.index.is_unique and w.index.is_unique and set(a.index)==set(old.index)==set(w.index)
 a=a.join(old[['gap','outer_bound','witness','threshold','k']],rsuffix='_R08').join(w[['selected_ids']]);max_obj=0.;max_def=0.
 for f,g in a.groupby(level=0):
  p=F[F.frame==f];d=D[D.COUNTRY==f].set_index('ID');met=p.metal.unique().tolist();pivot=lambda c:p.pivot(index='id',columns='metal',values=c).reindex(index=d.index,columns=met).to_numpy();L,U,H=pivot('lower'),pivot('upper'),pivot('predicted_score');Y=d[met].to_numpy(float)
  for idx,r in g.iterrows():
   j=d.index.get_indexer(r.selected_ids.split(';'));k=int(r.k);assert len(j)==len(set(j))==k and min(j)>=0 and k==r.k_R08 and abs(r.threshold-r.threshold_R08)<1e-12
   sig=1 if idx[-1]=='min' else -1;v=Y[j].sum(0)/np.sort(Y,axis=0)[-k:].sum(0);obj=float(v[met.index(idx[-2])]);max_obj=max(max_obj,abs(obj-r.witness));assert abs(obj-r.witness)<1e-8
   if fam=='robust':
    z=U.copy();z[j]=L[j];score=float((L[j].sum(0)/np.sort(z,axis=0)[-k:].sum(0)).min())
   else:score=float((H[j].sum(0)/np.sort(H,axis=0)[-k:].sum(0)).min())
   max_def=max(max_def,max(0,r.threshold-score));assert score>=r.threshold-1e-8
   assert sig*r.outer_bound>=sig*r.outer_bound_R08-1e-7 and sig*r.witness<=sig*r.witness_R08+1e-7 and r.gap<=r.gap_R08+1e-7 and abs(r.gap-sig*(r.witness-r.outer_bound))<1e-8
 out[fam]=dict(jobs=len(a),attempted=int((a.gap_R08>1e-5).sum()),closed_before=int((a.gap_R08<=1e-5).sum()),closed_after=int((a.gap<=1e-5).sum()),mean_before_pp=float(100*a.gap_R08.mean()),mean_after_pp=float(100*a.gap.mean()),median_before_pp=float(100*a.gap_R08.median()),median_after_pp=float(100*a.gap.median()),max_before_pp=float(100*a.gap_R08.max()),max_after_pp=float(100*a.gap.max()),improved=int((a.gap<a.gap_R08-1e-7).sum()),max_witness_recompute_error=max_obj,max_threshold_deficiency=max_def)
b=pd.read_csv(O/'solver_benchmark.csv');assert len(b)==216;bench={}
for method,g in b.groupby('method'):
 bench[method]=dict(jobs=len(g),mean_gap_pp=float(100*g.gap.mean()),median_gap_pp=float(100*g.gap.median()),mean_seconds=float(g.seconds.mean()),max_seconds=float(g.seconds.max()),overrun_count=int((g.seconds>.85).sum()),closed=int((g.gap<=1e-5).sum()),nodes=int(g.nodes.sum()))
out['benchmark']=bench
x=pd.read_csv(O/'rank_audit.csv');x=x[~x.overlap];assert len(x)==114
out['rank']=dict(nonoverlap_conditions=len(x),dominance=int(x.common_boundary_dominance.sum()),nominal_same=int(x.nominal_same_set.sum()),robust_same=int(x.robust_same_set.sum()),distinct_frames=int(x.frame.nunique()))
a=pd.read_csv(O/'pilot_calibration.csv');s=pd.read_csv(O/'pilot_scores.csv');p=pd.read_csv(O/'pilot_width_diagnostic.csv');assert len(a)==252 and len(s)==126 and len(p)==630
assert (a.direct_lower.fillna(-1)<=a.witness.fillna(1)+1e-7).all() and not a.direct_gate.any()
out['pilot']=dict(conditions=len(s),source_budget_conditions=int(s[['frame','budget']].drop_duplicates().shape[0]),sources=int(s.frame.nunique()),calibration_rows=len(a),finite=int(a.q.notna().sum()),covered=int(a.covered.sum()),old_switches=int(a.old_gate.sum()),direct_switches=int(a.direct_gate.sum()),diagnostic_rows=len(p),min_log_width=float(a.q.min()),max_log_width=float(a.q.max()),same_lists=int(a.same.sum()),positive_hindsight_rows=int((a.actual>1e-8).sum()),negative_hindsight_rows=int((a.actual< -1e-8).sum()))
out['new_data']=json.loads((O/'hatch_qa.json').read_text());out['theory']=json.loads((O/'theorem_qa.json').read_text());print(json.dumps(out,indent=2));(O/'r09_metrics.json').write_text(json.dumps(out,indent=2))
