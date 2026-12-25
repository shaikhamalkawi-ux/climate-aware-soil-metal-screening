from pathlib import Path
import sys,json,hashlib
import numpy as np,pandas as pd
W=Path(__file__).resolve().parents[2];O=W/'R07/results'
from paired import getframe,robust_ratios
import verify as prior
prior.O=O/'new_transfer';prior.D=W/'R07/private'
qa=prior.audit()
for name,slack,score,wfile in [('nearopt','slack','predicted_min','nearopt_witnesses_private.csv'),('robust','slack_relative','conditional_score','robust_envelope_witnesses_private.csv')]:
 f='nearopt_envelopes.csv' if name=='nearopt' else 'robust_envelopes.csv';a=pd.read_csv(O/f);b=pd.read_csv(O/wfile)
 keys=['frame','budget',slack,'metal','direction'];q=a.merge(b,on=keys,validate='one_to_one');assert len(q)==648
 fc=pd.read_csv(W/'R06/results/forecast_private.csv',dtype={'id':str})
 for frame,g in q.groupby('frame'):
  d=getframe(frame);p=fc[fc.frame==frame];m=p.metal.unique().tolist()
  pivot=lambda col:p.pivot(index='id',columns='metal',values=col).reindex(index=d.index,columns=m).to_numpy()
  Y=d[m].to_numpy();P=pivot('predicted_score');L=pivot('lower');U=pivot('upper')
  for r in g.itertuples():
   j=d.index.get_indexer(r.selected_ids.split(';'));assert len(j)==r.k and len(set(j))==r.k and min(j)>=0
   v=float(Y[j,m.index(r.metal)].sum()/np.sort(Y[:,m.index(r.metal)])[-r.k:].sum())
   s=float((P[j].sum(0)/np.sort(P,axis=0)[-r.k:].sum(0)).min()) if name=='nearopt' else float(robust_ratios(L,U,j).min())
   assert abs(v-r.witness)<1e-8 and abs(s-getattr(r,score))<1e-8 and s>=r.threshold-1e-8
   assert (r.outer_bound<=v+1e-8 if r.direction=='min' else r.outer_bound>=v-1e-8)
 qa[name+'_witness_replay']=len(q)
qa.update(json.loads((O/'paired_qa.json').read_text()))
(O/'verification.json').write_text(json.dumps(qa,indent=2));print(qa)
ca=pd.read_csv(O/'campaign_calibration.csv');cl=pd.read_csv(O/'campaign_lists_private.csv');sc=pd.read_csv(O/'campaign_scores.csv');q=ca.merge(cl,on=['frame','budget','alpha'],validate='one_to_one')
F=pd.concat([pd.read_csv(W/'R06/results/forecast_private.csv'),pd.read_csv(O/'new_transfer/forecast_private.csv')])
for r in q.itertuples():
 d=getframe(r.frame);met=F[F.frame==r.frame].metal.unique().tolist();Y=d[met].to_numpy();den=np.sort(Y,axis=0)[-r.k:].sum(0)
 val=lambda ids:float((Y[d.index.get_indexer(ids)].sum(0)/den).min())
 ids=[getattr(r,z).split(';') for z in ['pilot_ids','selected_ids','baseline_ids','candidate_ids']]
 assert len(ids[0])==r.pilot and all(len(x)==r.k and len(set(x))==r.k and set(ids[0]).issubset(x) for x in ids[1:])
 assert abs(val(ids[1])-r.actual_selected)<1e-8 and abs(val(ids[2])-r.actual_baseline)<1e-8
 names=r.calibration_frames.split(';');assert len(names)==r.n_calibration and r.frame not in names
 scores=sc[(sc.frame.isin(names))&(sc.budget==r.budget)]
 assert len(scores)==r.n_calibration and (scores.role=='R06_EXTERNAL').all()
 order=int(np.ceil((r.n_calibration+1)*(1-r.alpha)-1e-12));assert r.finite_width==(order<=len(scores))
 if r.finite_width:assert abs(float(np.sort(scores.score)[order-1])-r.width_log)<1e-8
 assert ids[1]==(ids[3] if r.gate else ids[2])
qa['campaign_decision_replay']=len(q);qa['campaign_calibration_quantile_replay']=len(q)
(O/'verification.json').write_text(json.dumps(qa,indent=2));print(qa)
