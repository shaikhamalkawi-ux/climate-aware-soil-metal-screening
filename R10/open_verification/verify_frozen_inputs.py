"""Standalone verify, not a retraining pipeline. Only GEMAS measurements, model outputs and USGS numbers."""
from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).resolve().parent;D=pd.read_csv(P/'GEMAS_measured_subset.csv',dtype={'ID':str});F=pd.read_csv(P/'frozen_model_outputs.csv',dtype={'id':str});N=0
for fam in ('robust','nominal'):
 s='slack_relative' if fam=='robust' else 'slack';keys=['frame','budget',s,'metal','direction'];A=pd.read_csv(P/(fam+'_brackets.csv')).merge(pd.read_csv(P/(fam+'_witnesses.csv'),dtype={'selected_ids':str}),on=keys,validate='one_to_one');assert len(A)==648
 for f,g in A.groupby('frame'):
  d=D[D.COUNTRY==f].set_index('ID');p=F[F.frame==f];m=p.metal.unique().tolist();Y=d[m].to_numpy();pivot=lambda c:p.pivot(index='id',columns='metal',values=c).reindex(index=d.index,columns=m).to_numpy();L,U,H=pivot('lower'),pivot('upper'),pivot('predicted_score')
  for r in g.itertuples():
   j=d.index.get_indexer(r.selected_ids.split(';'));k=r.k;assert min(j)>=0 and len(set(j))==k and len(j)==k
   assert abs(Y[j,m.index(r.metal)].sum()/np.sort(Y[:,m.index(r.metal)])[-k:].sum()-r.witness)<1e-8
   if fam=='robust':
    z=U.copy();z[j]=L[j];score=(L[j].sum(0)/np.sort(z,axis=0)[-k:].sum(0)).min()
   else:score=(H[j].sum(0)/np.sort(H,axis=0)[-k:].sum(0)).min()
   assert score>=r.threshold-1e-8;N+=1
A=pd.read_csv(P/'USGS_eligibility.csv');assert len(A)==39 and A.pdf_eligible.sum()==20 and A.status_match.all();assert len(pd.read_csv(P/'HatchPointSurface.csv'))==20
print(f'PASS: {N} exact-ID numerical witness checks; 39 USGS eligibility records and 20 accepted panels. Solver dual bounds and original training not independently reconstructed by this script.')
