"""Serial sensitivity to contention; one fixed first target/direction at middle slack
per country-budget group. Same 0.8s requested budget, common witness, rotated method order."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
W=Path(__file__).resolve().parents[2];sys.path.insert(0,str(W/'R09/code'))
from solver_r09 import A,B,F,KEY,O,getframe,fair_run
rows=[]
for (f,b,s),g in A[A.slack_relative==.1].groupby(KEY[:3],sort=False):
 r=g.iloc[0];d=getframe(f);p=F[F.frame==f];m=p.metal.unique().tolist();n=len(d);k=int(r.k);t=r.threshold
 pivot=lambda c:p.pivot(index='id',columns='metal',values=c).reindex(index=d.index,columns=m).to_numpy()
 L,U=pivot('lower'),pivot('upper');scale=np.sort(U,axis=0)[-k:].sum(0);L/=scale;U/=scale;Y=d[m].to_numpy();c=(1 if r.direction=='min' else -1)*Y[:,m.index(r.metal)]/np.sort(Y,axis=0)[-k:,m.index(r.metal)].sum()
 j=d.index.get_indexer(B.loc[r.name,'selected_ids'].split(';'));orders=[np.r_[j,np.setdiff1d(np.arange(n),j)]]+[np.argsort(-L[:,a],kind='stable') for a in range(len(m))]
 methods=['compact','cuts','hybrid'];q=(len(rows)//3)%3
 for method in methods[q:]+methods[:q]:
  res,_=fair_run(L,U,k,t,c,j.copy(),method,orders,.8);rows.append(dict(**{z:r[z] for z in KEY},method=method,**res))
 pd.DataFrame(rows).to_csv(O/'solver_benchmark_serial.csv',index=False);print(f,b,flush=True)
print(pd.DataFrame(rows).groupby('method')[['gap','seconds']].mean(),flush=True)
