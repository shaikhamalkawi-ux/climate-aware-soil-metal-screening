from pathlib import Path
import numpy as np,pandas as pd,hashlib
from paired import getframe,robust_ratios
W=Path(__file__).resolve().parents[2];O=W/'R07/results'
a=pd.read_csv(O/'robust_envelopes.csv');b=pd.read_csv(O/'robust_envelope_witnesses_private.csv')
keys=['frame','budget','slack_relative','metal','direction'];assert a[keys].equals(b[keys])
a.to_csv(O/'robust_envelopes_milp.csv',index=False);b.to_csv(O/'robust_envelope_witnesses_milp_private.csv',index=False)
f=pd.read_csv(W/'R06/results/forecast_private.csv',dtype={'id':str})
for frame,g in a.groupby('frame'):
 d=getframe(frame);q=f[f.frame==frame];m=q.metal.unique().tolist()
 pivot=lambda var:q.pivot(index='id',columns='metal',values=var).reindex(index=d.index,columns=m).to_numpy()
 L,U=pivot('lower'),pivot('upper');Y=d[m].to_numpy();n=len(d)
 for i,r in g.iterrows():
  rng=np.random.default_rng(int.from_bytes(hashlib.sha256('|'.join(str(r[z]) for z in keys).encode()).digest()[:4],'little'));k=r.k;t=r.threshold;j=m.index(r.metal);sign=1 if r.direction=='min' else -1
  sel=d.index.get_indexer(b.loc[i,'selected_ids'].split(';'));den=np.sort(Y[:,j])[-k:].sum();orig=float(Y[sel,j].sum()/den);truth=Y[:,j]/den
  for sweep in range(12):
   other=np.setdiff1d(np.arange(n),sel)
   ins=rng.choice(other,96,replace=True);pos=rng.integers(0,k,96);outs=sel[pos]
   good=sign*(truth[ins]-truth[outs])<-1e-10
   if not good.any():continue
   ins,outs,pos=ins[good],outs[good],pos[good]
   X=np.broadcast_to(U,(len(ins),n,len(m))).copy();X[:,sel]=L[sel];idx=np.arange(len(ins));X[idx,outs]=U[outs];X[idx,ins]=L[ins]
   v=(L[sel].sum(0)[None,:]+L[ins]-L[outs])/np.partition(X,n-k,axis=1)[:,n-k:,:].sum(1)
   feasible=v.min(1)>=t-1e-9
   if feasible.any():
    ii=np.flatnonzero(feasible);j0=ii[np.argmin(sign*(truth[ins[ii]]-truth[outs[ii]]))];sel[pos[j0]]=ins[j0]
  wit=truth[sel].sum();score=robust_ratios(L,U,sel).min();assert score>=t-1e-8 and sign*(wit-orig)<=1e-8
  a.loc[i,'witness']=wit;a.loc[i,'conditional_score']=score;a.loc[i,'gap']=abs(wit-r.outer_bound);b.loc[i,'selected_ids']=';'.join(d.index[sel])
 a.to_csv(O/'robust_envelopes.csv',index=False);b.to_csv(O/'robust_envelope_witnesses_private.csv',index=False)
 print(frame, 'improved',sum(abs(a.loc[g.index,'witness']-g.witness)>1e-8),flush=True)
