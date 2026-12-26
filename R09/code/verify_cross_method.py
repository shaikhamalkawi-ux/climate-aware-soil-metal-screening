"""Independent laboratory-method cross-check, holding all assay lists fixed."""
from pathlib import Path
import sys,itertools,json
import pandas as pd,numpy as np,re
W=Path(__file__).resolve().parents[2];O=W/'R09/results';sys.path.insert(0,str(W/'R09/code'))
# ingestion supplies original line identifiers and normalizer (reproducible).
import ingest_hatch as h
A={}
for n,v in h.lines.items():
 if 6840<=n<7056:
  z=h.item(v)
  if len(z)==11:
   k=h.norm(z[0])
   if re.fullmatch(r'0[56]U\d+[AB]?/\d+-\d+',k):
    try:A[k]=(h.number(z[3])*10000,h.number(z[9]),n)
    except ValueError:pass
a=pd.read_csv(W/'R09/private/HatchPointSurface.csv').set_index('id');r=[]
for k,v in a.iterrows():
 if k in A:r.append(dict(id=k,Fe_MS=v.FE,Fe_AES=A[k][0],Mn_MS=v.MN,Mn_AES=A[k][1],line=A[k][2]))
r=pd.DataFrame(r);assert len(r)==len(a)
r['Fe_relative_error']=abs(r.Fe_MS-r.Fe_AES)/r.Fe_AES;r['Mn_relative_error']=abs(r.Mn_MS-r.Mn_AES)/r.Mn_AES;r.to_csv(O/'hatch_cross_method.csv',index=False)
b=a.copy();b['FE']=r.set_index('id').Fe_AES;b['MN']=r.set_index('id').Mn_AES
cols=['CO','CR','CU','FE','MN','NI','PB','ZN'];li=pd.read_csv(O/'new_transfer/frozen_lists_private.csv',dtype={'selected_ids':str});rows=[]
for frac,g in li.groupby('budget'):
 k=int(g.k.iloc[0]);enum=np.array(list(itertools.combinations(range(len(a)),k)),dtype=np.int16)
 for r0 in g[g.policy.isin(['magnetic','robust','nom_rank_rf'])].itertuples():
  j=a.index.get_indexer(r0.selected_ids.split(';'));ret=[]
  for d in [a,b]:
   Y=d[cols].to_numpy();den=np.sort(Y,axis=0)[-k:].sum(0);ret.append((float((Y[j].sum(0)/den).min()),float((Y[enum].sum(1)/den).min(1).max())))
  rows.append(dict(frame='HatchPointSurface',budget=frac,policy=r0.policy,k=k,ICP_MS=ret[0][0],mixed_AES_Fe_Mn=ret[1][0],oracle_MS=ret[0][1],oracle_mixed=ret[1][1]))
pd.DataFrame(rows).to_csv(O/'cross_method_retention.csv',index=False);print(pd.DataFrame(rows).to_string(index=False))
