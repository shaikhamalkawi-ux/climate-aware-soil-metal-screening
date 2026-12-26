"""Adaptive second pass: cuts-only selected by matched benchmark, prior brackets retained."""
import sys,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
W=Path(__file__).resolve().parents[2];sys.path.insert(0,str(W/'R09/code'))
from solver_r09 import A,B,F,KEY,O,Pool,val,getframe,fair_run,improve
P=pd.read_csv(O/'robust_brackets_pass1.csv');Q=pd.read_csv(O/'robust_witnesses_pass1_private.csv',dtype={'selected_ids':str});assert P[KEY].equals(Q[KEY])
def solve(task):
 (frame,budget,slack),idxs=task;g=P.loc[idxs];d=getframe(frame);p=F[F.frame==frame];m=p.metal.unique().tolist();n=len(d);k=int(g.k.iloc[0]);t=float(g.threshold.iloc[0])
 pivot=lambda col:p.pivot(index='id',columns='metal',values=col).reindex(index=d.index,columns=m).to_numpy()
 L,U=pivot('lower'),pivot('upper');s=np.partition(U,n-k,axis=0)[-k:].sum(0);L/=s;U/=s;Y=d[m].to_numpy();Ys=Y/np.sort(Y,axis=0)[-k:].sum(0)
 pool=Pool(L,U,k,t)
 for jj in idxs:
  z=d.index.get_indexer(Q.loc[jj,'selected_ids'].split(';'));pool.add(np.r_[z,np.setdiff1d(np.arange(n),z)])
 for j in range(len(m)):pool.add(np.argsort(-L[:,j],kind='stable'))
 out=[];w=[]
 for i,r in g.iterrows():
  st=time.monotonic();sig=1 if r.direction=='min' else -1;c=sig*Ys[:,m.index(r.metal)];j=d.index.get_indexer(Q.loc[i,'selected_ids'].split(';'));bound=sig*r.outer_bound;wit=float(c[j].sum());calls=0;lp=0;nodes=0;attempt=bool(r.gap>1e-5)
  if attempt:
   pool.add(np.argsort(c,kind='stable'))
   for _ in range(6):
    z=pool.lp(c);lp+=1
    if not z.success:break
    bound=max(bound,min(wit,z.fun-2e-8))
    if not pool.add(np.argsort(-z.x,kind='stable'),z.x) or wit-bound<=1e-5:break
   for _ in range(3):
    if wit-bound<=1e-5 or time.monotonic()-st>2.7:break
    zz=pool.mip(c,min(1.1,max(.05,2.7-(time.monotonic()-st))));calls+=1;db=getattr(zz,'mip_dual_bound',None);nodes+=int(getattr(zz,'mip_node_count',0) or 0)
    if db is not None and np.isfinite(db):bound=max(bound,min(wit,float(db)-2e-8))
    if zz.x is None:break
    q=np.flatnonzero(zz.x>.5)
    if len(q)==k and val(L,U,q,k)>=t-1e-8:
     z=float(c[q].sum())
     if z<wit:j=q;wit=z
     if zz.status==0:break
     # feasible witness; additional local search to improve objective (no field decision).
     q,_,_=improve(L,U,k,t,c,j)
     if c[q].sum()<wit:j=q;wit=float(c[q].sum())
     break
    elif not pool.add(np.argsort(-zz.x,kind='stable'),zz.x):break
  assert val(L,U,j,k)>=t-1e-8 and wit<=sig*r.witness+1e-8
  bound=min(bound,wit);gap=wit-bound;assert gap<=r.gap+1e-7
  z=r.to_dict();z.update(pass1_gap=r.gap,pass1_bound=r.outer_bound,pass1_witness=r.witness,outer_bound=sig*bound,witness=sig*wit,gap=gap,conditional_score=val(L,U,j,k),pass2_attempted=attempt,pass2_lp=lp,pass2_mip=calls,pass2_nodes=nodes,pass2_seconds=time.monotonic()-st,pass2_pool=len(pool.A));out.append(z);w.append(dict(**{x:r[x] for x in KEY},selected_ids=';'.join(d.index[j])))
 return out,w
if __name__=='__main__':
 rows=[];wits=[];tasks=list(P.groupby(KEY[:3],sort=False).groups.items())
 with ProcessPoolExecutor(max_workers=6) as e:
  for i,(x,y) in enumerate(e.map(solve,tasks),1):
   rows+=x;wits+=y;pd.DataFrame(rows).to_csv(O/'robust_brackets_pass2.csv',index=False);pd.DataFrame(wits).to_csv(O/'robust_witnesses_pass2_private.csv',index=False);print(i,len(tasks),x[0]['frame'],x[0]['budget'],x[0]['slack_relative'],round(100*np.mean([z['gap'] for z in x]),3),flush=True)
 r=pd.DataFrame(rows);print(r[['prior_gap','pass1_gap','gap']].describe(),flush=True)
