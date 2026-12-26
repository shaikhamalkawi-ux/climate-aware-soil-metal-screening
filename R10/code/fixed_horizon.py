"""Common elapsed 1.00 s deadline, single serial worker and identical initial witness.
Process creation and solver setup charged; accepted checkpoints received before deadline.
No advanced inherited dual bounds. If timeout retain the common trivial certificate."""
from pathlib import Path
import sys,time,multiprocessing as mp
import numpy as np,pandas as pd
W=Path(__file__).resolve().parents[2];sys.path.insert(0,str(W/'R09/code'))
from solver_r09 import A,B,F,KEY,getframe,fair_run
OUT=W/'R10/results';H=1.0
def work(conn,L,U,k,t,c,j,method,orders):
    try:
        res,sel=fair_run(L,U,k,t,c,j.copy(),method,orders,.78)
        conn.send((res,sel))
    except Exception as e: conn.send((str(e),None))
    finally: conn.close()
if __name__=='__main__':
 ctx=mp.get_context('fork');rows=[]
 for (f,b,s),g in A[A.slack_relative==.1].groupby(KEY[:3],sort=False):
  d=getframe(f);p=F[F.frame==f];m=p.metal.unique().tolist();n=len(d);k=int(g.k.iloc[0]);t=float(g.threshold.iloc[0]);pivot=lambda c:p.pivot(index='id',columns='metal',values=c).reindex(index=d.index,columns=m).to_numpy()
  L,U=pivot('lower'),pivot('upper');scale=np.sort(U,axis=0)[-k:].sum(0);L/=scale;U/=scale;Y=d[m].to_numpy();ys=Y/np.sort(Y,axis=0)[-k:].sum(0)
  for idx in [g.index[0],g.index[-1]]:
   r=g.loc[idx];c=(1 if r.direction=='min' else -1)*ys[:,m.index(r.metal)];j=d.index.get_indexer(B.loc[idx,'selected_ids'].split(';'));orders=[np.r_[j,np.setdiff1d(np.arange(n),j)]]+[np.argsort(-L[:,a],kind='stable') for a in range(len(m))]
   methods=['compact','cuts','hybrid'];q=(len(rows)//3)%3
   for method in methods[q:]+methods[:q]:
    initial=dict(bound=float(np.sort(c)[:k].sum()),witness=float(c[j].sum()));initial['gap']=initial['witness']-initial['bound'];recv,send=ctx.Pipe(False);proc=ctx.Process(target=work,args=(send,L,U,k,t,c,j,method,orders));start=time.monotonic();proc.start();send.close();msg=None;receipt=None
    if recv.poll(max(0,H-(time.monotonic()-start))):
     try:msg,sel=recv.recv();receipt=time.monotonic()-start
     except EOFError:pass
    accepted=isinstance(msg,dict) and receipt<=H
    if accepted:
     z=U.copy();z[sel]=L[sel];score=(L[sel].sum(0)/np.sort(z,axis=0)[-k:].sum(0)).min()
     assert len(set(sel))==k and score>=t-1e-8 and abs(c[sel].sum()-msg['witness'])<1e-8 and msg['bound']<=msg['witness']+1e-8
    time.sleep(max(0,H-(time.monotonic()-start)));cutoff=time.monotonic()-start
    if proc.is_alive():proc.terminate()
    proc.join();recv.close()
    rows.append(dict(**{z:r[z] for z in KEY},method=method,horizon=H,accepted=accepted,receipt=receipt,cutoff=cutoff,initial_gap=initial['gap'],**(msg if accepted else initial)))
   pd.DataFrame(rows).to_csv(OUT/'fixed_horizon_benchmark.csv',index=False);print(f,b,r.metal,r.direction,flush=True)
 print(pd.DataFrame(rows).groupby('method').agg(mean_gap=('gap','mean'),accepted=('accepted','sum'),mean_cutoff=('cutoff','mean'),max_cutoff=('cutoff','max')),flush=True)
