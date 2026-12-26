"""R10: warm-started greedy-cut MILP with strictly retained same-threshold brackets."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import time,sys,math,json,itertools,hashlib,concurrent.futures as cf
import numpy as np,pandas as pd
from scipy.optimize._highspy import _core as hi
from scipy.sparse import csr_matrix
from scipy.optimize import linprog
W=Path(__file__).resolve().parents[2];O=W/'R10/results';P=W/'R09/results'
sys.path.insert(0,str(W/'R09/code'))
from solver_r09 import KEY,F,getframe,Pool,val,improve
A=pd.read_csv(P/'robust_brackets.csv');B=pd.read_csv(P/'robust_witnesses_private.csv',dtype={'selected_ids':str});assert A[KEY].equals(B[KEY])
def build(L,U,k,t,rows,low,up,c,j,sec,local=None):
    n=len(c);h=hi._Highs()
    for a,b in [('output_flag',False),('threads',1),('time_limit',float(sec)),('mip_rel_gap',1e-7),('mip_feasibility_tolerance',1e-8),('primal_feasibility_tolerance',1e-8),('random_seed',9)]:
        h.setOptionValue(a,b)
    z=np.zeros(n);z[j]=1
    h.addCols(n,np.asarray(c),np.zeros(n),np.ones(n),0,np.zeros(n+1,dtype=np.int32),np.array([],np.int32),np.array([],float))
    h.changeColsIntegrality(n,np.arange(n,dtype=np.int32),np.ones(n,dtype=np.uint8))
    aa=np.vstack([np.ones(n),rows]);bb=np.r_[k,low];cc=np.r_[k,up]
    if local is not None:
        aa=np.vstack([aa,z]);bb=np.r_[bb,k-local];cc=np.r_[cc,np.inf]
    M=csr_matrix(aa)
    h.addRows(M.shape[0],bb,cc,M.nnz,M.indptr.astype(np.int32),M.indices.astype(np.int32),M.data)
    h.setSolution(n,np.arange(n,dtype=np.int32),z)
    h.run();info=h.getInfo();sol=h.getSolution();status=h.getModelStatus()
    return dict(status=str(status),bound=float(info.mip_dual_bound),nodes=int(info.mip_node_count),x=np.array(sol.col_value) if sol.value_valid else None,time=float(h.getRunTime()))
def group(task):
    (f,b,s),idxs=task;g=A.loc[idxs];d=getframe(f);p=F[F.frame==f];m=p.metal.unique().tolist();n=len(d);k=int(g.k.iloc[0]);t=float(g.threshold.iloc[0])
    pivot=lambda c:p.pivot(index='id',columns='metal',values=c).reindex(index=d.index,columns=m).to_numpy()
    L,U=pivot('lower'),pivot('upper');scale=np.sort(U,axis=0)[-k:].sum(0);L/=scale;U/=scale;Y=d[m].to_numpy(float);Y/=np.sort(Y,axis=0)[-k:].sum(0)
    pool=Pool(L,U,k,t)
    jw={i:d.index.get_indexer(B.loc[i,'selected_ids'].split(';')) for i in idxs}
    for j in jw.values():
        pool.add(np.r_[j,np.setdiff1d(np.arange(n),j)])
    for col in range(len(m)):
        for a in (L[:,col],U[:,col],L[:,col]/U[:,col],Y[:,col],-Y[:,col]):pool.add(np.argsort(-a,kind='stable'))
    results=[];wits=[]
    # worst first; sharing cuts across objectives never uses target chemistry to redefine the forecast family.
    for i,r in g.sort_values('gap',ascending=False).iterrows():
        st=time.monotonic();sig=1 if r.direction=='min' else -1;c=sig*Y[:,m.index(r.metal)];j=jw[i].copy();wit=float(c[j].sum());bd=sig*r.outer_bound;calls=0;nodes=0;lp_calls=0;local_calls=0;statuses=[];src='retained';rejected=0
        # Fixed R09 gap strata; time-limited, not guaranteed closure.
        cap=0 if r.gap<=1e-5 else (1.7 if r.gap<.05 else 3.2 if r.gap<.15 else 6.5 if r.gap<.25 else 12.0)
        if cap:
            # Reuse every old group's feasible witness as a candidate for every objective.
            for q in jw.values():
                qobj=float(c[q].sum())
                if qobj<wit-1e-13 and val(L,U,q,k)>=t-1e-9:j=q.copy();wit=qobj;src='shared_witness'
            q,_,_=improve(L,U,k,t,c,j)
            if c[q].sum()<wit-1e-12:j=q;wit=float(c[q].sum());src='single_swap'
            # root separation, shared support pool
            for _ in range(4):
                if time.monotonic()-st>cap*.35:break
                aa,bb=pool.arrays();rr=linprog(c,A_ub=-aa,b_ub=-bb,A_eq=np.ones((1,n)),b_eq=[k],bounds=(0,1),method='highs',options={'threads':1,'time_limit':max(.1,cap*.35-(time.monotonic()-st))});lp_calls+=1
                if not rr.success:break
                bd=max(bd,min(wit,float(rr.fun)-2e-8))
                if not pool.add(np.argsort(-rr.x,kind='stable'),rr.x):break
            # Local branch warm-starts can supply better feasible witnesses; never use restricted bounds globally.
            if r.gap>.12 and time.monotonic()-st<cap*.40 and wit-bd>1e-5:
                aa,bb=pool.arrays();res=build(L,U,k,t,aa,bb,np.full(len(bb),np.inf),c,j,min(1.4,cap*.23),local=min(k,5));local_calls+=1
                if res['x'] is not None:
                    q=np.flatnonzero(res['x']>.5)
                    if len(q)==k and val(L,U,q,k)>=t-1e-9:
                        if c[q].sum()<wit-1e-13:j=q;wit=float(c[q].sum());src='local_branch'
                    else:pool.add(np.argsort(-res['x'],kind='stable'),res['x']);rejected+=1
            while wit-bd>1e-5 and cap-(time.monotonic()-st)>.13:
                aa,bb=pool.arrays();left=cap-(time.monotonic()-st);res=build(L,U,k,t,aa,bb,np.full(len(bb),np.inf),c,j,min(left,max(.4,cap*.42)));calls+=1;nodes+=res['nodes'];statuses.append(res['status'])
                db=res['bound']
                if np.isfinite(db):
                    # Valid outer bound of the relaxation; retain conservative numerical margin.
                    if db<=wit+1e-6:bd=max(bd,min(wit,db-2e-8))
                if res['x'] is None:break
                q=np.flatnonzero(res['x']>.5)
                if len(q)==k and val(L,U,q,k)>=t-1e-9:
                    if c[q].sum()<wit-1e-13:j=q;wit=float(c[q].sum());src='global_warm_MIP'
                    if res['status'].endswith('kOptimal'):break
                    pool.add(np.r_[q,np.setdiff1d(np.arange(n),q)])
                else:
                    rejected+=1
                    if not pool.add(np.argsort(-res['x'],kind='stable'),res['x']):break
                if calls>=6:break
        assert val(L,U,j,k)>=t-1e-8 and wit<=sig*r.witness+1e-8
        bd=min(bd,wit);gap=wit-bd;assert gap<=r.gap+1e-7
        jw[i]=j.copy()
        row={q:r[q] for q in KEY};row.update(k=k,threshold=t,R09_gap=r.gap,R09_bound=r.outer_bound,R09_witness=r.witness,outer_bound=sig*bd,witness=sig*wit,gap=gap,conditional_score=val(L,U,j,k),attempted=bool(cap),requested_cap=cap,elapsed=time.monotonic()-st,lp_calls=lp_calls,mip_calls=calls,local_calls=local_calls,nodes=nodes,rejected=rejected,cut_count=len(pool.A),status=';'.join(statuses),witness_source=src)
        results.append(row);wits.append(dict(**{q:r[q] for q in KEY},selected_ids=';'.join(d.index[j])))
    return results,wits
if __name__=='__main__':
    tasks=list(A.groupby(KEY[:3],sort=False).groups.items());tasks.sort(key=lambda x:A.loc[x[1]].gap.max(),reverse=True)
    rows=[];wits=[]
    with cf.ProcessPoolExecutor(max_workers=7) as ex:
        fs={ex.submit(group,t):t[0] for t in tasks}
        for z in cf.as_completed(fs):
            x,y=z.result();rows+=x;wits+=y
            pd.DataFrame(rows).to_csv(O/'robust_brackets.csv',index=False);pd.DataFrame(wits).to_csv(O/'robust_witnesses_private.csv',index=False)
            print(len(rows),fs[z], 'old',round(100*np.mean([a['R09_gap'] for a in x]),3),'new',round(100*np.mean([a['gap'] for a in x]),3),'max',round(100*max(a['gap'] for a in x),3),flush=True)
    print(pd.DataFrame(rows)[['R09_gap','gap']].describe(),flush=True)
