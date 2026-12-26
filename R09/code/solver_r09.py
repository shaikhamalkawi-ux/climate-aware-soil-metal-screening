"""Independently checked robust witness improvement; fresh equal-resource benchmark.
Run from extracted archive root. Numerical brackets, not rational certificates."""
import sys,time,json,os,warnings,itertools
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np,pandas as pd
from scipy.optimize import milp,linprog,Bounds,LinearConstraint
from scipy.sparse import csr_matrix,vstack,hstack
W=Path(__file__).resolve().parents[2];O=W/'R09/results';P=W/'R08/results'
sys.path[:0]=[str(W/'R08/code'),str(W/'R07/code')]
from tighten import cuts,val,Pool
from paired import getframe,family_matrix
warnings.filterwarnings('ignore',message='Unrecognized options')
KEY=['frame','budget','slack_relative','metal','direction']
A=pd.read_csv(P/'tightened_robust.csv');B=pd.read_csv(P/'tightened_robust_witnesses_private.csv',dtype={'selected_ids':str});assert A[KEY].equals(B[KEY])
F=pd.read_csv(W/'R06/results/forecast_private.csv',dtype={'id':str})
def fair_run(L,U,k,t,c,js,method,pool0,limit=.8):
    start=time.monotonic();n=len(L);wit=float(c[js].sum());bd=float(np.sort(c)[:k].sum());nodes=0;calls=0;lp_calls=0;status=-1
    pool=Pool(L,U,k,t)
    if method!='compact':
        for order in pool0:pool.add(order)
        # same initial information and independent separation; all charged to budget
        for _ in range(2):
            if time.monotonic()-start>=limit*.5:break
            a,b=pool.arrays()
            r=linprog(c,A_ub=-a,b_ub=-b,A_eq=np.ones((1,n)),b_eq=[k],bounds=(0,1),method='highs',options={'time_limit':max(.01,limit*.5-(time.monotonic()-start)),'threads':1})
            lp_calls+=1
            if not r.success:break
            bd=max(bd,min(wit,float(r.fun)-2e-8))
            if not pool.add(np.argsort(-r.x,kind='stable'),r.x):break
    if method!='cuts':M,lo,hi,upper=family_matrix(L,U,k,t)
    else:M=csr_matrix(np.ones((1,n)));lo=hi=np.array([k]);upper=np.ones(n)
    while time.monotonic()-start<limit and wit-bd>1e-5:
        if method!='compact':
            a,b=pool.arrays();C=hstack([csr_matrix(a),csr_matrix((len(a),M.shape[1]-n))],format='csr');MM=vstack([M,C],format='csr');ll=np.r_[lo,b];hh=np.r_[hi,np.full(len(b),np.inf)]
        else:MM,ll,hh=M,lo,hi
        sec=max(.01,limit-(time.monotonic()-start))
        r=milp(np.r_[c,np.zeros(M.shape[1]-n)],integrality=np.r_[np.ones(n),np.zeros(M.shape[1]-n)],bounds=Bounds(0,upper),constraints=LinearConstraint(MM,ll,hh),options={'time_limit':sec,'mip_rel_gap':1e-7,'threads':1,'node_limit':10000})
        calls+=1;status=int(r.status);z=getattr(r,'mip_dual_bound',None);nodes+=int(getattr(r,'mip_node_count',0) or 0)
        if z is not None and np.isfinite(z):bd=max(bd,min(wit,float(z)-2e-8))
        if r.x is None:break
        j=np.flatnonzero(r.x[:n]>.5)
        if len(j)==k and val(L,U,j,k)>=t-1e-8:
            q=float(c[j].sum())
            if q<wit-1e-12:js=j;wit=q
            break
        if method=='compact' or not pool.add(np.argsort(-r.x[:n],kind='stable'),r.x[:n]):break
    assert val(L,U,js,k)>=t-1e-8
    return dict(bound=min(wit,bd),witness=wit,gap=max(0,wit-bd),seconds=time.monotonic()-start,nodes=nodes,mip_calls=calls,lp_calls=lp_calls,status=status,cuts=len(pool.A)),js
def improve(L,U,k,t,c,js):
    """Deterministic local move, actual feasibility checked for each considered swap."""
    n=len(c);js=js.copy();moves=0;checks=0
    for _ in range(15):
        jj=js[np.argsort(-c[js],kind='stable')[:min(k,35)]]
        oo=np.setdiff1d(np.arange(n),js);oo=oo[np.argsort(c[oo],kind='stable')[:min(len(oo),45)]]
        delta=c[oo][None,:]-c[jj][:,None];idx=np.argsort(delta,axis=None,kind='stable')[:192];a,b=np.unravel_index(idx,delta.shape);z=U.copy();z[js]=L[js];base=L[js].sum(0)
        good=np.flatnonzero(delta[a,b]<-1e-12)
        if not len(good):break
        chosen=None
        for s in np.array_split(good,max(1,(len(good)+31)//32)):
            if len(s)==0:continue
            drop=jj[a[s]];add=oo[b[s]];v=np.broadcast_to(z,(len(s),*z.shape)).copy();v[np.arange(len(s)),drop]=U[drop];v[np.arange(len(s)),add]=L[add]
            D=np.partition(v,n-k,axis=1)[:,n-k:,:].sum(1);N=base+L[add]-L[drop];ok=np.flatnonzero(np.min(N/D,axis=1)>=t-1e-10);checks+=len(s)
            if len(ok):chosen=(drop[ok[0]],add[ok[0]]);break
        if chosen is None:break
        js[js==chosen[0]]=chosen[1];moves+=1
    assert val(L,U,js,k)>=t-1e-8
    return js,moves,checks
def group_run(task):
    (frame,budget,slack),inds=task;g=A.loc[inds];d=getframe(frame);p=F[F.frame==frame];m=p.metal.unique().tolist();n=len(d);k=int(g.k.iloc[0]);t=float(g.threshold.iloc[0])
    pivot=lambda col:p.pivot(index='id',columns='metal',values=col).reindex(index=d.index,columns=m).to_numpy()
    L,U=pivot('lower'),pivot('upper');scale=np.partition(U,n-k,axis=0)[-k:].sum(0);L/=scale;U/=scale
    Y=d[m].to_numpy();Ys=Y/np.sort(Y,axis=0)[-k:].sum(0)
    pool0=[]
    # Common outcome-free rank orders plus baseline witness orders (same to all methods).
    for j in range(len(m)):pool0.append(np.argsort(-L[:,j],kind='stable'))
    first=int(inds[0]);last=int(inds[-1]);bench=[]
    for idx in [first,last]:
        r=A.loc[idx];sign=1 if r.direction=='min' else -1;c=sign*Ys[:,m.index(r.metal)]
        j=d.index.get_indexer(B.loc[idx,'selected_ids'].split(';'));assert len(j)==k and min(j)>=0
        # Rotate method ordering to reduce systematic contention effects.
        methods=['compact','cuts','hybrid'];off=(int(k)+idx)%3;methods=methods[off:]+methods[:off]
        order=np.r_[j,np.setdiff1d(np.arange(n),j)]
        for method in methods:
            res,_=fair_run(L,U,k,t,c,j.copy(),method,[order]+pool0,.8)
            bench.append(dict(**{q:r[q] for q in KEY},method=method,**res))
    out=[];wits=[]
    for idx,r in g.iterrows():
        start=time.monotonic();sign=1 if r.direction=='min' else -1;c=sign*Ys[:,m.index(r.metal)];j=d.index.get_indexer(B.loc[idx,'selected_ids'].split(';'));assert len(j)==k and min(j)>=0
        old=float(c[j].sum());bd=sign*r.outer_bound;attempt=bool(r.gap>1e-5);moves=checks=0;res={}
        if attempt:
            j,moves,checks=improve(L,U,k,t,c,j)
            res,q=fair_run(L,U,k,t,c,j,'hybrid',[np.r_[j,np.setdiff1d(np.arange(n),j)],np.argsort(c,kind='stable')]+pool0,1.5)
            j=q;bd=max(bd,res['bound'])
        wit=float(c[j].sum());bd=min(bd,wit);gap=wit-bd
        assert wit<=old+1e-8 and gap<=r.gap+1e-7 and val(L,U,j,k)>=t-1e-8
        out.append(dict(**{z:r[z] for z in KEY},k=k,threshold=t,prior_bound=r.outer_bound,prior_witness=r.witness,prior_gap=r.gap,outer_bound=sign*bd,witness=sign*wit,gap=gap,conditional_score=val(L,U,j,k),attempted=attempt,moves=moves,swap_checks=checks,seconds=time.monotonic()-start,**{z:res.get(z,0) for z in ['nodes','mip_calls','lp_calls','cuts','status']}))
        wits.append(dict(**{z:r[z] for z in KEY},selected_ids=';'.join(d.index[j])))
    return out,wits,bench
if __name__=='__main__':
    tasks=list(A.groupby(KEY[:3],sort=False).groups.items());rows=[];wits=[];bench=[]
    with ProcessPoolExecutor(max_workers=6) as ex:
        for i,(r,w,b) in enumerate(ex.map(group_run,tasks),1):
            rows+=r;wits+=w;bench+=b
            pd.DataFrame(rows).to_csv(O/'robust_brackets.csv',index=False);pd.DataFrame(wits).to_csv(O/'robust_witnesses_private.csv',index=False);pd.DataFrame(bench).to_csv(O/'solver_benchmark.csv',index=False)
            print(i,len(tasks),r[0]['frame'],r[0]['budget'],r[0]['slack_relative'],round(100*np.mean([x['gap'] for x in r]),3),flush=True)
    r=pd.DataFrame(rows);b=pd.DataFrame(bench);print(r[['prior_gap','gap']].describe(),b.groupby('method')[['gap','seconds']].mean(),flush=True)
