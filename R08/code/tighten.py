"""R08 exact submodular greedy cuts and numerical robust-family brackets."""
from pathlib import Path
import numpy as np,pandas as pd,sys,itertools,json,hashlib,time
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
W=Path(__file__).resolve().parents[2];O=W/'R08/results';P=W/'R07'
sys.path.insert(0,str(P/'code'))
from paired import getframe,robust_ratios,family_matrix
def chain(L,U,k,order):
 # Column scale gives finite error control; input n x M.
 n=len(L);ii=np.arange(n+1)[:,None]>np.arange(n)[None,:]
 v=np.where(ii[:,:,None],L[order][None,:,:],U[order][None,:,:])
 fs=np.partition(v,n-k,axis=1)[:,n-k:,:].sum(1)
 d=np.empty_like(L);d[order]=np.diff(fs,axis=0)
 return fs[0],d
def cuts(L,U,k,t,order):
 f,d=chain(L,U,k,order);return (L-t*d).T,t*f
def math_check():
 rng=np.random.default_rng(20261226);num=0;lpcheck=0;exact=0;sub=0;maxerr=0.
 for n in range(3,9):
  for it in range(8):
   k=int(rng.integers(1,n));L=rng.uniform(.05,3,(n,3));U=L*rng.uniform(1,6,(n,3));L=L/U.max(0);U=U/U.max(0) # independent rescale only
   # use all subsets incl wrong cardinalities, compute f.
   bits=np.array(list(itertools.product([0,1],repeat=n)),float);vs=np.where(bits[:,:,None]>0,L[None,:,:],U[None,:,:]);F=np.partition(vs,n-k,axis=1)[:,n-k:,:].sum(1)
   for rr in range(8):
    order=rng.permutation(n);f,d=chain(L,U,k,order);aff=f+bits@d
    assert np.all(F>=aff-2e-12);num+=F.size
    j=order[:int(rng.integers(0,n+1))];z=np.zeros(n);z[j]=1;v=np.where(z[:,None]>0,L,U);g=np.sort(v,axis=0)[-k:].sum(0)
    assert np.max(abs(g-(f+z@d)))<2e-12;exact+=len(f)
   for _ in range(10):
    x=rng.uniform(0,1,n);order=np.argsort(-x,kind='stable');f,d=chain(L,U,k,order);lv=f+x@d;v=U+(L-U)*x[:,None];rv=np.sort(v,axis=0)[-k:].sum(0);assert np.all(lv>=rv-2e-12);lpcheck+=len(lv)
   # Diminishing returns independently by random nested sets.
   for _ in range(20):
    perm=rng.permutation(n);i=perm[-1];a=perm[:int(rng.integers(0,n))];b=perm[:-1];A=np.zeros(n,bool);B=A.copy();A[a]=True;B[b]=True
    f=lambda z:np.sort(np.where(z[:,None],L,U),axis=0)[-k:].sum(0)
    A1=A.copy();B1=B.copy();A1[i]=B1[i]=1;assert np.all(f(A1)-f(A)>=f(B1)-f(B)-2e-12);sub+=L.shape[1]
 return dict(greedy_binary_inequality_checks=num,chain_equality_checks=exact,fractional_dominance_checks=lpcheck,diminishing_return_checks=sub)
class Pool:
 def __init__(self,L,U,k,t):
  self.L=L;self.U=U;self.k=k;self.t=t;self.A=[];self.b=[];self.seen=set()
 def add(self,order,viol=None):
  a,b=cuts(self.L,self.U,self.k,self.t,order);added=0
  for i in range(len(b)):
   if viol is not None and a[i]@viol>=b[i]-1e-9:continue
   key=np.round(np.r_[a[i],b[i]],11).tobytes()
   if key not in self.seen:self.seen.add(key);self.A.append(a[i]);self.b.append(b[i]);added+=1
  return added
 def arrays(self):return np.array(self.A),np.array(self.b)
 def lp(self,c):
  a,b=self.arrays();return linprog(c,A_ub=-a,b_ub=-b,A_eq=np.ones((1,len(c))),b_eq=[self.k],bounds=(0,1),method='highs')
 def mip(self,c,seconds):
  a,b=self.arrays();return milp(c,integrality=np.ones(len(c)),bounds=Bounds(0,1),constraints=LinearConstraint(np.vstack([np.ones(len(c)),a]),np.r_[self.k,b],np.r_[self.k,np.full(len(b),np.inf)]),options={'time_limit':seconds,'mip_rel_gap':1e-6})
def val(L,U,js,k):
 v=U.copy();v[js]=L[js];return float((L[js].sum(0)/np.partition(v,len(v)-k,axis=0)[-k:].sum(0)).min())
def run():
 a=pd.read_csv(P/'results/robust_envelopes.csv');w=pd.read_csv(P/'results/robust_envelope_witnesses_private.csv',dtype={'selected_ids':str});f=pd.read_csv(W/'R06/results/forecast_private.csv',dtype={'id':str})
 keys=['frame','budget','slack_relative','metal','direction'];assert a[keys].equals(w[keys]);rows=[];wits=[];LPcalls=MIPcalls=0
 for (frame,budget,slack),g in a.groupby(['frame','budget','slack_relative'],sort=False):
  d=getframe(frame);p=f[f.frame==frame];m=p.metal.unique().tolist();n=len(d)
  pivot=lambda col:p.pivot(index='id',columns='metal',values=col).reindex(index=d.index,columns=m).to_numpy()
  L,U=pivot('lower'),pivot('upper');scale=np.partition(U,n-int(g.k.iloc[0]),axis=0)[-int(g.k.iloc[0]):].sum(0);L=L/scale;U=U/scale
  Y=d[m].to_numpy();k=int(g.k.iloc[0]);t=g.threshold.iloc[0];Ys=Y/np.sort(Y,axis=0)[-k:].sum(0)
  pool=Pool(L,U,k,t);rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f'{frame}|{budget}|{slack}'.encode()).digest()[:4],'little'))
  # Build shared cuts from frozen witnesses, each ordering chosen without seeking a new field decision.
  for i,r in g.iterrows():
   js=d.index.get_indexer(w.loc[i,'selected_ids'].split(';'));pool.add(np.r_[js,np.setdiff1d(np.arange(n),js)])
  for j in range(len(m)):pool.add(np.argsort(-L[:,j],kind='stable'))
  for i,r in g.iterrows():
   sign=1 if r.direction=='min' else -1;c=sign*Ys[:,m.index(r.metal)];js=d.index.get_indexer(w.loc[i,'selected_ids'].split(';'));assert len(js)==k and min(js)>=0
   wit=float(c[js].sum());prior_b=sign*r.outer_bound;bound=min(prior_b,wit);lp0=bound;passes=0;last_status=-1
   if wit-bound>1e-5:
    for it in range(5):
     rr=pool.lp(c);LPcalls+=1;assert rr.success,(frame,rr.message)
     lb=float(rr.fun)-2e-8;bound=max(bound,min(lb,wit));lp0=bound
     added=pool.add(np.argsort(-rr.x,kind='stable'),rr.x)
     if not added or wit-bound<1e-5:break
    # x-only MIP with valid cut pool. Add the exact support at an infeasible integer witness.
    for it in range(2):
     if wit-bound<1e-5:break
     rr=pool.mip(c,.55);MIPcalls+=1;passes+=1;last_status=int(rr.status);dual=getattr(rr,'mip_dual_bound',None)
     if dual is not None and np.isfinite(dual):bound=max(bound,min(wit,float(dual)-2e-8))
     if rr.x is None:break
     j=np.flatnonzero(rr.x>.5)
     if len(j)==k and val(L,U,j,k)>=t-1e-8:
      z=float(c[j].sum())
      if z<wit+1e-12:js=j;wit=z
      # If optimal over relaxation and also feasible, objective is now bracketed.
      if rr.status==0:break
     else:
      order=np.argsort(-rr.x,kind='stable')
      added=pool.add(order,rr.x)
      if not added:break
   bound=min(bound,wit);vv=val(L,U,js,k);assert vv>=t-1e-8 and wit<=sign*r.witness+1e-8 and bound>=prior_b-1e-8
   rows.append(dict(**{k0:r[k0] for k0 in keys},k=k,threshold=t,prior_bound=r.outer_bound,prior_witness=r.witness,prior_gap=r.gap,lp_bound=sign*lp0,outer_bound=sign*bound,witness=sign*wit,conditional_score=vv,gap=wit-bound,cut_count=len(pool.A),mip_rounds=passes,status=last_status))
   wits.append(dict(**{k0:r[k0] for k0 in keys},selected_ids=';'.join(d.index[js])))
  pd.DataFrame(rows).to_csv(O/'tightened_robust.csv',index=False);pd.DataFrame(wits).to_csv(O/'tightened_robust_witnesses_private.csv',index=False)
  z=pd.DataFrame(rows);print(frame,budget,slack,len(z),'cuts',len(pool.A),'mean gap pp',round(100*z.gap.mean(),3),'old',round(100*z.prior_gap.mean(),3),flush=True)
 (O/'solver_qa.json').write_text(json.dumps(dict(LP_calls=LPcalls,MILP_calls=MIPcalls,rows=len(rows),**math_check()),indent=2))
if __name__=='__main__':
 print(math_check(),flush=True)
 if '--math-only' not in sys.argv:run()
