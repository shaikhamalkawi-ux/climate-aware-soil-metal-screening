"""Fixed-threshold R16 rank/prefix augmentation. All prefix and rank rejections
are checked on the original finite-decimal rational inputs before use."""
from exact_family import *
from scipy.optimize._highspy import _core as hi
from scipy.sparse import csr_matrix
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse,os
from collections import defaultdict
# Model construction, independent object per objective, numerical only.
class Model:
 def __init__(self,c,k):
  self.n=len(c);self.c=list(c);self.lo=[0.]*self.n;self.up=[1.]*self.n;self.integ=[1]*self.n;self.rows=[];self.rlo=[];self.rup=[]
  self.row(dict.fromkeys(range(self.n),1.),k,k)
 def var(self,lb=0,ub=1,z=0):
  j=len(self.c);self.c.append(0.);self.lo.append(lb);self.up.append(ub);self.integ.append(z);return j
 def row(self,a,l=-np.inf,u=np.inf):
  self.rows.append(a);self.rlo.append(l);self.rup.append(u)
 def matrix(self):
  ii=[];jj=[];vv=[]
  for i,a in enumerate(self.rows):
   for j,x in a.items():
    if x:ii.append(i);jj.append(j);vv.append(x)
  return csr_matrix((vv,(ii,jj)),shape=(len(self.rows),len(self.c)))
 def solve(self,j,sec,seed=9):
  M=self.matrix();h=hi._Highs()
  for a,b in [('output_flag',False),('threads',1),('time_limit',float(sec)),('mip_rel_gap',1e-8),('mip_abs_gap',1e-8),('mip_feasibility_tolerance',1e-8),('primal_feasibility_tolerance',1e-8),('random_seed',seed)]:
   h.setOptionValue(a,b)
  N=len(self.c);h.addCols(N,np.asarray(self.c),np.asarray(self.lo),np.asarray(self.up),0,np.zeros(N+1,dtype=np.int32),np.array([],np.int32),np.array([],float))
  ids=np.flatnonzero(self.integ).astype(np.int32);h.changeColsIntegrality(len(ids),ids,np.ones(len(ids),np.uint8))
  h.addRows(M.shape[0],np.asarray(self.rlo),np.asarray(self.rup),M.nnz,M.indptr.astype(np.int32),M.indices.astype(np.int32),M.data)
  h.setSolution(self.n,np.arange(self.n,dtype=np.int32),np.isin(np.arange(self.n),j).astype(float))
  h.run();info=h.getInfo();sol=h.getSolution()
  return dict(status=str(h.getModelStatus()),bound=float(info.mip_dual_bound),nodes=int(info.mip_node_count),x=np.array(sol.col_value[:self.n]) if sol.value_valid else None,time=float(h.getRunTime()),rows=M.shape[0],cols=N)
def exact_ints(vals):
 vals=list(map(Q,vals));den=1
 # input finite decimals; denominators powers of 2 and 5.
 import math
 for v in vals:den=math.lcm(den,v.denominator)
 return [v.numerator*(den//v.denominator) for v in vals],den
def setup_group(f,k,tq):
 d,ms,LL,UU=input_frame(f);n=len(d);m=len(ms);L=LL.to_numpy(float);U=UU.to_numpy(float)
 scale=np.sort(U,axis=0)[-k:].sum(0);L/=scale;U/=scale
 t=float(tq);prefix=[];rank={};orders={};audit=[];forced_in=set();forced_out=set()
 for a,metal in enumerate(ms):
  vals,D0=exact_ints(list(LL[metal])+list(UU[metal]));l=vals[:n];u=vals[n:];p=np.array(sorted(range(n),key=lambda i:(-l[i],-u[i],i)),int)
  if not all(u[i]>=u[j] for i,j in zip(p[:-1],p[1:])):continue
  il=[l[i] for i in p];iu=[u[i] for i in p]
  def exact_pass(S):
   s=set(S);N=sum(il[i] for i in s);D=sum(sorted([il[i] if i in s else iu[i] for i in range(n)],reverse=True)[:k])
   return N*tq.denominator>=D*tq.numerator
  def float_pass(S):
   ix=p[np.asarray(S,int)];v=U[:,a].copy();v[ix]=L[ix,a]
   return L[ix,a].sum()>=t*np.partition(v,n-k)[-k:].sum()
  pc=0
  for r in range(1,n):
   lo=max(0,k-(n-r));hi=min(k,r)
   # Among selections with q in the prefix, optimal list picks first q of prefix and first k-q of tail.
   if lo==hi:continue
   def sel(q):return list(range(q))+list(range(r,r+k-q))
   if float_pass(sel(lo)):continue
   a0=lo;b0=hi
   while a0<b0:
    mid=(a0+b0)//2
    if float_pass(sel(mid)):b0=mid
    else:a0=mid+1
   # Numerical candidate only. Validity is determined by rational strict rejection.
   q=a0
   while q>lo and exact_pass(sel(q-1)):q-=1
   if q<=lo:continue
   assert not exact_pass(sel(q-1))
   prefix.append((p[:r].copy(),q));pc+=1
   if q==r:forced_in.update(p[:r])
   if q==k:forced_out.update(p[r:])
  hs=[]
  if max(il)<min(iu) and n-k>=k:
   for h in range(k,min(2*k,n)+1):
    take=h-k;left=k-take
    if left>n-h:continue
    if exact_pass(list(range(take))+list(range(h,h+left))):hs.append(h)
   assert hs, (f,metal,k,float(tq))
   rank[a]=hs;orders[a]=p
  audit.append(dict(metal=metal,prefix_cuts=pc,rank_alternatives=len(hs) if a in rank else None))
 assert not forced_in&forced_out and len(forced_in)<=k and len(forced_out)<=n-k
 return d,ms,L,U,prefix,rank,orders,audit,forced_in,forced_out
def add_greedy(M,L,U,k,t,order):
 n=len(L);order=np.asarray(order);ii=np.arange(n+1)[:,None]>np.arange(n)[None,:]
 v=np.where(ii[:,:,None],L[order][None,:,:],U[order][None,:,:]);fs=np.partition(v,n-k,axis=1)[:,n-k:,:].sum(1);delta=np.empty_like(L);delta[order]=np.diff(fs,axis=0)
 for a in range(L.shape[1]):M.row(dict(enumerate(L[:,a]-t*delta[:,a])),t*fs[0,a]-1e-11)
def add_target(M,L,U,k,t,a,hs,p):
 n=len(L)
 if hs is None:
  lam=M.var(0,float(U[:,a].max()));zz=[M.var(0,float(U[i,a])) for i in range(n)]
  for i,q in enumerate(zz):M.row({i:L[i,a]-U[i,a],lam:-1.,q:-1.},u=-U[i,a]+1e-11)
  M.row({i:float(L[i,a]) for i in range(n)}|{lam:-t*k}|{q:-t for q in zz},l=-1e-11);return
 u=U[p,a];dv=[M.var(z=1) for h in hs];M.row(dict.fromkeys(dv,1.),1,1)
 zv=[M.var() for i in range(max(hs))];M.row(dict.fromkeys(zv,1.),k,k)
 for r,z in enumerate(zv,1):
  ix=int(p[r-1]);ys={dv[j]:1. for j,h in enumerate(hs) if h>=r}
  M.row({z:1.,ix:1.},u=1.);M.row({z:1.,**{q:-v for q,v in ys.items()}},u=0.);M.row({z:1.,ix:1.,**{q:-v for q,v in ys.items()}},l=0.)
 for h,q in zip(hs,dv):M.row({q:1.,int(p[h-1]):1.},u=1.)
 for r in range(min(hs)-1,max(hs)):
  lower=max(0,k-(n-r));upper=min(k,r);pre=dict.fromkeys(map(int,p[:r]),1.)
  M.row(pre|{q:-float(max(lower,r-k+1) if h>r else lower) for q,h in zip(dv,hs)},l=0.)
  M.row(pre|{q:-float(min(upper,r-k) if h<=r else upper) for q,h in zip(dv,hs)},u=0.)
 M.row({i:float(L[i,a]) for i in range(n)}|{q:-t*float(u[j]) for j,q in enumerate(zv)},l=-1e-11)
def build_group(key,inds,phase):
 f,b,s=key;g=BASE.loc[inds];k=int(g.k.iloc[0]);tq=Q(AS.loc[inds[0],'threshold']);t=float(tq)
 d,ms,L,U,prefix,rank,orders,audit,fi,fo=setup_group(f,k,tq)
 n,m=L.shape;Y=d[ms].to_numpy(float);Y/=np.sort(Y,axis=0)[-k:].sum(0)
 allg=BASE[(BASE.frame==f)&(BASE.budget==b)&(BASE.slack_relative==s)]
 allw=[d.index.get_indexer(WBASE.loc[i,'selected_ids'].split(';')) for i in allg.index]
 assert all(len(j)==k and min(j)>=0 and score(L,U,j,k)>=t-1e-8 for j in allw)
 blank=Model(np.zeros(n),k)
 for i in fi:blank.lo[int(i)]=1.
 for i in fo:blank.up[int(i)]=0.
 # Duplicate identical prefix sets can be combined by maximum q.
 pool={}
 for p,q in prefix:
  ps=tuple(sorted(map(int,p)));pool[ps]=max(pool.get(ps,0),q)
 for p,q in pool.items():blank.row(dict.fromkeys(p,1.),l=q)
 # Use rank disjunctions for all separated metals unless alternatives broad and loose.
 # More than 50 alternatives: compact plus prefix cuts; both formulations exact.
 use_rank={a:hs for a,hs in rank.items() if len(hs)<=55}
 for a in range(m):add_target(blank,L,U,k,t,a,use_rank.get(a),orders.get(a))
 for j in allw:add_greedy(blank,L,U,k,t,np.r_[j,np.setdiff1d(np.arange(n),j)])
 for a in range(m):add_greedy(blank,L,U,k,t,np.argsort(-L[:,a],kind='stable'))
 print('SETUP',key,'objectives',len(g),'prefix',len(pool),'rank',len(use_rank),'fixed',len(fi),len(fo),flush=True)
 rows=[];wits=[]
 for i,r in g.sort_values('gap',ascending=False).iterrows():
  st=time.monotonic();sig=1 if r.direction=='min' else -1;c=sig*Y[:,ms.index(r.metal)];j0=d.index.get_indexer(WBASE.loc[i,'selected_ids'].split(';'))
  # Reuse all checked family witnesses, including new witnesses from the current pass.
  j=min([j0]+allw,key=lambda j:c[j].sum()).copy();obj=float(c[j].sum());bd=sig*r.outer_bound
  import copy
  M=copy.deepcopy(blank);M.c[:n]=c.tolist()
  add_greedy(M,L,U,k,t,np.argsort(c,kind='stable'));add_greedy(M,L,U,k,t,np.r_[j,np.setdiff1d(np.arange(n),j)])
  # Prior valid outer bound and current checked incumbent; numerical margins avoid rounding cutoff.
  M.row(dict(enumerate(c)),l=bd-1e-8,u=obj+1e-8)
  cap=(18 if r.gap>=.15 else 9 if r.gap>=.07 else 4.5) if phase=='all' else 12
  if obj-bd>1e-5:
   z=M.solve(j,cap)
   xx=z.pop('x');db=z['bound']
   if xx is not None:
    q=np.flatnonzero(xx>.5)
    if len(q)==k and score(L,U,q,k)>=t-1e-10 and c[q].sum()<obj:j=q;obj=float(c[j].sum());allw.append(j)
   if np.isfinite(db) and db<=obj+1e-7:bd=max(bd,min(obj,db-2e-8))
  else:z=dict(status='closed_shared_witness',bound=bd,nodes=0,time=0,rows=len(M.rows),cols=len(M.c))
  bd=min(bd,obj);gap=obj-bd;assert gap<=r.gap+1e-7 and score(L,U,j,k)>=t-1e-8
  row=dict(index=int(i),**{c0:r[c0] for c0 in KEY},k=k,threshold=t,old_bound=r.outer_bound,old_witness=r.witness,old_gap=r.gap,outer_bound=sig*bd,witness=sig*obj,gap=gap,conditional_score=score(L,U,j,k),method='rational_prefix_rank_hybrid',prefix_cuts=len(pool),rank_targets=len(use_rank),fixed_in=len(fi),fixed_out=len(fo),elapsed=time.monotonic()-st,cap=cap,**z)
  rows.append(row);wits.append(dict(index=int(i),selected_ids=';'.join(d.index[j])))
  # per-group checkpoint after each solve
  stem=f'{f}_{b}_{s}'.replace('.','p')
  pd.DataFrame(rows).to_csv(R16/f'results/jobs/{stem}.csv',index=False);pd.DataFrame(wits).to_csv(R16/f'private/jobs/{stem}.csv',index=False)
  print('JOB',i,f,b,s,r.metal,r.direction,round(100*r.gap,4),'->',round(100*gap,4),z['status'],flush=True)
 return dict(key=key,n=len(rows),prefix=len(pool),rank=len(use_rank),audit=audit,closed=sum(x['gap']<=1e-5 for x in rows),mean_before=np.mean([x['old_gap'] for x in rows]),mean_after=np.mean([x['gap'] for x in rows]))
def main():
 p=argparse.ArgumentParser();p.add_argument('--phase',default='all');p.add_argument('--workers',type=int,default=7);p.add_argument('--limit',type=int,default=0);a=p.parse_args()
 exact=set(pd.read_csv(R16/'results/exact_new.csv')['index']);q=BASE[(BASE.gap>1e-5)&(~BASE.index.isin(exact))]
 if a.limit:q=q.nlargest(a.limit,'gap')
 tasks=[(key,g.index.tolist()) for key,g in q.groupby(KEY[:3])];tasks.sort(key=lambda x:BASE.loc[x[1],'gap'].sum(),reverse=True)
 (R16/'results/jobs').mkdir(exist_ok=True);(R16/'private/jobs').mkdir(exist_ok=True)
 print('RUN',len(q),'objectives',len(tasks),'families',flush=True)
 out=[]
 with ProcessPoolExecutor(max_workers=a.workers) as ex:
  fs={ex.submit(build_group,key,inds,a.phase):key for key,inds in tasks}
  for z in as_completed(fs):
   try:r=z.result()
   except Exception as e:print('FAILED',fs[z],repr(e),flush=True);continue
   out.append(r);print('DONE',r['key'],r['closed'],r['n'],round(r['mean_after']*100,3),flush=True);(R16/'results/group_runs.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
