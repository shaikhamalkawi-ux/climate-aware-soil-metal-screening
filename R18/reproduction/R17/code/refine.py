"""R17 objective-conditioned cardinality cuts and rank-disjunction Lagrangian bounds.
All rejections are exact finite-decimal integer calculations; solver bounds numerical.
The prior immutable R16 bracket and witnesses are the baseline."""
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'R16/code'))
from rank_prefix import *
import math,copy
from fractions import Fraction
R17=ROOT/'R17'
BASE=pd.read_csv(ROOT/'R16/results/robust_brackets.csv')
WB=pd.read_csv(ROOT/'R16/private/robust_witnesses.csv',dtype={'selected_ids':str})
assert BASE[KEY].equals(WB[KEY])
def intvec(v):return exact_ints(v)[0]
def cheapest(v,ix,q):
 if q<0 or q>len(ix):return None
 return sum(sorted(v[int(i)] for i in ix)[:q])
def conditioned_prefix(c,order,k,ub):
 """Exact feasible count interval under the objective cutoff. Each count's lower
 bound is the sum of the cheapest q entries in P and k-q in its complement."""
 from bisect import insort
 p=[];tail=sorted(c);n=len(c)
 out=[]
 for r,i in enumerate(order[:-1],1):
  v=c[int(i)];insort(p,v);tail.pop(__import__('bisect').bisect_left(tail,v))
  ps=[0];ts=[0]
  for a in p:ps.append(ps[-1]+a)
  for a in tail:ts.append(ts[-1]+a)
  lo=max(0,k-len(tail));hi=min(k,r)
  qs=[q for q in range(lo,hi+1) if ps[q]+ts[k-q]<=ub]
  assert qs
  if qs[0]>lo or qs[-1]<hi:out.append((tuple(sorted(map(int,order[:r]))),qs[0],qs[-1]))
 return out
def exact_lagrange(c,wi,R,pre,tail,q,k,lam,dy,dw):
 """Exact rational lower bound of integer signed objective for fixed rank.
 Float-selected multiplier is converted exactly; sort integer adjusted costs."""
 a=Fraction(float(lam)).limit_denominator(1000000)*Fraction(dy,dw)
 aa,bb=a.numerator,a.denominator
 v=[bb*ci-aa*w for ci,w in zip(c,wi)]
 return Fraction(cheapest(v,pre,q)+cheapest(v,tail,k-q)+aa*R,bb)
def rank_bound(c,cf,ub,dy,L,U,l,u,p,h,k,tq):
 # h-th position is unselected; q=h-k selected earlier, k-q later.
 pre=p[:h-1];tail=p[h:];q=h-k
 assert 0<=q<=len(pre) and 0<=k-q<=len(tail)
 cheap=cheapest(c,pre,q)+cheapest(c,tail,k-q)
 if cheap>ub:return Fraction(cheap),0
 # maximize dual g(lambda) using derivative. Approximate search, exact bound evaluation.
 t=float(tq);w=L.copy();w[p[:h]]+=t*U[p[:h]];rhs=t*U[p[:h]].sum()
 def select(v,a,n):
  return a[np.argpartition(v[a],n-1)[:n]] if n>0 and n<len(a) else (a if n else a[:0])
 def ev(lam):
  v=cf-lam*w;a=select(v,pre,q);b=select(v,tail,k-q);j=np.r_[a,b];return float(cf[j].sum()+lam*(rhs-w[j].sum())),float(rhs-w[j].sum())
 g0,d0=ev(0)
 if d0<=1e-12:return Fraction(cheap),0
 left=0.;right=1.;best=(g0,0.)
 for j in range(11):
  g,der=ev(right)
  if g>best[0]:best=(g,right)
  if der<=0 or right>=1024:break
  left=right;right*=2
 for _ in range(10):
  mid=(left+right)/2;g,der=ev(mid)
  if g>best[0]:best=(g,mid)
  if der>0:left=mid
  else:right=mid
 # All use exact weights: input L/U common units and exact threshold.
 w0=[int(a)*tq.denominator for a in l];R=0
 for i in p[:h]:w0[int(i)]+=int(u[int(i)])*tq.numerator;R+=int(u[int(i)])*tq.numerator
 dw=tq.denominator*sum(sorted(u,reverse=True)[:k])
 b=exact_lagrange(c,w0,R,pre,tail,q,k,best[1],dy,dw)
 return max(b,Fraction(cheap)),best[1]
def direct_cut(M,L,U,k,t,x):
 """Top-k adversary cut for fractional x (valid for every binary list).
 For every k-set T, (L + t(U-L)1_T)^T x >= t sum_{i in T} U_i."""
 n,m=L.shape
 for a in range(m):
  v=U[:,a]-(U[:,a]-L[:,a])*x
  j=np.argpartition(v,n-k)[-k:]
  w=L[:,a].copy();w[j]+=t*(U[j,a]-L[j,a])
  M.row(dict(enumerate(w)),t*U[j,a].sum()-1e-11)
def getlp(M):
 from scipy.optimize import linprog
 from scipy.sparse import vstack
 mat=M.matrix();low=np.asarray(M.rlo);up=np.asarray(M.rup);lm=np.isfinite(low);um=np.isfinite(up)
 return linprog(M.c,A_ub=vstack([-mat[lm],mat[um]],format='csr'),b_ub=np.r_[-low[lm],up[um]],bounds=list(zip(M.lo,M.up)),method='highs',options={'threads':1,'time_limit':2})
def solve_group(task):
 key,ids,sec=task;f,b,s=key;g=BASE.loc[ids];k=int(g.k.iloc[0]);tq=Q(AS.loc[ids[0],'threshold']);t=float(tq)
 d,ms,L,U,prefix,rank,orders,audit,fi,fo=setup_group(f,k,tq);n,m=L.shape;_,_,LL,UU=input_frame(f);Y=d[ms].to_numpy(float);Y/=np.sort(Y,axis=0)[-k:].sum(0)
 allg=BASE[(BASE.frame==f)&(BASE.budget==b)&(BASE.slack_relative==s)]
 allw=[d.index.get_indexer(WB.loc[i,'selected_ids'].split(';')) for i in allg.index]
 assert all(len(j)==k and min(j)>=0 and score(L,U,j,k)>=t-1e-8 for j in allw)
 pool={}
 for p,q in prefix:
  ps=tuple(sorted(map(int,p)));pool[ps]=max(pool.get(ps,0),q)
 # exact target arrays used for rank-conditioned lower bounds.
 raw=[]
 for metal in ms:
  vals,D=exact_ints(list(LL[metal])+list(UU[metal]));raw.append((vals[:n],vals[n:]))
 out=[];wits=[];rankcerts=[]
 for i,r in g.sort_values('gap',ascending=False).iterrows():
  st=time.monotonic();sg=1 if r.direction=='min' else -1;col=ms.index(r.metal)
  y=intvec(d[r.metal]);dy=sum(sorted(y,reverse=True)[:k]);c=[sg*v for v in y];cf=sg*Y[:,col]
  jj=min(allw,key=lambda j:sum(c[int(a)] for a in j)).copy();ub=sum(c[int(a)] for a in jj);ob=ub/dy;bd=sg*r.outer_bound
  M=Model(cf,k)
  for a in fi:M.lo[int(a)]=1
  for a in fo:M.up[int(a)]=0
  cuts={p:[q,min(k,len(p))] for p,q in pool.items()}
  # Use every target's lower and measured order plus objective order; deduplicate.
  ps=[np.argsort(-L[:,a],kind='stable') for a in range(m)]+[np.argsort(cf,kind='stable')]
  ncond=0
  for p in ps:
   for P,lo,hi in conditioned_prefix(c,p,k,ub):
    old=cuts.get(P,[max(0,k-(n-len(P))),min(k,len(P))]);new=[max(lo,old[0]),min(hi,old[1])]
    if new!=old:ncond+=1
    cuts[P]=new
  for P,(lo,hi) in cuts.items():
   assert lo<=hi
   M.row(dict.fromkeys(P,1.),lo,hi)
   if lo==len(P):
    for a in P:M.lo[a]=1
   if hi==0:
    for a in P:M.up[a]=0
  ranks={};rbd={};removed=0;tested=0;exactbest=None
  for a,hs in rank.items():
   p=orders[a];l,u=raw[a];keep=[];bb=[]
   for h in hs:
    q,lam=rank_bound(c,cf,ub,dy,L[:,a],U[:,a],l,u,p,h,k,tq)
    tested+=1
    # Since C is integer, use ceiling; exact integer elimination.
    lb=math.ceil(q)
    rankcerts.append(dict(index=int(i),metal=ms[a],h=h,bound_num=str(q.numerator),bound_den=str(q.denominator),objective_den=str(dy),incumbent=str(ub),multiplier=lam,excluded=lb>ub))
    if lb<=ub:keep.append(h);bb.append(lb)
    else:removed+=1
   assert keep,(i,a,ub)
   vv=min(bb);ranks[a]=keep;rbd[a]={h:lim for h,lim in zip(keep,bb)}
   if exactbest is None or vv>exactbest:exactbest=vv
  if exactbest is not None:bd=max(bd,min(ob,exactbest/dy-2e-12))
  # Exact rational proof if any exhaustive target rank lower bound reaches feasible objective.
  exact=exactbest is not None and exactbest>=ub
  if exact:bd=ob
  for a in range(m):
   hs=ranks.get(a)
   # Keep tight disjunctions only; broad rank cases use compact exact epigraph.
   direct=hs is not None and len(hs)<=min(36,max(14,k//2+8))
   if direct:
    j0=len(M.c)
    add_target(M,L,U,k,t,a,hs,orders[a])
    # First len(hs) variables are one-hot ranks. Conditional objective lower bounds.
    M.row(dict(enumerate(cf))|{j0+z:-rbd[a][h]/dy for z,h in enumerate(hs)},l=-2e-10)
   else:add_target(M,L,U,k,t,a,None,None)
  for j in allw:
   x=np.isin(np.arange(n),j).astype(float);direct_cut(M,L,U,k,t,x)
  add_greedy(M,L,U,k,t,np.argsort(cf,kind='stable'))
  for a in range(m):add_greedy(M,L,U,k,t,np.argsort(-L[:,a],kind='stable'))
  # Numerical objective bracket; actual objective cutoff depends only on the exact feasible incumbent.
  M.row(dict(enumerate(cf)),l=bd-1e-9,u=ob+1e-9)
  lpiter=0
  if not exact and ob-bd>1e-5:
   for _ in range(3):
    z=getlp(M)
    if not z.success:break
    lpiter+=1
    if z.fun<=ob+1e-7:bd=max(bd,min(ob,z.fun-2e-8))
    direct_cut(M,L,U,k,t,z.x[:n]);add_greedy(M,L,U,k,t,np.argsort(-z.x[:n],kind='stable'))
  result={'status':'exact_rank_bound' if exact else 'closed_by_shared_witness_or_bound','bound':bd,'nodes':0,'time':0.,'cols':len(M.c),'rows':len(M.rows)}
  if not exact and ob-bd>1e-5:
   cap=sec if r.gap>=.002 else max(15,sec*.55)
   result=M.solve(jj,cap,seed=27)
   x=result.pop('x');db=result['bound']
   if x is not None:
    j=np.flatnonzero(x>.5)
    if len(j)==k and score(L,U,j,k)>=t-1e-10 and sum(c[int(a)] for a in j)<ub:
     jj=j;ub=sum(c[int(a)] for a in jj);ob=ub/dy;allw.append(j)
   if np.isfinite(db) and db<=ob+1e-7:bd=max(bd,min(ob,db-2e-8))
  bd=min(bd,ob);gap=ob-bd
  assert gap<=r.gap+1e-7
  out.append(dict(index=int(i),**{z:r[z] for z in KEY},k=k,threshold=t,old_bound=r.outer_bound,old_witness=r.witness,old_gap=r.gap,outer_bound=sg*bd,witness=sg*ob,gap=gap,method='exact_objective_rank_bound' if exact else 'objective_conditioned_rank_lagrange',conditional_score=score(L,U,jj,k),objective_prefix_cuts=ncond,rank_cases_tested=tested,rank_cases_excluded=removed,lp_iterations=lpiter,exact=exact,elapsed=time.monotonic()-st,**result))
  wits.append(dict(index=int(i),selected_ids=';'.join(d.index[jj])))
  stem=f'{f}_{b}_{s}'.replace('.','p')
  pd.DataFrame(out).to_csv(R17/f'results/jobs/{stem}.csv',index=False);pd.DataFrame(wits).to_csv(R17/f'private/jobs/{stem}.csv',index=False);pd.DataFrame(rankcerts).to_csv(R17/f'audit/rank_{stem}.csv',index=False)
  print('R17',i,key,r.metal,r.direction,round(100*r.gap,6),'->',round(100*gap,6),'cut',ncond,'ranks',removed,'/',tested,result['status'],round(time.monotonic()-st,2),flush=True)
 return len(out),sum(z['gap']<=1e-5 for z in out),sum(z['exact'] for z in out)
def main():
 p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=8);p.add_argument('--seconds',type=float,default=42);p.add_argument('--limit',type=int,default=0);a=p.parse_args()
 q=BASE[BASE.gap>1e-5]
 if a.limit:q=q.nlargest(a.limit,'gap')
 tasks=[(key,g.index.tolist(),a.seconds) for key,g in q.groupby(KEY[:3])];tasks.sort(key=lambda t:BASE.loc[t[1],'gap'].sum(),reverse=True)
 print('R17 START',len(q),len(tasks),a.seconds,flush=True)
 with ProcessPoolExecutor(max_workers=a.workers) as ex:
  fs={ex.submit(solve_group,t):t[0] for t in tasks}
  for z in as_completed(fs):
   try:print('GROUP DONE',fs[z],z.result(),flush=True)
   except Exception as e:print('FAILED',fs[z],repr(e),flush=True);raise
if __name__=='__main__':main()
