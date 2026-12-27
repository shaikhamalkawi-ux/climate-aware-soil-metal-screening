"""Alternative compact-only feasibility test at an improvement of 1e-5.
No use of inherited objective outer bounds, rank selectors, or first-pass duals.
Same HiGHS backend, so this is not a solver-independent exact proof."""
from refine import *
import math
R=ROOT/'R17'
B=pd.read_csv(R/'results/robust_brackets.csv')
W=pd.read_csv(R/'private/robust_witnesses.csv',dtype={'selected_ids':str})
def solve_target(i):
 r=B.loc[i];f,b,s=[r[z] for z in KEY[:3]];k=int(r.k);tq=Q(AS.loc[i,'threshold']);t=float(tq)
 d,ms,L,U,prefix,rank,orders,audit,fi,fo=setup_group(f,k,tq);_,_,LL,UU=input_frame(f);n,m=L.shape
 sg=1 if r.direction=='min' else -1;col=ms.index(r.metal);y=intvec(d[r.metal]);dy=sum(sorted(y,reverse=True)[:k]);c=[sg*v for v in y];cf=np.asarray(c,dtype=float)/dy
 j=d.index.get_indexer(W.loc[i,'selected_ids'].split(';'));cut=math.floor(sum(c[a] for a in j)-Q(dy,100000));M=Model(np.zeros(n),k)
 # If count partition already excludes all lists, independent exact objective-count certificate.
 if sum(sorted(c)[:k])>cut:return dict(index=i,status='integer_cardinality_infeasible',verified=True,time=0,nodes=0)
 pool={}
 for p,q in prefix:
  P=tuple(sorted(map(int,p)));pool[P]=[max(q,pool.get(P,[0,0])[0]),min(k,len(P))]
 try:
  for p in [np.argsort(-L[:,a],kind='stable') for a in range(m)]+[np.argsort(cf,kind='stable')]:
   for P,lo,hi in conditioned_prefix(c,p,k,cut):
    old=pool.get(P,[max(0,k-(n-len(P))),min(k,len(P))]);pool[P]=[max(lo,old[0]),min(hi,old[1])]
 except AssertionError:
  return dict(index=i,status='integer_prefix_infeasible',verified=True,time=0,nodes=0)
 for P,(lo,hi) in pool.items():
  if lo>hi:return dict(index=i,status='integer_prefix_conflict',verified=True,time=0,nodes=0)
  M.row(dict.fromkeys(P,1.),lo,hi)
 # Retain exact prior rank and breakpoint screening certificates, but no rank variables.
 stem=f'{f}_{b}_{s}'.replace('.','p');ranks=pd.read_csv(R/f'audit/rank_{stem}.csv',dtype={'bound_num':str,'bound_den':str,'incumbent':str});ranks=ranks[ranks['index']==i]
 bpfile=R/f'audit/breakpoint_{i}.csv';bp=pd.read_csv(bpfile,dtype=str) if bpfile.exists() else pd.DataFrame()
 for a,metal in enumerate(ms):
  lo=0.;hi=float(U[:,a].max())
  q=ranks[(ranks.metal==metal)&(~ranks.excluded)]
  if not q.empty:
   assert all(int(x)>=cut for x in q.incumbent)
   p=orders[a];vals=[float(U[p[int(h)-1],a]) for h in q.h]
   lo=max(lo,min(vals));hi=min(hi,max(vals))
  if not bp.empty:
   raw=toints_local(list(LL[metal])+list(UU[metal]));sc=sum(sorted(raw[n:],reverse=True)[:k]);z=bp[(bp.metal==metal)&(bp.excluded=='False')]
   assert len(z)>0 and all(int(x)>=cut for x in z.cutoff)
   vals=[int(v)/sc for v in z.breakpoint];lo=max(lo,min(vals));hi=min(hi,max(vals))
  lam=M.var(max(0.,lo-1e-12),hi+1e-12);zz=[M.var(0,float(U[b,a])) for b in range(n)]
  for b,z in enumerate(zz):M.row({b:L[b,a]-U[b,a],lam:-1.,z:-1.},u=-U[b,a]+1e-11)
  M.row(dict(enumerate(L[:,a]))|{lam:-t*k}|{z:-t for z in zz},l=-1e-11)
 M.row(dict(enumerate(cf)),u=cut/dy+1e-11)
 # Objective is feasibility; never force previous numerical outer bound.
 ans=M.solve(j,45,seed=71);ans.pop('x',None)
 return dict(index=i,verified=ans['status'].endswith('kInfeasible'),**ans)
def toints_local(vals):return exact_ints(vals)[0]
if __name__=='__main__':
 ids=BASE.nlargest(10,'gap').index.tolist();out=[]
 with ProcessPoolExecutor(max_workers=8) as e:
  for z in as_completed([e.submit(solve_target,int(i)) for i in ids]):
   row=z.result();out.append(row);print(row,flush=True)
   pd.DataFrame(out).to_csv(R/'audit/independent_dual_checks.csv',index=False)
 print('VERIFIED',sum(x['verified'] for x in out),'/',len(out),flush=True)
