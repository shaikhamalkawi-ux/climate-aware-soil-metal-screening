"""Second pass for residual cases: general endpoint breakpoint bounds, including
overlapping intervals. Exact integer verification of each retained or rejected breakpoint;
numerical optimization of the strengthened compact epigraph."""
from refine import *
def min_partition(v,P,T,k,lo,hi):
 # unconstrained optimum, projected onto feasible selected cardinality interval.
 p=sorted(v[int(i)] for i in P);u=sorted(v[int(i)] for i in T)
 ps=[0];us=[0]
 for z in p:ps.append(ps[-1]+z)
 for z in u:us.append(us[-1]+z)
 return min(ps[q]+us[k-q] for q in range(lo,hi+1))
def lambda_case(c,cf,dy,l,u,k,tq,lam,ub):
 n=len(l);A=np.array([i for i in range(n) if u[i]>lam>=l[i]],int); Ac=np.setdiff1d(np.arange(n),A)
 B={i for i in range(n) if u[i]>=lam>l[i]};aa=set(A.tolist())
 low=max(0,k-len(Ac),sum(v>lam for v in u)-k)
 high=min(k,len(A),sum(v>=lam for v in u)-k+len(aa-B))
 if low>high:return None
 cheap=min_partition(c,A,Ac,k,low,high)
 # largest possible objective-improving score uses top-k epigraph at this breakpoint.
 if cheap>ub:return (Q(cheap),low,high,A,0.)
 nt,dt=tq.numerator,tq.denominator
 w=[dt*l[i]+nt*(max(0,u[i]-lam)-max(0,l[i]-lam)) for i in range(n)]
 rhs=nt*(k*lam+sum(max(0,v-lam) for v in u));dw=dt*sum(sorted(u,reverse=True)[:k])
 # Relax the second tied-count constraint conservatively; exact Lagrange bound over first partition.
 wf=np.array([v/dw for v in w]);rf=rhs/dw
 def ev(g):
  v=cf-g*wf;pa=A[np.argsort(v[A],kind='stable')];ta=Ac[np.argsort(v[Ac],kind='stable')]
  vp=np.r_[0.,np.cumsum(v[pa])];vt=np.r_[0.,np.cumsum(v[ta])]
  qs=np.arange(low,high+1);q=int(qs[np.argmin(vp[qs]+vt[k-qs])]);j=np.r_[pa[:q],ta[:k-q]]
  return float(v[j].sum()+g*rf),float(rf-wf[j].sum())
 g0,d0=ev(0);best=(g0,0.)
 if d0>1e-12:
  left=0.;right=1.
  for _ in range(12):
   val,der=ev(right)
   if val>best[0]:best=(val,right)
   if der<=0 or right>=2048:break
   left=right;right*=2
  for _ in range(11):
   mid=(left+right)/2;val,der=ev(mid)
   if val>best[0]:best=(val,mid)
   if der>0:left=mid
   else:right=mid
 # Rational replay of the candidate multiplier on original finite decimal inputs.
 mult=Q(float(best[1])).limit_denominator(1000000)*Q(dy,dw);a,bb=mult.numerator,mult.denominator
 v=[bb*z-a*w1 for z,w1 in zip(c,w)]
 lb=Q(min_partition(v,A,Ac,k,low,high)+a*rhs,bb)
 return (max(lb,Q(cheap)),low,high,A,best[1])
def solve_one(task):
 r,ids,all_ids,sec=task;i=int(r['index']);f,b,s=[r[q] for q in KEY[:3]];k=int(r['k']);tq=Q(AS.loc[i,'threshold']);t=float(tq)
 st=time.monotonic();d,ms,L,U,prefix,rank,orders,_,fi,fo=setup_group(f,k,tq);_,_,LL,UU=input_frame(f);n,m=L.shape
 col=ms.index(r['metal']);sig=1 if r['direction']=='min' else -1;y=intvec(d[r['metal']]);dy=sum(sorted(y,reverse=True)[:k]);c=[sig*z for z in y];cf=np.asarray(c,dtype=float)/dy
 allw=[d.index.get_indexer(x.split(';')) for x in all_ids];jj=min(allw,key=lambda j:sum(c[int(a)] for a in j));ub=sum(c[int(a)] for a in jj);ob=ub/dy;bd=sig*r['outer_bound']
 assert score(L,U,jj,k)>=t-1e-10
 M=Model(cf,k);pool={}
 for p,q in prefix:
  P=tuple(sorted(map(int,p)));pool[P]=[max(q,pool.get(P,[0,0])[0]),min(k,len(P))]
 # Include all exact-conditioned counts in both endpoint orders (for overlapping) and objective.
 ps=[np.argsort(-L[:,a],kind='stable') for a in range(m)]+[np.argsort(-U[:,a],kind='stable') for a in range(m)]+[np.argsort(cf,kind='stable')]
 nc=0
 for p in ps:
  for P,lo,hi in conditioned_prefix(c,p,k,ub):
   old=pool.get(P,[max(0,k-(n-len(P))),min(k,len(P))]);new=[max(lo,old[0]),min(hi,old[1])]
   nc+=new!=old;pool[P]=new
 for P,(lo,hi) in pool.items():
  assert lo<=hi
  M.row(dict.fromkeys(P,1.),lo,hi)
  if lo==len(P):
   for j in P:M.lo[j]=1
  if hi==0:
   for j in P:M.up[j]=0
 cases=[];nkeep=0;nbreak=0;ngap=0;exact=False
 for a,metal in enumerate(ms):
  raw,D=exact_ints(list(LL[metal])+list(UU[metal]));l=raw[:n];u=raw[n:];sc=sum(sorted(u,reverse=True)[:k])
  keep=[];bb=[]
  # kth largest value is an endpoint. All impossible breakpoints explicitly checked.
  for lam in sorted(set(l+u)):
   z=lambda_case(c,cf,dy,l,u,k,tq,lam,ub)
   nbreak+=1
   if z is None:
    cases.append(dict(index=i,metal=metal,breakpoint=str(lam),excluded=True,reason='count_infeasible'));continue
   bound,lo,hi,A,mult=z;ex=math.ceil(bound)>ub
   cases.append(dict(index=i,metal=metal,breakpoint=str(lam),excluded=ex,reason='exact_lagrange',bound_num=str(bound.numerator),bound_den=str(bound.denominator),cutoff=str(ub),objective_den=str(dy),multiplier=mult,qlo=lo,qhi=hi))
   if not ex:keep.append(lam);bb.append(math.ceil(bound))
  assert keep,(i,metal)
  nkeep+=len(keep);lb=min(bb);bd=max(bd,min(ob,lb/dy-2e-12));exact|=lb>=ub
  # General epigraph with continuous lambda bounded by surviving exact breakpoints.
  # Since any integer list has a kth endpoint, some optimal lambda is in this range.
  lam=M.var(float(min(keep)/sc),float(max(keep)/sc));zz=[M.var(0,float(U[j,a])) for j in range(n)]
  for j,z in enumerate(zz):M.row({j:L[j,a]-U[j,a],lam:-1.,z:-1.},u=-U[j,a]+1e-11)
  M.row(dict(enumerate(L[:,a]))|{lam:-t*k}|{z:-t for z in zz},l=-1e-11)
  # Uniform rank count cuts at each boundary, exact for all retained candidates.
  lo_v=min(keep);hi_v=max(keep)
  AA=[j for j in range(n) if u[j]>hi_v>=l[j]];BB=[j for j in range(n) if u[j]>=lo_v>l[j]]
  M.row(dict.fromkeys(AA,1.),l=sum(z>hi_v for z in u)-k);M.row(dict.fromkeys(BB,1.),u=sum(z>=lo_v for z in u)-k)
  # For narrow surviving lists, selector-strengthened exact breakpoint formulation.
  if len(keep)<=45:
   dv=[M.var(z=1) for z in keep];M.row(dict.fromkeys(dv,1.),1,1)
   M.row({lam:1.}|{q:-v/sc for q,v in zip(dv,keep)},0,0)
   M.row(dict(enumerate(cf))|{q:-h/dy for q,h in zip(dv,bb)},l=-2e-10)
   # When a breakpoint is chosen, exact counts for ties and strict values.
   for ell,q in zip(keep,dv):
    A=[j for j in range(n) if u[j]>ell>=l[j]];B=[j for j in range(n) if u[j]>=ell>l[j]]
    low=sum(v>ell for v in u)-k;high=sum(v>=ell for v in u)-k
    natural=max(0,k-(n-len(A)));nat_hi=min(k,len(B))
    if low>natural:M.row(dict.fromkeys(A,1.)|{q:float(natural-low)},l=natural)
    if high<nat_hi:M.row(dict.fromkeys(B,1.)|{q:float(nat_hi-high)},u=nat_hi)
   ngap+=1
 for j in allw:
  direct_cut(M,L,U,k,t,np.isin(np.arange(n),j).astype(float));add_greedy(M,L,U,k,t,np.r_[j,np.setdiff1d(np.arange(n),j)])
 add_greedy(M,L,U,k,t,np.argsort(cf,kind='stable'))
 if exact:bd=ob
 M.row(dict(enumerate(cf)),l=bd-1e-9,u=ob+1e-9)
 count=0
 if not exact and ob-bd>1e-5:
  for _ in range(6):
   z=getlp(M)
   if not z.success:break
   count+=1
   if z.fun<=ob+1e-7:bd=max(bd,min(ob,z.fun-2e-8))
   direct_cut(M,L,U,k,t,z.x[:n]);add_greedy(M,L,U,k,t,np.argsort(-z.x[:n],kind='stable'))
 result=dict(status='exact_breakpoint' if exact else 'closed_by_bound',bound=bd,nodes=0,time=0.,cols=len(M.c),rows=len(M.rows))
 if not exact and ob-bd>1e-5:
  result=M.solve(jj,sec,seed=177);x=result.pop('x');db=result['bound']
  if x is not None:
   j=np.flatnonzero(x>.5)
   if len(j)==k and score(L,U,j,k)>=t-1e-10 and sum(c[a] for a in j)<ub:jj=j;ub=sum(c[a] for a in j);ob=ub/dy
  if np.isfinite(db) and db<=ob+1e-7:bd=max(bd,min(ob,db-2e-8))
 bd=min(bd,ob);gap=ob-bd
 assert gap<=r['gap']+1e-7
 ans=dict(index=i,**{q:r[q] for q in KEY},k=k,threshold=t,old_bound=r['outer_bound'],old_witness=r['witness'],old_gap=r['gap'],outer_bound=sig*bd,witness=sig*ob,gap=gap,method='exact_breakpoint_bound' if exact else 'general_breakpoint_refinement',conditional_score=score(L,U,jj,k),objective_prefix_cuts=nc,breakpoint_cases=nbreak,retained_breakpoints=nkeep,rank_selectors=ngap,lp_iterations=count,exact=exact,elapsed=time.monotonic()-st,**result)
 pd.DataFrame([ans]).to_csv(R17/f'results/second/{i}.csv',index=False);pd.DataFrame([dict(index=i,selected_ids=';'.join(d.index[jj]))]).to_csv(R17/f'private/second/{i}.csv',index=False);pd.DataFrame(cases).to_csv(R17/f'audit/breakpoint_{i}.csv',index=False)
 print('SECOND',i,'gap pp',100*r['gap'],'->',100*gap,'breakpoints',nkeep,'/',nbreak,result['status'],flush=True)
 return ans
def main():
 p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);p.add_argument('--seconds',type=float,default=95);p.add_argument('--indices',nargs='*',type=int);a=p.parse_args()
 x=pd.concat([pd.read_csv(p) for p in sorted((R17/'results/jobs').glob('*.csv'))]);w=pd.concat([pd.read_csv(p,dtype={'selected_ids':str}) for p in sorted((R17/'private/jobs').glob('*.csv'))])
 z=x.merge(w,on='index');q=z[z.gap>1e-5]
 if a.indices:q=q[q['index'].isin(a.indices)]
 tasks=[]
 for r in q.to_dict('records'):
  allg=BASE[(BASE.frame==r['frame'])&(BASE.budget==r['budget'])&(BASE.slack_relative==r['slack_relative'])]
  # Both baseline and first-pass family incumbents.
  ids=WB.loc[allg.index,'selected_ids'].tolist()+z[z['index'].isin(allg.index)].selected_ids.tolist();tasks.append((r,r['selected_ids'],ids,a.seconds))
 (R17/'results/second').mkdir(exist_ok=True);(R17/'private/second').mkdir(exist_ok=True)
 print('R17 second',len(tasks),flush=True)
 with ProcessPoolExecutor(max_workers=a.workers) as e:
  for f in as_completed([e.submit(solve_one,t) for t in tasks]):print('SECOND DONE',f.result()['index'],flush=True)
if __name__=='__main__':main()
