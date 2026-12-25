"""Sharp interval paired differences and compact robust-family formulation.
No record-level data needed for math-only test."""
import sys,json,itertools
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
from scipy.sparse import lil_matrix,csr_matrix
W=Path(__file__).resolve().parents[2];P=W/'R07';sys.path.insert(0,str(W/'R06/code'))
from robust import robust_ratios
def top(a,k):return np.sort(np.asarray(a))[-k:].sum()
def pair_lower(l,u,S,B):
 l=np.array(l,float);u=np.array(u,float);n=len(l);k=len(S)
 assert k==len(B) and len(set(S))==k and len(set(B))==k and 1<=k<=n and np.all(l>0) and np.all(u>=l)
 c=np.zeros(n);c[S]+=1;c[B]-=1
 scale=max(u);l/=scale;u/=scale
 dmin=float(np.dot(c,np.where(c>0,l,u)))
 if dmin>=0:
  y=np.where(c>0,l,u);v=float(c@y/top(y,k));return v,y*scale,'corner'
 # w=y/D_k(y), lambda and excess variables, tau=1/D. Maximize -c*w.
 # index: w(0..n-1),tau(n),lambda(n+1),h(n+2..)
 N=2*n+2;A=lil_matrix((3*n+1,N));b=np.zeros(3*n+1)
 for i in range(n):
  A[i,i]=1;A[i,n]=-u[i]
  A[n+i,i]=-1;A[n+i,n]=l[i]
  A[2*n+i,i]=1;A[2*n+i,n+1]=-1;A[2*n+i,n+2+i]=-1
 A[3*n,n+1]=k;A[3*n,n+2:]=1;b[-1]=1
 obj=np.r_[c,np.zeros(n+2)]
 res=linprog(obj,A_ub=A.tocsr(),b_ub=b,bounds=(0,None),method='highs')
 assert res.success and res.x[n]>0
 y=res.x[:n]/res.x[n];v=float(c@y/top(y,k))
 assert np.all(y>=l-1e-7) and np.all(y<=u+1e-7) and abs(v-res.fun)<1e-7,(v,res.fun)
 return v,y*scale,'LP'
def family_matrix(l,u,k,t):
 """Exact extended linear formulation with k lambda + sum h top-k epigraph."""
 l=np.asarray(l,float);u=np.asarray(u,float);n,m=l.shape
 scale=u.max(0);l=l/scale;u=u/scale
 N=n+m*(n+1);A=lil_matrix((1+m*(n+1),N));lb=np.full(A.shape[0],-np.inf);ub=np.zeros(A.shape[0]);A[0,:n]=1;lb[0]=ub[0]=k
 for j in range(m):
  k0=1+j*(n+1);lam=n+j*(n+1);hh=lam+1
  # upper_i + (lower_i-upper_i)x_i <= lambda+h_i
  for i in range(n):
   A[k0+i,i]=l[i,j]-u[i,j];A[k0+i,lam]=-1;A[k0+i,hh+i]=-1;ub[k0+i]=-u[i,j]
  A[k0+n,:n]=-l[:,j];A[k0+n,lam]=t*k;A[k0+n,hh:hh+n]=t
 return A.tocsr(),lb,ub,np.r_[np.ones(n),np.full(N-n,np.inf)]
def math_check():
 rng=np.random.default_rng(712);cases=0;grid=0;lp=0;family=0
 for n in range(3,8):
  for _ in range(12):
   k=int(rng.integers(1,n+1));S=rng.choice(n,k,False);B=rng.choice(n,k,False);l=rng.uniform(.1,3,n);u=l+rng.uniform(.01,4,n)
   v,y,kind=pair_lower(l,u,S,B);h,_,_=pair_lower(l,u,B,S);lp+=kind=='LP'
   c=np.zeros(n);c[S]+=1;c[B]-=1
   grids=np.array(list(itertools.product([0,.5,1],repeat=n)));z=l+grids*(u-l);a=(z@c)/np.sort(z,axis=1)[:,-k:].sum(1)
   assert a.min()>=v-1e-8 and a.max()<=-h+1e-8 and abs(c@y/top(y,k)-v)<1e-7
   grid+=len(a);cases+=1
  L=rng.uniform(.1,2,(n,3));U=L+rng.uniform(.1,2,(n,3));k=max(1,n//2);sets=list(itertools.combinations(range(n),k));values=[robust_ratios(L,U,np.array(j)).min() for j in sets]
  for t in [0,float(np.median(values)),float(max(values))+.0001]:
   # enumerate every candidate; solve feasibility via compact LP fixing x
   A,lb,ub,upper=family_matrix(L,U,k,t);N=A.shape[1]
   for j,v in zip(sets,values):
    lo=np.zeros(N);hi=upper.copy();q=np.zeros(n);q[list(j)]=1;lo[:n]=hi[:n]=q
    R=milp(np.zeros(N),bounds=Bounds(lo,hi),constraints=LinearConstraint(A,lb,ub))
    assert (R.status==0)==(v>=t-1e-8),(v,t,R.status)
    family+=1
 return dict(paired_synthetic_cases=cases,grid_evaluations=grid,negative_LP_cases=int(lp),compact_family_checks=family)
def getframe(f):
 if f in ['FRA','SPA','GER','ITA']:
  d=pd.read_csv(W/'R06/private/GEMAS.csv',dtype={'ID':str});d=d[d.COUNTRY==f].copy();d['id']=d.ID.astype(str);return d.set_index('id')
 p=P/'private'/f'{f}.csv'
 if not p.exists():p=W/'R06/private'/f'{f}.csv'
 return pd.read_csv(p,dtype={'id':str}).set_index('id')
def full_audit():
 rows=[];checks=0
 for source in [W/'R06/results',P/'results/new_transfer']:
  fc=pd.read_csv(source/'forecast_private.csv',dtype={'id':str});li=pd.read_csv(source/'frozen_lists_private.csv',dtype={'selected_ids':str});sel=li[li.policy.isin(['magnetic','nominal','robust'])]
  for frame,g in fc.groupby('frame'):
   d=getframe(frame);m=g.metal.unique().tolist()
   pivot=lambda c:g.pivot(index='id',columns='metal',values=c).reindex(index=d.index,columns=m).to_numpy()
   L=pivot('lower');U=pivot('upper');Y=d[m].to_numpy(float);assert np.isfinite(L).all()
   for budget,q in sel[sel.frame==frame].groupby('budget'):
    q=q.set_index('policy');js={p:np.array([d.index.get_loc(i) for i in q.loc[p,'selected_ids'].split(';')]) for p in ['magnetic','nominal','robust']}
    B=js['magnetic']
    for pol in ['nominal','robust']:
     S=js[pol];k=len(S)
     for j,metal in enumerate(m):
      lo,_,typ=pair_lower(L[:,j],U[:,j],S,B);nhi,_,typ2=pair_lower(L[:,j],U[:,j],B,S);hi=-nhi
      actual=(Y[S,j].sum()-Y[B,j].sum())/top(Y[:,j],k)
      assert lo<=hi+1e-8 and lo>=-1-1e-8 and hi<=1+1e-8
      rows.append(dict(frame=frame,budget=budget,policy=pol,metal=metal,k=k,lower=lo,upper=hi,actual=actual,lower_method=typ,upper_method=typ2));checks+=1
 pd.DataFrame(rows).to_csv(P/'results/paired_sharp.csv',index=False)
 return checks
if __name__=='__main__':
 qa=math_check()
 if '--math-only' not in sys.argv:qa['real_pair_target_checks']=full_audit()
 print(qa,flush=True)
 if '--math-only' not in sys.argv:(P/'results/paired_qa.json').write_text(json.dumps(qa,indent=2))
