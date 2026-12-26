"""Sharp worst-target *difference* under independent target boxes.
Exact MILP representation; time-capped numerical brackets. Public data-free test possible.
"""
from pathlib import Path
import numpy as np,pandas as pd,sys,json,itertools
from scipy.optimize import milp,linprog,LinearConstraint,Bounds
from scipy.sparse import lil_matrix
W=Path(__file__).resolve().parents[2];P=W/'R08';O=P/'results';sys.path.insert(0,str(W/'R07/code'))
from paired import pair_lower
def top(x,k):return np.sort(x,axis=0)[-k:].sum(0)
def ratio(y,j,k):return y[j].sum(0)/top(y,k)
def one(l,u,S,B,C,k,limit=1.2):
 n=len(l);scale=u.max();l=l/scale;u=u/scale
 # w n, tau 1, lambda 1, h n, z n, q 1.
 tt=n;la=n+1;hh=n+2;zz=2*n+2;qq=3*n+2;N=qq+1
 A=[];lo=[];hi=[]
 def add(items,a=-np.inf,b=np.inf):
  r=np.zeros(N)
  for i,v in items:r[i]+=v
  A.append(r);lo.append(a);hi.append(b)
 for i in range(n):
  add([(i,1),(tt,-u[i])],b=0);add([(i,1),(tt,-l[i])],a=0)
  # z=1: w>=lambda and h=w-lambda. z=0: w<=lambda and h=0.
  add([(i,1),(la,-1),(zz+i,-1)],b=0)
  add([(la,1),(i,-1),(zz+i,1)],b=1)
  add([(hh+i,1),(i,-1),(la,1)],a=0)
  add([(hh+i,1),(i,-1),(la,1),(zz+i,1)],b=1)
  add([(hh+i,1),(zz+i,-1)],b=0)
 add([(zz+i,1) for i in range(n)],a=k,b=k)
 add([(la,k)]+[(hh+i,1) for i in range(n)],a=1,b=1)
 add([(i,1) for i in S]+[(i,-1) for i in B]+[(qq,-1)],b=0)
 add([(i,1) for i in S]+[(qq,-1)],b=C)
 low=np.zeros(N);up=np.ones(N);low[tt]=1/top(u,k);up[tt]=1/top(l,k);low[qq]=-1
 c=np.zeros(N);c[qq]=1;integrality=np.zeros(N);integrality[zz:zz+n]=1
 ans=milp(c,integrality=integrality,bounds=Bounds(low,up),constraints=LinearConstraint(np.array(A),lo,hi),options={'time_limit':limit,'mip_rel_gap':1e-7})
 # Feasible fallback corners independent of MILP output.
 ys=np.array([l,u,np.where(np.isin(np.arange(n),S),l,u),np.where(np.isin(np.arange(n),B),u,l)])
 if ans.x is not None:
  v=ans.x[:n]/ans.x[tt]
  if np.all(v>=l-1e-6) and np.all(v<=u+1e-6):ys=np.vstack([ys,np.clip(v,l,u)])
 vals=np.array([float(ratio(v,S,k)-min(ratio(v,B,k),C)) for v in ys]);j=vals.argmin()
 # Independent analytic lower bound from two terms.
 pa=pair_lower(l.copy(),u.copy(),S,B)[0];pl=ratio(np.where(np.isin(np.arange(n),S),l,u),S,k)-C
 bound=max(pa,pl)
 db=getattr(ans,'mip_dual_bound',None)
 if db is not None and np.isfinite(db):bound=max(bound,db-2e-7)
 v=ys[j]*scale;return min(bound,vals[j]),vals[j],v,ans.status
def sharp(L,U,S,B,limit=1.2):
 k=len(S);M=L.shape[1];n=len(L);idx=np.arange(n);corn= L.copy();corn[B,:]=U[B,:];bestB=ratio(corn,B,k)
 lows=[];upps=[];states=[];witness=[]
 for a in range(M):
  C=float(np.min(np.delete(bestB,a))) if M>1 else 1.
  low,up,v,st=one(L[:,a],U[:,a],S,B,C,k,limit);Y=corn.copy();Y[:,a]=v
  # Candidate min over all targets can be smaller than R_a; gives an actual full-box witness.
  actual=float(ratio(Y,S,k).min()-ratio(Y,B,k).min());assert actual<=up+2e-7
  lows.append(low);upps.append(actual);states.append(st);witness.append(Y)
 j=int(np.argmin(upps));return min(lows),upps[j],witness[j],states
def check():
 rng=np.random.default_rng(928);checks=0
 for _ in range(12):
  n=5;k=2;m=3;L=rng.uniform(.1,2,(n,m));U=L*rng.uniform(1,3,(n,m));S=np.array([0,1]);B=np.array([1,2]);low,up,Y,st=sharp(L,U,S,B)
  assert low<=up+5e-7 and up-low<3e-6,(low,up,st)
  for _ in range(200):
   v=rng.uniform(L,U);delta=ratio(v,S,k).min()-ratio(v,B,k).min();assert delta>=low-5e-7;checks+=1
  assert np.max(np.abs(Y-np.clip(Y,L,U)))<1e-6
 return checks
if __name__=='__main__':
 test=check();print('test',test,flush=True)
 if '--math-only' in sys.argv:sys.exit(0)
 fc=pd.read_csv(O/'new_transfer/forecast_private.csv',dtype={'id':str});c=pd.read_csv(O/'campaign_calibration.csv');li=pd.read_csv(O/'campaign_lists_private.csv');out=[];wits=[]
 # Reproduce pilot p and calibration using the exact predeclared code, no changes.
 sys.path.insert(0,str(P/'code'));import campaign_calibrate as cc
 for r in li[li.alpha==.2].itertuples():
  d=cc.make(r.frame,r.budget);n=d['n'];k=d['k'];S=d['a'];B=d['b'];yp=d['Y'];h=d['h'];p=d['p'];pilot=d['pil'];q=c[(c.frame==r.frame)&(c.budget==r.budget)&(c.alpha==.2)].iloc[0]
  if not q.finite_width:continue
  L=p*np.exp(-q.width_log);U=p*np.exp(q.width_log);L[pilot]=U[pilot]=yp[pilot]
  if set(S)==set(B):lb=ub=0.;Y=L.copy();states=[0]*len(d['m'])
  else:lb,ub,Y,states=sharp(L,U,S,B)
  actual=float(ratio(yp,S,k).min()-ratio(yp,B,k).min())
  lower_pair=min(pair_lower(L[:,j].copy(),U[:,j].copy(),S,B)[0] for j in range(L.shape[1]))
  assert lb>=lower_pair-1e-6 and lb<=ub+1e-6
  if q.whole_frame_covered:assert lb<=actual+1e-6
  out.append(dict(frame=r.frame,budget=r.budget,k=k,alpha=.2,lower_bound=lb,feasible_witness=ub,gap=ub-lb,paired_min_bound=lower_pair,actual=actual,whole_frame_covered=q.whole_frame_covered,statuses=';'.join(map(str,states))))
  for i,j in enumerate(d['d'].index):
   for a,m in enumerate(d['m']):wits.append(dict(frame=r.frame,budget=r.budget,id=j,metal=m,witness=Y[i,a],lower=L[i,a],upper=U[i,a]))
  print(r.frame,r.budget,lb,ub,actual,flush=True)
 pd.DataFrame(out).to_csv(O/'worst_target_delta.csv',index=False);pd.DataFrame(wits).to_csv(O/'worst_target_witnesses_private.csv',index=False)
 (O/'worst_target_qa.json').write_text(json.dumps({'random_box_checks':test,'cases':len(out),'exact_within_1e-5':sum(x['gap']<=1e-5 for x in out)},indent=2))
