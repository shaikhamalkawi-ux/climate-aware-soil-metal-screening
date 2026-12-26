"""Ordered-list theorem audit and source-excluded pilot calibration.
All decisions use forecast, rank, disclosed pilot chemistry; chemistry otherwise retrospective."""
from pathlib import Path
import sys,json,math,itertools,hashlib
import numpy as np,pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import Ridge
W=Path(__file__).resolve().parents[2];P=W/'R09';O=P/'results'
sys.path[:0]=[str(W/'R06/code'),str(W/'R07/code'),str(W/'R08/code')]
from pilot import optimize
from paired import pair_lower
from worst_target import sharp
def top(a,k):return np.argsort(-a,kind='stable')[:k]
def D(a,k):return np.sort(a,axis=0)[-k:].sum(0)
def R(Y,j):return Y[j].sum(0)/D(Y,len(j))
def corner(L,U,j):
 z=U.copy();z[j]=L[j];return R(z,j)
def high(L,U,j):
 z=L.copy();z[j]=U[j];return R(z,j)
def readframe(frame):
 if frame in ['FRA','GER','SPA','ITA']:
  d=pd.read_csv(W/'R06/private/GEMAS.csv',dtype={'ID':str});return d[d.COUNTRY==frame].set_index('ID')
 for stage in ['R09','R08','R07','R06']:
  p=W/stage/'private'/f'{frame}.csv'
  if p.exists():return pd.read_csv(p,dtype={'id':str}).set_index('id')
 raise ValueError(frame)
def get(f,g):
 d=readframe(f);m=g.metal.unique().tolist();pivot=lambda v:g.pivot(index='id',columns='metal',values=v).reindex(index=d.index,columns=m).to_numpy()
 return d,m,pivot('predicted_score'),pivot('lower'),pivot('upper'),d[m].to_numpy(float),d.mag.to_numpy(float)
def mathcheck():
 rng=np.random.default_rng(902612);checks=0;nonzero=0
 for n in range(3,9):
  for _ in range(10):
   k=int(rng.integers(1,n));p=np.sort(rng.uniform(.1,2,(n,3)),axis=0);L=np.sort(rng.uniform(.1,2,(n,3)),axis=0);U=L+np.sort(rng.uniform(.1,3,(n,3)),axis=0);j=np.arange(n-k,n)
   for q in itertools.combinations(range(n),k):
    q=np.array(q);assert np.all(R(p,j)>=R(p,q)-1e-12) and np.all(corner(L,U,j)>=corner(L,U,q)-1e-12);checks+=6
 # explicitly nonmonotone: forecast and endpoint order reverses across targets.
 p=np.array([[1.,4.],[3.,3.],[4.,1.]]);j=top(np.array([1.,2.,3.]),1)
 assert R(p,np.array([1])).min()>R(p,j).min()
 # Positive direct certificate despite negative targetwise paired margin.
 Y=np.array([[2.,.8],[1.,1.]]);L=Y*.95;U=Y*1.05;a=np.array([0]);b=np.array([1])
 lb,ub,v,st=sharp(L,U,a,b,2.0);paired=min(pair_lower(L[:,i].copy(),U[:,i].copy(),a,b)[0] for i in range(2))
 grid=[np.array(z).reshape(2,2) for z in itertools.product([0.,.25,.5,.75,1.],repeat=4)]
 gg=[R(L+z*(U-L),a).min()-R(L+z*(U-L),b).min() for z in grid];assert abs(min(gg)-ub)<1e-6 and lb>0 and paired<0 and ub-lb<1e-5
 (O/'theorem_qa.json').write_text(json.dumps(dict(ordered_target_checks=checks,nonmonotone_counterexample=True,synthetic_grid_points=len(grid),synthetic_direct_lower=lb,synthetic_direct_upper=ub,synthetic_paired_min=paired,synthetic_true_grid_min=min(gg)),indent=2));print('math',checks,lb,ub,paired,flush=True)
def audit():
 rows=[];frames={};overlap={'BelgiumParent','AmazonPositive','LaPazAlias','IlorinStation26'}
 for stage,path in [('R06',W/'R06/results'),('R07',W/'R07/results/new_transfer'),('R08',W/'R08/results/new_transfer'),('R09',O/'new_transfer')]:
  ff=pd.read_csv(path/'forecast_private.csv',dtype={'id':str});li=pd.read_csv(path/'frozen_lists_private.csv',dtype={'selected_ids':str})
  for f,g in ff.groupby('frame'):
   d,m,p,L,U,Y,mag=get(f,g);n=len(d);frames[f]=(stage,g)
   # deterministic ascending susceptibility, tied ranks by original specimen order; boundary check uses actual frozen magnetic list.
   order=np.argsort(mag,kind='stable');P0=p[order];L0=L[order];U0=U[order]
   inv=np.sum((np.diff(P0,axis=0)<-1e-10*P0.max(0))|(np.diff(L0,axis=0)<-1e-10*L0.max(0))|(np.diff(U0,axis=0)<-1e-10*U0.max(0)))
   for frac,q in li[(li.frame==f)&li.policy.isin(['magnetic','nominal','robust'])].groupby('budget'):
    z={r.policy:d.index.get_indexer(r.selected_ids.split(';')) for r in q.itertuples()};b=z['magnetic'];k=len(b);o=np.setdiff1d(np.arange(n),b)
    dom=all(np.all(V[b].min(0)>=V[o].max(0)-1e-10*V.max(0)) for V in [p,L,U])
    sameN=set(b)==set(z['nominal']);sameR=set(b)==set(z['robust'])
    if dom:
     assert R(p,b).min()>=R(p,z['nominal']).min()-1e-7 and corner(L,U,b).min()>=corner(L,U,z['robust']).min()-1e-7
    rows.append(dict(stage=stage,frame=f,overlap=f in overlap,budget=frac,n=n,k=k,targets=len(m),adjacent_inversions=int(inv),common_boundary_dominance=bool(dom),nominal_same_set=sameN,robust_same_set=sameR,magnetic_actual=float(R(Y,b).min()),nominal_actual=float(R(Y,z['nominal']).min()),robust_actual=float(R(Y,z['robust']).min())))
 pd.DataFrame(rows).to_csv(O/'rank_audit.csv',index=False);print('rank',pd.DataFrame(rows).groupby('stage')[['common_boundary_dominance','nominal_same_set','robust_same_set']].sum(),flush=True)
 return frames
def balanced(mag,groups,k):
 order=top(mag,len(mag));j=[];used=set()
 for band in np.array_split(order,k):
  z=min(range(len(band)),key=lambda i:(groups[band[i]] in used,abs(i-(len(band)-1)/2),i));q=int(band[z]);j.append(q);used.add(groups[q])
 return np.array(j)
def cheap(L,U,a,b,exact=True):
 # max of same-target sharp lower and independent cross-target lower.
 # For width diagnostics only cheap pair lower; label accordingly.
 d=L[np.setdiff1d(a,b)].sum(0)-U[np.setdiff1d(b,a)].sum(0)
 if exact:pair=np.array([pair_lower(L[:,i].copy(),U[:,i].copy(),a,b)[0] for i in range(L.shape[1])])
 else:pair=np.maximum(-1,np.where(d>=0,d/D(U,len(a)),d/D(L,len(a))))
 aa=corner(L,U,a);bb=high(L,U,b)
 C=np.array([np.delete(bb,i).min() for i in range(len(bb))])
 direct=np.maximum(pair,aa-C).min()
 # actual feasible adverse witness (independent targets can be realized together).
 Y=L.copy();Y[b]=U[b];w=float(R(Y,a).min()-R(Y,b).min())
 assert direct<=w+1e-7
 return float(pair.min()),float(direct),w,bool((d>=-1e-12*np.max(U,axis=0)).all() and (d>1e-12*np.max(U,axis=0)).any())
def pilots(frames):
 history=set(pd.read_csv(W/'R07/results/campaign_scores.csv').query("role=='R06_EXTERNAL'").frame)
 ext=[f for f,(stage,g) in frames.items() if f not in ['FRA','GER','SPA','ITA','BelgiumParent','AmazonPositive','LaPazAlias','IlorinStation26'] and not f.startswith('GEMAS_')]
 cases=[];scores=[];rows=[];sweep=[];listrows=[];checks=0
 for f in sorted(ext):
  stage,g=frames[f];d,m,prior,L,U,Y,mag=get(f,g);n=len(d);groups=d['group'].astype(str).to_numpy() if 'group' in d else np.arange(n).astype(str);rank=(rankdata(mag)-.5)/n;X=np.c_[2*rank-1,(2*rank-1)**2];order=top(mag,n)
  for frac in [.1,.25,.4]:
   k=max(1,min(n-1,int(np.floor(n*frac+.5))))
   if k<6:continue
   for share in [.25,1/3,.5]:
    h=min(k-1,max(4,math.ceil(k*share)));pil=balanced(mag,groups,h);other=np.setdiff1d(np.arange(n),pil)
    def fit(yp):
     pred=np.exp(np.log(prior)+Ridge(alpha=1).fit(X[pil],np.log(yp)-np.log(prior[pil])).predict(X));pred[pil]=yp;return pred
    p=fit(Y[pil]);changed=Y.copy();changed[other]*=37;assert np.array_equal(p,fit(changed[pil]));checks+=1
    b=np.r_[pil,[i for i in order if i not in set(pil)][:k-h]];a,st=optimize(p,D(p,k),k,pil);assert len(set(a))==k and set(pil).issubset(a)
    err=float(np.max(np.abs(np.log(Y[other])-np.log(p[other]))));base=dict(frame=f,stage=stage,calibration_source=f in history,budget=frac,share=share,n=n,k=k,h=h,score=err,solver_status=st)
    scores.append(base);cases.append((base,d,Y,p,pil,other,a,b));listrows.append(dict(**base,pilot_ids=';'.join(d.index[pil]),candidate_ids=';'.join(d.index[a]),baseline_ids=';'.join(d.index[b])))
 sc=pd.DataFrame(scores)
 for base,d,Y,p,pil,other,a,b in cases:
  f=base['frame'];frac=base['budget'];share=base['share'];actual=float(R(Y,a).min()-R(Y,b).min());same=set(a)==set(b)
  for alpha in [.2,.1]:
   z=sc[(sc.calibration_source)&(sc.frame!=f)&(sc.budget==frac)&(sc.share==share)].sort_values('score');M=len(z);j=math.ceil((M+1)*(1-alpha)-1e-12);q=float(z.score.iloc[j-1]) if 1<=j<=M else np.inf
   if not np.isfinite(q):
    rows.append(dict(**base,alpha=alpha,M=M,q=np.nan,covered=None,cell_coverage=None,old_gate=False,direct_gate=False,paired_lower=np.nan,direct_lower=np.nan,witness=np.nan,actual=actual,same=same,old_delta=0,direct_delta=0));continue
   def evaluate(width,exact):
    L=p*np.exp(-width);U=p*np.exp(width);L[pil]=U[pil]=Y[pil];cov=((Y[other]>=L[other])&(Y[other]<=U[other]));pl,dl,w,og=(0.,0.,0.,False) if same else cheap(L,U,a,b,exact);dg=dl>1e-8
    if cov.all():assert dl<=actual+1e-6 and (not dg or actual>=-1e-6)
    return dict(covered=bool(cov.all()),cell_coverage=float(cov.mean()),old_gate=og,direct_gate=dg,paired_lower=pl,direct_lower=dl,witness=w,actual=actual,same=same,old_delta=actual if og else 0.,direct_delta=actual if dg else 0.)
   rows.append(dict(**base,alpha=alpha,M=M,q=q,**evaluate(q,True)))
   if alpha==.2:
    for mult in [.1,.25,.5,1.,1.5]:
     sweep.append(dict(**base,alpha=alpha,M=M,q=q,multiplier=mult,**evaluate(q*mult,False)))
 pd.DataFrame(rows).to_csv(O/'pilot_calibration.csv',index=False);pd.DataFrame(sweep).to_csv(O/'pilot_width_diagnostic.csv',index=False);sc.to_csv(O/'pilot_scores.csv',index=False);pd.DataFrame(listrows).to_csv(O/'pilot_lists_private.csv',index=False)
 (O/'pilot_qa.json').write_text(json.dumps(dict(unassayed_perturbation_checks=checks,conditions=len(cases),source_count=len(ext),historical_calibration_sources=len(history),finite_calibration_rows=int(sum(np.isfinite(x['q']) for x in rows)),diagnostic_rows=len(sweep)),indent=2))
 print('pilot',checks,len(rows),len(sweep),flush=True)
if __name__=='__main__':mathcheck();frames=audit();pilots(frames)
