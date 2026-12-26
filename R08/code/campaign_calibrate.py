"""Retrospective source-level split calibration for local pilots.
No outcome beyond disclosed pilot enters the fitted score or decision. Entire R06
external campaigns are calibration units; new independent campaign scores never
used to calibrate each other. Heterogeneity invalidates unconditional exchangeability claims."""
from pathlib import Path
import sys,json,math,hashlib,os
import numpy as np,pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import Ridge
W=Path(__file__).resolve().parents[2];P=W/'R08';O=P/'results';sys.path.insert(0,str(W/'R06/code'))
from pilot import optimize
from robust import top,denom,ratios
def getframe(f):
 return pd.read_csv(P/'private'/f'{f}.csv',dtype={'id':str}).set_index('id')
from scipy.stats import spearmanr
F1=pd.read_csv(W/'R06/results/forecast_private.csv',dtype={'id':str});F2=pd.read_csv(O/'new_transfer/forecast_private.csv',dtype={'id':str})
F=F2;ledger=pd.read_csv(O/'new_source_ledger.csv');roles=ledger.set_index('frame').role.to_dict()
old=set(F1.frame.unique())-{'FRA','SPA','GER','ITA'}
# No sensitivity replicates used as independent calibration sources.
frames=sorted(set(F.frame));frozen=pd.read_csv(W/'R07/results/campaign_scores.csv');frozen=frozen[frozen.role=='R06_EXTERNAL']
def balanced(mag,groups,k):
 n=len(mag);order=top(mag,n);j=[];used=set()
 for band in np.array_split(order,k):
  # Pick closest rank midpoint; prefer not-yet-used group when available.
  idx=sorted(range(len(band)),key=lambda i:(groups[band[i]] in used,abs(i-(len(band)-1)/2),i))[0];v=int(band[idx]);j.append(v);used.add(groups[v])
 return np.array(j)
def make(f,frac):
 g=F[F.frame==f];d=getframe(f);m=g.metal.unique().tolist();Y=d[m].to_numpy(float);ms=d.mag.to_numpy(float);groups=d.group.astype(str).to_numpy() if 'group' in d else d.block.astype(str).to_numpy()
 prior=g.pivot(index='id',columns='metal',values='predicted_score').reindex(index=d.index,columns=m).to_numpy()
 width=np.log(g.pivot(index='id',columns='metal',values='upper').reindex(index=d.index,columns=m).to_numpy()/prior)[0]
 n=len(d);k=max(1,min(n-1,int(np.floor(n*frac+.5))));h=min(k-1,max(4,math.ceil(k/3))) if k>=6 else 0
 jmag=top(ms,k);jbal=balanced(ms,groups,k)
 order=top(ms,n);rng=np.random.default_rng(int.from_bytes(hashlib.sha256(f'{f}|{frac}|r07'.encode()).digest()[:4],'little'))
 rnd=np.stack([rng.choice(n,k,False) for i in range(1000)])
 rankrandom=np.stack([np.array([rng.choice(z) for z in np.array_split(order,k)]) for i in range(1000)])
 base=dict(frame=f,role=roles.get(f,'R06_EXTERNAL' if f in old else 'R06_COUNTRY'),budget=frac,d=d,m=m,Y=Y,ms=ms,groups=groups,n=n,k=k,h=h,jmag=jmag,jbal=jbal,rnd=rnd,rankrandom=rankrandom,prior=prior,width=width)
 if not h:return base
 pil=balanced(ms,groups,h)
 rank=(rankdata(ms)-.5)/n;X=np.c_[2*rank-1,(2*rank-1)**2]
 def fit(y_p):
  z=np.exp(np.log(prior)+Ridge(alpha=1).fit(X[pil],np.log(y_p)-np.log(prior[pil])).predict(X));z[pil]=y_p;return z
 p=fit(Y[pil]);other=np.setdiff1d(np.arange(n),pil);err=np.abs(np.log(Y[other])-np.log(p[other]))
 changed=Y.copy();changed[other]*=31.;assert np.array_equal(p,fit(changed[pil]))
 b=np.r_[pil,[i for i in order if i not in set(pil)][:k-h]]
 a,st=optimize(p,denom(p,k),k,pil)
 local=np.exp(Ridge(alpha=1).fit(X[pil],np.log(Y[pil])).predict(X));local[pil]=Y[pil];jlocal,stl=optimize(local,denom(local,k),k,pil)
 base.update(pil=pil,p=p,other=other,score=float(err.max()),err=err,b=b,a=a,jlocal=jlocal,solver_status=st,solver_local_status=stl)
 return base
def quant(x,alpha):
 j=int(math.ceil((len(x)+1)*(1-alpha)-1e-12));return np.sort(x)[j-1] if 1<=j<=len(x) else np.inf
def marg(L,U,a,b):
 return L[np.setdiff1d(a,b)].sum(0)-U[np.setdiff1d(b,a)].sum(0)
if __name__=='__main__':
 cases=[make(f,b) for f in frames for b in [.1,.25,.4]]
 score_rows=[dict(frame=c['frame'],role=c['role'],budget=c['budget'],n=c['n'],groups=len(set(c['groups'])),pilot=c['h'],score=c['score']) for c in cases if c['h']]
 pd.DataFrame(score_rows).to_csv(O/'campaign_scores.csv',index=False)
 rows=[];bounds=[];lists=[];checks=0
 for c in cases:
  f,role,frac,n,k,h,d,Y=c['frame'],c['role'],c['budget'],c['n'],c['k'],c['h'],c['d'],c['Y'];den=denom(Y,k)
  def score(j):return float(ratios(Y,j).min())
  ref=score(c['jmag']);r0=Y[c['rnd']].sum(1)/den;r1=Y[c['rankrandom']].sum(1)/den
  def row(pol,actual,**kw):rows.append(dict(frame=f,role=role,budget=frac,n=n,k=k,pilot=h,policy=pol,actual_min=actual,delta_vs_mag=actual-ref,**kw))
  row('magnetic',ref);row('group_rank_balanced',score(c['jbal']));row('random_mean',float(r0.min(1).mean()));row('rank_stratified_random_mean',float(r1.min(1).mean()))
  if not h:continue
  checks+=1;pil,p,other,a,b=c['pil'],c['p'],c['other'],c['a'],c['b'];assert set(pil).issubset(a) and set(pil).issubset(b) and len(set(a))==k and len(set(b))==k
  row('pilot_magnetic',score(b));row('pilot_nominal',score(a));row('pilot_local',score(c['jlocal']))
  for alpha in [.2,.1]:
   candidates=frozen[frozen.budget==frac].to_dict('records')
   z=quant([q['score'] for q in candidates],alpha);finite=np.isfinite(z)
   if finite:
    L=p*np.exp(-z);U=p*np.exp(z);L[pil]=U[pil]=Y[pil]
    cell=((Y[other]>=L[other])&(Y[other]<=U[other]));covered=bool(cell.all());margin=marg(L,U,a,b)
    gate=bool(np.all(margin>=-1e-12*np.max(U,axis=0)) and np.any(margin>1e-12*np.max(U,axis=0)))
    # Candidate's nominal list chosen without held-out truth; conservative paired gate.
    chosen=a if gate else b
    assert not gate or (not covered or np.all(Y[a].sum(0)>=Y[b].sum(0)-1e-8))
    cov=float(cell.mean());allrow=float(cell.all(1).mean());margin_min=float(np.min(margin/denom(U,k)))
   else:chosen=b;gate=False;covered=None;cov=None;allrow=None;margin_min=None
   row(f'gate_{int((1-alpha)*100)}',score(chosen),gate=gate,finite_width=finite)
   bounds.append(dict(frame=f,role=role,budget=frac,n=n,k=k,pilot=h,alpha=alpha,n_calibration=len(candidates),width_log=z if finite else np.nan,finite_width=finite,whole_frame_covered=covered,cell_coverage=cov,row_coverage=allrow,gate=gate,margin_min=margin_min,actual_selected=score(chosen),actual_baseline=score(b),calibration_frames=';'.join(q['frame'] for q in candidates)))
   lists.append(dict(frame=f,budget=frac,alpha=alpha,pilot_ids=';'.join(d.index[pil]),selected_ids=';'.join(d.index[chosen]),baseline_ids=';'.join(d.index[b]),candidate_ids=';'.join(d.index[a])))
  print('pilot',f,frac,'k',k,flush=True)
 pd.DataFrame(rows).to_csv(O/'campaign_pilot_policies.csv',index=False);pd.DataFrame(bounds).to_csv(O/'campaign_calibration.csv',index=False);pd.DataFrame(lists).to_csv(O/'campaign_lists_private.csv',index=False)
 (O/'campaign_qa.json').write_text(json.dumps(dict(cases=len(cases),pilot_eligible=checks,unassayed_outcome_perturbation_checks=checks,source_calibration_records=len(bounds)),indent=2))
