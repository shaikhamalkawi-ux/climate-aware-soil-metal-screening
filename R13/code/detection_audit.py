"""R13 retrospective evaluation; run from directory containing extracted archive stages.
Raw/ID-level results are PRIVATE; public export is frame-level summaries or pooled results."""
from pathlib import Path
import hashlib,json,time,math
import numpy as np,pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csr_matrix
W=Path(__file__).resolve().parents[2]
O=W/'R13/results'; PR=W/'R13/private'
paths={'R06':W/'R07/R06','R07':W/'R07/R07','R08':W/'R08/R08','R09':W/'R09/R09'}
audit=pd.read_csv(paths['R09']/'results/rank_audit.csv')
audit=audit[~audit.overlap]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read_frame(f):
 if f in ['FRA','GER','SPA','ITA']:
  d=pd.read_csv(paths['R06']/'private/GEMAS.csv',dtype={'ID':str});d=d[d.COUNTRY==f].set_index('ID');d=d.assign(group=d.block)
  return d
 for a in ['R09','R08','R07','R06']:
  p=paths[a]/'private'/f'{f}.csv'
  if p.exists():return pd.read_csv(p,dtype={'id':str}).set_index('id')
 raise ValueError(f)
def load_frozen():
 cached={}
 for stage,p in paths.items():
  p=p/'results' if stage=='R06' else p/'results/new_transfer'
  cached[stage]=(pd.read_csv(p/'forecast_private.csv',dtype={'id':str}),pd.read_csv(p/'frozen_lists_private.csv',dtype={'selected_ids':str}))
 for f,ag in audit.groupby('frame',sort=True):
  stage=ag.stage.iloc[0];ff,li=cached[stage];g=ff[ff.frame==f];d=read_frame(f)
  m=g.metal.unique().tolist(); y=d[m].to_numpy(float); n=len(d)
  assert d.index.is_unique and np.isfinite(y).all() and (y>0).all()
  assert set(g.id)==set(d.index) and len(g)==n*len(m) and n==int(ag.n.iloc[0])
  mag=d.mag.to_numpy(float); order=np.argsort(-mag,kind='stable'); groups=d.group.astype(str).to_numpy() if 'group' in d else np.arange(n).astype(str)
  def ids(s,k):
   j=d.index.get_indexer(s.split(';'));assert len(j)==k and len(set(j))==k and (j>=0).all(),(f,k,s)
   return j
  lists={}
  for r in li[(li.frame==f)&li.policy.isin(['magnetic','nominal','robust'])].itertuples():
   lists.setdefault(r.budget,{})[r.policy]=ids(r.selected_ids,r.k)
  for r in ag.itertuples():
   for p in ['magnetic','nominal','robust']:
    j=lists[r.budget][p]; assert len(j)==r.k
    ret=y[j].sum(0)/np.sort(y,axis=0)[-r.k:].sum(0)
    assert abs(ret.min()-getattr(r,p+'_actual'))<2e-8,(f,r.budget,p,ret)
   assert set(lists[r.budget]['magnetic'])==set(order[:r.k]),(f,r.budget)
  yield f,stage,d,m,y,order,groups,lists,ids
def balanced(order,groups,k):
 j=[];used=set()
 for band in np.array_split(order,k):
  v=min(range(len(band)),key=lambda i:(groups[band[i]] in used,abs(i-(len(band)-1)/2),i));q=int(band[v]);j.append(q);used.add(groups[q])
 return np.array(j)
def labels(y,frac):
 h=math.ceil(len(y)*frac-1e-10); thresholds=np.sort(y,axis=0)[-h]; B=(y>=thresholds).astype(int)
 assert (B.sum(0)>=h).all();return B,h
def metric(y,B,j):
 k=len(j);h=B.sum(0);tp=B[j].sum(0);rec=tp/h;prec=tp/k;f1=2*tp/(h+k);ret=y[j].sum(0)/np.sort(y,axis=0)[-k:].sum(0)
 return dict(min_recall=float(rec.min()),mean_recall=float(rec.mean()),mean_precision=float(prec.mean()),mean_f1=float(f1.mean()),all_detected=float((tp>0).all()),zero_prob=float((tp==0).any()),min_concentration=float(ret.min()),mean_norm_recall=float((tp/np.minimum(k,h)).mean()))
def oracle(B,k,initial):
 n,m=B.shape;h=B.sum(0)
 A=np.vstack([np.r_[np.ones(n),0],np.c_[B.T,-h]])
 c=np.r_[np.zeros(n),-1.];r=milp(c,integrality=np.r_[np.ones(n),0],bounds=Bounds(np.zeros(n+1),np.ones(n+1)),constraints=LinearConstraint(csr_matrix(A),np.r_[k,np.zeros(m)],np.r_[k,np.full(m,np.inf)]),options={'time_limit':8.,'mip_rel_gap':0.})
 j=initial.copy();v=float((B[j].sum(0)/h).min())
 if r.x is not None:
  q=np.flatnonzero(r.x[:n]>.5)
  if len(q)==k:
   vv=float((B[q].sum(0)/h).min())
   if vv>=v-1e-12:j=q;v=vv
 dual=getattr(r,'mip_dual_bound',None);ub=min(1.,min(k/h),-dual+1e-8 if dual is not None and np.isfinite(dual) else 1.)
 # Numerical upper bound snapped to the discrete feasible objective grid (with tolerance).
 # Keep original bound in report; exact-formulation grid gap closure not formal arithmetic independent of solver.
 grid=np.unique(np.concatenate([np.arange(int(x)+1)/x for x in h]));ub=max(v,float(grid[grid<=max(v,ub)+1e-10].max()))
 assert v<=ub+1e-9
 return j,v,ub,int(r.status)
def minimum_budget(B,order):
 n,m=B.shape;h=B.sum(0);req=(4*h+4)//5;cum=np.cumsum(B[order],axis=0);k_mag=int(np.flatnonzero((cum>=req).all(1))[0]+1)
 r=milp(np.ones(n),integrality=np.ones(n),bounds=Bounds(np.zeros(n),np.ones(n)),constraints=LinearConstraint(csr_matrix(B.T),req,np.full(m,np.inf)),options={'time_limit':8.,'mip_rel_gap':0.})
 j=order[:k_mag];v=k_mag
 if r.x is not None:
  q=np.flatnonzero(r.x>.5)
  if (B[q].sum(0)>=req).all() and len(q)<=v:j=q;v=len(q)
 dual=getattr(r,'mip_dual_bound',None);lb=max(int(req.max()),math.ceil(dual-1e-7) if dual is not None and np.isfinite(dual) else 0);lb=min(lb,v)
 assert (B[j].sum(0)>=req).all() and lb<=v<=k_mag
 return j,lb,v,k_mag,int(r.status)
def random_stats(y,B,k,rng):
 n=len(y);h=B.sum(0);N=2000
 # Each random row is a uniform fixed-cardinality subset. No outcome enters selection.
 j=np.argpartition(rng.random((N,n)),k-1,axis=1)[:,:k]
 tp=B[j].sum(1);rec=tp/h;ret=y[j].sum(1)/np.sort(y,axis=0)[-k:].sum(0)
 return dict(min_recall=float(rec.min(1).mean()),mean_recall=float(rec.mean()),mean_precision=float((tp/k).mean()),mean_f1=float((2*tp/(h+k)).mean()),all_detected=float((tp>0).all(1).mean()),zero_prob=float((tp==0).any(1).mean()),min_concentration=float(ret.min(1).mean()),mean_norm_recall=float((tp/np.minimum(k,h)).mean()),random_exact_mean=k/n,mc_se_min=float(rec.min(1).std(ddof=1)/np.sqrt(N)))
def main():
 out=[];det=[];minb=[];sweep=[];pil=[];wit=[];meta=[];t0=time.time()
 pp=pd.read_csv(paths['R09']/'results/pilot_lists_private.csv',dtype={'pilot_ids':str,'candidate_ids':str,'baseline_ids':str})
 for fi,(f,stage,d,m,y,order,groups,lists,ids) in enumerate(load_frozen()):
  n=len(y);meta.append(dict(frame=f,n=n,targets=len(m),stage=stage))
  for frac in [.25,.10]:
   B,h0=labels(y,frac);h=B.sum(0);base=dict(frame=f,stage=stage,n=n,targets=len(m),high_fraction=frac,tie_extra=int(h.sum()-len(m)*h0),min_positives=int(h.min()),max_positives=int(h.max()))
   j,lb,v,magk,st=minimum_budget(B,order);minb.append(dict(**base,lower=lb,upper=v,magnetic_k=magk,oracle_fraction=v/n,magnetic_fraction=magk/n,status=st));wit.append(dict(frame=f,high_fraction=frac,objective='min_budget',budget=None,selected_ids=';'.join(d.index[j]),lower=lb,upper=v))
   for budget,z in sorted(lists.items()):
    k=len(z['magnetic']);common=dict(**base,budget=budget,k=k,actual_fraction=k/n)
    z=dict(z,rank_band=balanced(order,groups,k));metrics={p:metric(y,B,j) for p,j in z.items()}
    seed=13113000+1000*fi+int(frac*100)*10+int(budget*100)
    metrics['random_mean']=random_stats(y,B,k,np.random.default_rng(seed))
    initial=max(z.values(),key=lambda j:(B[j].sum(0)/h).min())
    j,lo,up,st=oracle(B,k,initial);metrics['detection_oracle']=metric(y,B,j)
    assert abs(metrics['detection_oracle']['min_recall']-lo)<1e-12
    det.append(dict(**common,lower=lo,upper=up,gap=up-lo,status=st))
    wit.append(dict(frame=f,high_fraction=frac,objective='max_min_detection',budget=budget,selected_ids=';'.join(d.index[j]),lower=lo,upper=up))
    for p,x in metrics.items():out.append(dict(**common,policy=p,**x))
   for budget in [.05,.10,.15,.20,.25,.30,.40,.50,.60,.80,1.]:
    k=max(1,min(n,int(math.floor(n*budget+.5))));sweep.append(dict(**base,budget=budget,k=k,actual_fraction=k/n,**metric(y,B,order[:k])))
   for r in pp[pp.frame==f].itertuples():
    a=ids(r.candidate_ids,r.k);b=ids(r.baseline_ids,r.k);p=ids(r.pilot_ids,r.h)
    assert set(p)<=set(a) and set(p)<=set(b)
    aa=metric(y,B,a);bb=metric(y,B,b)
    pil.append(dict(**base,budget=r.budget,share=r.share,k=r.k,h=r.h,candidate_min=aa['min_recall'],baseline_min=bb['min_recall'],delta=aa['min_recall']-bb['min_recall'],candidate_f1=aa['mean_f1'],baseline_f1=bb['mean_f1']))
  print(f'{fi+1:02d} {f} n={n} t={time.time()-t0:.1f}s',flush=True)
 df=pd.DataFrame(out);b=pd.DataFrame(det);mb=pd.DataFrame(minb);sw=pd.DataFrame(sweep);pi=pd.DataFrame(pil)
 assert len(meta)==38 and sum(x['n'] for x in meta)==3359 and len(df)==1368 and len(b)==228 and len(mb)==76 and len(pi)==252
 for name,x in [('detection_by_frame',df),('detection_oracle_brackets',b),('minimum_budget',mb),('magnetic_curve',sw),('pilot_detection',pi),('frames',pd.DataFrame(meta))]:x.to_csv(O/(name+'.csv'),index=False)
 pd.DataFrame(wit).to_csv(PR/'detection_witnesses.csv',index=False)
 summary=df.groupby(['high_fraction','budget','policy'],as_index=False).agg(frames=('frame','size'),min_recall=('min_recall','mean'),mean_recall=('mean_recall','mean'),mean_f1=('mean_f1','mean'),mean_precision=('mean_precision','mean'),all_detected=('all_detected','mean'),min_concentration=('min_concentration','mean'),actual_fraction=('actual_fraction','mean'),zero_min=('zero_prob','mean'))
 summary.to_csv(O/'detection_summary.csv',index=False)
 sweeps=sw.groupby(['high_fraction','budget'],as_index=False).mean(numeric_only=True);sweeps.to_csv(O/'magnetic_curve_summary.csv',index=False)
 micro=[]
 for frac in [.25,.1]:
  s=df[df.high_fraction==frac];pivot=s.pivot(index=['frame','budget'],columns='policy',values='min_recall')
  for pol in ['nominal','robust','rank_band']:
   q=pivot[pol]-pivot.magnetic;micro.append(dict(high_fraction=frac,policy=pol,wins=int((q>1e-10).sum()),ties=int((abs(q)<=1e-10).sum()),losses=int((q< -1e-10).sum()),mean_delta=float(q.mean()),median_delta=float(q.median())))
 pd.DataFrame(micro).to_csv(O/'paired_detection_summary.csv',index=False)
 qs=dict(frames=len(meta),n=sum(x['n'] for x in meta),target_pairs=sum(x['targets'] for x in meta),frozen_cardinality_retention_checks=342,oracle_cases=len(b),oracle_closed=int((b.gap<=1e-9).sum()),max_oracle_gap=float(b.gap.max()),min_budget_cases=len(mb),min_budget_closed=int((mb.lower==mb.upper).sum()),max_budget_gap=int((mb.upper-mb.lower).max()),pilot_conditions=len(pi),random_draws=228*2000,elapsed_s=time.time()-t0)
 (O/'qa.json').write_text(json.dumps(qs,indent=2))
 print(json.dumps(qs),flush=True)
if __name__=='__main__':main()
