"""R06 audit: training only forecasts and fixed portfolios, then retrospectively evaluate withheld chemical readback."""
from pathlib import Path
import os,sys,hashlib,json,time,math
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import rankdata
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor,HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold
from robust import top,nominal,robust_opt,ratios,robust_ratios,loose,denom,norm
P=Path(__file__).resolve().parents[1];D=P/'private';O=Path(os.environ.get('RESULTS_DIR',P/'results'));O.mkdir(parents=True,exist_ok=True)
METALS=['CD','CO','CR','CU','FE','MN','NI','PB','ZN'];BUDGETS=[.1,.25,.4];SEED=25062026
CLIM=['temp_annual','temp_sd','prec_annual','prec_sd','wind_annual','wind_sd']
def keyseed(*ss):return int.from_bytes(hashlib.sha256('|'.join(map(str,(SEED,*ss))).encode()).digest()[:4],'little')
def q90(x):return np.quantile(np.abs(x),.9,axis=0,method='higher')
def predict(kind,xt,y,xe):
 if kind=='ridge':
  sc=StandardScaler().fit(xt);m=Ridge(alpha=10).fit(sc.transform(xt),y);return m.predict(sc.transform(xe))
 if kind=='rf':
  return RandomForestRegressor(n_estimators=100,max_depth=5,min_samples_leaf=8,random_state=SEED,n_jobs=1).fit(xt,y).predict(xe)
 if kind=='hgb':
  return np.column_stack([HistGradientBoostingRegressor(max_iter=80,max_leaf_nodes=15,min_samples_leaf=20,learning_rate=.07,random_state=SEED).fit(xt,y[:,i]).predict(xe) for i in range(y.shape[1])])
def fit(kind,X,Y,test,folds):
 oof=np.full_like(Y,np.nan)
 for i,j in folds:oof[j]=predict(kind,X[i],Y[i],X[j])
 assert np.isfinite(oof).all()
 pred=predict(kind,X,Y,test)
 residual=Y-oof
 return np.exp(pred),q90(residual),float(np.mean(residual**2)),residual
def box(p,width):
 x=norm(p);return x*np.exp(-width),x*np.exp(width)
def divtest(data):
 tr=data.copy();de=[];assert np.isfinite(tr[METALS]).all().all();return tr
pol=[];met=[];cals=[];models=[];splits=[];cert=[];boot=[];forecast=[];locks=[];sources=[];bounds=[]
def frozen_eval(frame,test,predictions,choice,metals,groups,mag,ids,task,caltruth_scale=None,strict_nominal=None):
 n=len(test);selected=predictions[choice];p,w,_,_=selected
 # Freeze all predictions, candidate lists and oracle denominators for model scores before reading test chemistry.
 l,u=box(p,w);lraw=np.asarray(p)*np.exp(-w);uraw=np.asarray(p)*np.exp(w)
 for a,el in enumerate(metals):
  forecast.extend(dict(frame=frame,task=task,id=str(i),metal=el,model=choice,predicted_score=float(v),lower=float(lo),upper=float(hi)) for i,v,lo,hi in zip(ids,p[:,a],lraw[:,a],uraw[:,a]))
 frozen=[]
 for b in BUDGETS:
  k=int(np.floor(n*b+.5));k=max(1,min(n-1,k))
  mtop=top(mag,k);rng=np.random.default_rng(keyseed(frame,b));rand=np.stack([rng.choice(n,k,replace=False) for _ in range(1000)])
  lst={'magnetic':mtop,'mean_predicted_rank':top(rankdata(p,axis=0).mean(1),k)}
  nom0,dl,du,st=nominal(p,k);lst['nominal']=nom0;cert.append(dict(frame=frame,task=task,budget=b,policy='nominal',lower=dl,upper=du,status=st,iterations=1,solves=1,cuts=0))
  for label,(pp,ww,_,_) in predictions.items():
   if label==choice:jj,lb,ub,ss=nom0,dl,du,st
   else:jj,lb,ub,ss=nominal(pp,k,.4)
   lst['nom_'+label]=jj;cert.append(dict(frame=frame,task=task,budget=b,policy='nom_'+label,lower=lb,upper=ub,status=ss,iterations=1,solves=1,cuts=0))
  j,rl,ru,rs,ri,ns,nc=robust_opt(p,l,u,k,[nom0,mtop,lst['mean_predicted_rank']],tol=.008,limit=.5)
  lst['robust']=j;cert.append(dict(frame=frame,task=task,budget=b,policy='robust',lower=rl,upper=ru,status=rs,iterations=ri,solves=ns,cuts=nc))
  # all policies frozen (IDs & predicted only) before evaluation labels read below
  for name,jj in lst.items():
   locks.append(dict(frame=frame,task=task,budget=b,k=k,policy=name,selected_ids=';'.join(str(i) for i in ids[jj]),ids_sha=hashlib.sha256('\n'.join(map(str,ids[jj])).encode()).hexdigest()))
  frozen.append((b,k,lst,rand,rl,ru))
 # physical evaluation and coverage available only after all lists frozen
 Y=test[metals].to_numpy(float);assert np.isfinite(Y).all() and (Y>0).all()
 if caltruth_scale is None:
  Ycal=Y; cc='log_concentration'
 else:
  # Only retrospective scale audit; not used by predictor/list/threshold.
  Ycal=Y/np.median(Y,axis=0);cc='target_cohort_median_scaled_diagnostic'
 cov=(Ycal>=lraw)&(Ycal<=uraw)
 for i,m in enumerate(metals):
  cals.append(dict(frame=frame,task=task,scope=cc,model=choice,metal=m,coverage=float(cov[:,i].mean()),oof_log_width=float(w[i]),whole_box=bool(cov.all()),row_full=float(cov.all(1).mean()),cell_coverage=float(cov.mean())))
 for b,k,ls,rand,rl,ru in frozen:
  yd=denom(Y,k);mret=ratios(Y,ls['magnetic'])
  for name,j in ls.items():
   ret=ratios(Y,j);pr=ratios(p,j);rr=robust_ratios(l,u,j);ll=loose(l,u,j)
   assert np.all(rr>=ll-1e-10) and np.all(rr<=pr+1e-10)
   if cov.all():assert (ret>=rr-1e-8).all()
   pol.append(dict(frame=frame,task=task,n=n,k=k,budget=b,targets=len(metals),policy=name,model=choice,actual_min=float(ret.min()),actual_mean=float(ret.mean()),predicted_min=float(pr.min()),box_min=float(rr.min()),loose_min=float(ll.min()),delta_vs_mag=float(ret.min()-mret.min()),worst=metals[int(ret.argmin())],jaccard=len(set(j)&set(ls['magnetic']))/len(set(j)|set(ls['magnetic']))))
   for idx,m in enumerate(metals):
    met.append(dict(frame=frame,task=task,n=n,k=k,budget=b,policy=name,metal=m,retention=float(ret[idx]),predicted=float(pr[idx]),box=float(rr[idx]),loose=float(ll[idx]),delta_vs_mag=float(ret[idx]-mret[idx])))
   if name in ['robust','nominal','magnetic']:
    for mul in [.5,1,1.5]:
     L,U=box(p,w*mul);bounds.append(dict(frame=frame,task=task,budget=b,policy=name,width_multiplier=mul,exact_min=float(robust_ratios(L,U,j).min()),loose_min=float(loose(L,U,j).min()),actual_min=float(ret.min())))
  rr=Y[rand].sum(1)/yd;mm=rr.min(1)
  pol.append(dict(frame=frame,task=task,n=n,k=k,budget=b,targets=len(metals),policy='random_mean',model='none',actual_min=float(mm.mean()),actual_mean=float(rr.mean()),predicted_min=np.nan,box_min=np.nan,loose_min=np.nan,delta_vs_mag=float(mm.mean()-mret.min()),worst='',jaccard=np.nan))
  # Conditional fixed-list block/group resampling. Never interpret as independent inferential CI.
  G=np.unique(groups);M=np.stack([groups==v for v in G]).astype(float);rng=np.random.default_rng(keyseed(frame,b,'boot'))
  counts=rng.multinomial(len(G),np.ones(len(G))/len(G),size=2000)
  mag_sel=np.zeros(n);mag_sel[ls['magnetic']]=1;mag_boot=(counts@(M@(Y*mag_sel[:,None]))/yd).min(1)
  for name in ('nominal','robust'):
   j=ls[name];v=np.zeros(n);v[j]=1;actual=(counts@(M@(Y*v[:,None]))/yd).min(1);delta=actual-mag_boot
   boot.append(dict(frame=frame,task=task,budget=b,policy=name,groups=len(G),delta=float(ratios(Y,j).min()-mret.min()),q025=float(np.quantile(delta,.025)),q975=float(np.quantile(delta,.975)),random_q025=float(np.quantile(mm,.025)),random_q975=float(np.quantile(mm,.975))))
 print(frame,'N',n,choice,'robust actual@25',round(100*next(x['actual_min'] for x in reversed(pol) if x['frame']==frame and x['policy']=='robust' and x['budget']==.25),2),'coverage',round(float(cov.mean()),3),flush=True)
def europe():
 s=pd.read_csv(D/'GEMAS.csv')
 for country in ['FRA','SPA','GER','ITA']:
  tr=s[s.COUNTRY!=country].copy();te=s[s.COUNTRY==country].copy().reset_index(drop=True)
  kept=cdist(tr[['XLAEA','YLAEA']],te[['XLAEA','YLAEA']]).min(1)>=100000
  tr=tr.loc[kept].reset_index(drop=True)
  Xcoord=tr[['XLAEA','YLAEA']].to_numpy();folds=[]
  for i,j in GroupKFold(n_splits=5).split(tr,groups=tr.block):
   i=i[cdist(Xcoord[i],Xcoord[j]).min(1)>=100000];assert len(i)>30
   assert set(tr.block.iloc[i]).isdisjoint(tr.block.iloc[j])
   folds.append((i,j));splits.append(dict(frame=country,train=len(i),validation=len(j),train_ids=';'.join(map(str,tr.ID.iloc[i])),validation_ids=';'.join(map(str,tr.ID.iloc[j])),outer_excluded=int((~kept).sum()),min_distance=float(cdist(Xcoord[i],Xcoord[j]).min())))
  assert country not in tr.COUNTRY.unique() and cdist(tr[['XLAEA','YLAEA']],te[['XLAEA','YLAEA']]).min()>=100000
  specs={'mag_ridge':('ridge',['mag']), 'climate_ridge':('ridge',CLIM),'combo_ridge':('ridge',['mag']+CLIM),'combo_rf':('rf',['mag']+CLIM),'combo_hgb':('hgb',['mag']+CLIM)}
  for family in ['temp','prec','wind']:specs['drop_'+family]=('ridge',['mag']+[c for c in CLIM if not c.startswith(family)])
  fitres={};trainY=np.log(tr[METALS].to_numpy(float))
  for label,(kind,features) in specs.items():
   def xx(d):
    v=d[features].to_numpy(float).copy()
    if 'mag' in features:v[:,features.index('mag')]=np.arcsinh(v[:,features.index('mag')])
    return v
   res=fit(kind,xx(tr),trainY,xx(te),folds);fitres[label]=res;models.append(dict(frame=country,task='country',model=label,oof_mse=res[2],train=len(tr),test=len(te),features=','.join(features)))
  choice=min(['combo_ridge','combo_rf','combo_hgb'],key=lambda k:fitres[k][2])
  frozen_eval(country,te,fitres,choice,METALS,te.block.to_numpy(),te.mag.to_numpy(),te.ID.to_numpy(),'country')
  checkpoint()
def external():
 s=pd.read_csv(D/'GEMAS.csv')
 # Within-cohort rank and normalized training responses. Each country is a separate calibration fold.
 for c,g in s.groupby('COUNTRY'):
  s.loc[g.index,'rank']=(rankdata(g.mag)-.5)/len(g)
  s.loc[g.index,METALS]=g[METALS].to_numpy()/np.median(g[METALS],axis=0)
 X=s[['rank']].to_numpy();Y=np.log(s[METALS].to_numpy());folds=[]
 for c in sorted(s.COUNTRY.unique()):
  train=s.COUNTRY!=c;test=~train;folds.append((np.flatnonzero(train),np.flatnonzero(test)))
 # fit per full shared 9-element panel; panel-specific selection uses only train OOF metal error
 full={}
 for label,kind in [('rank_ridge','ridge'),('rank_rf','rf')]:
  res=fit(kind,X,Y,X,folds);full[label]=(kind,res)
 for f in sorted(D.glob('*.csv')):
  if f.stem=='GEMAS' or (os.environ.get('ONLY_FRAME') and f.stem!=os.environ['ONLY_FRAME']):continue
  d=pd.read_csv(f,dtype={'id':str,'group':str});panel=[m for m in METALS if m in d];assert len(panel)>=3
  inds=[METALS.index(m) for m in panel];T=((rankdata(d.mag)-.5)/len(d))[:,None];preds={}
  for label,(kind,res) in full.items():
   pr=np.exp(predict(kind,X,Y,T))[:,inds];w=res[1][inds];err=res[3][:,inds];mse=float(np.mean(err**2));preds[label]=(pr,w,mse,err)
   models.append(dict(frame=f.stem,task='external_rank',model=label,oof_mse=mse,train=len(s),test=len(d),features='within-frame susceptibility rank'))
  choice=min(preds,key=lambda k:preds[k][2]);frozen_eval(f.stem,d,preds,choice,panel,d.group.to_numpy(),d.mag.to_numpy(),d.id.to_numpy(),'external_rank',caltruth_scale=True)
  checkpoint()
def checkpoint():
 for fname,rows in [('policies',pol),('metals',met),('calibration',cals),('models',models),('splits',splits),('certificates',cert),('bootstrap',boot),('forecast_private',forecast),('frozen_lists_private',locks),('interval_sensitivity',bounds)]:
  if rows:pd.DataFrame(rows).to_csv(O/(fname+'.csv'),index=False)
if __name__=='__main__':
 if not os.environ.get('ONLY_FRAME'):europe()
 external();checkpoint()
