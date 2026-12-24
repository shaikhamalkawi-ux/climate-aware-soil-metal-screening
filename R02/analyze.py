"""Target-blind climate-conditioned soil assay prioritization; retrospective finite-record audit.
Climate is regional reanalysis, not independent per-location soil/meteorology.
Uses chemistry only in post-selection evaluation.
"""
from pathlib import Path
import numpy as np, pandas as pd, json, hashlib, re
from scipy.stats import rankdata
from scipy.optimize import milp,Bounds,LinearConstraint
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'; OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
ELEMENTS='Cd Co Cr Cu Fe Mn Ni Pb Zn'.split()
TARGETS=['F1','NR','SUM']
BUDGETS=[4,8,12,16]
PERIODS={'early':(1991,2005),'recent':(2011,2025)}
SEASONS={'DJF':[12,1,2],'MAM':[3,4,5],'JJA':[6,7,8],'SON':[9,10,11]}
def dms(x):
 a,b,c=map(float,re.findall(r'[0-9]+(?:[.][0-9]+)?',str(x)))
 return a+b/60+c/3600
def load_soil():
 path=ROOT/'Iron Factory.xlsx'
 assert hashlib.sha256(path.read_bytes()).hexdigest()=='1f403f49d399643455cffaad47d4445dee8acfba40ca14b6452283bd9e7e6b8b'
 a=pd.read_excel(path,sheet_name='All rsults',header=None).iloc[3:35]
 ids=a.iloc[:,0].astype(int).to_numpy(); assert np.array_equal(ids,np.arange(1,33))
 s=pd.DataFrame({'id':ids,'distance_m':a.iloc[:,52].astype(float).to_numpy(),'lat':a.iloc[:,53].map(dms).to_numpy(),'lon':a.iloc[:,54].map(dms).to_numpy(),'xlf':a.iloc[:,58].astype(float).to_numpy()})
 assert (s.distance_m>=0).all() and (s.xlf>0).all()
 for e,metal in enumerate(ELEMENTS):
  frac=np.stack([a.iloc[:,j+e].astype(float).to_numpy() for j in (1,11,21,31)],axis=1)
  assert (frac>0).all() and np.isfinite(frac).all()
  s[metal+'_F1']=frac[:,0];s[metal+'_NR']=frac[:,:3].sum(axis=1);s[metal+'_SUM']=frac.sum(axis=1)
  assert np.allclose(s[metal+'_SUM'],a.iloc[:,41+e].astype(float),atol=1e-9,rtol=1e-12)
 return s
def load_climate():
 c=pd.read_csv(DATA/'mafraq_daily_1991_2025.csv',dtype={'date':str})
 c['date']=pd.to_datetime(c.date,format='%Y%m%d')
 assert len(c)==12784 and c.date.is_unique and c.date.is_monotonic_increasing
 assert c.date.iloc[0]==pd.Timestamp('1991-01-01') and c.date.iloc[-1]==pd.Timestamp('2025-12-31')
 assert np.all(np.diff(c.date.values)==np.timedelta64(1,'D'))
 assert (c.GWETTOP.between(0,1)).all()
 assert c.WD10M.between(0,360).all() and (c.WS10M>=0).all() and (c.PRECTOTCORR>=0).all()
 return c
def rank(x):
 return (rankdata(x,method='average')-0.5)/len(x)
def bearing(s,origin):
 lat1,lon1=np.radians(origin)
 lat2,lon2=np.radians(s.lat.to_numpy()),np.radians(s.lon.to_numpy())
 lon=lon2-lon1
 return np.arctan2(np.sin(lon)*np.cos(lat2),np.cos(lat1)*np.sin(lat2)-np.sin(lat1)*np.cos(lat2)*np.cos(lon))
def climate_score(s,c,origin,dryness=True):
 # Meteorological direction FROM -> direction TO. Daily mean wind is a regional exposure proxy,
 # not an emission, particle flux, source attribution, soil moisture observation or dispersion model.
 to=np.radians((c.WD10M.to_numpy()+180)%360)
 theta=bearing(s,origin)
 weight=c.WS10M.to_numpy()**2 * ((1-c.GWETTOP.to_numpy()) if dryness else 1)
 align=np.maximum(0,np.cos(to[:,None]-theta[None,:]))
 # Recorded zero-distance records: no well-defined bearing, use isotropic mean of positive cosine.
 align[:,s.distance_m.to_numpy()==0]=1/np.pi
 amp=(weight[:,None]*align).mean(axis=0)
 scale=float(s.loc[s.distance_m>0,'distance_m'].median())
 return amp/(1+s.distance_m.to_numpy()/scale)
def tie_retention(score,y,k):
 score=np.asarray(score);y=np.asarray(y)
 cutoff=np.sort(score)[-k]; mandatory=score>cutoff; tied=y[score==cutoff]
 extra=k-int(mandatory.sum()); base=y[mandatory].sum();opt=np.sort(y)[-k:].sum()
 return (base+np.sort(tied)[:extra].sum())/opt,(base+np.sort(tied)[-extra:].sum())/opt
def pick(score,k):
 return np.lexsort((np.arange(len(score)),-np.asarray(score)))[:k]
def retention(sel,y,k):return np.asarray(y)[sel].sum()/np.sort(y)[-k:].sum()
def robust_pick(A,k):
 # Each row is a proxy utility under one climate regime; normalize by its oracle proxy top-k sum.
 B=A/np.sort(A,axis=1)[:,-k:].sum(axis=1)[:,None]
 n=A.shape[1]
 mat=np.vstack([np.r_[np.ones(n),0.],np.c_[B,-np.ones(len(B))]])
 fit=milp(c=np.r_[np.zeros(n),-1.],integrality=np.r_[np.ones(n),0],bounds=Bounds(np.zeros(n+1),np.ones(n+1)),constraints=LinearConstraint(mat,np.r_[k,np.zeros(len(B))],np.r_[k,np.full(len(B),np.inf)]),options={'mip_rel_gap':0.,'time_limit':60})
 assert fit.success and fit.mip_gap<=1e-9,fit.message
 sel=np.flatnonzero(fit.x[:n]>0.5)
 assert len(sel)==k
 val=(B[:,sel].sum(axis=1)).min()
 assert abs(val-fit.x[-1])<1e-5,(val,fit.x[-1])
 return sel,val,float(fit.mip_gap)
def main():
 s=load_soil();c=load_climate()
 origin=(s.loc[s.distance_m==0,'lat'].mean(),s.loc[s.distance_m==0,'lon'].mean())
 mag=rank(s.xlf)
 clims={};scores={};metrics=[]
 for ep,(lo,hi) in PERIODS.items():
  ce=c[c.date.dt.year.between(lo,hi)]
  for sea,months in {'annual':list(range(1,13)),**SEASONS}.items():
   cc=ce[ce.date.dt.month.isin(months)]
   name=ep+'_'+sea
   clims[name]=cc
   scores[name]=climate_score(s,cc,origin)
   metrics.append({'regime':name,'days':len(cc),'temp_C':cc.T2M.mean(),'hot_days_ge35_per_year':(cc.T2M_MAX>=35).sum()/(hi-lo+1),'precip_mm_per_year':cc.PRECTOTCORR.sum()/(hi-lo+1),'wind_m_s':cc.WS10M.mean(),'surface_wetness':cc.GWETTOP.mean(),'dry_windy_days_per_year':((cc.PRECTOTCORR<1)&(cc.WS10M>=5)).sum()/(hi-lo+1)})
 A=np.array([0.5*mag+0.5*rank(v) for name,v in scores.items() if not name.endswith('_annual')])
 results=[];selections=[];stability=[];robust=[];sensitivity=[];seasonal=[];utility=[]
 base={'magnetic':s.xlf.to_numpy(),'proximity':-s.distance_m.to_numpy(),'wind_early':scores['early_annual'],'wind_recent':scores['recent_annual'],'hybrid_early':0.5*mag+0.5*rank(scores['early_annual']),'hybrid_recent':0.5*mag+0.5*rank(scores['recent_annual'])}
 for k in BUDGETS:
  sel,proxy,gap=robust_pick(A,k)
  robust.append({'k':k,'worst_case_proxy_utility':proxy,'mip_gap':gap,'selected_ids':','.join(map(str,s.id.iloc[sel]))})
  picks={name:pick(v,k) for name,v in base.items()};picks['robust']=sel
  for name,ix in picks.items():
   selections.append({'k':k,'rule':name,'selected_ids':','.join(map(str,s.id.iloc[ix]))})
  B=A/np.sort(A,axis=1)[:,-k:].sum(axis=1)[:,None]
  for rule,ix in picks.items():
   utility.append({'k':k,'rule':rule,'worst_case_proxy_utility':B[:,ix].sum(axis=1).min()})
  for name,cc in clims.items():
   if name.endswith('_annual'): continue
   ix=pick(0.5*mag+0.5*rank(scores[name]),k)
   seasonal.append({'k':k,'regime':name,'ids':','.join(map(str,s.id.iloc[ix])),'overlap_robust':len(set(sel)&set(ix)),'jaccard_robust':len(set(sel)&set(ix))/len(set(sel)|set(ix))})
  e=set(picks['wind_early']);r=set(picks['wind_recent'])
  stability.append({'k':k,'wind_epoch_jaccard':len(e&r)/len(e|r),'wind_epoch_changed':k-len(e&r),'hybrid_epoch_jaccard':len(set(picks['hybrid_early'])&set(picks['hybrid_recent']))/len(set(picks['hybrid_early'])|set(picks['hybrid_recent']))})
  for rule,ix in picks.items():
   for metal in ELEMENTS:
    for target in TARGETS:
     y=s[f'{metal}_{target}'].to_numpy()
     val=retention(ix,y,k)
     lo,hi=tie_retention(base[rule],y,k) if rule in base else (val,val)
     rand=k*y.mean()/np.sort(y)[-k:].sum()
     results.append({'k':k,'rule':rule,'metal':metal,'target':target,'retention':val,'cutoff_min':lo,'cutoff_max':hi,'uniform_mean':rand,'flagged_metal':metal in ['Cd','Cr'],'above_uniform_mean':val>rand})
  # sensitivity to proxy composition and omission of modelled wetness
  for name,w,dry in [('mag25',0.25,True),('mag75',0.75,True),('no_wetness',0.5,False)]:
   alt=np.array([w*mag+(1-w)*rank(climate_score(s,cc,origin,dry)) for n,cc in clims.items() if not n.endswith('_annual')])
   alt_sel,v,g=robust_pick(alt,k)
   sensitivity.append({'k':k,'variant':name,'overlap':len(set(sel)&set(alt_sel)),'jaccard':len(set(sel)&set(alt_sel))/len(set(sel)|set(alt_sel)),'proxy_utility':v,'mip_gap':g,'ids':','.join(map(str,s.id.iloc[alt_sel]))})
 # Output primary 7-metal unflagged summaries but retain all 9 in the complete results.
 R=pd.DataFrame(results)
 S=R[~R.flagged_metal].groupby(['k','rule','target'],as_index=False).agg(retention=('retention','mean'),uniform_mean=('uniform_mean','mean'),min_retention=('retention','min'),above_uniform_count=('above_uniform_mean','sum'))
 for name,obj in [('soil_records',s),('climate_regimes',pd.DataFrame(metrics)),('retention',R),('summary_unflagged',S),('selections',pd.DataFrame(selections)),('stability',pd.DataFrame(stability)),('robust_optimization',pd.DataFrame(robust)),('sensitivity',pd.DataFrame(sensitivity)),('seasonal_selections',pd.DataFrame(seasonal)),('proxy_utility_comparisons',pd.DataFrame(utility))]:
  obj.to_csv(OUT/(name+'.csv'),index=False)
 # Verify published Cu magnetic and proximity envelope at k=8, rounded to paper precision.
 cu=R[(R.k==8)&(R.metal=='Cu')].set_index(['rule','target'])
 assert round(cu.loc[('magnetic','SUM'),'retention']*100,1)==91.7
 assert round(cu.loc[('magnetic','F1'),'retention']*100,1)==84.3
 assert round(cu.loc[('magnetic','NR'),'retention']*100,1)==60.3
 assert round(cu.loc[('proximity','NR'),'cutoff_min']*100,1)==80.8
 assert round(cu.loc[('proximity','NR'),'cutoff_max']*100,1)==86.6
 assert all(x['worst_case_proxy_utility'] <= next(z['worst_case_proxy_utility'] for z in robust if z['k']==x['k'])+1e-5 for x in utility)
 assert len(R)==4*7*9*3 and R.retention.between(0,1+1e-12).all()
 assert (R.cutoff_min<=R.retention+1e-12).all() and (R.retention<=R.cutoff_max+1e-12).all()
 assert all(x>=0 and x<=1+1e-12 for x in [r['worst_case_proxy_utility'] for r in robust])
 audit={'source_sha256':'1f403f49d399643455cffaad47d4445dee8acfba40ca14b6452283bd9e7e6b8b','records':len(s),'daily_climate_rows':len(c),'retention_comparisons':len(R),'all_primary_checks':'PASS','provenance_flags':['Cd','Cr','sampling month unresolved','zero-distance centroid is not verified emission origin'],'origins':origin,'epochs':PERIODS,'budget_k':BUDGETS,'robust_proxy_scenarios':len(A),'chemical_targets_used_in_selection':False}
 (OUT/'audit.json').write_text(json.dumps(audit,indent=2))
 print(json.dumps(audit,indent=2));print(pd.DataFrame(metrics).query("regime.str.endswith('annual')",engine='python').to_string(index=False));print(pd.DataFrame(stability).to_string(index=False));print(S[S.k==8].to_string(index=False));print(cu[['retention','cutoff_min','cutoff_max']].to_string())
if __name__=='__main__':main()
