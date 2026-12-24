"""Source-conditioned, nondirectional climate-priority audit for GEMAS Portugal.
All selections are chemistry-blind. No source direction/proximity is invented.
"""
from pathlib import Path
import pandas as pd,numpy as np,json,math,itertools,hashlib,calendar
from scipy.stats import rankdata
from scipy.optimize import milp,Bounds,LinearConstraint
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results_r03';OUT.mkdir(exist_ok=True)
S=pd.read_csv(ROOT/'data/portugal_sites.csv').sort_values('ID').reset_index(drop=True);S.ID=S.ID.astype(int)
C=pd.read_csv(ROOT/'data/portugal_monthly.csv',parse_dates=['date'])
METALS=['CD','CO','CR','CU','FE','MN','NI','PB','ZN','AS_']
PER={'early':(1991,2005),'recent':(2011,2025)}
SEAS={'DJF':[12,1,2],'MAM':[3,4,5],'JJA':[6,7,8],'SON':[9,10,11]}
FRAC=[.125,.25,.375,.5]
def write(f,x):pd.DataFrame(x).to_csv(OUT/f'{f}.csv',index=False)
def rank(a):return (rankdata(a,method='average')-.5)/len(a)
def pick(score,k):return np.lexsort((np.arange(len(score)),-np.asarray(score)))[:k]
def normalize(A,k):return A/np.sort(A,axis=1)[:,-k:].sum(1)[:,None]
def maximin(A,k):
 B=normalize(A,k);n=A.shape[1]
 mat=np.vstack([np.r_[np.ones(n),0.],np.c_[B,-np.ones(len(B))]])
 res=milp(np.r_[np.zeros(n),-1.],integrality=np.r_[np.ones(n),0.],bounds=Bounds(np.zeros(n+1),np.ones(n+1)),constraints=LinearConstraint(mat,np.r_[k,np.zeros(len(B))],np.r_[k,np.full(len(B),np.inf)]),options={'mip_rel_gap':0.,'time_limit':60})
 assert res.success and res.mip_gap<=1e-9,res.message
 ix=np.flatnonzero(res.x[:n]>.5);v=B[:,ix].sum(1).min();assert len(ix)==k and abs(v-res.x[-1])<1e-5
 return ix,v,float(res.mip_gap)
def exact_ties(score,y,k):
 cutoff=np.sort(score)[-k]; mandatory=score>cutoff;tied=np.sort(y[score==cutoff]);m=k-int(mandatory.sum());den=np.sort(y)[-k:].sum()
 return (y[mandatory].sum()+tied[:m].sum())/den,(y[mandatory].sum()+tied[-m:].sum())/den
def scenario_matrix(s,c,sources,rain_scale=1.,mag_weight=.5,wind_only=False):
 x=rank(s.SUSCEPTIBI); vals=[];label=[];physical=[]
 for src in sources:
  for per,(lo,hi) in PER.items():
   for sea,months in SEAS.items():
    q=c[(c.source==src)&c.date.dt.year.between(lo,hi)&c.date.dt.month.isin(months)].copy()
    q['wetwind']=q.wind_ms**2 if wind_only else q.wind_ms**2/(1+q.rain_mm_day/rain_scale)
    q['weighted']=q.wetwind*q.days
    p=(q.groupby('id').weighted.sum()/q.groupby('id').days.sum()).reindex(s.ID)
    assert not p.isna().any();rr=rank(p)
    vals.append(mag_weight*x+(1-mag_weight)*rr);label.append((src,per,sea));physical.append(p.to_numpy())
 return np.array(vals),label,np.array(physical)
def geo_pick(s,k):
 # deterministic geodesic coverage comparator; not a source-proximity score.
 a=np.radians(s[['lat','lon']].to_numpy());diff=a[:,None,:]-a[None,:,:]
 h=np.sin(diff[:,:,0]/2)**2+np.cos(a[:,None,0])*np.cos(a[None,:,0])*np.sin(diff[:,:,1]/2)**2
 D=6371.0088*2*np.arcsin(np.sqrt(np.clip(h,0,1)))
 ix=[int(np.argmin(D.sum(1)))]
 while len(ix)<k:
  d=D[:,ix].min(1);d[ix]=-1;ix.append(int(np.argmax(d)))
 return np.asarray(ix)
def jacc(a,b):return len(set(a)&set(b))/len(set(a)|set(b))
def brute(A,k,expect):
 B=normalize(A,k);best=-1.;n=A.shape[1];num=0;it=itertools.combinations(range(n),k)
 while (batch:=list(itertools.islice(it,12000))):
  ix=np.array(batch);z=B[:,ix].sum(2).min(0);best=max(best,float(z.max()));num+=len(batch)
 assert num==math.comb(n,k) and abs(best-expect)<1e-8,(best,expect)
 return {'n':n,'k':k,'sets_enumerated':num,'exact_exhaustive_proxy_optimum':best,'MILP_proxy_optimum':expect,'absolute_difference':abs(best-expect)}
def chem_rows(s,frame,f,k,rule,ix,raw=None):
 out=[]
 for m in METALS:
  y=s[m].to_numpy();assert np.isfinite(y).all() and (y>0).all()
  den=np.sort(y)[-k:].sum();v=y[ix].sum()/den;l,h=exact_ties(raw,y,k) if raw is not None else (v,v)
  assert l<=v+1e-12 and v<=h+1e-12 and 0<=v<=1+1e-12
  out.append(dict(frame=frame,k=k,fraction=f,rule=rule,metal=m,retention=v,tie_min=l,tie_max=h,uniform_mean=k*y.mean()/den,primary_metal=m!='AS_'))
 return out
def run():
 assert len(S)==36 and S.ID.nunique()==36 and (abs(S.lon-S.XCOO)<1e-7).all() and (abs(S.lat-S.YCOO)<1e-7).all()
 assert (S.TYPE_=='Ap').all() and (S.COUNTRY=='PTG').all()
 assert len(C[C.source=='POWER'])==36*420
 pair_ids=set(C[C.source=='ERA5'].id)&set(S.ID)
 assert set(C[C.source=='TerraClimate'].id)==set(S.ID)
 frames=[('Portugal_all',S,['POWER','TerraClimate'])]
 if len(pair_ids)>=8:frames.append(('Portugal_matched',S[S.ID.isin(pair_ids)].reset_index(drop=True),['POWER','ERA5','TerraClimate']))
 # When complete, matched is primary and POWER all is a distinct single-source sensitivity only.
 all_sets=[];perf=[];ret=[];scores=[];sens=[];overlaps=[];brutes=[];comparisons=[]
 climates=[]
 C['year']=C.date.dt.year
 for (src,id),g in C.groupby(['source','id']):
  row={'source':src,'id':id}
  for per,(lo,hi) in PER.items():
   x=g[g.year.between(lo,hi)]
   assert len(x)==180
   row['temp_'+per]=(x.temp_C*x.days).sum()/x.days.sum()
   row['rain_'+per]=(x.rain_mm_day*x.days).sum()/15
   row['wind_'+per]=(x.wind_ms*x.days).sum()/x.days.sum()
  for col in ['temp','rain','wind']:row[col+'_delta']=row[col+'_recent']-row[col+'_early']
  climates.append(row)
 write('climate_site_windows',climates)
 for frame,s,sources in frames:
  A,labs,P=scenario_matrix(s,C,sources); n=len(s)
  assert len(A)==len(sources)*8
  for row,(src,ep,season) in enumerate(labs):
   for i,id in enumerate(s.ID):scores.append(dict(frame=frame,source=src,epoch=ep,season=season,id=id,proxy=A[row,i],physical_index=P[row,i]))
  for f in FRAC:
   k=math.floor(n*f+.5);B=normalize(A,k);mag=rank(s.SUSCEPTIBI)
   # Identical score scales for the non-climate and climate comparator.
   raw={'magnetic':s.SUSCEPTIBI.to_numpy(),'other_magnetic':s.SUSCEPTI_1.to_numpy(),'magnetic_pair':.5*mag+.5*rank(s.SUSCEPTI_1),'climate_mean':np.array([rank(x) for x in P]).mean(0),'mean_hybrid':A.mean(0)}
   sets={key:pick(value,k) for key,value in raw.items()};sets['geographic_coverage']=geo_pick(s,k)
   J,v,g=maximin(A,k);sets['joint']=J
   if len(sources)>=2:
    for ii,src in enumerate(sources):sets[src+'_only']=maximin(A[8*ii:8*(ii+1)],k)[0]
    for s1,s2 in itertools.combinations(sources,2):overlaps.append(dict(frame=frame,k=k,comparison=s1+'_vs_'+s2,jaccard=jacc(sets[s1+'_only'],sets[s2+'_only'])))
   for ep in PER:sets[ep+'_only']=maximin(A[[i for i,l in enumerate(labs) if l[1]==ep]],k)[0]
   overlaps.append(dict(frame=frame,k=k,comparison='early_vs_recent',jaccard=jacc(sets['early_only'],sets['recent_only'])))
   for rule,ix in sets.items():
    r=B[:,ix].sum(1)
    assert r.min()<=v+1e-5
    row=dict(frame=frame,k=k,fraction=f,rule=rule,min_proxy=r.min(),joint_opt=v,regret=v-r.min(),**{src+'_min':r[8*ii:8*(ii+1)].min() for ii,src in enumerate(sources)})
    perf.append(row)
    all_sets.append(dict(frame=frame,n=n,k=k,fraction=f,rule=rule,ids=','.join(map(str,s.ID.iloc[ix]))))
    ret+=chem_rows(s,frame,f,k,rule,ix,raw.get(rule))
   # At each budget, vary only a declared scalar or drop precipitation: separate objective.
   for name,rs,w,wo in [('rain_half',.5,.5,False),('rain_double',2.,.5,False),('mag25',1.,.25,False),('mag75',1.,.75,False),('wind_only',1.,.5,True)]:
    AA,_,_=scenario_matrix(s,C,sources,rs,w,wo);ix,vv,gg=maximin(AA,k);sensitivity_on_primary=B[:,ix].sum(1).min()
    sens.append(dict(frame=frame,k=k,variant=name,jaccard=jacc(J,ix),own_proxy=vv,primary_min_proxy=sensitivity_on_primary,ids=','.join(map(str,s.ID.iloc[ix]))))
   if f==FRAC[0]:brutes.append(dict(frame=frame,**brute(A,k,v)))
   print(frame,n,k,v,flush=True)
 write('scenario_scores',scores);write('selections',all_sets);write('proxy_transfer',perf);write('chemical_retention',ret);write('sensitivity',sens);write('set_overlap',overlaps);write('exhaustive_checks',brutes)
 R=pd.DataFrame(ret);sumry=R[R.primary_metal].groupby(['frame','k','fraction','rule'],as_index=False).agg(mean_retention=('retention','mean'),mean_uniform=('uniform_mean','mean'),minimum_retention=('retention','min'),n_metals=('metal','size'))
 write('chemical_summary',sumry)
 for (frame,k,m),q in R.groupby(['frame','k','metal']):
  d=q.set_index('rule');j=d.loc['joint'];a=d.loc['magnetic'];lower=j.tie_min-a.tie_max;upper=j.tie_max-a.tie_min
  comparisons.append(dict(frame=frame,k=k,metal=m,joint_minus_mag_min=lower,joint_minus_mag_max=upper,preference='joint' if lower>1e-12 else 'magnetic' if upper< -1e-12 else 'undetermined',joint_minus_mag=j.retention-a.retention))
 write('joint_vs_magnetic',comparisons)
 qa=dict(soil_records=len(S),matched_sites=len(pair_ids),monthly_rows=len(C),scenarios={f:len(src)*8 for f,s,src in frames},chemical_rows=len(R),proxy_rows=len(perf),sensitivity_runs=len(sens),exhaustive_sets=sum(x['sets_enumerated'] for x in brutes),max_coordinate_abs_error=float(max(abs(S.lon-S.XCOO).max(),abs(S.lat-S.YCOO).max())),origin='not documented: no directional/proximity proxy',chemistry_used_in_selection=False,status='PASS')
 (OUT/'qa.json').write_text(json.dumps(qa,indent=2));print(json.dumps(qa,indent=2))
if __name__=='__main__':run()
