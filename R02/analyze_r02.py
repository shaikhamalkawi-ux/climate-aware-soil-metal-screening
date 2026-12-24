"""R02: matched climate-product robustness, cross-site policy audit, chemistry-blind.
Run from any directory with R01 inputs and additional ERA5/Amman data.
"""
from analyze import *
from pathlib import Path
import math
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'; OUT=ROOT/'results_r02';OUT.mkdir(exist_ok=True)
def write(name,rows):
 pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False)
def climate_table():
 n=load_climate(); e=pd.read_csv(DATA/'mafraq_era5_seamless_daily_1991_2025.csv').rename(columns={'time':'date','temperature_2m_mean':'T2M','temperature_2m_max':'T2M_MAX','precipitation_sum':'PRECTOTCORR','wind_speed_10m_mean':'WS10M','wind_direction_10m_dominant':'WD10M','soil_moisture_0_to_7cm_mean':'GWETTOP'})
 e.date=pd.to_datetime(e.date);assert np.array_equal(n.date,e.date)
 for c in (n,e):
  assert np.isfinite(c[['T2M','T2M_MAX','PRECTOTCORR','WS10M','WD10M','GWETTOP']]).all().all()
  assert c.WD10M.between(0,360).all() and (c.WS10M>=0).all() and (c.PRECTOTCORR>=0).all()
  assert c.GWETTOP.between(0,1).all()
 return {'POWER':n,'ERA5_seamless':e}
def build(s,climates,origin,wet=False):
 mag=rank(s.xlf); reg=[]; vals=[]; metrics=[]
 for source,c0 in climates.items():
  c=c0.copy()
  if wet:c.GWETTOP=rank(c.GWETTOP) # within-product ranks over fixed full 35-year history, unlike native absolute units
  for epoch,(lo,hi) in PERIODS.items():
   for sea,months in SEASONS.items():
    cc=c[c.date.dt.year.between(lo,hi)&c.date.dt.month.isin(months)]
    vals.append(.5*mag+.5*rank(climate_score(s,cc,origin,dryness=wet)))
    reg.append((source,epoch,sea))
   co=c0[c0.date.dt.year.between(lo,hi)]
   metrics.append(dict(source=source,epoch=epoch,days=len(co),temp_C=co.T2M.mean(),hot_days_per_year=(co.T2M_MAX>=35).sum()/15,precip_mm_per_year=co.PRECTOTCORR.sum()/15,mean_wind_ms=co.WS10M.mean(),wet_native=co.GWETTOP.mean()))
 return np.array(vals),reg,metrics
def normalized(A,k):return A/np.sort(A,axis=1)[:,-k:].sum(axis=1)[:,None]
def main():
 s=load_soil(); climates=climate_table()
 origin=(s.loc[s.distance_m==0,'lat'].mean(),s.loc[s.distance_m==0,'lon'].mean())
 A,regs,climate=build(s,climates,origin); W,regs_w,_=build(s,climates,origin,wet=True)
 assert regs==regs_w and len(A)==16
 # All source and joint optimizations use only magnetic + wind ranks and declared budgets.
 write('climate_context',climate)
 overlap=[]; transfer=[]; chem=[]; picks_all=[]; sensitivity=[]; scen=[]
 for j,(src,ep,sea) in enumerate(regs):
  for i,id in enumerate(s.id):scen.append(dict(source=src,epoch=ep,season=sea,id=id,wind_only_hybrid=A[j,i],wetness_rank_hybrid=W[j,i]))
 write('scenario_scores',scen)
 def eval_chem(site,data,rule,ix,k,f,targets,raw=None):
  for metal,target,col,flag in targets:
   y=data[col].to_numpy()
   val=retention(ix,y,k);lo,hi=tie_retention(raw,y,k) if raw is not None else (val,val)
   assert lo<=val+1e-12 and val<=hi+1e-12
   chem.append(dict(site=site,budget_fraction=f,k=k,rule=rule,metal=metal,target=target,retention=val,tie_min=lo,tie_max=hi,uniform_mean=k*y.mean()/np.sort(y)[-k:].sum(),flagged=flag))
 targets=[(e,t,e+'_'+t,e in ('Cd','Cr')) for e in ELEMENTS for t in TARGETS]
 for k in BUDGETS:
  B=normalized(A,k)
  N,vn,gn=robust_pick(A[:8],k); E,ve,ge=robust_pick(A[8:],k); J,vj,gj=robust_pick(A,k); Q,vq,gq=robust_pick(W,k)
  assert max(gn,ge,gj,gq)<=1e-9
  raw={'magnetic':s.xlf.to_numpy(),'proximity':-s.distance_m.to_numpy(),'magnetic_proximity':.5*rank(s.xlf)+.5*rank(-s.distance_m)}
  selected={n:pick(x,k) for n,x in raw.items()};selected.update(POWER_only=N,ERA5_only=E,joint=J,wetness_rank_joint=Q)
  for name,ix in selected.items():
   r=B[:,ix].sum(axis=1)
   transfer.append(dict(k=k,rule=name,POWER_min=r[:8].min(),ERA5_min=r[8:].min(),joint_min=r.min(),gap_to_joint=vj-r.min()))
   assert r.min()<=vj+1e-5
   picks_all.append(dict(site='Mafraq',k=k,budget_fraction=k/32,rule=name,ids=','.join(map(str,s.id.iloc[ix]))))
   eval_chem('Mafraq',s,name,ix,k,k/32,targets,raw.get(name))
  for aa,bb,ia,ib in [('POWER_only','ERA5_only',N,E),('joint','wetness_rank_joint',J,Q)]:
   inter=len(set(ia)&set(ib));overlap.append(dict(k=k,rule_a=aa,rule_b=bb,overlap=inter,jaccard=inter/(2*k-inter)))
  # leave-one-zero-origin-record-out, not invented factory/source points
  zero=s[s.distance_m==0]
  for ix in zero.index:
   sub=zero.drop(ix); alt=(sub.lat.mean(),sub.lon.mean())
   AA,_,_=build(s,climates,alt);sel,v,g=robust_pick(AA,k); inter=len(set(J)&set(sel))
   sensitivity.append(dict(k=k,excluded_origin_id=int(s.loc[ix,'id']),new_lat=alt[0],new_lon=alt[1],jaccard=inter/(2*k-inter),proxy_utility=v,ids=','.join(map(str,s.id.iloc[sel]))))
 write('source_transfer',transfer);write('source_overlap',overlap);write('origin_sensitivity',sensitivity)
 # External archive: 43 complete paired magnetic rows; all nine metal fields available, Cd flagged.
 p=DATA/'amman_master.csv';assert hashlib.sha256(p.read_bytes()).hexdigest()=='e1804049d7e2819e8b1228eb55db81524caaa18cb6d4745000c20d3ce609d105'
 a=pd.read_csv(p);a=a[a.Coarse_LF_reconstructed.notna()].sort_values('Sample').reset_index(drop=True); assert len(a)==43 and 24 not in a.Sample.values
 targets=[(e,'archived_concentration',e+'_mgkg',e=='Cd') for e in ELEMENTS]
 assert (a[[c for e,t,c,f in targets]]>0).all().all()
 raw={'magnetic':a.Fine_LF_reconstructed.to_numpy(),'proximity':-a.Distance_numeric_m.to_numpy(),'magnetic_proximity':.5*rank(a.Fine_LF_reconstructed)+.5*rank(-a.Distance_numeric_m),'coarse_magnetic':a.Coarse_LF_reconstructed.to_numpy()}
 for f in [.125,.25,.375,.5]:
  k=math.floor(len(a)*f+.5)
  for name,score in raw.items():
   ix=pick(score,k)
   picks_all.append(dict(site='Amman-Airport',k=k,budget_fraction=f,rule=name,ids=','.join(map(str,a.Sample.iloc[ix]))))
   eval_chem('Amman-Airport',a,name,ix,k,f,targets,score)
 C=pd.DataFrame(chem);write('chemical_retention',C);write('selections',picks_all)
 S=C[~C.flagged].groupby(['site','k','budget_fraction','rule','target'],as_index=False).agg(mean_retention=('retention','mean'),mean_uniform=('uniform_mean','mean'),worst_retention=('retention','min'),n=('retention','size'))
 write('chemical_summary',S)
 # Strong sign only when tie envelopes strictly separated; independent of arbitrary tie break.
 rev=[]
 for (site,k,f,metal,tgt),g in C.groupby(['site','k','budget_fraction','metal','target']):
  m=g[g.rule=='magnetic'].iloc[0]; p=g[g.rule=='proximity'].iloc[0]
  low=m.tie_min-p.tie_max; high=m.tie_max-p.tie_min
  sign='magnetic' if low>1e-12 else ('proximity' if high< -1e-12 else 'undetermined')
  rev.append(dict(site=site,k=k,budget_fraction=f,metal=metal,target=tgt,flagged=m.flagged,difference_min=low,difference_max=high,canonical_difference=m.retention-p.retention,certified_preference=sign))
 R=pd.DataFrame(rev);write('tie_preference',R)
 # Per-site per-budget count excludes flagged metals and distinguishes unresolved ties.
 counts=R[~R.flagged].groupby(['site','k','budget_fraction','target','certified_preference']).size().unstack(fill_value=0).reset_index()
 write('tie_preference_counts',counts)
 assert len(C)==4*7*27+4*4*9 and C.retention.between(0,1+1e-12).all()
 # climate product paired checks, no statistical independent observations claim
 n,e=climates.values()
 r=dict(POWER_days=len(n),ERA5_days=len(e),mafraq_records=len(s),amman_records=len(a),chemical_comparisons=len(C),proxy_scenarios=len(A),origin_sensitivity_runs=len(sensitivity),primary_weight=.5,all_checks='PASS',amman_climate_eligibility='HOLD: inconsistent GPS text and unverified direction relative to highway',chemical_targets_used_in_selection=False,source_daily_temperature_correlation=float(n.T2M.corr(e.T2M)),source_daily_wind_speed_correlation=float(n.WS10M.corr(e.WS10M)),mean_wind_direction_cosine=float(np.cos(np.radians(n.WD10M-e.WD10M)).mean()))
 (OUT/'qa.json').write_text(json.dumps(r,indent=2))
 print(json.dumps(r,indent=2));print(pd.DataFrame(climate).to_string(index=False));print(pd.DataFrame(overlap).to_string(index=False));print(pd.DataFrame(transfer).query('k==8 or k==12').to_string(index=False));print(S[(S.budget_fraction==.25)].to_string(index=False));print(counts.to_string(index=False))
if __name__=='__main__':main()
