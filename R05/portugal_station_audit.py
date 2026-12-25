from analyze import *
import calendar
P=Path(__file__).resolve().parent
N=P/'station_source';N.mkdir(exist_ok=True)
# Use files from validated NOAA manifest; incomplete acquisition is not treated as zero.
manifest=pd.read_csv(N/'download_manifest.csv',dtype={'station':str})
catalog=pd.read_csv(N/'candidate_stations.csv',dtype={'station':str})
manifest=manifest[(manifest.year.between(1991,2005))&(manifest.http==200)].copy()
def season(m):return ['DJF','MAM','JJA','SON'][((m%12)//3)]
mon=[];daily=0
for z in manifest.itertuples():
 f=N/'raw'/f'{z.station}_{z.year}.csv';assert sha(f)==z.sha256
 x=pd.read_csv(f,dtype={'STATION':str,'PRCP_ATTRIBUTES':str,'FRSHTT':str},parse_dates=['DATE']);assert x.STATION.eq(z.station).all() and x.DATE.dt.year.eq(z.year).all() and x.DATE.is_unique
 daily+=len(x);x['valid_wind']=x.WDSP.between(0,200)&(x.WDSP_ATTRIBUTES>=4)
 x['valid_rain']=x.PRCP.between(0,99.98)&x.PRCP_ATTRIBUTES.str.strip().isin(['D','F','G'])
 for mm,g in x.groupby(x.DATE.dt.month):
  nd=calendar.monthrange(z.year,mm)[1];nw=g.valid_wind.sum();both=g.valid_wind&g.valid_rain;nr=both.sum()
  mon.append(dict(station=z.station,year=z.year,month=mm,date=f'{z.year}-{mm:02d}-01',days=nd,season=season(mm),wind_days=int(nw),joint_days=int(nr),wind_ms=g.loc[g.valid_wind,'WDSP'].mean()*.514444,rain_mm_day=g.loc[both,'PRCP'].mean()*25.4,joint_wind_ms=g.loc[both,'WDSP'].mean()*.514444,wind_eligible=nw>=math.ceil(.8*nd),joint_eligible=nr>=math.ceil(.8*nd)))
M=pd.DataFrame(mon);M.to_csv(O/'station_month_ledger.csv',index=False)
eligible={}
for mode in ['wind','joint']:
 g=M[M[mode+'_eligible']].groupby(['station','season']).size().unstack(fill_value=0).reindex(columns=['DJF','MAM','JJA','SON'],fill_value=0)
 eligible[mode]=g.index[(g>=36).all(1)].tolist() # >=80% of 45 months per season
 print(mode,eligible[mode],flush=True)
S=pd.read_csv(D/'sites.csv');S=S[S.COUNTRY=='PTG'].sort_values('ID').reset_index(drop=True)
R=pd.read_csv(D/'r04_portugal_monthly.zip',compression='zip');R['date']=R.date.astype(str);R=R[R.date.str[:4].astype(int).between(1991,2005)]
def dist(lat,lon,st):
 a=np.radians((st.LAT-lat)/2);b=np.radians((st.LON-lon)/2)
 return 6371*2*np.arcsin(np.sqrt(np.sin(a)**2+np.cos(np.radians(lat))*np.cos(np.radians(st.LAT))*np.sin(b)**2))
matches=[];out=[];pol=[]
for mode in ['wind','joint']:
 ST=catalog[catalog.station.isin(eligible[mode])].copy()
 if ST.empty:continue
 for z in S.itertuples():
  ds=dist(z.lat,z.lon,ST);j=ds.idxmin()
  matches.append(dict(mode=mode,id=z.ID,station=ST.loc[j,'station'],station_name=ST.loc[j,'STATION NAME'],station_lat=ST.loc[j,'LAT'],station_lon=ST.loc[j,'LON'],distance_km=ds.loc[j],within75=bool(ds.loc[j]<=75)))
 match=pd.DataFrame(matches);match=match[(match['mode']==mode)&match.within75]
 if len(match)<4:continue
 Q=S.set_index('ID').loc[match.id].reset_index();ids=Q.ID.to_numpy();n=len(Q)
 for z in match.itertuples():
  g=M[(M.station==z.station)&M[mode+'_eligible']].copy()
  for seas,g in g.groupby('season'):
   for src in ['NOAA_GSOD','POWER','TerraClimate']:
    if src=='NOAA_GSOD':
     v=g.wind_ms if mode=='wind' else g.joint_wind_ms;rain=g.rain_mm_day;days=g.days
    else:
     L=R[(R.id==z.id)&(R.source==src)].merge(g[['date','season']],on='date',validate='one_to_one')
     # TerraClimate exact archived source string may have version suffix; fail closed.
     if len(L)!=len(g):raise RuntimeError((src,len(L),len(g),R.source.unique().tolist()))
     v=L.wind_ms;rain=L.rain_mm_day;days=L.days
    H=v**2 if mode=='wind' else v**2/(1+rain)
    out.append(dict(mode=mode,id=z.id,season=seas,source=src,months=len(g),H=np.average(H,weights=days)))
 A=pd.DataFrame(out);A=A[A['mode']==mode].pivot(index=['source','season'],columns='id',values='H').loc[:,ids]
 W=np.stack([rankdata(Q.SUSCEPTIBI)*2-1+rankdata(x)*2-1 for x in A.values]).astype(int).T
 Y=Q[METALS].to_numpy();idx=np.array(A.index.get_level_values('source'));noaa=idx=='NOAA_GSOD'
 for f in [.1,.25,.4]:
  k=math.floor(n*f+.5);k=max(1,k)
  a=top(Q.SUSCEPTIBI.to_numpy(),k,ids)
  b=top(np.mean(A.values[noaa],axis=0),k,ids)
  j,q,d,st,_,_,_=optimum(W,k)
  train,qt,_,stt,_,_,_=optimum(W[:,~noaa],k)
  for rule,ix in [('magnetic',a),('station_climate_only',b),('all_source_robust',j),('grid_only_robust',train)]:
   z=Y[ix].sum(0)/den(Y,k); pr=W[ix].sum(0)/den(W,k)
   pol.append(dict(mode=mode,n=n,stations=match.station.nunique(),fraction=f,k=k,rule=rule,ids=idsstr(ids,ix),all_proxy_min=pr.min(),station_proxy_min=pr[noaa].min(),actual_min=z.min(),actual_mean=z.mean(),weakest=METALS[z.argmin()],delta_min=z.min()-(Y[a].sum(0)/den(Y,k)).min(),optimum_certified=st=='infeasible' and stt=='infeasible'))
pd.DataFrame(matches).to_csv(O/'station_mapping.csv',index=False);pd.DataFrame(out).to_csv(O/'station_scenario_scores.csv',index=False);pd.DataFrame(pol).to_csv(O/'station_policies.csv',index=False)
qa=dict(station_year_files=len(manifest),daily_rows=daily,station_months=len(M),eligible_wind_stations=len(eligible['wind']),eligible_joint_stations=len(eligible['joint']),source='NOAA GSOD',period='1991-2005 (pre-collection)',distance_limit_km=75,coverage='>=80% days per month; >=36 of 45 months per season')
(O/'station_qa.json').write_text(json.dumps(qa,indent=2));print(qa,flush=True)
