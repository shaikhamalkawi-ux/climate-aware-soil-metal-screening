"""Convert source responses to matched calendar months while preserving source IDs and units."""
from pathlib import Path
import json,hashlib,math
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
s=pd.read_csv(ROOT/'data/portugal_sites.csv').sort_values('ID')
C=ROOT/'data/climate_raw'
records=[]; metadata=[]
for q in s.itertuples():
 f=C/f'POWER_{q.ID}.json'
 if not f.exists():continue
 j=json.loads(f.read_bytes())
 a=j['properties']['parameter']; rows=[]
 for year in range(1991,2026):
  for month in range(1,13):
   date=pd.Timestamp(year,month,1);key=date.strftime('%Y%m')
   rows.append({'source':'POWER','id':int(q.ID),'date':date,'days':date.days_in_month,'temp_C':a['T2M'][key],'wind_ms':a['WS10M'][key],'rain_mm_day':a['PRECTOTCORR'][key]})
 records+=rows
 metadata.append(dict(source='POWER',id=int(q.ID),requested_lat=q.lat,requested_lon=q.lon,returned_lat=j['geometry']['coordinates'][1],returned_lon=j['geometry']['coordinates'][0],file=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),n_months=len(rows)))
for i in range(0,len(s),4):
 f=C/f'ERA5_{i//4}.json'
 if not f.exists():continue
 j=json.loads(f.read_bytes());assert len(j)==len(s.iloc[i:i+4])
 for qq,x in zip(s.iloc[i:i+4].itertuples(),j):
  # Provider order and spatial consistency both checked. API returns grid-cell coords.
  assert abs(qq.lat-x['latitude'])<.20 and abs(qq.lon-x['longitude'])<.20,(qq.ID,x['latitude'],x['longitude'])
  d=pd.DataFrame(x['daily']).rename(columns={'time':'date','temperature_2m_mean':'temp_C','wind_speed_10m_mean':'wind_ms','precipitation_sum':'rain_mm'})
  d.date=pd.to_datetime(d.date);assert len(d)==12784 and d.date.is_unique and np.array_equal(d.date,pd.date_range('1991-01-01','2025-12-31'))
  assert not d.isna().any().any() and (d.rain_mm>=0).all() and (d.wind_ms>=0).all()
  d['month']=d.date.dt.to_period('M').dt.to_timestamp()
  for m,g in d.groupby('month'):
   assert len(g)==m.days_in_month
   records.append(dict(source='ERA5',id=int(qq.ID),date=m,days=len(g),temp_C=g.temp_C.mean(),wind_ms=g.wind_ms.mean(),rain_mm_day=g.rain_mm.mean()))
  metadata.append(dict(source='ERA5',id=int(qq.ID),requested_lat=qq.lat,requested_lon=qq.lon,returned_lat=x['latitude'],returned_lon=x['longitude'],file=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),n_months=420))
c=pd.DataFrame(records).sort_values(['source','id','date'])
assert not c.duplicated(['source','id','date']).any() and (c.rain_mm_day>=0).all() and (c.wind_ms>=0).all() and c.temp_C.between(-30,55).all()
assert c.groupby(['source','id']).size().eq(420).all()
c.to_csv(ROOT/'data/portugal_monthly.csv',index=False,float_format='%.10f')
pd.DataFrame(metadata).sort_values(['source','id']).to_csv(ROOT/'data/climate_site_ledger.csv',index=False)
print(c.groupby('source').agg(sites=('id','nunique'),month_records=('date','size')).to_string())
