"""Extract the nearest documented TerraClimate cell, with packed-value decoding."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib
from scipy.io import netcdf_file
root=Path(__file__).resolve().parent
p=root/'data/terra'
s=pd.read_csv(root/'data/portugal_sites.csv').sort_values('ID')
c=pd.read_csv(root/'data/portugal_monthly.csv');c=c[c.source!='TerraClimate']
ledger=pd.read_csv(root/'data/climate_site_ledger.csv');ledger=ledger[ledger.source!='TerraClimate']
raw={};grid=None
for v in ['ws','ppt','tmax','tmin']:
 with netcdf_file(p/f'{v}.nc','r',mmap=False) as d:
  dates=pd.to_datetime(d.variables['time'].data,unit='D',origin='1900-01-01').to_period('M').to_timestamp()
  lat=d.variables['lat'].data;lon=d.variables['lon'].data
  assert dates.equals(pd.date_range('1991-01-01','2025-12-01',freq='MS'))
  if grid is None:grid=(lat,lon)
  else:assert np.array_equal(lat,grid[0]) and np.array_equal(lon,grid[1])
  a=d.variables[v];raw[v]=(a.data.copy(),a._FillValue,a.scale_factor,a.add_offset)
r=[];l=[]
for q in s.itertuples():
 i=int(np.argmin(abs(lat-q.lat)));j=int(np.argmin(abs(lon-q.lon)));assert abs(lat[i]-q.lat)<.017 and abs(lon[j]-q.lon)<.017
 vals={}
 for v,(a,fill,scale,offset) in raw.items():
  z=a[:,i,j];assert not (z==fill).any(),(q.ID,v)
  vals[v]=z.astype(float)*scale+offset
 days=dates.days_in_month
 for t,date in enumerate(dates):r.append(dict(source='TerraClimate',id=q.ID,date=date.strftime('%Y-%m-%d'),days=days[t],temp_C=(vals['tmax'][t]+vals['tmin'][t])/2,wind_ms=vals['ws'][t],rain_mm_day=vals['ppt'][t]/days[t]))
 l.append(dict(source='TerraClimate',id=q.ID,requested_lat=q.lat,requested_lon=q.lon,returned_lat=lat[i],returned_lon=lon[j],file='terra/provenance.json',sha256=hashlib.sha256((p/'provenance.json').read_bytes()).hexdigest(),n_months=420))
c=pd.concat([c,pd.DataFrame(r)],ignore_index=True).sort_values(['source','id','date']);assert len(c)==(36+36+24)*420 and not c.duplicated(['source','id','date']).any()
assert c.temp_C.between(-30,55).all() and (c.wind_ms>=0).all() and (c.rain_mm_day>=0).all()
c.to_csv(root/'data/portugal_monthly.csv',index=False,float_format='%.10f')
pd.concat([ledger,pd.DataFrame(l)],ignore_index=True).sort_values(['source','id']).to_csv(root/'data/climate_site_ledger.csv',index=False)
print(c.groupby('source').agg(sites=('id','nunique'),month_records=('date','size')))
