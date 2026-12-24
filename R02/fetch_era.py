"""Fetch openly available ERA5 + ERA5-Land reanalysis via Open-Meteo; daily GMT."""
import urllib.parse, urllib.request, json, hashlib, time
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parent
p=ROOT/'data'
coords=(32.38737111111111,36.26922888888889)
variables=['temperature_2m_mean','temperature_2m_max','precipitation_sum','wind_speed_10m_mean','wind_direction_10m_dominant','soil_moisture_0_to_7cm_mean']
frames=[];sources=[]
for lo,hi in [(1991,2000),(2001,2010),(2011,2020),(2021,2025)]:
 params=dict(latitude=coords[0],longitude=coords[1],start_date=f'{lo}-01-01',end_date=f'{hi}-12-31',daily=','.join(variables),models='era5_seamless',wind_speed_unit='ms',timezone='GMT')
 url='https://archive-api.open-meteo.com/v1/archive?'+urllib.parse.urlencode(params)
 path=p/f'era5_seamless_mafraq_{lo}_{hi}.json'
 if not path.exists():
  for attempt in range(4):
   try:
    req=urllib.request.Request(url,headers={'User-Agent':'Research reproducibility/1.0'})
    blob=urllib.request.urlopen(req,timeout=80).read(); j=json.loads(blob)
    assert 'daily' in j,j;path.write_bytes(blob);break
   except Exception as e:
    print('retry',attempt,e,flush=True);time.sleep(3*(attempt+1))
  else:raise RuntimeError(url)
 j=json.loads(path.read_bytes())
 sources.append({'url':url,'file':path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'returned_latitude':j['latitude'],'returned_longitude':j['longitude'],'units':j['daily_units']})
 frames.append(pd.DataFrame(j['daily']))
 print(lo,hi,len(frames[-1]),flush=True)
c=pd.concat(frames,ignore_index=True)
assert len(c)==12784 and c.time.is_unique and not c.isna().any().any()
c.to_csv(p/'mafraq_era5_seamless_daily_1991_2025.csv',index=False)
(p/'era5_provenance.json').write_text(json.dumps({'source':'Open-Meteo historical API; ERA5-Seamless combines ERA5 and ERA5-Land; non-identical daily wind aggregation compared with NASA POWER','requested_coordinates':coords,'sources':sources,'attribution':'Copernicus Climate Change Service (C3S), ECMWF, via Open-Meteo (CC BY 4.0; source terms apply).'},indent=2))
