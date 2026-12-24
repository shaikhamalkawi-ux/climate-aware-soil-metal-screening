"""Public source-specific acquisitions at all 36 GEMAS Portugal WGS84 sites.
POWER monthly native means; ERA5-Seamless daily fields aggregated later.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import json, urllib.request,urllib.parse,time,hashlib
import pandas as pd
ROOT=Path(__file__).resolve().parent
C=ROOT/'data/climate_raw';C.mkdir(exist_ok=True)
s=pd.read_csv(ROOT/'data/gemas_ap_extracted.csv').query("COUNTRY=='PTG'").sort_values('ID')
assert len(s)==36 and s.ID.nunique()==36 and ((s.lon-s.XCOO).abs()<1e-7).all() and ((s.lat-s.YCOO).abs()<1e-7).all()
s.ID=s.ID.astype(int);s.to_csv(ROOT/'data/portugal_sites.csv',index=False)
jobs=[]
for q in s.itertuples():
 params={'parameters':'T2M,WS10M,PRECTOTCORR','community':'AG','longitude':f'{q.lon:.4f}','latitude':f'{q.lat:.4f}','start':1991,'end':2025,'format':'JSON','time-standard':'UTC'}
 url='https://power.larc.nasa.gov/api/temporal/monthly/point?'+urllib.parse.urlencode(params)
 jobs.append(('POWER',str(q.ID),url,[int(q.ID)]))
# Open-Meteo supports comma-separated locations. Use blocks of 4, each query 35 years, 3 daily fields.
for i in range(0,len(s),4):
 sub=s.iloc[i:i+4]
 params={'latitude':','.join(f'{x:.4f}' for x in sub.lat),'longitude':','.join(f'{x:.4f}' for x in sub.lon),'start_date':'1991-01-01','end_date':'2025-12-31','daily':'temperature_2m_mean,precipitation_sum,wind_speed_10m_mean','models':'era5_seamless','wind_speed_unit':'ms','timezone':'GMT'}
 url='https://archive-api.open-meteo.com/v1/archive?'+urllib.parse.urlencode(params)
 ids=sub.ID.astype(int).tolist()
 jobs.append(('ERA5',str(i//4),url,ids))
def fetch(job):
 src,key,url,ids=job;f=C/f'{src}_{key}.json'
 if not f.exists():
  for k in range(4):
   try:
    req=urllib.request.Request(url,headers={'User-Agent':'Research reproducibility/1.0'})
    b=urllib.request.urlopen(req,timeout=100).read();j=json.loads(b)
    if src=='POWER':assert 'properties' in j and 'parameter' in j['properties'],j
    else:assert isinstance(j,list) and len(j)==len(ids) and all('daily' in x for x in j),str(j)[:800]
    f.write_bytes(b);break
   except Exception as e:
    print(f'RETRY {src} {key} {k+1}: {repr(e)}',flush=True);time.sleep(2+3*k)
  else:raise RuntimeError((src,key))
 b=f.read_bytes()
 print('OK',src,key,len(b),flush=True)
 return dict(source=src,key=key,ids=ids,url=url,file=f.name,sha256=hashlib.sha256(b).hexdigest())
# Submit the two API groups concurrently, throttle POWER and ERA5 separately.
from concurrent.futures import ThreadPoolExecutor
J=[]
with ThreadPoolExecutor(5) as p,ThreadPoolExecutor(2) as e:
 futures=[(p if j[0]=='POWER' else e).submit(fetch,j) for j in jobs]
 for x in as_completed(futures):
  try:J.append(x.result())
  except Exception as err:print('FAIL',err,flush=True)
(ROOT/'data/climate_provenance.json').write_text(json.dumps(sorted(J,key=lambda x:(x['source'],x['key'])),indent=2))
assert len(J)==len(jobs),(len(J),len(jobs))
