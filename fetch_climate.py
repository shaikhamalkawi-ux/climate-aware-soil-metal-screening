"""Fetch one regional weather series, not one independent climate series per soil point."""
import urllib.request, urllib.parse, json, datetime, pathlib, hashlib, csv
ROOT=pathlib.Path(__file__).resolve().parent
DATA=ROOT/'data'; DATA.mkdir(exist_ok=True)
LAT,LON=32.387371111111115,36.26922888888889
PARAMS=['T2M','T2M_MAX','PRECTOTCORR','RH2M','WS10M','WD10M','GWETTOP']
BASE='https://power.larc.nasa.gov/api/temporal/daily/point'
provenance=[]
allrows={}
for a in range(1991,2026,5):
 b=min(a+4,2025)
 args=dict(parameters=','.join(PARAMS),community='AG',longitude=LON,latitude=LAT,start=f'{a}0101',end=f'{b}1231',format='JSON',**{'time-standard':'UTC'})
 url=BASE+'?'+urllib.parse.urlencode(args)
 path=DATA/f'power_{a}_{b}.json'
 if path.exists(): raw=path.read_bytes()
 else:
  with urllib.request.urlopen(url,timeout=120) as res: raw=res.read()
  path.write_bytes(raw)
 x=json.loads(raw); p=x['properties']['parameter']
 assert set(p)==set(PARAMS),set(p)
 keys=set(p[PARAMS[0]])
 assert all(set(p[v])==keys for v in PARAMS)
 for day in sorted(keys):
  assert day not in allrows
  allrows[day]=[p[v][day] for v in PARAMS]
 provenance.append(dict(file=path.name,url=url,sha256=hashlib.sha256(raw).hexdigest(),geometry=x['geometry'],header=x.get('header'),parameters=x.get('parameters'),n=len(keys)))
 print(a,b,len(keys),flush=True)
expected=(datetime.date(2025,12,31)-datetime.date(1991,1,1)).days+1
assert len(allrows)==expected
for day,row in allrows.items():
 assert all(float(v)>-900 for v in row), (day,row)
with (DATA/'mafraq_daily_1991_2025.csv').open('w',newline='') as out:
 w=csv.writer(out);w.writerow(['date']+PARAMS);w.writerows([[d]+v for d,v in sorted(allrows.items())])
(DATA/'climate_provenance.json').write_text(json.dumps(provenance,indent=2))
print('COMPLETE',len(allrows))
