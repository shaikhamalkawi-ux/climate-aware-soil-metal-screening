from pathlib import Path
import requests,hashlib,json,concurrent.futures,urllib.parse
P=Path(__file__).resolve().parent; out=P/'raw';out.mkdir(exist_ok=True)
def get(v):
 params={'var':v,'north':56,'south':35,'west':-11,'east':20,'time_start':'1991-01-01T00:00:00Z','time_end':'2005-12-31T23:59:59Z','horizStride':4,'accept':'netcdf','addLatLon':'true'}
 u='https://thredds.northwestknowledge.net/thredds/ncss/grid/agg_terraclimate_'+v+'_1950_CurrentYear_GLOBE.nc?'+urllib.parse.urlencode(params)
 f=out/f'terra_{v}.nc'
 try:
  r=requests.get(u,timeout=170);r.raise_for_status();b=r.content;assert b.startswith(b'CDF') or b.startswith(b'\x89HDF');f.write_bytes(b);print(v,len(b),flush=True);return dict(var=v,url=u,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),status=200)
 except Exception as e:print(v,repr(e),flush=True);return dict(var=v,url=u,status='failed',error=str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: res=list(ex.map(get,['ws','ppt','tmax','tmin']))
(out/'terra_manifest.json').write_text(json.dumps(res,indent=2))
