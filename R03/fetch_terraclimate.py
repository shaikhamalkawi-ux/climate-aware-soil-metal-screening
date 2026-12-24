"""Optional third-source rectangular TerraClimate v1.1 historical monthly subset."""
import urllib.request,urllib.parse,hashlib,json,concurrent.futures
from pathlib import Path
root=Path(__file__).resolve().parent
p=root/'data/terra';p.mkdir(exist_ok=True)
def get(v):
 url='https://thredds.northwestknowledge.net/thredds/ncss/grid/agg_terraclimate_'+v+'_1950_CurrentYear_GLOBE.nc?'+urllib.parse.urlencode({'var':v,'north':41.85,'south':36.98,'west':-9.42,'east':-6.42,'time_start':'1991-01-01T00:00:00Z','time_end':'2025-12-31T23:59:59Z','horizStride':1,'accept':'netcdf','addLatLon':'true'})
 f=p/f'{v}.nc'
 try:
  r=urllib.request.urlopen(url,timeout=150); b=r.read(); print(v,r.status,len(b),b[:12],flush=True)
  if not (b.startswith(b'CDF') or b.startswith(b'\x89HDF')):raise RuntimeError(b[:250])
  f.write_bytes(b);return {'var':v,'url':url,'file':f.name,'sha256':hashlib.sha256(b).hexdigest()}
 except Exception as e:print(v,repr(e),flush=True);return None
with concurrent.futures.ThreadPoolExecutor(2) as ex:r=list(ex.map(get,['ws','ppt','tmax','tmin']))
(p/'provenance.json').write_text(json.dumps(r,indent=2))
