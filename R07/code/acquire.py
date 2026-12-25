from urllib.request import urlopen,Request
import concurrent.futures,json,pathlib,hashlib
p=pathlib.Path(__file__).resolve().parents[1]/'source'
ids=['c47swmm729','pwjh8gpz93','kzf4dcpwys','7wrzf352tx']
def fetch(u):
 with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0','Accept':'*/*'}),timeout=35) as r:return r.read()
def get(id):
 for endpoint in [f'https://data.mendeley.com/public-api/datasets/{id}/files?folder_id=root&version=1',f'https://data.mendeley.com/public-api/datasets/{id}/files?version=1']:
  try:
   data=json.loads(fetch(endpoint));print(id,str(data)[:500],flush=True);(p/(id+'_metadata.json')).write_text(json.dumps(data,indent=2))
   for f in data:
    print('FILE',id,f.get('filename'),f.get('content_details'),flush=True)
    u=f.get('content_details',{}).get('download_url')
    if not u:continue
    z=fetch(u);dest=p/(id+'_'+f['filename']);dest.write_bytes(z);print('SAVED',dest,len(z),hashlib.sha256(z).hexdigest(),flush=True)
   return
  except Exception as e:print(id,str(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(get,ids))
