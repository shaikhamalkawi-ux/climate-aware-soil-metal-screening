"""Extract the public GSI GEMAS source exactly, requiring point geometry and identifiers."""
import zipfile,struct,hashlib,math
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parent
zpath=ROOT/'data/gemas_source.zip'
assert hashlib.sha256(zpath.read_bytes()).hexdigest()=='5d12bc896f2899ed405d1f41bec7a6648febb5d5ffc5de9ab9da8db14786f9b4'
z=zipfile.ZipFile(zpath)
base='IE_GSI_GEMAS_Agricultural_Soil_Ap_Samples_AR_XRF_EU_WGS84'
assert 'GCS_WGS_1984' in z.read(base+'.prj').decode()
b=z.read(base+'.dbf');n,hlen,rl=struct.unpack('<IHH',b[4:12]);fields=[]
offset=1
for i in range(32,hlen-1,32):
 name=b[i:i+11].split(b'\0')[0].decode('latin1');typ=chr(b[i+11]);width=b[i+16]
 fields.append((name,typ,offset,width));offset+=width
assert offset==rl and n==2113
rows=[]
for i in range(n):
 v=b[hlen+i*rl:hlen+(i+1)*rl]; assert v[:1]==b' '
 d={}
 for name,typ,off,w in fields:
  s=v[off:off+w].decode('utf-8',errors='replace').strip()
  d[name]=(float(s) if s else float('nan')) if typ=='N' else s
 rows.append(d)
d=pd.DataFrame(rows)
# ESRI shapefile record headers big-endian, Point contents little-endian, n identical.
sh=z.read(base+'.shp');assert struct.unpack('<I',sh[32:36])[0]==1
points=[];pos=100
while pos<len(sh):
 i,w=struct.unpack('>II',sh[pos:pos+8]);v=sh[pos+8:pos+8+2*w];typ=struct.unpack('<I',v[:4])[0]
 if typ==1:lon,lat=struct.unpack('<dd',v[4:20])
 elif typ==0:lon,lat=float('nan'),float('nan')
 else:raise ValueError(typ)
 points.append((i,lon,lat));pos+=8+2*w
assert len(points)==len(d) and [p[0] for p in points]==list(range(1,n+1))
d['lon']=[p[1] for p in points];d['lat']=[p[2] for p in points]
# Work on Portugal and Spain separately; no data-driven chemical choice.
d['record']=range(1,n+1)
columns=['record','ID','COUNTRY','TYPE_','XCOO','YCOO','lon','lat','SUSCEPTIBI','SUSCEPTI_1','AS_','CD','CR','CU','NI','PB','ZN','CO','FE','MN','PH_CACL2','CLAY']
d[columns].to_csv(ROOT/'data/gemas_ap_extracted.csv',index=False)
print('country counts:',d.COUNTRY.value_counts().to_string())
print(d.loc[d.COUNTRY.str.lower().str.contains('portugal|spain'),'COUNTRY'].value_counts())
print(d[columns].head(15).to_string(index=False))
print('ids',d.ID.notna().sum(),d.ID.nunique(), 'coordinate diffs',(d.lon-d.XCOO).abs().describe(),(d.lat-d.YCOO).abs().describe())
print('mag',d[['SUSCEPTIBI','SUSCEPTI_1']].describe())
