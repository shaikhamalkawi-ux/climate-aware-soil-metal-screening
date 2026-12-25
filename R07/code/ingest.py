"""R07 new admissions, source-level sensitivities and additional geographic holdouts."""
from pathlib import Path
import numpy as np,pandas as pd,openpyxl,zipfile,struct,re,io,json,hashlib
from scipy.spatial.distance import cdist
from fractions import Fraction
W=Path(__file__).resolve().parents[2];P=W/'R07';S=P/'source';D=P/'private';O=P/'results';old=W/'R06/private'
met=['CD','CO','CR','CU','FE','MN','NI','PB','ZN'];ledger=[];aud=[]
def save(name,d,panel,scope,role,source,notes):
 d=d[['id','group','mag']+panel].copy()
 for c in ['mag']+panel:d[c]=pd.to_numeric(d[c],errors='coerce')
 total=len(d);d=d[np.isfinite(d.mag)&np.isfinite(d[panel]).all(1)&(d[panel]>0).all(1)].copy()
 assert len(d)>=6 and d.id.astype(str).is_unique
 d.to_csv(D/(name+'.csv'),index=False)
 ledger.append(dict(frame=name,n_source=total,n=len(d),groups=d.group.nunique(),panel=','.join(panel),scope=scope,role=role,source=source,notes=notes))
 print(name,len(d),d.group.nunique(),panel,flush=True)
# Verify bytes against provider hashes; duplicate of Nanjing is not new
for f in S.glob('*_metadata.json'):
 for a in json.loads(f.read_text()):
  p=S/(f.name.split('_')[0]+'_'+a['filename']);h=hashlib.sha256(p.read_bytes()).hexdigest()
  assert h==a['content_details']['sha256_hash'];aud.append(dict(file=p.name,sha256=h,provider_match=True))
# Loess, exact ID AND printed depth, bulk-only
f=next(S.glob('c47*.xlsx'));w=openpyxl.load_workbook(f,data_only=True,read_only=True)
a={r[1]:r for r in w['Table 1'].iter_rows(min_row=4,max_col=15,values_only=True) if isinstance(r[1],str) and re.fullmatch(r'(WN|YB)19-\d+',r[1])}
b={r[1]:r for r in w['Table S1 '].iter_rows(min_row=4,max_col=25,values_only=True) if isinstance(r[1],str) and re.fullmatch(r'(WN|YB)19-\d+',r[1])}
assert set(a)==set(b) and len(a)==30
rows=[]
for k,r in a.items():
 v=b[k];assert r[3]==v[2]
 rows.append(dict(id=k,group=k[:2],mag=r[6],CD=r[8],CR=v[13],MN=v[14],NI=v[15],ZN=v[16],PB=v[24],FE=v[5]*10000*0.69943))
save('Loess',pd.DataFrame(rows),['CD','CR','FE','MN','NI','PB','ZN'],'two loess/paleosol profiles, bulk chemistry','NEW_STRESS','doi:10.17632/c47swmm729.1','Table 1 + S1 exact ID and cm depth, duplicates/standards/leaching fractions excluded; Fe2O3 wt% converted to elemental Fe mg/kg, 0.69943; other targets ug/g = mg/kg. CC BY 4.0.')
# Polish soil cores, PDF table means directly aligned by core and cm depth. Exclude Ni (n/a) and 30cm dubious duplicated MS row K1-K34 and missing 30cm LG.
txt=(S/'poland2025_supplement.txt').read_text()
lines=txt.splitlines();mag={};names=[];mode=0
for line in lines:
 if 'Table S3' in line:break
 if 'Table S1' in line:mode=1
 if 'Table S2' in line:mode=2
 if mode and re.search(r'\[cm\]\s+[GK]\d+',line):
  names=re.findall(r'[GK]\d+',line);assert len(names)==10
 if mode and names and (m:=re.match(r'^\s*(\d+)\s+(\d[\d.]*|n/a)\s+',line)):
  z=line.split()
  if len(z)==11 and int(z[0]) in range(2,31,2):
   depth=int(z[0])
   if depth==30:continue # common recorded 2-28 cm, no exceptional duplicated 30cm values
   for name,val in zip(names,z[1:]):mag[(name,depth)]=float(val) if val!='n/a' else np.nan
assert len(mag)==280
core=None;depth=None;means=[];reps=[];mean_checks=[];mismatch=[]
for line in lines:
 if (m:=re.search(r'topsoil core number ([GK])-(\d+)',line)):
  core=''.join(m.groups());depth=None;reps=[]
 if not core:continue
 if re.fullmatch(r'\s*(?:[2-9]|[12]\d|30)\s*',line):
  depth=int(line.strip());continue
 z=line.split()
 if len(z)==10 and z[0] in ['1','2','3','4','5']:
  try:reps.append([float(v) if v not in ('n/a','n.d.','n.d','–','-') else np.nan for v in z[1:]])
  except ValueError:pass
 if z and z[0]=='mean':
  if len(z)!=10 or len(reps)!=5 or depth is None:
   mismatch.append((core,depth,-1,np.nan,np.nan,np.nan));depth=None;reps=[];continue
  assert depth is not None,(core,line)
  try:v=np.array([float(x) if x not in ['n/a','n.d.','–','-'] else np.nan for x in z[1:]])
  except ValueError:raise ValueError((core,depth,line))
  assert len(reps)==5
  rr=np.array(reps)
  # Printed mean vs available readings audit, allow rounding and n/a; report differences, retain published mean.
  for j in [2,3,5,7,8]:
   if np.isfinite(v[j]) and np.isfinite(rr[:,j]).any():
    diff=abs(v[j]-np.nanmean(rr[:,j]));mean_checks.append(diff)
    if diff>.12:mismatch.append((core,depth,j,v[j],float(np.nanmean(rr[:,j])),diff))
  if (core,depth) in mag:
   means.append(dict(id=f'{core}-{depth}',group=core,mag=mag[(core,depth)],CR=v[2],MN=v[3],ZN=v[5],PB=v[7],FE=v[8]*10000*.69943))
  depth=None;reps=[]
# Mean discrepancies in target cells: decide prior to outcomes. Exclude specific rows if source observed mean differs > rounding .12; Fe conversion after compare.
# Some means may reflect special handling nondetects; retain explicitly flagged reported means only if all selected target positive and consistent.
bad={(x[0],x[1]) for x in mismatch};panel=['CR','FE','MN','PB','ZN'];df=pd.DataFrame(means)
print('Poland mean check',len(means),len(mean_checks),len(mismatch),mismatch[:14],flush=True)
pd.DataFrame(mismatch,columns=['core','depth','target_index','printed_mean','replicate_available_mean','abs_difference']).to_csv(O/'poland_mean_discrepancies.csv',index=False)
df=df[~df.id.isin({f'{c}-{d}' for c,d in bad})]
save('PolandCores',df,panel,'20 topsoil cores, 2–28 cm depth, two areas','NEW_STRESS','doi:10.7494/geol.2025.51.2.133','CC BY 4.0 PDF supplement S1–S22, direct ID/depth match, one printed mean per depth; excluded 30cm, incomplete replicate lines and replicate-discrepant target rows; Ni absent, Fe2O3 converted; no independence of horizons.')
# 2020 Polish selected peak specimens; primary screening frame preselected before chemistry; do not call representative topsoil.
t=(S/'poland_urban_park.txt').read_text().split('Table 1. Mass magnetic susceptibility',1)[1].split('W badaniach potwierdzono',1)[0]
rows=[]
for l in t.splitlines():
 z=l.split()
 if len(z)==14 and z[0].isdigit() and all(q.isdigit() for q in z):
  v=list(map(float,z));i=int(v[0]);rows.append(dict(id=str(i),group='TG' if i<=8 else 'B',mag=v[1],**dict(zip(met,v[4:13]))))
# Actual table is 13 numeric columns: ID,mag,fd,Ag,Cd,Co,Cr,Cu,Fe,Mn,Ni,Pb,Zn. 
if not rows:
 for l in t.splitlines():
  z=l.split()
  if len(z)==13 and z[0].isdigit() and all(q.isdigit() for q in z):
   v=list(map(float,z));i=int(v[0]);rows.append(dict(id=str(i),group='TG' if i<=8 else 'B',mag=v[1],**dict(zip(met,v[4:13]))))
assert sorted(int(r['id']) for r in rows)==list(range(1,17))
save('PolandPeaks',pd.DataFrame(rows),met,'magnetic peak-selected extracts from two Polish soil core sites','NEW_STRESS','doi:10.32045/PG-2020-014','Table 1; selected peak specimens, aqua regia; 16 published rows; group assignment TG 1–8, B 9–16 from text; article rights not explicitly resolved, private aggregate only.')
# Three original sensitivities
z=zipfile.ZipFile(W/'sample35/belgian.zip');b=pd.read_csv(io.BytesIO(z.read('results/source_rows_PRIVATE.csv')))
r=b[b.ancillary.eq(0)];a=pd.read_csv(old/'Belgium.csv',dtype={'id':str});a=a[a.id.isin(r.id.astype(str))]
save('BelgiumParent',a,['FE','MN','CU','ZN'],'Belgium parent-only','SENSITIVITY','R06 Belgium','ancillary==0; no extra independent records.')
a=pd.read_csv(old/'Amazon.csv');save('AmazonPositive',a[a.mag>0],['CU','NI','PB','ZN'],'Amazon positive magnetic only','SENSITIVITY','R06 Amazon','excludes zero/nonpositive MS; no extra independent records.')
z=zipfile.ZipFile(W/'sample35/lapaz.zip');a=pd.read_csv(io.BytesIO(z.read('table1_chemistry.csv')));b=pd.read_csv(io.BytesIO(z.read('table4_magnetic.csv')));c=pd.read_csv(io.BytesIO(z.read('sample_crosswalk.csv')))
d=c.merge(a,left_on='chemistry_label',right_on='source_id',validate='one_to_one').merge(b,left_on='magnetic_label',right_on='source_id',validate='one_to_one')
d=d[d.id!='background'];r=pd.DataFrame(dict(id=d.id,group=d.id.str.replace(r'[- ]\d+$','',regex=True),mag=d.chi_lf,**{m.upper():d[m] for m in ['Cd','Co','Cr','Cu','Ni','Pb','Zn']}))
save('LaPazAlias',r,['CD','CO','CR','CU','NI','PB','ZN'],'La Paz conditional aliases','SENSITIVITY','R06 La Paz','explicit conditional alias crosswalk, not authoritative match; provisional table, no extra independent campaign.')
# GEMAS within-survey, new country codes, buffer prior 716 by 100 km, minimum 20 solely sample count.
raw=W/'r06input/base/R05/raw/gemas_source.zip';z=zipfile.ZipFile(raw);f=next(n for n in z.namelist() if 'Ap_Samples_AR_XRF' in n and n.endswith('.dbf'));b=z.read(f);n,h,r=struct.unpack_from('<IHH',b,4);ds=[];off=1
for pos in range(32,h-1,32):
 q=b[pos:pos+32];ds.append((q[:11].split(b'\0')[0].decode(),off,q[16]));off+=q[16]
cols=['ID','COUNTRY','TYPE_','XLAEA','YLAEA','SUSCEPTIBI']+met;records=[]
for i in range(n):
 rec=b[h+i*r:h+(i+1)*r];records.append({v:rec[o:o+l].decode('ascii',errors='replace').strip() for v,o,l in ds if v in cols})
a=pd.DataFrame(records);train=pd.read_csv(old/'GEMAS.csv',dtype={'ID':str})
for c in ['ID','XLAEA','YLAEA','SUSCEPTIBI']+met:a[c]=pd.to_numeric(a[c],errors='coerce')
a=a[(a.ID>0)&(a.TYPE_=='Ap')&~a.COUNTRY.isin(train.COUNTRY.unique())&a.COUNTRY.ne('')];a=a[np.isfinite(a[['XLAEA','YLAEA','SUSCEPTIBI']+met]).all(1)&(a[met]>0).all(1)&(a.SUSCEPTIBI>0)]
assert a.ID.is_unique and not set(a.ID.astype(int).astype(str))&set(train.ID)
a['mindist']=cdist(a[['XLAEA','YLAEA']],train[['XLAEA','YLAEA']]).min(1);checks=[]
for c,g in a.groupby('COUNTRY'):
 v=g[g.mindist>=100000].copy();checks.append(dict(country=c,n_eligible=len(g),n_buffered=len(v),admitted=len(v)>=20))
 if len(v)<20:continue
 v['id']=v.ID.astype(int).astype(str);v['group']=(v.XLAEA//200000).astype(int).astype(str)+'_'+(v.YLAEA//200000).astype(int).astype(str);v['mag']=v.SUSCEPTIBI
 save('GEMAS_'+c,v,met,'new geographic within GEMAS','NEW_GEOGRAPHY','same GSI GEMAS AR/XRF archive R06','country not in 5 R06 training/test countries; min 100km from all 716 original sites, 200km blocks; rank only; >=20.')
pd.DataFrame(checks).to_csv(O/'gemas_geography_admission.csv',index=False)
pd.DataFrame(aud).to_csv(O/'download_hashes.csv',index=False)
pd.DataFrame(ledger).to_csv(O/'new_source_ledger.csv',index=False)
