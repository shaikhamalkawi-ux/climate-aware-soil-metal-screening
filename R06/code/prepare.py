"""Prepare private inputs from source archives. Usage: python R06/code/prepare.py (workspace layout)."""
from pathlib import Path
from zipfile import ZipFile
import io, hashlib, json, re
from fractions import Fraction
import numpy as np,pandas as pd,openpyxl
from docx import Document
from scipy.stats import rankdata
ROOT=Path(__file__).resolve().parents[1]; W=ROOT.parent; OUT=ROOT/'private';OUT.mkdir(exist_ok=True)
METALS=['CD','CO','CR','CU','FE','MN','NI','PB','ZN']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def finite(x):return isinstance(x,(int,float)) and np.isfinite(x)
ledger=[]
def save(source,df,panel,original_n,scope,licence,paths,notes):
 df=df.copy()
 for c in ['mag']+panel:df[c]=pd.to_numeric(df[c],errors='coerce')
 initial=len(df); ok=np.isfinite(df.mag)&np.isfinite(df[panel]).all(1)&(df[panel]>0).all(1)
 df=df.loc[ok].reset_index(drop=True)
 assert len(df)>5 and df.id.astype(str).is_unique
 df[['id','group','mag']+panel].to_csv(OUT/(source+'.csv'),index=False)
 ledger.append(dict(source=source,records_original=original_n,frame_before_numeric_gate=initial,n=len(df),groups=int(df.group.nunique()),panel=','.join(panel),scope=scope,license_status=licence,files=';'.join(str(p.relative_to(W)) for p in paths),sha256=';'.join(sha(p) for p in paths),notes=notes))
 print(source,len(df),panel,'groups',df.group.nunique(),flush=True)
def xl(p,sheet=0):return pd.read_excel(p,sheet_name=sheet,header=None)
# GEMAS and climate join: exact country and ID, verify coordinates concordance.
p=W/'r06input/base/R05/data/sites.csv'; cp=W/'r06input/climate.csv'
a=pd.read_csv(p); b=pd.read_csv(cp); m=a.merge(b,on=['ID','COUNTRY'],suffixes=('','_clim'),validate='one_to_one')
assert len(m)==len(a)==len(b)==716 and np.max(abs(m[['lat','lon']].to_numpy()-m[['lat_clim','lon_clim']].to_numpy()))<1e-8
assert m.complete_36_months.all() and m[METALS].gt(0).all().all()
m['mag']=m.SUSCEPTIBI
for name,stem in [('temp','tavg'),('prec','prec'),('wind','wind')]:
 cols=[f'{stem}_{i:02}' for i in range(1,13)]; assert m[cols].notna().all().all()
 m[name+'_annual']=m[cols].sum(axis=1) if name=='prec' else m[cols].mean(axis=1)
 m[name+'_sd']=m[cols].std(axis=1,ddof=0)
m.to_csv(OUT/'GEMAS.csv',index=False)
# audit Fe normalized raw source actually requires Fe2O3; decode source shapefile
import struct
raw=W/'r06input/base/R05/raw/gemas_source.zip'
with ZipFile(raw) as z:
 f=next(n for n in z.namelist() if 'Ap_Samples_AR_XRF' in n and n.endswith('.dbf'))
 bdb=z.read(f);nrec,hlen,rlen=struct.unpack_from('<IHH',bdb,4);ds=[];pos=32;off=1
 while bdb[pos]!=13:
  q=bdb[pos:pos+32];name=q[:11].split(b'\x00')[0].decode();width=q[16];ds.append((name,off,width));off+=width;pos+=32
 rr=[]
 for j in range(nrec):
  rec=bdb[hlen+j*rlen:hlen+(j+1)*rlen];v={n:rec[o:o+l].decode('ascii',errors='replace').strip() for n,o,l in ds};rr.append(v)
 rt=pd.DataFrame(rr);
 for c in ['ID','SUSCEPTIBI','SUSCEPTI_1','FE2O3']:
  if c in rt:rt[c]=pd.to_numeric(rt[c],errors='coerce')
 fields=list(rt.columns);print('DBF iron fields',[x for x in fields if 'FE' in x],flush=True)
 fename=next(x for x in fields if x.upper()=='FE2O3')
 a2=rt[rt.ID.notna()].copy();a2=a2[a2.ID.isin(a.ID)]
 err=np.abs(a2.SUSCEPTI_1*a2[fename]-a2.SUSCEPTIBI)
(OUT/'gemas_audit.json').write_text(json.dumps(dict(n=len(m),complete_month_cells=716*36,mag_Fe_normalized_identity_max=float(err.max()),identity_n=int(err.notna().sum()),source_sha=sha(raw),climate_sha=sha(cp)),indent=2))
# source records never included in public package
p=W/'sample35/china_author.xlsx'; w=openpyxl.load_workbook(p,read_only=True,data_only=True)
rows=[]
for r in w.active.iter_rows(min_row=3,values_only=True):
 if finite(r[0]) and r[1] is not None:
  rows.append(dict(id=str(r[1]),group=str((r[37],r[38])),mag=r[13],NI=r[2],PB=r[4],ZN=r[5],CR=r[6],FE=r[7]))
assert len(rows)==165
save('Qiao',pd.DataFrame(rows),['CR','FE','NI','PB','ZN'],165,'soil; repeated coordinates','CC BY-NC-SA 4.0 recorded, controlled until reuse approval',[p],'Official MD5 matches 7b9f25dd903cf9e1c231ff1d3946fa5a; 157 complete common-panel specimens, clustered locations; Fe g/kg.')
p=W/'sample35/dong.xlsx';w=openpyxl.load_workbook(p,read_only=True,data_only=True)
A={str(int(r[0])):r for r in w['heavy metal'].iter_rows(min_row=3,values_only=True) if finite(r[0])}
B={str(int(str(r[0]).split('-')[0])):r for r in w['MS'].iter_rows(min_row=3,values_only=True) if r[0] and str(r[0]).endswith('-2')}
assert len(A)==len(B)==122 and A.keys()==B.keys()
rows=[]
for k,a in A.items():
 b=B[k]; assert a[1:3]==b[1:3]
 rows.append(dict(id=k,group=str((a[1],a[2])),mag=b[3],**dict(zip(['CD','CR','CU','NI','PB','ZN'],a[3:9]))))
save('Dong',pd.DataFrame(rows),['CD','CR','CU','NI','PB','ZN'],122,'soil; shallow MS channel, depth equivalence conditional','original workbook rights pending; controlled',[p],'Exact ID+coordinate pairs, anomaly site 121; no climate/location regressors; no inferred chemistry depth.')
p=W/'sample35/yunfu.xlsx'; w=openpyxl.load_workbook(p,read_only=True,data_only=True)
rows=[]
for s in w:
 for r in s.iter_rows(min_row=2,values_only=True):
  if r[0] and str(r[0]).startswith('YL'):
   rows.append(dict(id=r[0],group=s.title,mag=r[1],**dict(zip(['CR','CO','NI','CU','ZN','PB'],r[11:17]))))
save('Yunfu',pd.DataFrame(rows),['CR','CO','NI','CU','ZN','PB'],53,'surface soil','CC BY 4.0 per Mendeley metadata',[p],'3 recorded directional groups; no coordinates or exact chemistry method verified; Fe2O3 excluded from Fe target.')
p=W/'r06input/karak.csv'; d=pd.read_csv(p); d=d[d.primary_cohort==1]
r=pd.DataFrame(dict(id=d.sample_id,group=d.historical_land_use,mag=d.AC_LF_per_g,FE=d.Fe_recorded,ZN=d.Zn_recorded,NI=d.Ni_recorded,MN=d.Mn_recorded))
save('Karak',r,['FE','ZN','NI','MN'],115,'historical topsoil; coarse acid-extractable','public curated derivative CC BY 4.0; rights of archived originals separate',[p],'114 matched cohort; other elements zero-coded, not treated as measured zero; user authorized Karak; no Gharram/Amman rows; no GPS.')
p=W/'internal_sample_audit/iron_xlsx.xlsx';w=openpyxl.load_workbook(p,read_only=True,data_only=True);s=w['All rsults'];r=[]
for row in s.iter_rows(min_row=4,max_row=35,values_only=True):
 r.append(dict(id=row[0],group=row[51],mag=row[58],**dict(zip(METALS,row[41:50]))))
save('Iron',pd.DataFrame(r),METALS,32,'industrial soil; sums of four sequential extraction fractions','public curated worksheet; user authorized, raw private archive not redistributed',[p],'Parent paper campaign; separate from GEMAS not independent of parent; Cd possible reporting floor, no ash. No distance or climate features.')
p=W/'r06input/amazon.zip'; z=ZipFile(p); w=openpyxl.load_workbook(io.BytesIO(z.read('inputs/TPI_dataset_14.8.2024_Zenodo.xlsx')),read_only=True,data_only=True)
reg=pd.read_csv(io.BytesIO(z.read('inputs/Amazon_masked_identity_register.csv')),dtype=str);keys=set(reg.loc[(reg.Depth=='0-10')&(reg['Magnetic suceptibility_status']=='finite')&np.logical_and.reduce([reg[m+'_total_status']=='finite' for m in ['Cu','Ni','Pb','Zn']]),'ID'])
rows=[]; it=w['Soil chem'].values; h=list(next(it))
for r in it:
 d=dict(zip(h,r)); k=str(d['ID'])
 if k in keys:rows.append(dict(id=k,group=d['Region'],mag=d['Magnetic suceptibility'],**{m.upper():d[m+'_total'] for m in ['Cu','Ni','Pb','Zn']}))
assert len(rows)==79 and len(keys)==79
save('Amazon',pd.DataFrame(rows),['CU','NI','PB','ZN'],450,'surface 0–10 cm; monoliths','CC BY 4.0 archived Zenodo metadata',[p],'79 unique surface monoliths, zeros retained as printed; pseudo-total chemistry, uncertain MS frequency and higher-level independence.')
p=W/'sample35/lapaz.zip';z=ZipFile(p);a=pd.read_csv(io.BytesIO(z.read('table1_chemistry.csv')));b=pd.read_csv(io.BytesIO(z.read('table4_magnetic.csv')));c=pd.read_csv(io.BytesIO(z.read('sample_crosswalk.csv')))
d=c.merge(a,left_on='chemistry_label',right_on='source_id',validate='one_to_one').merge(b,left_on='magnetic_label',right_on='source_id',validate='one_to_one')
print('LAPAZ statuses',d.join_status.value_counts().to_dict())
d=d[(d.id!='background')&(~d.id.str.contains('arboledas|ladrillera',case=False,regex=True))].copy()
r=pd.DataFrame(dict(id=d.id,group=d.id.str.replace(r'[- ]\d+$','',regex=True),mag=d.chi_lf,**{m.upper():d[m] for m in ['Cd','Co','Cr','Cu','Ni','Pb','Zn']}))
save('LaPaz',r,['CD','CO','CR','CU','NI','PB','ZN'],26,'urban soil, strict 23 rows','CC BY 4.0 article; adapted tables, provisional',[p],'Exclude background and two disputed name joins; table transcription not instrument archive.')
p=W/'sample35/taiwan.docx';d=Document(p);rows=[];pid=None
for r in d.tables[0].rows[3:]:
 v=[c.text.strip() for c in r.cells]
 try: mag,fe,cr,ni=map(float,[v[3],v[10],v[14],v[15]])
 except ValueError:continue
 if v[0]:pid=v[0]
 rows.append(dict(id=str(pid)+'/'+v[1],group=pid,mag=mag,FE=fe,CR=cr,NI=ni))
save('Taiwan',pd.DataFrame(rows),['FE','CR','NI'],42,'soil-profile horizons (not independent sites)','CC BY 4.0 Mendeley',[p],'Eight profiles; depth support different from topsoil. Secondary stress only.')
p=W/'sample35/belgian.zip';z=ZipFile(p);d=pd.read_csv(io.BytesIO(z.read('results/source_rows_PRIVATE.csv')))
r=pd.DataFrame(dict(id=d.id,group=d.parent,mag=d.surface.map(lambda v:float(Fraction(str(v)))),**{m.upper():d[m] for m in ['Mn','Fe','Cu','Zn']}))
save('Belgium',r,['MN','FE','CU','ZN'],168,'soil XRF/parent+ancillary rows','rights pending; controlled',[p],'Four positive metals; Pb omitted because nonpositive instrument readings. No mixed support across countries; parent clustering.')
p=W/'r06input/whidbey_source.zip';z=ZipFile(p);rows=[]
for n in z.namelist():
 if '_XRF_' not in n:continue
 t=z.read(n).decode();d=pd.read_csv(io.StringIO(t.split('*/\n')[-1]),sep='\t')
 group=n.split('_XRF_')[-1].split('.')[0]
 for i,r in d.iterrows():
  rows.append(dict(id=group+'/'+str(i+1),group=group,mag=r['MAGS [SI] (Low frequency)'],**{m.upper():r[m+' [mg/kg]'] for m in ['Mn','Fe','Cu','Ni','Zn']}))
save('Whidbey',pd.DataFrame(rows),['MN','FE','CU','NI','ZN'],len(rows),'coastal sediment; site/horizon support','CC BY 4.0 PANGAEA',[p],'Separate non-soil domain stress; censored <0 values not zero-filled; all candidate chemistry-positive panel.')
p=W/'r06input/base/R04_ORIGINAL_REPRODUCIBILITY.zip';z=ZipFile(p);d=pd.read_csv(io.BytesIO(z.read('R04/data/louisiana_horizons.csv')))
r=pd.DataFrame(dict(id=d.ID,group=d.group,mag=d.KLF,CR=d.Cr,MN=d.Mn,FE=d.Fe))
save('Louisiana',r,['CR','MN','FE'],72,'soil-profile horizons; 13 blocks','CC BY 4.0 Mendeley, frozen R04 archive',[p],'R04 source reused, not new evidence; Cr/Mn/Fe all positive, Cu/Pb/Zn censored values omitted as endpoints, no imputation.')
pd.DataFrame(ledger).to_csv(ROOT/'results/source_ledger.csv',index=False)
