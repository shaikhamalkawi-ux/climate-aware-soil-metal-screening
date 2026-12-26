from pathlib import Path
import pandas as pd, numpy as np, re, json, hashlib
from lxml import etree as E
W=Path(__file__).resolve().parents[2];P=W/'R08';S=P/'source';D=P/'private';R=P/'results'
# Independent dual extraction: downloaded PDF's layout text vs publisher indexed table.
x=pd.read_csv(S/'banjarmasin_table1.csv');t=(S/'banjarmasin.txt').read_text().split('TABLE I.')[1].split('TABLE II.')[0]
lines=[line.split() for line in t.splitlines() if re.match(r'^\s*[1-6][A-E]\s+(?:\d+\.\d+\s+){10}\d+\.\d+\s*$',line)]
y=pd.DataFrame(lines,columns=x.columns);y[y.columns[1:]]=y[y.columns[1:]].astype(float)
assert len(y)==len(x)==30 and x.id.is_unique and x.id.tolist()==y.id.tolist()
assert np.allclose(x.iloc[:,1:].to_numpy(float),y.iloc[:,1:].to_numpy(float),atol=0,rtol=0)
# Table I chiLF 10^-6 m3/kg, metals 10^3 mg/kg. Group by the six reported locations.
met=['Cr','Mn','Fe','Ni','Cu','Zn']
z=pd.DataFrame({'id':x.id,'group':x.id.str[0],'mag':x.chiLF*100})
for m in met:z[m.upper()]=x[m]*1000
assert (z.iloc[:,2:]>0).all().all();z.to_csv(D/'Banjarmasin.csv',index=False)
a=E.parse(str(S/'antimony.xml'));q=[]
for t,group in zip(a.xpath('//table-wrap')[1:4],['dump','WEEE','highway']):
 v=[[''.join(td.itertext()).strip() for td in tr] for tr in t.xpath('.//tr')]
 assert len(v[2:-1])==8 and len(v[0])==17
 for row in v[2:-1]:q.append(dict(id=row[0],group=group,**{k:float(r) for k,r in zip(v[0][1:],row[1:])}))
a=pd.DataFrame(q);m=['Cd','Co','Cr','Cu','Mn','Pb','Zn','Fe'];z=pd.DataFrame({'id':a.id,'group':a.group,'mag':a['χ']})
for k in m:z[k.upper()]=a[k]*(1000 if k=='Fe' else 1)
assert len(z)==24 and z.id.is_unique and (z.iloc[:,2:]>0).all().all();z.to_csv(D/'PolandSb24.csv',index=False)
pd.DataFrame([dict(frame='Banjarmasin',role='NEW_SURFACE',records=30,groups=6,panel='CR;MN;FE;NI;CU;ZN',doi='10.48084/etasr.13459',license='CC BY 4.0',scope='Industrial Banjarmasin, Indonesia; 5–15 cm, 30 distinct sample points in six location groups. Bulk XRF, mass χLF. Single external campaign; not probability sample.'),dict(frame='PolandSb24',role='NEW_STRESS',records=24,groups=3,panel='CD;CO;CR;CU;MN;PB;ZN;FE',doi='10.1007/s10653-024-02086-0',license='CC BY 4.0',scope='24 selected samples, dump/WEEE/highway; cores selected at magnetic peaks and highway surface samples; exact depth unknown for highway. Selection-conditioned only.')]).to_csv(R/'new_source_ledger.csv',index=False)
(R/'ingest_qa.json').write_text(json.dumps({'Banjarmasin_dual_extraction_values':330,'Banjarmasin_ids':30,'Poland_paired_rows':24,'Poland_tables':3,'positive_panel_and_unique_ids':True},indent=2))
# Ilorin: join independent magnetic and chemical tables by exact printed coordinates,
# within source-defined station/reference strata. No row-order pairing.
txt=(S/'ilorin.txt').read_text()
def loadtab(num,typ,n):
 t=txt.split(f'Table {num}.',1)[1];t=re.split(r'(?m)^\s*Min\s',t,maxsplit=1)[0]
 r=[]
 for line in t.splitlines():
  mm=re.match(r'^\s*(?:(\d+)\.?\s+)?(\d+\.\d+)°?\s*N\s+(\d+\.\d+)°?\s*E\s+(.+?)\s*$',line)
  if not mm:continue
  vals=mm[4].split();expected=4 if typ=='mag' else 10
  if len(vals)!=expected:continue
  r.append([mm[1],mm[2],mm[3],*vals])
 assert len(r)==n,(num,len(r));cols=['sample','lat','lon']+(['mass','mag','hf','fd'] if typ=='mag' else ['MG','MN','AG','ZN','CD','PB','CU','FE','AS','CR'])
 return pd.DataFrame(r,columns=cols)
alln=[]
for k,g,n in [(1,'station',26),(2,'reference',5)]:
 a=loadtab(k,'mag',n);b=loadtab(k+2,'chem',n);z=a.merge(b,on=['lat','lon'],validate='one_to_one',suffixes=('_m','_c'))
 assert len(z)==n and z.sample_c.astype(int).tolist()==list(range(1,n+1))
 if z.sample_m.notna().all():assert (z.sample_m==z.sample_c).all()
 z['id']=g+'_'+z.sample_c;z['group']=g;alln.append(z)
q=pd.concat(alln,ignore_index=True);q.to_csv(S/'ilorin_joined_table.csv',index=False)
panel=['MN','ZN','CD','PB','CU','FE','CR'];z=q[['id','group','mag']+panel].copy();z[z.columns[2:]]=z[z.columns[2:]].astype(float)
# XLF printed 10^-5. Rank-only procedure invariant to magnitude; no interpretation of abstract vs table scale.
assert len(z)==31 and z.id.is_unique and (z.iloc[:,2:]>0).all().all();z.to_csv(D/'Ilorin31.csv',index=False)
z[z.group=='station'].to_csv(D/'IlorinStation26.csv',index=False)
l=pd.read_csv(R/'new_source_ledger.csv');l=pd.concat([l,pd.DataFrame([dict(frame='Ilorin31',role='NEW_SURFACE_DEPTH_UNREPORTED',records=31,groups=2,panel=';'.join(panel),doi='10.1088/2515-7620/ab636a',license='CC BY 4.0',scope='Ilorin Nigeria, sampled topsoil with numeric depth unreported. 26 auto-station and 5 outside samples. Exact coordinate join of 4 tables; two strata, not 31 independent campaigns.'),dict(frame='IlorinStation26',role='SENSITIVITY',records=26,groups=1,panel=';'.join(panel),doi='10.1088/2515-7620/ab636a',license='CC BY 4.0',scope='Overlapping station-only cohort of Ilorin31, excludes five outside samples; not additional evidence count.')])]);l.to_csv(R/'new_source_ledger.csv',index=False)
qa=json.loads((R/'ingest_qa.json').read_text());qa.update(Ilorin_exact_coordinate_pairs=31,Ilorin_distinct_cohorts=2,Ilorin_station_sensitivity=26);(R/'ingest_qa.json').write_text(json.dumps(qa,indent=2))
