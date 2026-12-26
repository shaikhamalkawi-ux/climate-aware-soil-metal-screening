"""Extract public-domain numerical tables from the retrieved USGS indexed PDF.
No reconstruction from figures. Normalization removes typography-only whitespace and a dash after U.
Retain only complete positive ICP-MS eight-target panel and depth 0–20 cm.
"""
from pathlib import Path
import re,html,json
import pandas as pd, numpy as np
W=Path(__file__).resolve().parents[2];P=W/'R09'
lines={}
for s in (P/'source/hatch_point_indexed_lines.txt').read_text().splitlines():
 if '\t' in s:
  n,v=s.split('\t',1);assert int(n) not in lines or lines[int(n)]==v;lines[int(n)]=v
def norm(s):
 return re.sub(r'(?<=U)-(?=\d)','',re.sub(r'\s+','',s.strip())).upper()
def item(s):
 if s.startswith('|'):return [html.unescape(z.strip()) for z in s.strip('|').split('|')]
 if '<td>' in s:return [html.unescape(re.sub('<[^>]*>','',z)).strip() for z in re.findall(r'<td[^>]*>(.*?)</td>',s)]
 return []
def number(x):return float(x.replace(',',''))
M={};C={};coords={}
for n,v in sorted(lines.items()):
 if not 6391<=n<7975:continue
 if n>=6835 and n<7093:continue
 if n>=7093:
  if 'Table 11b.' in v:kind=None
  for name,word in [('a','Co (ppm)'),('b','Mg (ppm)'),('c','Sb (ppm)')]:
   if word in v and ('<th>' in v or 'Sample #' in v):kind=name
 vals=item(v)
 if len(vals)<2:continue
 raw=vals[0];key=norm(raw)
 if not re.fullmatch(r'0[56]U\d+[AB]?/\d+-\d+',key):continue
 if n<6835:
  assert len(vals)==10,(n,vals)
  mag=number(vals[1]);assert key not in M or M[key]['mag']==mag
  M[key]={'mag':mag,'mag_line':n,'mag_printed':raw}
 elif kind in ('a','b','c'):
  z=C.setdefault(key,{});metals={'a':[('CO',1),('CR',2),('CU',4),('FE',5)],'b':[('MN',2),('NI',6),('PB',8)],'c':[('ZN',10)]}[kind]
  for m,i in metals:
   try:x=number(vals[i])
   except (ValueError,IndexError):continue
   assert m not in z or z[m]==x,(n,key,m,z[m],x)
   z[m]=x
  z[kind+'_line']=n;z[kind+'_printed']=raw
met=['CO','CR','CU','FE','MN','NI','PB','ZN'];audit=[]
for key,v in sorted(M.items()):
 site,depth=key.split('/');lo,hi=map(int,depth.split('-'))
 if lo==0 and hi<=20:
  z=C.get(key,{});complete=all(z.get(m,0)>0 for m in met) and v['mag']>0
  audit.append(dict(id=key,site=site,depth_top=lo,depth_bottom=hi,eligible=complete,**v,**z))
a=pd.DataFrame(audit);a.to_csv(P/'results/hatch_pair_audit.csv',index=False);a=a[a.eligible].copy();assert a.site.is_unique
a['group']=a.site.str[:2] # year only: two strata, not independent campaigns
a[['id','group','mag']+met].to_csv(P/'private/HatchPointSurface.csv',index=False)
qa=dict(magnetic_specimen_ids=len(M),chemical_specimen_ids=len(C),admitted_surface=len(a),surface_magnetic_candidates=len(audit),complete_positive_cells=len(a)*9,site_unique=bool(a.site.is_unique),minimum_depth_cm=int(a.depth_bottom.min()),maximum_depth_cm=int(a.depth_bottom.max()),source='USGS OFR 2009–1219, tables 10 and 11b; indexed numerical table retrieval, original PDF download blocked',source_url='https://pubs.usgs.gov/of/2009/1219/pdf/OF09-1219.pdf',doi='10.3133/ofr20091219')
(P/'results/hatch_qa.json').write_text(json.dumps(qa,indent=2));print(qa);print(a[['id','mag']+met].to_string(index=False));print('EXCLUDED',pd.DataFrame(audit).query('not eligible').id.tolist())
