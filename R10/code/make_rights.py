from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parents[2]
rows=[]
def add(s,status,evidence,action):rows.append(dict(source=s,release_status=status,evidence=evidence,action=action))
add('GEMAS (all 20 frames + training)','OPEN_DATA','Official GSI portal CC BY 4.0 https://data.gov.ie/dataset/gsi-gemas-european-geochemical-data','Attribute, indicate filtered rows/columns; no raw climate columns')
add('WorldClim 2.1','CONTROLLED_NO_REDISTRIBUTION','Official license https://worldclim.org/about.html permits academic use, not redistribution without permission','Direct download and acknowledge; remove raw climate layers/values from public archive')
add('HatchPointSurface','PUBLIC_DOMAIN_NUMBERS','DOI 10.3133/ofr20091219; original PDF rights notice and tables 1/10/11a/11b','Attribute USGS and distinguish methods; numerical values only')
for r in pd.read_csv(P/'R06/results/source_ledger.csv').itertuples():
 status='ATTRIBUTION_REVIEW';action='Original repository retrieval; author review license, attribution and source material before raw release'
 if r.source in ('Dong','Belgium'):status='PENDING_PERMISSION';action='Written data owner permission for workbook distribution and reviewer access; retain only aggregates publicly'
 if r.source=='Qiao':status='RESTRICTED_NC_SA';action='Keep controlled; confirm license compatibility and noncommercial/share-alike terms before any raw release'
 if r.source=='Karak':status='CURATED_ONLY';action='Use only attributed licensed curated derivative; original archive controlled'
 if r.source=='Iron':status='CURATED_ONLY';action='User authorization recorded; archive raw private; author confirmation of publication rights'
 if r.source=='LaPaz':status='PROVISIONAL_TABLE';action='Verify adapted table attribution and disputed alias separately'
 add(r.source,status,r.license_status,action)
for r in pd.read_csv(P/'R07/results/new_source_ledger.csv').itertuples():
 if r.frame.startswith('GEMAS_'):continue
 if r.role=='SENSITIVITY':add(r.frame,'INHERITED',r.source,'Same restrictions as parent; no separate records');continue
 add(r.frame,'PENDING_PERMISSION' if r.frame=='PolandPeaks' else 'ATTRIBUTION_REVIEW',r.source+'; '+r.notes,'Confirm publisher/source terms and attribution; no original file public')
for r in pd.read_csv(P/'R08/results/new_source_ledger.csv').itertuples():
 add(r.frame,'INHERITED' if r.role=='SENSITIVITY' else 'ATTRIBUTION_REVIEW',r.doi+'; '+r.license,'CC BY attribution and exact source verification before record release; aggregate only')
pd.DataFrame(rows).to_csv(P/'R10/results/rights_matrix.csv',index=False)
