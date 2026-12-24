"""Independent result-ledger verification, without calling optimization or selector functions."""
from pathlib import Path
import pandas as pd, numpy as np, hashlib, json
from itertools import combinations
p=Path(__file__).parent;out=p/'results_r02'
chem=pd.read_csv(out/'chemical_retention.csv'); selections=pd.read_csv(out/'selections.csv')
# Read source independently: parent fraction layout; external archive exact published bytes.
a=pd.read_excel(p/'Iron Factory.xlsx',sheet_name='All rsults',header=None).iloc[3:35]
e='Cd Co Cr Cu Fe Mn Ni Pb Zn'.split()
maf={}
for j,m in enumerate(e):
 f=np.array([a.iloc[:,offset+j].astype(float).to_numpy() for offset in [1,11,21,31]])
 for t,y in [('F1',f[0]),('NR',f[:3].sum(0)),('SUM',f.sum(0))]:maf[m,t]=dict(zip(a.iloc[:,0].astype(int),y))
am=pd.read_csv(p/'data/amman_master.csv');am=am[am.Sample!=24]
amma={(m,'archived_concentration'):dict(zip(am.Sample,am[m+'_mgkg'])) for m in e}
checks=0
for _,row in chem.iterrows():
 y=(maf if row.site=='Mafraq' else amma)[row.metal,row.target]
 recorded=selections[(selections.site==row.site)&(selections.k==row.k)&(selections.rule==row.rule)]
 assert len(recorded)==1
 ids=list(map(int,recorded.iloc[0].ids.split(',')));assert len(ids)==len(set(ids))==row.k and set(ids)<=set(y)
 denom=sum(sorted(y.values(),reverse=True)[:row.k])
 assert abs(sum(y[id] for id in ids)/denom-row.retention)<1e-12
 assert abs(row.k*sum(y.values())/len(y)/denom-row.uniform_mean)<1e-12
 checks+=2
s=pd.read_csv(out/'scenario_scores.csv')
A=s.pivot(index=['source','epoch','season'],columns='id',values='wind_only_hybrid')
tr=pd.read_csv(out/'source_transfer.csv')
for _,row in tr.iterrows():
 sel=selections[(selections.site=='Mafraq')&(selections.k==row.k)&(selections.rule==row.rule)].iloc[0]
 ids=list(map(int,sel.ids.split(',')))
 ratio=A[ids].sum(axis=1)/A.apply(lambda ar:sum(sorted(ar,reverse=True)[:row.k]),axis=1)
 assert abs(ratio.min()-row.joint_min)<1e-12
 assert abs(ratio.loc['POWER'].min()-row.POWER_min)<1e-12
 assert abs(ratio.loc['ERA5_seamless'].min()-row.ERA5_min)<1e-12
 checks+=3
R=pd.read_csv(out/'tie_preference.csv')
for _,r in R.iterrows():
 g=chem[(chem.site==r.site)&(chem.k==r.k)&(chem.metal==r.metal)&(chem.target==r.target)].set_index('rule')
 lower=g.loc['magnetic','tie_min']-g.loc['proximity','tie_max'];upper=g.loc['magnetic','tie_max']-g.loc['proximity','tie_min']
 assert abs(lower-r.difference_min)<1e-12 and abs(upper-r.difference_max)<1e-12
 assert r.certified_preference==('magnetic' if lower>1e-12 else 'proximity' if upper< -1e-12 else 'undetermined')
 checks+=3
report={'chemical_rows':len(chem),'proxy_rows':len(tr),'tie_preference_rows':len(R),'numeric_checks':checks,'status':'PASS','scope':'Independent arithmetic replay from source tables, fixed selections, and scenario scores; not independent MILP reoptimization or field validation'}
(out/'independent_verification.json').write_text(json.dumps(report,indent=2));print(report)
