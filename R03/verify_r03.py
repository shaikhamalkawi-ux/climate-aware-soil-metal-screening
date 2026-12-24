"""Independent replay from the declared score ledger and archived chemistry."""
from pathlib import Path
import pandas as pd,numpy as np,hashlib,json,math
P=Path(__file__).resolve().parent; R=P/'results_r03'; D=P/'data'
s=pd.read_csv(D/'portugal_sites.csv').set_index('ID'); c=pd.read_csv(D/'portugal_monthly.csv')
a=pd.read_csv(R/'scenario_scores.csv');u=pd.read_csv(R/'proxy_transfer.csv');r=pd.read_csv(R/'chemical_retention.csv');sel=pd.read_csv(R/'selections.csv');q=pd.read_csv(R/'exhaustive_checks.csv')
assert len(s)==36 and max(abs(s.lat-s.YCOO).max(),abs(s.lon-s.XCOO).max())<5.1e-10
assert len(c)==40320 and not c.duplicated(['source','id','date']).any()
assert c.groupby(['source','id']).size().eq(420).all()
assert c.groupby('source').id.nunique().to_dict()=={'ERA5':24,'POWER':36,'TerraClimate':36}
nproxy=nchem=0;maxerr=0
for x in sel.itertuples():
 ids=list(map(int,x.ids.split(',')));assert len(ids)==len(set(ids))==x.k
 A=a[a.frame==x.frame].pivot(index=['source','epoch','season'],columns='id',values='proxy')
 assert set(ids)<=set(A.columns) and x.n==len(A.columns)
 base=np.sort(A.values,axis=1)[:,-x.k:].sum(axis=1)
 val=(A.loc[:,ids].sum(axis=1).values/base).min()
 p=u[(u.frame==x.frame)&(u.k==x.k)&(u.rule==x.rule)].iloc[0]
 err=abs(val-p.min_proxy);maxerr=max(maxerr,err);assert err<1e-10;nproxy+=1
 for t in r[(r.frame==x.frame)&(r.k==x.k)&(r.rule==x.rule)].itertuples():
  y=s.loc[A.columns,t.metal];den=y.nlargest(x.k).sum();ref=s.loc[ids,t.metal].sum()/den
  err=abs(ref-t.retention);maxerr=max(maxerr,err)
  assert err<1e-10 and t.tie_min<=ref+1e-10 and t.tie_max>=ref-1e-10
  assert abs(x.k*y.mean()/den-t.uniform_mean)<1e-10;nchem+=1
assert nproxy==92 and nchem==920
assert q.sets_enumerated.sum()==379016 and q.absolute_difference.max()<1e-8
# Verify all raw acquisition hashes if raw files are present (optional for harmonized-only GitHub replay).
nraw=0
for name,folder in [('climate_provenance.json',D/'climate_raw'),('terra/provenance.json',D/'terra')]:
 for x in json.loads((D/name).read_text()):
  if (folder/x['file']).exists():assert hashlib.sha256((folder/x['file']).read_bytes()).hexdigest()==x['sha256'];nraw+=1
out=dict(status='PASS',coordinate_records=len(s),monthly_records=len(c),proxy_recomputed=nproxy,chemical_recomputed=nchem,exhaustive_subsets=int(q.sets_enumerated.sum()),max_abs_replay_error=maxerr,raw_hashes_checked=nraw)
(R/'independent_replay.json').write_text(json.dumps(out,indent=2));print(out)
