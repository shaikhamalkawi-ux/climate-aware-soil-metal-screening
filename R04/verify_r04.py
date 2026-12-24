"""Independent replay of integer score rows, witnesses, original tables and selections."""
from pathlib import Path
from fractions import Fraction
import hashlib,json,numpy as np,pandas as pd
from scipy.stats import rankdata
P=Path(__file__).resolve().parent; D=P/'data';O=P/'results'
sc=pd.read_csv(O/'integer_scores.csv',dtype={'id':str});e=pd.read_csv(O/'chemical_envelopes.csv');c=pd.read_csv(O/'proxy_certificates.csv');sel=pd.read_csv(O/'selections.csv')
cl=D/'portugal_monthly.csv'
if not cl.exists():
 import zipfile
 with zipfile.ZipFile(D/'portugal_monthly.zip') as z:z.extractall(D)
mon=pd.read_csv(cl,parse_dates=['date']);ps=pd.read_csv(D/'portugal_sites.csv').set_index('ID')
assert len(mon)==40320 and not mon.duplicated(['id','source','date']).any()
mon['weighted']=mon.days*mon.wind_ms**2/(1+mon.rain_mm_day)
seasons={'DJF':[12,1,2],'MAM':[3,4,5],'JJA':[6,7,8],'SON':[9,10,11]}
frames={'Portugal_all':ps.reset_index(),'Portugal_matched':ps.reset_index(),'Yunfu':pd.read_csv(D/'yunfu_samples.csv'),'Louisiana_horizons':pd.read_csv(D/'louisiana_horizons.csv'),'Louisiana_shallow':pd.read_csv(D/'louisiana_horizons.csv').groupby('group',sort=False).head(1)}
magcols={'Yunfu':['KLF','ARM','SIRM','HIRM','IRM20'],'Louisiana_horizons':['KLF','NRM','Ms_per_g','Mr_per_g'],'Louisiana_shallow':['KLF','NRM','Ms_per_g','Mr_per_g']}
count=0;witness=0;maxerr=0
for f,st in frames.items():
 st.ID=st.ID.astype(str);st=st.set_index('ID')
 q=sc[sc.frame==f];tab=q.pivot(index='scenario',columns='id',values='integer_rank')
 st=st.loc[tab.columns];W=tab.values
 for lab,row in zip(tab.index,W):
  if f.startswith('Portugal'):
   src,epoch,season=lab.split('|');lo,hi=(1991,2005) if epoch=='early' else (2011,2025)
   g=mon[(mon.source==src)&mon.date.dt.year.between(lo,hi)&mon.date.dt.month.isin(seasons[season])]
   p=g.groupby('id').weighted.sum()/g.groupby('id').days.sum();p.index=p.index.astype(str)
   true=2*rankdata(st.SUSCEPTIBI)+2*rankdata(p.loc[st.index])-2
  else:true=2*rankdata(st[lab])-1
  assert np.allclose(row,true,rtol=0,atol=1e-10)
  count+=len(row)
 for _,z in c[c.frame==f].iterrows():
  k=int(z.k);den=np.sort(W,axis=1)[:,-k:].sum(1);Q=Fraction(int(z.q_numerator),int(z.q_denominator))
  def nums(ids):
   ix=np.array([tab.columns.get_loc(x) for x in str(ids).split(',')]);assert len(set(ix))==k
   return ix,min(Fraction(int(v),int(d)) for v,d in zip(W[:,ix].sum(1),den))
  for _,r in sel[(sel.frame==f)&(sel.k==k)].iterrows():
   ix,v=nums(r.ids);assert abs(float(v)-r.proxy)<1e-12
   if r.policy in ('maximin','R03_joint'):assert v==Q
  for _,r in e[(e.frame==f)&(e.k==k)].iterrows():
   y=st[r.metal].to_numpy(float);d=np.sort(y)[-k:].sum()
   for key,thr in [('exact',Q),('near',max(Fraction(0),Q-Fraction(1,100)))]:
    for side in ['min','max']:
     ids=r[key+'_'+side+'_ids'];ix,v=nums(ids);assert v>=thr
     delta=abs(y[ix].sum()/d-r[key+'_'+side]);maxerr=max(maxerr,delta)
     assert delta<1e-12 and abs(float(v)-r[key+'_'+side+'_proxy'])<1e-12
     witness+=1
   assert r.near_min<=r.exact_min+1e-12 and r.exact_max<=r.near_max+1e-12
   assert r.exact_min<=r.returned+1e-12<=r.exact_max+2e-12
qa={'status':'PASS','score_cells_recomputed':count,'chemical_extrema_witnesses_checked':witness,'max_retention_replay_error':maxerr,'monthly_rows':len(mon),'scope':'Recomputed real-input score and feasible witness checks. Optimality/infeasibility beyond enumerated cases uses numerical HiGHS, not a formal proof.'}
(O/'independent_replay.json').write_text(json.dumps(qa,indent=2));print(qa)
