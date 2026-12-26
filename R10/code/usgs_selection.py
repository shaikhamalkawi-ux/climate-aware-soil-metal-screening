"""Completeness-selection audit on the complete frozen 39-record candidate frame.
No new chemistry; actual Table 1 coordinates, NAD83 decimal degrees."""
from pathlib import Path
import re,subprocess,json
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu
from scipy.spatial.distance import cdist
W=Path(__file__).resolve().parents[2];O=W/'R10/results';P=W/'R09'
pdf=W/'R09A/audit/OF09-1219.pdf'
s=subprocess.check_output(['pdftotext','-f','34','-l','36','-layout',str(pdf),'-'],text=True)
rows=[]
rx=re.compile(r'^\s*(CS\d+)\s+(.*?)\s+(0[56]U\d+[AB]?)\s+(.*?)\s+(\d+\.\d+)\s+(-\d+\.\d+)\s+([\d,]+\.\d+)\s+(.*?)\s{2,}(.*?)\s*$')
for line in s.splitlines():
 m=rx.match(line)
 if m:
  loc,typ,id,veg,lat,lon,el,scheme,purpose=m.groups();rows.append(dict(location=loc,site=id,site_type=typ.strip(),vegetation=veg.strip(),lat=float(lat),lon=float(lon),elev=float(el.replace(',','')),scheme=scheme.strip(),purpose=purpose.strip()))
g=pd.DataFrame(rows);assert g.site.is_unique and len(g)>=38
p=pd.read_csv(P/'results/hatch_pair_audit.csv').merge(g,on='site',validate='many_to_one',how='left',indicator=True)
assert (p._merge=='both').all(),p[p._merge!='both'];assert len(p)==39
p['year']=p.site.str[:2].map({'05':2005,'06':2006});p['logmag']=np.log(p.mag);flag=p.eligible.astype(bool).to_numpy()
p['geopoint']=p.lat.astype(str)+'|'+p.lon.astype(str)
# Equal site designations / coordinates not independent. Descriptive distance via small-area local projection.
lat0=np.deg2rad(p.lat.mean());xy=111195*np.c_[(p.lon-p.lon.mean())*np.cos(lat0),p.lat-p.lat.mean()]
dist=cdist(xy,xy);np.fill_diagonal(dist,np.inf)
p['nearest_m']=dist.min(1)
p.to_csv(W/'R10/private/usgs_candidate_coordinates.csv',index=False)
agg=p.groupby('location').agg(candidate=('id','size'),accepted=('eligible','sum'),unique_sites=('site','nunique'),unique_coordinates=('geopoint','nunique'),mean_susc=('mag','mean'))
agg['excluded']=agg.candidate-agg.accepted
agg.to_csv(O/'usgs_location_selection.csv')
summary=[]
def stats(x,y,var,dataset):
 q=np.r_[x,y];den=np.sqrt((np.var(x,ddof=1)+np.var(y,ddof=1))/2)
 # U statistic is descriptive; p-value intentionally not reported (row dependence / selection).
 U=mannwhitneyu(x,y,alternative='two-sided').statistic
 return dict(dataset=dataset,variable=var,n_accepted=len(x),n_excluded=len(y),mean_accepted=float(np.mean(x)),mean_excluded=float(np.mean(y)),median_accepted=float(np.median(x)),median_excluded=float(np.median(y)),mean_difference=float(np.mean(x)-np.mean(y)),standardized_difference=float((np.mean(x)-np.mean(y))/den) if den else np.nan,rank_biserial=float(2*U/(len(x)*len(y))-1))
for var in ['mag','logmag','depth_bottom','elev','nearest_m']:
 summary.append(stats(p.loc[flag,var],p.loc[~flag,var],var,'all_records'))
 # Exclude duplicate designations altogether, not arbitrarily choose one of two specimens.
 dd=p[~p.site.duplicated(False)];summary.append(stats(dd.loc[dd.eligible,var],dd.loc[~dd.eligible,var],var,'unique_designations_only'))
 for loc in sorted(p.location.unique()):
  dd=p[p.location!=loc];summary.append(stats(dd.loc[dd.eligible,var],dd.loc[~dd.eligible,var],var,'leave_'+loc+'_out'))
out=pd.DataFrame(summary);out.to_csv(O/'usgs_selection_effects.csv',index=False)
for col in ['year','scheme','vegetation','site_type']:
 z=p.groupby(col).eligible.agg(['count','sum']).reset_index();z['field']=col;z.rename(columns={col:'category','count':'candidate','sum':'accepted'},inplace=True);z['excluded']=z.candidate-z.accepted
 z.to_csv(O/f'usgs_{col}.csv',index=False)
allx=out[out.dataset=='all_records'].set_index('variable');loo=out[out.dataset.str.startswith('leave_')]
capture=dict(eligible=int(flag.sum()),excluded=int((~flag).sum()),site_designations=int(p.site.nunique()),coordinate_pairs=int(p.geopoint.nunique()),location_clusters=int(p.location.nunique()),mixed_location_clusters=int(((agg.accepted>0)&(agg.excluded>0)).sum()),duplicate_site_rows=int(p.site.duplicated(False).sum()),
 median_nearest_m=float(p.nearest_m.median()),near_25m=int((p.nearest_m<=25).sum()),mag_median_accepted=float(allx.loc['mag','median_accepted']),mag_median_excluded=float(allx.loc['mag','median_excluded']),mag_smd_log=float(allx.loc['logmag','standardized_difference']),mag_rank_biserial=float(allx.loc['mag','rank_biserial']),depth_median_accepted=float(allx.loc['depth_bottom','median_accepted']),depth_median_excluded=float(allx.loc['depth_bottom','median_excluded']),logmag_loo_diff_range=[float(loo[loo.variable=='logmag'].mean_difference.min()),float(loo[loo.variable=='logmag'].mean_difference.max())],fully_excluded_locations=agg[agg.accepted==0].index.tolist(),fully_accepted_locations=agg[agg.excluded==0].index.tolist(),inference='descriptive only; location and repeated specimens dependent; source designed at vegetation boundaries and chemical coverage selective')
(O/'usgs_selection_summary.json').write_text(json.dumps(capture,indent=2))
print(agg.to_string());print(json.dumps(capture,indent=2));print(out[out.dataset=='all_records'].to_string(index=False))
