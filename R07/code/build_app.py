from pathlib import Path
import pandas as pd,json
W=Path(__file__).resolve().parents[2];R=W/'R07/results';P=W/'R07/public'
allow=['FRA','SPA','GER','ITA','Yunfu','Karak','Amazon','Taiwan','Whidbey','Louisiana','Loess','PolandCores']
L=pd.read_csv(R/'new_source_ledger.csv');allow+=L[L.role=='NEW_GEOGRAPHY'].frame.tolist()
def combine(fn):
 return pd.concat([pd.read_csv(W/'R06/results'/fn),pd.read_csv(R/'new_transfer'/fn)],ignore_index=True)
def public(df,cols,name):
 x=df[df.frame.isin(allow)][cols];x.to_csv(P/(name+'.csv'),index=False);return json.loads(x.to_json(orient='records'))
x=combine('policies.csv');x=x[x.policy.isin(['magnetic','random_mean','nominal','robust'])]
data={'transfer':public(x,['frame','budget','n','k','policy','actual_min','box_min'],'public_transfer'),'pair':public(pd.read_csv(R/'paired_sharp.csv'),['frame','budget','policy','metal','lower','upper','actual'],'public_paired'),'cal':public(pd.read_csv(R/'campaign_calibration.csv'),['frame','budget','alpha','n_calibration','finite_width','whole_frame_covered','gate'],'public_calibration'),'pilot':public(pd.read_csv(R/'campaign_pilot_policies.csv'),['frame','budget','policy','actual_min'],'public_pilot')}
scope={f:'GEMAS original climate-model country holdout.' for f in allow[:4]};scope.update({r.frame:r.scope for r in L.itertuples() if r.frame in allow});data['scope']=scope
frames=[]
for fn,slack,typ in [('nearopt_envelopes.csv','slack','nominal'),('robust_envelopes.csv','slack_relative','robust')]:
 a=pd.read_csv(R/fn).pivot(index=['frame','budget',slack,'metal'],columns='direction',values=['witness','outer_bound']).reset_index()
 for row in a.itertuples(index=False,name=None):frames.append(dict(frame=row[0],budget=row[1],slack=row[2],metal=row[3],family=typ,hi=row[4],lo=row[5],ou=row[6],ol=row[7]))
q=pd.DataFrame(frames);assert (q.hi+1e-9>=q.lo).all() and (q.ou+1e-9>=q.hi).all() and (q.ol<=q.lo+1e-9).all()
q.to_csv(P/'public_family.csv',index=False);data['family']=json.loads(q.to_json(orient='records'))
(P/'index.html').write_text((P/'app_template.html').read_text().replace('__DATA__',json.dumps(data,separators=(',',':'))))
print({k:len(v) for k,v in data.items()})
