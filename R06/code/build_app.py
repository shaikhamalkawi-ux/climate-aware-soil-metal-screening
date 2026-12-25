from pathlib import Path
import pandas as pd,json
P=Path(__file__).resolve().parents[1];R=P/'results';W=P/'public'
allow=['FRA','SPA','GER','ITA','Yunfu','Karak','Amazon','Taiwan','Whidbey','Louisiana']
x=pd.read_csv(R/'policies.csv');x=x[x.frame.isin(allow)&x.policy.isin(['magnetic','random_mean','nominal','robust'])];p=pd.read_csv(R/'pilot_results.csv');p=p[p.frame.isin(allow)];c=pd.read_csv(R/'calibration.csv');c=c[c.frame.isin(allow)].groupby('frame').first().reset_index()
x[['frame','task','budget','n','k','policy','actual_min','predicted_min','box_min','worst']].to_csv(W/'public_policies.csv',index=False)
p[['frame','budget','k','pilot_count','policy','actual_min']].to_csv(W/'public_pilot.csv',index=False)
data={'rows':json.loads(x[['frame','task','budget','n','k','policy','actual_min','predicted_min','box_min','worst']].to_json(orient='records')),'pilot':json.loads(p[['frame','budget','k','pilot_count','policy','actual_min']].to_json(orient='records')),'coverage':json.loads(c[['frame','cell_coverage','row_full','whole_box']].to_json(orient='records'))}
html=(W/'app_template.html').read_text();(W/'index.html').write_text(html.replace('__DATA__',json.dumps(data,separators=(',',':'))))
