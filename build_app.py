from pathlib import Path
import json,pandas as pd
ROOT=Path(__file__).resolve().parent
R=ROOT/'results'
def records(name,cols=None):
 d=pd.read_csv(R/(name+'.csv'))
 if cols: d=d[cols]
 return d.to_dict('records')
d=dict(retention=records('retention')+records('ablation_magnetic_proximity'),selections=records('selections')+records('ablation_selections'),climate=records('climate_regimes'),utility=records('proxy_utility_comparisons')+records('ablation_proxy_utility'),seasonal=records('seasonal_selections'),soil=records('soil_records',['id','lat','lon','distance_m','xlf']))
template=(ROOT/'app_template.html').read_text()
(ROOT/'index.html').write_text(template.replace('__DATA__',json.dumps(d,separators=(',',':'),allow_nan=False)))
