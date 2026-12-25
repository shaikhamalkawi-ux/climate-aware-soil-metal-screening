from pathlib import Path
import json,pandas as pd
P=Path(__file__).resolve().parent;O=P/'results'
def read(f,cols=None):
 x=pd.read_csv(f)
 if cols:x=x[cols]
 return json.loads(x.to_json(orient='records',double_precision=12))
D={'sites':read(P/'data/sites.csv',['ID','COUNTRY','lon','lat']),'policies':read(O/'policies.csv'),'retention':read(O/'retention.csv'),'envelopes':read(O/'envelopes.csv',['country','fraction','metal','slack','min_witness','max_witness','magnetic_min','magnetic_max','preference','sharp_numerical']),'bootstrap':read(O/'bootstrap.csv'),'random':read(O/'random.csv'),'station':read(O/'station_policies.csv') if (O/'station_policies.csv').exists() and (O/'station_policies.csv').stat().st_size>20 else [],'stationqa':json.loads((O/'station_qa.json').read_text()) if (O/'station_qa.json').exists() else None}
(P/'index.html').write_text((P/'app_template.html').read_text().replace('__DATA__',json.dumps(D,separators=(',',':'),allow_nan=False)))
