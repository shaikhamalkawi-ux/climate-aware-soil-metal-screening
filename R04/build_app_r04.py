from pathlib import Path
import pandas as pd,json
P=Path(__file__).resolve().parent
def read(f):return json.loads(pd.read_csv(P/'results'/(f+'.csv')).to_json(orient='records',double_precision=12))
data={'e':read('chemical_envelopes'),'c':read('proxy_certificates'),'s':read('selections')}
(P/'index.html').write_text((P/'app_template.html').read_text().replace('/*__DATA__*/',json.dumps(data,separators=(',',':'))))
