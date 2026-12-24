"""Build the offline-ready R03 public interactive results explorer."""
from pathlib import Path
import json,pandas as pd
P=Path(__file__).resolve().parent
def rows(name):return json.loads(pd.read_csv(P/'results_r03'/f'{name}.csv').to_json(orient='records',double_precision=9))
site=json.loads(pd.read_csv(P/'data/portugal_sites.csv').to_json(orient='records',double_precision=10))
o={x:rows(x) for x in ['selections','proxy_transfer','chemical_retention','chemical_summary','climate_site_windows','joint_vs_magnetic']}
o['sites']=site;o['qa']=json.loads((P/'results_r03/qa.json').read_text())
template=(P/'app_r03_template.html').read_text()
(P/'index_r03.html').write_text(template.replace('/*__DATA__*/',json.dumps(o,separators=(',',':'))))
