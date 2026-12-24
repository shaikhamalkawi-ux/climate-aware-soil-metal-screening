from pathlib import Path
import json,pandas as pd
r=Path(__file__).parent
d={key:pd.read_csv(r/'results_r02'/f'{name}.csv').to_dict('records') for key,name in [('chem','chemical_retention'),('selections','selections'),('transfer','source_transfer'),('climate','climate_context')]}
(r/'index_r02.html').write_text((r/'app_template.html').read_text().replace('__DATA__',json.dumps(d,separators=(',',':'))))
