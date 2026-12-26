"""Versioned public aggregate dashboard; no record-level data, IDs, climate values or lists."""
from pathlib import Path
import json,shutil,pandas as pd
W=Path(__file__).resolve().parents[2];P=W/'R09/public';O=W/'R10/public';R=W/'R10/results'
for p in P.glob('public_*.csv'):shutil.copy(p,O/p.name)
d=json.loads((P/'index.html').read_text().split('const D=',1)[1].split(', $=id',1)[0]);m=json.loads((R/'verified_gaps.json').read_text());d['metrics']={f:dict(old_closed=x['closed_before'],new_closed=x['closed_after'],old_mean_pp=x['mean_before_pp'],new_mean_pp=x['mean_after_pp']) for f,x in m.items()}
def write(df,name):
 df.to_csv(O/(name+'.csv'),index=False);return json.loads(df.to_json(orient='records'))
x=pd.read_csv(R/'robust_brackets.csv');fam=[]
for (f,b,s,metal),g in x.groupby(['frame','budget','slack_relative','metal']):
 lo=g[g.direction=='min'].iloc[0];hi=g[g.direction=='max'].iloc[0]
 fam.append(dict(frame=f,budget=b,slack=s,metal=metal,family='robust',hi=hi.witness,lo=lo.witness,ou=hi.outer_bound,ol=lo.outer_bound,prior_ou=hi.R09_bound,prior_ol=lo.R09_bound,prior_gap=hi.R09_gap+lo.R09_gap,new_gap=hi.gap+lo.gap))
for q in d['family']:
 if q['family']=='nominal':
  q['prior_ou']=q['ou'];q['prior_ol']=q['ol'];q['prior_gap']=q['new_gap'];fam.append(q)
d['family']=write(pd.DataFrame(fam),'public_family')
d['bench10']=write(pd.read_csv(R/'fixed_horizon_summary.csv'),'public_fixed_horizon')
d['cal10']=write(pd.read_csv(R/'calibration_summary.csv'),'public_scaled_calibration')
u=pd.read_csv(R/'usgs_location_selection.csv')[['location','candidate','accepted','excluded']];d['usgs10']=write(u,'public_usgs_selection')
d['scope']['HatchPointSurface']='USGS Hatch Point, Utah: 20 chemically complete surface specimens from 39 magnetic records; 3 of 6 location groups wholly excluded. Purposive natural-background soil, not a representative pollution survey.'
s=(P/'app_template.html').read_text();s=s.replace('R09</title>','R10</title>').replace('>R09</span>','>R10</span>').replace('R09 numerical strengthening','R10 numerical strengthening').replace('Identical Frozen family thresholds; hybrid and cut-only passes tighten the solver brackets.','Identical frozen thresholds; further warm-started cut refinement. 461 robust objectives remain open; largest gap 45.42 pp.').replace('R09 external field audit','External field audit').replace('Select an R09 source above.','Select a source above.').replace('R09 | Permission','R10 | Permission').replace('R09 outer bounds','R10 outer bounds').replace('R08 outer bounds','R09 outer bounds').replace('No eligible R09 pilot condition','No eligible pilot condition').replace('R07 archive</a>','R07 archive</a><a href="https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/R09/">R09 archive</a>').replace('<a href="#newaudit">Rank and pilot audit</a>','<a href="#newaudit">Rank and pilot audit</a><a href="#closure10">R10 verification</a>')
# Explicit historical benchmark vs actual same-horizon results.
s=s.replace('Matched solver comparison</h3>','Earlier requested-cap solver comparison (historical)</h3>')
s=s.replace('</section></main>','''</section><section id="closure10"><h2>R10 verification</h2><p class="note">All 487 previously open robust cases retried; 163 improve, 26 additional numerical closures. Mean gap 5.71 pp; maximum 45.42 pp. Neither aspirational numerical target was achieved. All 1,296 final numerical witnesses independently pass the original thresholds.</p><h3>Common elapsed horizon: 1.00 s</h3><p class="note">24 fixed cases per method, rotated order, identical initial bound and feasible witness; late returns retain the initial bracket. Equal deadline, not identical CPU time.</p><div id="bench10out"></div><h3>USGS completeness and location</h3><div id="usgs10out"></div><p class="note">39 records, 20 accepted; 3 locations wholly excluded. Median nearest neighbor 9.34 m; susceptibility rank-biserial effect 0.721. Descriptive, spatially dependent, no representativeness claim.</p><h3>Pilot-only scaled empirical calibration</h3><div class="control"><label for="scope10">Calibration evaluation scope</label><select id="scope10"><option value="all">All cases</option><option value="external_only">External only</option></select></div><div id="cal10out"></div><p class="note">No certified strict switch. Scaled calibration does not uniformly improve coverage, and the global score remains the baseline. No prospective coverage claim.</p><h3>Reproducibility</h3><p>Public original code and permitted aggregates; raw restricted sources and climate layers are not redistributed. A separate frozen-input verification track and source-rights ledger are available for author review.</p></section></main>''')
js="""function audit10(){
$('bench10out').innerHTML='<table class="table"><tr><th>Method</th><th>Mean gap (pp)</th><th>On-time returns</th><th>Mean elapsed horizon (s)</th></tr>'+D.bench10.map(x=>'<tr><td>'+x.method+'</td><td>'+(100*x.mean_gap).toFixed(2)+'</td><td>'+x.returned+'/'+x.n+'</td><td>'+x.mean_cutoff.toFixed(4)+'</td></tr>').join('')+'</table>';
$('usgs10out').innerHTML='<table class="table"><tr><th>Location</th><th>Candidate</th><th>Accepted</th><th>Excluded</th></tr>'+D.usgs10.map(x=>'<tr><td>'+x.location+'</td><td>'+x.candidate+'</td><td>'+x.accepted+'</td><td>'+x.excluded+'</td></tr>').join('')+'</table>';
$('cal10out').innerHTML='<table class="table"><tr><th>Score</th><th>Quantile</th><th>Covered / finite</th><th>Coverage</th><th>Mean log width</th></tr>'+D.cal10.filter(x=>x.split===$('scope10').value).map(x=>'<tr><td>'+x.method+'</td><td>'+pct(1-x.alpha)+'</td><td>'+x.covered+'/'+x.finite+'</td><td>'+pct(x.coverage)+'</td><td>'+x.mean_log_width.toFixed(3)+'</td></tr>').join('')+'</table>';
}
$('scope10').addEventListener('change',audit10);$('scope10').value='all';audit10();
"""
s=s.replace('</script>',js+'</script>')
(O/'app_template.html').write_text(s);(O/'index.html').write_text(s.replace('__DATA__',json.dumps(d,separators=(',',':'),ensure_ascii=False)))
