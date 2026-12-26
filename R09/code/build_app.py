"""Preserve the prior dashboard; append permission-cleared R09 aggregates."""
from pathlib import Path
import json,pandas as pd,numpy as np
W=Path(__file__).resolve().parents[2];O=W/'R09/public';R=W/'R09/results';P=W/'R08/public'
d=json.loads((P/'index.html').read_text().split('const D=',1)[1].split(', $=id',1)[0])
def write(df,name):
 df.to_csv(O/(name+'.csv'),index=False);return json.loads(df.to_json(orient='records'))
def append(key,file,df):
 d[key]=write(pd.concat([pd.DataFrame(d[key]),df],ignore_index=True),file)
x=pd.read_csv(R/'new_transfer/policies.csv');x=x[x.policy.isin(['magnetic','random_mean','nominal','robust'])]
append('transfer','public_transfer',x[['frame','budget','n','k','policy','actual_min','box_min']])
y=pd.read_csv(R/'new_transfer/frozen_lists_private.csv');z=pd.read_csv(R/'new_transfer/forecast_private.csv');pairs=[]
for b,g in y.groupby('budget'):
 j=g.set_index('policy').selected_ids.to_dict()
 for pol in ['nominal','robust']:
  assert set(j[pol].split(';'))==set(j['magnetic'].split(';'))
  for m in z.metal.unique():pairs.append(dict(frame='HatchPointSurface',budget=b,policy=pol,metal=m,lower=0.,upper=0.,actual=0.))
append('pair','public_paired',pd.DataFrame(pairs))
fam=[]
for name,sl,f in [('robust','slack_relative','robust_brackets.csv'),('nominal','slack','tightened_nominal.csv')]:
 a=pd.read_csv(R/f)
 for (ff,b,s,m),g in a.groupby(['frame','budget',sl,'metal']):
  lo=g[g.direction=='min'].iloc[0];hi=g[g.direction=='max'].iloc[0]
  # before bound fields R08 prior_ names preserved in R09 final results.
  lob=lo.prior_bound if name=='robust' else lo.prior_outer_bound;hib=hi.prior_bound if name=='robust' else hi.prior_outer_bound
  fam.append(dict(frame=ff,budget=b,slack=s,metal=m,family=name,hi=hi.witness,lo=lo.witness,ou=hi.outer_bound,ol=lo.outer_bound,prior_ou=hib,prior_ol=lob,prior_gap=hi.prior_gap+lo.prior_gap,new_gap=hi.gap+lo.gap))
d['family']=write(pd.DataFrame(fam),'public_family')
a=pd.read_csv(R/'hatch_oracle.csv');a['n']=20;a['oracle_upper']=a.oracle;a['gap']=0.;a['status']=0
append('oracle','public_oracle',a[['frame','budget','n','k','magnetic','oracle','oracle_upper','headroom','gap','status']])
scope='USGS Hatch Point, Utah, 20 paired natural-background surface specimens, 0–3 to 0–18 cm; eight-metal ICP-MS plus Fe/Mn cross-method check; one source, not a pollution survey.'
d['scope']['HatchPointSurface']=scope
append('sources','public_sources',pd.DataFrame([dict(frame='HatchPointSurface',role='NEW_SURFACE_BACKGROUND',records=20,groups=2,panel='CO;CR;CU;FE;MN;NI;PB;ZN',doi='10.3133/ofr20091219',license='USGS public-domain numerical data',scope=scope)]))
r=json.loads((R/'r09_metrics.json').read_text());d['metrics']={f:dict(old_closed=r[f]['closed_before'],new_closed=r[f]['closed_after'],old_mean_pp=r[f]['mean_before_pp'],new_mean_pp=r[f]['mean_after_pp']) for f in ['nominal','robust']}
d['r09metrics']=r
allowed=set(x['frame'] for x in d['transfer'])
d['rank9']=write(pd.read_csv(R/'rank_audit.csv').loc[lambda x:x.frame.isin(allowed)].drop(columns=['stage']),'public_rank_audit')
c=pd.read_csv(R/'pilot_calibration.csv');c=c[c.frame.isin(allowed)];d['pilot9']=write(c[['frame','budget','share','n','k','h','alpha','M','q','covered','old_gate','direct_gate','paired_lower','direct_lower','actual','same','old_delta','direct_delta']],'public_pilot_r09')
d['width9']=write(pd.read_csv(R/'pilot_width_diagnostic.csv').groupby('multiplier').agg(conditions=('frame','size'),coverage=('covered','mean'),paired_switches=('old_gate','sum'),direct_switches=('direct_gate','sum')).reset_index(),'public_width_diagnostic')
d['direct9']=write(pd.read_csv(R/'real_direct_sensitivity.csv').drop(columns=['solver_statuses']),'public_direct_sensitivity')
d['benchmark9']=write(pd.read_csv(R/'solver_benchmark.csv').groupby('method').agg(jobs=('frame','size'),mean_gap=('gap','mean'),mean_seconds=('seconds','mean'),nodes=('nodes','sum')).reset_index(),'public_solver_benchmark')
d['serial9']=write(pd.read_csv(R/'solver_benchmark_serial.csv').groupby('method').agg(jobs=('frame','size'),mean_gap=('gap','mean'),mean_seconds=('seconds','mean')).reset_index(),'public_solver_serial')
d['cross9']=write(pd.read_csv(R/'cross_method_retention.csv'),'public_cross_method')
# preserve separately cleared prior tables
for k,fn in [('cal','public_calibration'),('pilot','public_pilot'),('worst','public_worst_target'),('hotspot','public_hotspot'),('location','public_location_sensitivity')]:write(pd.DataFrame(d[k]),fn)
t=(P/'app_template.html').read_text().replace('R08','R09').replace('R07 outer bounds','R08 outer bounds').replace('R07 family thresholds','Frozen family thresholds').replace('new permutation cuts tighten','hybrid and cut-only passes tighten')
t=t.replace('Choose Banjarmasin, Ilorin31, PolandSb24 or the overlapping IlorinStation26 sensitivity.','Choose HatchPointSurface, Banjarmasin, Ilorin31, PolandSb24 or IlorinStation26 (overlap sensitivity).')
t=t.replace('<a href="#external">R09 field evidence</a>','<a href="#external">Field evidence</a><a href="#newaudit">Rank and pilot audit</a>')
t=t.replace('</section></main>','''</section><section id="newaudit"><h2>Rank dominance, matched solvers and strict switching</h2><p class="note">The selected-vs-omitted rank boundary test is sufficient for forecast-level optimality, not measured superiority. Requested time limits are not exact elapsed times.</p><div id="rank9out"></div><h3>Matched solver comparison</h3><div id="bench9out"></div><h3>Source-excluded pilot sensitivity</h3><div class="grid"><div class="control"><label for="share9">Pilot share</label><select id="share9"><option value=".25">1/4</option><option value=".3333333333333333" selected>1/3</option><option value=".5">1/2</option></select></div></div><div id="pilot9out"></div><h3>Hatch Point retrospective measurement-box audit</h3><p class="note">RF versus magnetic at 10% assay budget. Boxes centered at measured chemistry; not forecast calibration or prospective guarantee.</p><div class="control"><label for="err9">Relative measurement box</label><select id="err9"><option value=".01">±1%</option><option value=".05">±5%</option><option value=".1">±10%</option><option value=".2">±20%</option></select></div><div id="direct9out"></div></section></main>''')
t=t.replace('function pilot(){','''function audit9(){
let f=$('frame').value,b=+$('budget').value,x=D.rank9.find(r=>r.frame===f&&eq(r.budget,b)),q=D.pilot9.find(r=>r.frame===f&&eq(r.budget,b)&&eq(r.share,$('share9').value)&&eq(r.alpha,$('alpha').value));
$('rank9out').innerHTML=x?'<div class="grid"><div class="metric"><strong>'+(x.common_boundary_dominance?'Holds':'Not established')+'</strong><span>Common boundary dominance</span></div><div class="metric"><strong>'+(x.robust_same_set?'Same set':'Different set')+'</strong><span>Robust vs magnetic membership</span></div></div>':'No rank audit for selected frame.';
$('bench9out').innerHTML='<table class="table"><tr><th>Method</th><th>72-job gap</th><th>Mean time</th><th>12-job serial gap</th></tr>'+D.benchmark9.map(r=>{let s=D.serial9.find(z=>z.method===r.method);return '<tr><td>'+r.method+'</td><td>'+pp(r.mean_gap)+'</td><td>'+r.mean_seconds.toFixed(3)+' s</td><td>'+pp(s.mean_gap)+'</td></tr>'}).join('')+'</table>';
$('pilot9out').innerHTML=q?'<div class="grid"><div class="metric"><strong>'+q.h+' / '+q.k+'</strong><span>Pilot assays / total</span></div><div class="metric"><strong>'+(q.q===null?'Infinite':q.q.toFixed(3))+'</strong><span>Empirical log width</span></div><div class="metric"><strong>'+(q.direct_gate?'Switch':'Abstain')+'</strong><span>Strict worst-target gate</span></div></div><p>Observed containment: '+(q.covered===null?'not finite':q.covered?'yes':'no')+'; candidate measured difference '+pp(q.actual)+'. Calibration source count '+q.M+'.</p>':'No eligible R09 pilot condition for this selection (requires at least six assays).';
let v=D.direct9.find(r=>r.policy==='nom_rank_rf'&&eq(r.budget,.1)&&eq(r.relative_box,$('err9').value));
$('direct9out').innerHTML=v?'<div class="grid"><div class="metric"><strong>'+pp(v.paired_lower)+'</strong><span>Paired lower</span></div><div class="metric"><strong>'+pp(v.sharp_lower)+'</strong><span>Direct worst-target lower</span></div><div class="metric"><strong>'+pp(v.actual)+'</strong><span>Measured change</span></div></div><p class="note">'+(v.sharp_lower>0?'Positive conditional sensitivity result only.':'Uniform improvement unsupported at this width.')+'</p>':'No result.';
}
function pilot(){''')
t=t.replace("pair();pilot();external();}","pair();pilot();external();audit9();}")
t=t.replace("$('alpha').addEventListener('change',pilot);", "$('alpha').addEventListener('change',()=>{pilot();audit9()});$('share9').addEventListener('change',audit9);$('err9').addEventListener('change',audit9);")
# earlier table label replaced to correct before/after
(O/'app_template.html').write_text(t);(O/'index.html').write_text(t.replace('__DATA__',json.dumps(d,separators=(',',':'),ensure_ascii=False)));print('App data',len(d['transfer']),len(d['family']),len(d['direct9']),len(d['pilot9']))
