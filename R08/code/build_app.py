from pathlib import Path
import pandas as pd,json,re
W=Path(__file__).resolve().parents[2];P=W/'R08';R=P/'results';O=P/'public';S=W/'R07/public'
def read(fn):return pd.read_csv(R/fn)
def write(df,name):
 df.to_csv(O/(name+'.csv'),index=False);return json.loads(df.to_json(orient='records'))
def old(name):return pd.read_csv(S/(name+'.csv'))
x=read('new_transfer/policies.csv');x=x[x.policy.isin(['magnetic','random_mean','nominal','robust'])]
data={}
for key,name,df in [('transfer','public_transfer',x),('pair','public_paired',read('new_paired.csv')),('cal','public_calibration',read('campaign_calibration.csv')),('pilot','public_pilot',read('campaign_pilot_policies.csv'))]:
 a=old(name);data[key]=write(pd.concat([a,df[a.columns]],ignore_index=True),name)
prior=old('public_family');frames=[]
for fn,slack,typ,ob in [('tightened_nominal.csv','slack','nominal','prior_outer_bound'),('tightened_robust.csv','slack_relative','robust','prior_bound')]:
 a=read(fn);assert len(a)==648
 for key,g in a.groupby(['frame','budget',slack,'metal']):
  m=g[g.direction=='min'].iloc[0];p=g[g.direction=='max'].iloc[0]
  frames.append(dict(frame=key[0],budget=key[1],slack=key[2],metal=key[3],family=typ,hi=p.witness,lo=m.witness,ou=p.outer_bound,ol=m.outer_bound,prior_ou=p[ob],prior_ol=m[ob],prior_gap=p.prior_gap+m.prior_gap,new_gap=p.gap+m.gap))
q=pd.DataFrame(frames);assert (q.hi+1e-8>=q.lo).all() and (q.ou+1e-8>=q.hi).all() and (q.ol<=q.lo+1e-8).all()
data['family']=write(q,'public_family')
ledger=read('new_source_ledger.csv');raw=(S/'index.html').read_text();olddata=json.loads(raw.split('const D=',1)[1].split(', $=id',1)[0]);scope=olddata['scope'];scope.update(dict(zip(ledger.frame,ledger.scope)));data['scope']=scope
data['oracle']=write(read('oracle_headroom.csv'),'public_oracle')
data['worst']=write(read('worst_target_delta.csv').drop(columns=['statuses']),'public_worst_target')
data['metrics']=json.loads((R/'r08_metrics.json').read_text())
data['sources']=write(ledger,'public_sources')
data['hotspot']=write(read('empirical_hotspot_recall.csv'),'public_hotspot')
data['location']=write(read('leave_group_out.csv'),'public_location_sensitivity')
t=(S/'app_template.html').read_text().replace('R07','R08').replace('R06 archive','R07 archive').replace('/R06/','/R07/')
t=t.replace('<a href="#pilot">Pilot calibration</a>','<a href="#pilot">Pilot calibration</a><a href="#external">R08 field evidence</a>')
t=t.replace('<main><section','<main><section id="closure"><h2>R08 numerical strengthening</h2><p class="note">Identical R07 family thresholds; new permutation cuts tighten the solver brackets. Closed means gap at most 0.001 percentage points, not formal exact arithmetic.</p><div id="closureout" class="grid"></div></section><section',1)
t=t.replace('</section></main>', '</section><section id="external"><h2>R08 external field audit</h2><p class="note">Select an R08 source above. The measured-chemistry oracle is a hindsight upper benchmark, not a field policy. A depth-unreported or selected stress sample is not interchangeable with independent depth-documented topsoil.</p><div id="extout"></div></section></main>')
t=t.replace("transfer();slack();","transfer();slack();closure();external();")
t=t.replace("pair();pilot();}","pair();pilot();external();}")
t=t.replace("<tr><td>Relaxation / solver bounds</td><td>'+pct(x.ol)+'</td><td>'+pct(x.ou)+'</td></tr>","<tr><td>R07 outer bounds</td><td>'+pct(x.prior_ol)+'</td><td>'+pct(x.prior_ou)+'</td></tr><tr><td>R08 outer bounds</td><td>'+pct(x.ol)+'</td><td>'+pct(x.ou)+'</td></tr>")
t=t.replace("function pilot(){","""function closure(){let h='';for(const k of ['nominal','robust']){let a=D.metrics[k];h+='<div class="metric"><strong>'+a.old_closed+' → '+a.new_closed+' / 648</strong><span>'+k+' closed jobs</span><p>'+a.old_mean_pp.toFixed(2)+' → '+a.new_mean_pp.toFixed(2)+' pp mean gap</p></div>'}$('closureout').innerHTML=h}\nfunction external(){const frame=$('frame').value,b=+$('budget').value;let x=D.oracle.find(q=>q.frame===frame&&eq(q.budget,b)),w=D.worst.find(q=>q.frame===frame&&eq(q.budget,b)),z=D.hotspot.filter(q=>q.frame===frame&&eq(q.budget,b));if(!x){$('extout').textContent='Choose Banjarmasin, Ilorin31, PolandSb24 or the overlapping IlorinStation26 sensitivity.';return} let h='<div class="grid"><div class="metric"><strong>'+pct(x.oracle)+'</strong><span>Feasible hindsight oracle</span></div><div class="metric"><strong>'+pp(x.headroom)+'</strong><span>Measured headroom vs magnetic</span></div></div>'+bar('Magnetic',x.magnetic)+bar('Chemistry oracle',x.oracle);if(w)h+='<div class="warn">Sharp worst-target lower endpoint (80% empirical box): '+pp(w.lower_bound)+'; feasible box witness '+pp(w.feasible_witness)+'; observed difference '+pp(w.actual)+'. Conditional only.</div>';if(z.length)h+='<h3>Exploratory empirical top-quartile recall (not a regulatory threshold)</h3>'+z.map(q=>bar(q.policy.replaceAll('_',' '),q.min_recall,q.policy.includes('random'))).join('');$('extout').innerHTML=h}\nfunction pilot(){""")
(O/'app_template.html').write_text(t);(O/'index.html').write_text(t.replace('__DATA__',json.dumps(data,separators=(',',':'),ensure_ascii=False)))
print({k:len(v) for k,v in data.items()})
