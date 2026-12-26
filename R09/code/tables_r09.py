"""Create manuscript/appendix tables directly from independently checked outputs."""
from pathlib import Path
import pandas as pd,json,numpy as np
W=Path(__file__).resolve().parents[2];R=W/'R09/results';T=W/'R09/tex'
def table(name,cap,lab,cols,heads,rows):
 s='\\begin{table}[htbp]\\centering\\small\n\\caption{'+cap+'}\\label{'+lab+'}\n\\begin{tabular}{'+cols+'}\\toprule\n'+' & '.join(heads)+r'\\\midrule'+'\n'+'\n'.join(' & '.join(str(z) for z in r)+r' \\' for r in rows)+'\n\\bottomrule\\end{tabular}\\end{table}\n';(T/name).write_text(s)
p=pd.concat([pd.read_csv(W/'R08/results/new_transfer/policies.csv'),pd.read_csv(R/'new_transfer/policies.csv')]);o=pd.concat([pd.read_csv(W/'R08/results/oracle_headroom.csv'),pd.read_csv(R/'hatch_oracle.csv')]);rows=[]
for f in ['Banjarmasin','Ilorin31','PolandSb24','HatchPointSurface']:
 for b in [.1,.25,.4]:
  q=p[(p.frame==f)&(p.budget==b)].set_index('policy');v=o[(o.frame==f)&(o.budget==b)].iloc[0];rows.append([f.replace('HatchPointSurface','Hatch Point'),f'{100*b:.0f}',int(q.k.iloc[0]),*[f'{100*q.loc[z,"actual_min"]:.2f}' for z in ['magnetic','random_mean','robust']],f'{100*v.oracle:.2f}',f'{100*v.headroom:.2f}'])
table('field_table_new.tex','Measured worst-target retention (percent). Hindsight maximin is chemistry-informed, not a field policy. Poland is selection-conditioned; Nigeria depth is unreported. Headroom in percentage points.','tab:field','lrrrrrrr',['Frame','Budget (\\%)','$k$','Mag.','Random','Robust','Oracle','Headroom'],rows)
a=json.loads((R/'r09_metrics.json').read_text());bb=pd.read_csv(R/'solver_benchmark_serial.csv');rows=[]
for f in ['robust','nominal']:
 q=a[f];rows.append([f.capitalize(),q['closed_before'],q['closed_after'],f"{q['mean_before_pp']:.4f}",f"{q['mean_after_pp']:.5f}",f"{q['max_after_pp']:.5f}"])
table('solver_table_new.tex','Same-threshold numerical closure; gap in percentage points. Closure tolerance $10^{-5}$ in retention units. Each family has 648 objectives.','tab:closure','lrrrrr',['Family','Before closed','After closed','Before mean','After mean','After maximum'],rows)
rows=[]
for m,v in a['benchmark'].items():
 z=bb[bb.method==m];rows.append([m.capitalize(),v['jobs'],f"{v['mean_gap_pp']:.2f}",f"{v['mean_seconds']:.3f}",v['overrun_count'],v['nodes'],f'{100*z.gap.mean():.2f}',f'{z.seconds.mean():.3f}'])
table('solver_benchmark_table.tex','Matched benchmark; primary 72 jobs per method, serial sensitivity 12 jobs per method. Overrun above 0.85 s. Node counts are totals, not equalized.','tab:solvers','lrrrrrrr',['Method','$n$','Gap pp','Time s','Overruns','Nodes','Serial pp','Serial s'],rows)
p=pd.read_csv(R/'pilot_calibration.csv');rows=[]
for (s,alpha),g in p.groupby(['share','alpha']):
 rows.append([f'{s:.3f}',f'{100*(1-alpha):.0f}',len(g),g.q.notna().sum(),int(g.covered.sum()),int(g.old_gate.sum()),int(g.direct_gate.sum())])
table('pilot_table_new.tex','Pilot-share and empirical quantile comparison. Coverage is whole-frame containment among finite boxes; repeated shares may use the same pilot count.','tab:pilot','rrrrrrr',['Share','Quantile (\\%)','Rows','Finite','Covered','Paired switch','Direct switch'],rows)
a=pd.read_csv(R/'robust_brackets.csv');rows=[]
for (f,b,s),g in a.groupby(['frame','budget','slack_relative']):
 rows.append([f,f'{100*b:.0f}',f'{100*s:.0f}',int((g.prior_gap<=1e-5).sum()),int((g.gap<=1e-5).sum()),f'{100*g.prior_gap.mean():.2f}',f'{100*g.gap.mean():.2f}',f'{100*g.gap.max():.2f}'])
# two compact tables, country groups kept contiguous
for i in range(2):table(f'groups_{i}.tex','Robust objective brackets grouped by country, budget and relative slack; 18 objectives each. Gaps in pp.','tab:groups'+str(i),'lrrrrrrr',['Frame','Budget (\\%)','Slack (\\%)','Initial closed','Final closed','Initial mean','Final mean','Max'],rows[i*18:(i+1)*18])
rows=[]
for r in a.nlargest(10,'gap').itertuples():rows.append([r.frame,f'{100*r.budget:.0f}',f'{100*r.slack_relative:.0f}',r.metal,r.direction,f'{100*r.outer_bound:.2f}',f'{100*r.witness:.2f}',f'{100*r.gap:.2f}'])
table('open_gaps.tex','Ten largest remaining robust numerical gaps, oriented by objective direction. Outer bound and witness in percent; gap in pp.','tab:open','lrrllrrr',['Frame','Budget','Slack','Target','Direction','Outer','Witness','Gap'],rows)
p=pd.read_csv(R/'real_direct_sensitivity.csv').query("policy=='nom_rank_rf' and budget==.1");rows=[[f'{100*r.relative_box:.0f}',f'{100*r.paired_lower:.4f}',f'{100*r.analytic_direct_lower:.4f}',f'{100*r.sharp_lower:.4f}',f'{100*r.sharp_upper:.4f}'] for r in p.itertuples()]
table('direct_table.tex','Hatch Point 10 percent budget, RF versus magnetic. Retrospective measurement-centred boxes only. Endpoints in pp.','tab:direct','rrrrr',['Box (\\%)','Paired lower','Cheap direct','Sharp lower','Witness upper'],rows)
# Supplementary full frame summary (not restricted raw record values).
q=pd.read_csv(R/'rank_audit.csv');s=r'\begin{longtable}{lrrrrrrr}'+'\n'+r'\caption{All distinct and overlapping sensitivity frames. Worst measured retention at 10, 25 and 40 percent budgets (magnetic/robust, percent); D is number of budgets satisfying boundary dominance. An asterisk identifies overlap only.}\\\toprule'+'\n'+r'Frame & $n$ & 10 M/R & 25 M/R & 40 M/R & D\\\midrule\endhead'+'\n'
# column count six
s=s.replace('{lrrrrrrr}','{lrrrrr}')
for f,g in q.groupby('frame',sort=True):
 z=g.sort_values('budget');name=f.replace('_',r'\_')+('*' if z.overlap.iloc[0] else '')
 s+=' & '.join([name,str(int(z.n.iloc[0]))]+[f'{100*r.magnetic_actual:.1f}/{100*r.robust_actual:.1f}' for r in z.itertuples()]+[str(int(z.common_boundary_dominance.sum()))])+r' \\'+'\n'
s+=r'\bottomrule\end{longtable}'+'\n';(T/'rank_full_table.tex').write_text(s)
h=pd.read_csv(W/'R09/private/HatchPointSurface.csv');s=r'\begin{longtable}{lrrrrrrrrr}'+'\n'+r'\caption{USGS paired surface observations, numeric data only. Mass susceptibility in $10^{-7}$ m$^3$/kg, elemental ICP-MS concentrations in ppm. IDs normalized typographically; source lines and printed IDs in the machine-readable evidence.}\\\toprule'+'\n'+r'Sample ID & $\chi$ & Co & Cr & Cu & Fe & Mn & Ni & Pb & Zn\\\midrule\endhead'+'\n'
for r in h.itertuples():s+=' & '.join([r.id,f'{r.mag*1e7:.2f}',*[f'{getattr(r,m):g}' for m in ['CO','CR','CU','FE','MN','NI','PB','ZN']]])+r' \\'+'\n'
s+=r'\bottomrule\end{longtable}'+'\n';(T/'hatch_samples.tex').write_text(s)
