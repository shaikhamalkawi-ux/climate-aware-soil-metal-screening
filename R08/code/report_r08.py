from pathlib import Path
import json,pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
W=Path(__file__).resolve().parents[2];P=W/'R08';R=P/'results';T=P/'tex';Q=W/'R07/results'
r=pd.read_csv(R/'tightened_robust.csv');n=pd.read_csv(R/'tightened_nominal.csv');assert len(r)==len(n)==648
p=pd.read_csv(R/'new_transfer/policies.csv');p=p.pivot(index=['frame','budget'],columns='policy',values='actual_min')
o=pd.read_csv(R/'oracle_headroom.csv').set_index(['frame','budget'])
ca=pd.read_csv(R/'campaign_calibration.csv');pi=pd.read_csv(R/'campaign_pilot_policies.csv');wd=pd.read_csv(R/'worst_target_delta.csv');ledger=pd.read_csv(R/'new_source_ledger.csv')
core=['Banjarmasin','Ilorin31','PolandSb24'];allf=core+['IlorinStation26']
def f(x):return f'{100*x:.2f}'
stats={}
for typ,a,old in [('robust',r,'prior_gap'),('nominal',n,'prior_gap')]:
 stats[typ]={'jobs':len(a),'old_closed':int((a[old]<=1e-5).sum()),'new_closed':int((a.gap<=1e-5).sum()),'old_mean_pp':100*a[old].mean(),'new_mean_pp':100*a.gap.mean(),'old_median_pp':100*a[old].median(),'new_median_pp':100*a.gap.median(),'old_max_pp':100*a[old].max(),'new_max_pp':100*a.gap.max(),'improved':int((a[old]-a.gap>1e-5).sum())}
stats['worst_target']={'cases':len(wd),'closed':int((wd.gap<=1e-5).sum()),'nonoverlap_cases':int(wd.frame.isin(core).sum()),'improved_pair_lower':int((wd.lower_bound-wd.paired_min_bound>1e-5).sum()),'max_gap_pp':100*wd.gap.max()}
q=ca[ca.frame.isin(core)];stats['field']={'new_records':85,'depth_documented':30,'depth_unreported':31,'selected_stress':24,'eligible_all':3375,'evaluated_all':3339,'frames':37,'nonoverlap_conditions':9,'calibration_cases':len(q),'covered':int(q.whole_frame_covered.sum()),'gate_switches':int(q.gate.sum()),'oracle_gap_max':float(o.gap.max())}
(R/'r08_metrics.json').write_text(json.dumps(stats,indent=2));a=stats['robust'];b=stats['nominal'];delta=1-a['new_mean_pp']/a['old_mean_pp'];print(json.dumps(stats,indent=2))
(T/'r08_metrics.tex').write_text(r'\newcommand{\REightAbstract}{'+f"The tightened robust-family mean numerical gap falls from {a['old_mean_pp']:.2f} to {a['new_mean_pp']:.2f} percentage points ({100*delta:.1f}\\% reduction), and {a['new_closed']}/648 jobs close to tolerance $10^{{-5}}$ versus {a['old_closed']} before. "+'}\n')
def table_rows(frame):
 out=[]
 for frac in [.1,.25,.4]:
  u=p.loc[(frame,frac)];v=o.loc[(frame,frac)]
  out.append(f'{frame} & {100*frac:.0f} & {int(v.k)} & {f(u.magnetic)} & {f(u.random_mean)} & {f(u.robust)} & {f(v.oracle)} & {f(v.headroom)} '+r'\\')
 return '\n'.join(out)
s=r'''\subsection{R08 external surface evidence and practical headroom}
The independent new publications add 85 paired measured records, not 85 campaigns: 30 depth-documented topsoil, 31 depth-unreported topsoil, and 24 selection-conditioned stress specimens. Three distinct new frames enter the evidence count; the nested station-only subset is sensitivity evidence. Table~\ref{tab:r08field} reports all nine nonoverlapping budget conditions. Frozen nominal and robust ranking tie magnetic ranking in measured worst-target retention throughout these nine cases. On the overlapping station-only subset, nominal/robust improve by 0.78 pp at 25\% budget, a small sensitivity finding rather than independent evidence. At 25\% budget the Indonesia magnetic list retains 57.03\% of the worst target's own hindsight oracle sum, versus 32.85\% for mean random; the all-chemistry maximin oracle retains 77.49\% (20.46 pp headroom). In Nigeria the corresponding magnetic retention is 94.19\%, compared with the oracle 98.03\%; the station-only sensitivity prevents interpreting contrast with the outside samples as all of the apparent usefulness. In the selected Polish sample, magnetic retention is 24.30\% versus random 37.79\% and oracle 73.35\%. Even strong magnetic screening in one domain does not establish universal decision quality. The oracle is a hindsight diagnostic and cannot be deployed without knowing all measurements.
\begin{table}[htbp]\centering\small\caption{R08 actual measured minimum retention (percent) versus random and the all-chemistry maximin oracle. Headroom is the feasible oracle minus magnetic (pp); no cross-panel pooling.}\label{tab:r08field}
\begin{tabular}{lrrrrrrr}\toprule
Frame & Budget (\%) & $k$ & Mag. & Random & Robust & Oracle & Headroom\\\midrule
'''+ '\n'.join(table_rows(f) for f in core)+r'''
\bottomrule\end{tabular}\end{table}
\begin{figure}[htbp]\centering\includegraphics[width=.98\linewidth]{figures/r08_field.pdf}\caption{Measured minimum retention at each budget in the three additional source frames. Oracle: chemistry-informed hindsight upper benchmark, not a deployable policy.}\end{figure}
At both empirical quantiles all six new nonoverlapping pilot conditions have finite boxes and observed simultaneous coverage of withheld chemistry (11 frozen source calibration scores per budget); none switches. The same holds for the two station-only sensitivity conditions. Coverage is descriptive evidence, not an 80\% or 90\% prospective coverage claim. At 25\% budget in Indonesia, pilot-plus-magnetic retains 41.00\% compared with 57.03\% for ordinary magnetic; allocating assays to pilot diversity has a real opportunity cost. At 40\% budget Poland's pilot-nominal gains 8.70 pp over pilot-magnetic, but no certified switch is available. Additional group-deletion and empirical top-quartile detection results are included in the supplement; these exploratory checks do not represent regulatory exceedance.
\subsection{R08 numerical closure and sharp worst-target differences}
'''+f"The original 648 robust-family jobs were refined using Proposition~\\ref{{prop:cuts}} with the same feasible-reference thresholds. Mean numerical gap decreased from {a['old_mean_pp']:.2f} to {a['new_mean_pp']:.2f} pp ({100*delta:.1f}\\%); {a['improved']} jobs improved by more than $10^{{-5}}$. At tolerance $10^{{-5}}$, {a['old_closed']} old versus {a['new_closed']} new jobs close. Maximum gap is still {a['new_max_pp']:.2f} pp. The 38 open nominal jobs were retried, leaving {648-b['new_closed']} open rather than {648-b['old_closed']}. No closed instance is rerun for a stronger-looking claim. All 648 old bounds and witnesses are preserved for comparison. These are numerical brackets, not exact arithmetic certificates. "+r'''
\begin{figure}[htbp]\centering\includegraphics[width=.93\linewidth]{figures/r08_gap.pdf}\caption{Mean numerical objective gaps by robust relative slack before and after permutation-cut strengthening. Remaining gaps are explicitly retained.}\end{figure}
'''+f"Proposition~\\ref{{prop:worst}} is exercised on {len(wd)} new and sensitivity pilot conditions using the finite 80\\% empirical boxes, including identical lists; {stats['worst_target']['closed']} close within $10^{{-5}}$. In {stats['worst_target']['improved_pair_lower']} cases the direct lower endpoint improves over the minimum of separate paired lower bounds. Maximum numerical gap is {stats['worst_target']['max_gap_pp']:.2f} pp. Full-box feasible realizations and per-case results are archived. This exact formulation diagnoses conditional differences in the minimum itself, not independent worst-case values. The conservative gate remains unchanged: a positive hindsight gain cannot substitute for a nonnegative conditional certificate.\n"
(T/'r08_results.tex').write_text(s)
# Gap comparison with precise numerical axis.
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(6.3,3.0));g=r.groupby('slack_relative')[['prior_gap','gap']].mean()*100;x=np.arange(len(g));ax.bar(x-.18,g.prior_gap,.36,label='R07 outer/incumbent gap',color='#9dada7');ax.bar(x+.18,g.gap,.36,label='R08 strengthened gap',color='#26735f');ax.set_xticks(x,[f'{v*100:.0f}%' for v in g.index]);ax.set_xlabel('Robust relative forecast slack');ax.set_ylabel('Mean numerical gap (pp)');ax.legend(frameon=False,ncol=2,fontsize=8);ax.grid(axis='y',alpha=.2);fig.tight_layout();fig.savefig(T/'figures/r08_gap.pdf');plt.close(fig)
fig,axs=plt.subplots(1,3,figsize=(8,2.85),sharey=True)
for ax,name,title in zip(axs,core,['Indonesia (depth documented)','Nigeria (depth unknown)','Poland (selected stress)']):
 x=[10,25,40];v=p.loc[name];u=o.loc[name];ax.plot(x,100*v.magnetic,'o-',label='Magnetic / robust',color='#26735f');ax.plot(x,100*v.random_mean,'s--',label='Random mean',color='#a77a35');ax.plot(x,100*u.oracle,'^:',label='Chemistry oracle',color='#234e86');ax.set_title(title,fontsize=9);ax.set_xticks(x);ax.set_ylim(0,104);ax.grid(alpha=.2);ax.set_xlabel('Budget (%)')
axs[0].set_ylabel('Worst-target retention (%)');handles,labels=axs[0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',ncol=3,frameon=False,fontsize=8);fig.tight_layout(rect=[0,.12,1,1]);fig.savefig(T/'figures/r08_field.pdf');plt.close(fig)
# Supplemental independent new-source audit and complete new comparisons.
def latex_rows(df,cols,types):
 out=[]
 for row in df[cols].itertuples(index=False,name=None):
  vals=[]
  for v,t in zip(row,types):
   if t=='p':vals.append(f(v))
   elif t=='i': vals.append(str(int(v)))
   elif t=='b':vals.append('yes' if v else 'no')
   else:vals.append(str(v).replace('_',r'\_'))
  out.append(' & '.join(vals)+r' \\')
 return '\n'.join(out)
supp=r'''\section{R08 extension: acquisition, matching and admission}
R08 uses the byte-identical R07 archive (SHA-256 recorded in the protocol). Source-level counts are 30 Banjarmasin (Sudarningsih et al., DOI 10.48084/etasr.13459; CC BY 4.0; Table I), 31 Ilorin (Orosun et al., DOI 10.1088/2515-7620/ab636a; CC BY 4.0; Tables 1--4), 24 Polish antimony (Jab\l{}o\'nska-Czapla et al., DOI 10.1007/s10653-024-02086-0; CC BY 4.0; Tables 2--4). No sample overlap with the training frame is claimed; these independent publications are not independent prospectively blinded replications. Indonesia group labels are the six printed location prefixes. All 30 IDs and 330 numeric cells were identical in two retrieval/extraction routes; metals in Table I (mg/kg times $10^3$) multiplied by 1000, $\chi_{LF}$ converted from $10^{-6}$ to $10^{-8}$ units. Chemical panel CR, MN, FE, NI, CU, ZN. Nigeria joins magnetic and chemistry on exact printed coordinate pairs within station/reference strata, and verifies listed chemical sample numbers; all 31 join one-to-one. The 26-station subset is overlap. Numeric depth missing, hence secondary surface evidence only. For within-frame rank we use the printed low-frequency susceptibility without interpreting conflicting scale descriptions; Ag has nondetects and is not in common panel, all retained shared targets positive (MN, ZN, CD, PB, CU, FE, CR). Poland: eight selected records per dump/WEEE/highway group; mean rows excluded, Fe g/kg multiplied by 1000, eight common positive targets. Selection, partly at magnetic core peaks, prevents unconditional conclusions. No absolute concentration pooling, no new Al-Gharram or airport data. Source originals and normalized derivative hashes archived. A revised Dryad Amazon record explicitly overlaps the Zenodo record: not counted. Poland slag article provided aggregates not adequate exact pairs, New Zealand portal did not yield paired raw downloadable values, Northern Ireland Tellus airborne magnetism cannot be substituted for laboratory soil susceptibility; held. Earlier R07 holds remain.
\subsection{All additional direct-policy comparisons}
\begin{longtable}{lrrrrrrr}\toprule Frame & Budget & $k$ & Mag. & Random & Robust & Oracle & Headroom\\\midrule\endhead
'''+ '\n'.join(table_rows(z) for z in allf)+r'''
\bottomrule\end{longtable}
Budget and retentions expressed in percent; the station-only result is sensitivity. The oracle is a deliberately chemistry-informed maximin MILP at fixed $k$, feasible objective and numerical upper bound archived. All 12 oracle solves close within $10^{-5}$; no prospective implication.
\subsection{R08 budgeted pilots, calibration and direct worst-target difference}
\begin{longtable}{lrrrrrr}\toprule Frame & Budget (\%) & Lower (pp) & Witness (pp) & Gap (pp) & Old bound (pp) & Measured (pp)\\\midrule\endhead
'''+latex_rows(wd,['frame','budget','lower_bound','feasible_witness','gap','paired_min_bound','actual'],'spppppp')+r'''
\bottomrule\end{longtable}
The lower bound refers to the worst-target difference at finite 80\% empirical box, not a sampling confidence interval. Realization witnesses validate the upper bracket on the lower endpoint, not the upper endpoint of the entire difference interval. The new pilot fits use frozen R06-source scores (11 per eligible budget) and the same R07 rank/pilot procedure. All eight pilot perturbation tests pass, including the overlapping station-only subset. No gate triggers at either quantile. All finite boxes contain the withheld cells in these eight particular cases at both quantiles.
\subsection{R08 numerical gap closure}
All 648 nominal and 648 robust rows are in the machine-readable ledgers, including prior and current bounds, retained witnesses, status and gap. R08 nominal retries only 38 with gap $>10^{-5}$, 1.5 s and 2000 nodes per retry. Robust cuts use prior witnesses and per-target descending-lower order as initial supports, then at most five LP refinement passes and two 0.55 s MILP passes per objective; order sorting adds violated supports. Certified mathematical inequalities are exact; solver-derived dual values are guarded by $2\times10^{-8}$ and clipped against the feasible incumbent to suppress numerical sign errors. Prior numerical bounds retained, so the release is not formal exact arithmetic. The direct worst-target MILPs use 1.2 s per inner target and $2\times10^{-7}$ numerical guard; retain analytical paired lower bound and full-box realization. Synthetic checks (seeded) include 96,768 greedy binary inequality evaluations, 1,152 chain equalities, 1,440 fractional dominance checks, 2,880 diminishing-return checks and 2,400 sampled full-box worst-target comparisons across 12 small cases. These are computational checks rather than replacements for the proofs.
\begin{longtable}{lrrrrr}\toprule Slack & Jobs & Old mean & New mean & Old max & New max\\\midrule\endhead
'''
for sl,g in r.groupby('slack_relative'):
 supp+=f'{sl*100:.0f}\\% & {len(g)} & {f(g.prior_gap.mean())} & {f(g.gap.mean())} & {f(g.prior_gap.max())} & {f(g.gap.max())} '+r'\\'+'\n'
supp+=r'''\bottomrule\end{longtable}
All gaps in pp. A finite support pool need not close the relaxation. No exact extremum asserted for open cases.
\subsection{Exploratory location deletion and empirical target hotspots}
At each budget delete one observed location group at a time, recompute the magnetic list and compare mean simple random retention across 2,000 lists in the remaining subframe. This is a deterministic sensitivity, not a confidence interval. The empirical top-quartile detection check uses a target-specific concentration cut at the sample's top 25\%, including all boundary ties, and reports the minimum over targets. This is not a toxicological or legal threshold. The data-informed concentration oracle may not optimize hotspot recall. Raw cohort records are not redistributed in the public app; normalized and source tables are in the controlled archive.
\begin{longtable}{lrrrrr}\toprule Frame & Budget & Magnetic & Random & Oracle & Robust\\\midrule\endhead
'''
h=pd.read_csv(R/'empirical_hotspot_recall.csv').pivot(index=['frame','budget'],columns='policy',values='min_recall').reset_index()
supp+=latex_rows(h,['frame','budget','magnetic','random_mean','concentration_oracle','robust'],'sppppp')+r'''
\bottomrule\end{longtable}
Percent minimum empirical hotspot recall. Location-deletion full results in CSV. No hotspot claim was predeclared; exploratory only.
'''
(T/'r08_supplement.tex').write_text(supp)
