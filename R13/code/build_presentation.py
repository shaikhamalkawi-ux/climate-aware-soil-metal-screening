from pathlib import Path
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json, shutil
W=Path(__file__).resolve().parents[1];R=W/'results';T=W/'tex';P=W/'public'
s=pd.read_csv(R/'detection_summary.csv');sw=pd.read_csv(R/'magnetic_curve_summary.csv')
m=pd.read_csv(R/'minimum_budget.csv');d=pd.read_csv(R/'detection_by_frame.csv');pair=pd.read_csv(R/'paired_detection_summary.csv');pi=pd.read_csv(R/'pilot_detection.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':8,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
colors={'magnetic':'#176C52','nominal':'#7B4FA3','robust':'#4477AA','random_mean':'#777777','rank_band':'#B67A27','detection_oracle':'#D45E00'}
names={'magnetic':'Magnetic','nominal':'Nominal','robust':'Robust','random_mean':'Random mean','rank_band':'Rank-band','detection_oracle':'Hindsight oracle'}
fig,ax=plt.subplots(1,2,figsize=(8.2,3.28),layout='constrained',gridspec_kw={'width_ratios':[1.3,1]})
q=.25;a=ax[0]
z=sw[sw.high_fraction==q];a.plot(100*z.budget,100*z.min_recall,c=colors['magnetic'],marker='o',ms=3,label='Magnetic prefix')
for p,sty in [('robust','s'),('random_mean','D'),('detection_oracle','^')]:
 z=s[(s.high_fraction==q)&(s.policy==p)];a.plot(100*z.budget,100*z.min_recall,marker=sty,ms=5,ls='--' if p=='detection_oracle' else ':',lw=1.5,c=colors[p],label=names[p])
a.axhline(80,c='#A0A0A0',lw=.8,ls='--');a.set(xlabel='Nominal assay budget (%)',ylabel='Mean worst-target recall (%)',xlim=(0,102),ylim=(0,103),title='(a) Top-quarter detection')
a.grid(axis='y',alpha=.2);a.legend(loc='lower right',frameon=False)
a=ax[1];x=np.array([0,1]);w=.32
for i,q in enumerate([.25,.1]):
 z=m[m.high_fraction==q];a.bar(i-w/2,100*z.oracle_fraction.mean(),w,color=colors['detection_oracle'],label='Hindsight minimum' if i==0 else None);a.bar(i+w/2,100*z.magnetic_fraction.mean(),w,color=colors['magnetic'],label='Magnetic minimum' if i==0 else None)
 for xx,val in [(i-w/2,z.oracle_fraction.mean()),(i+w/2,z.magnetic_fraction.mean())]:a.text(xx,100*val+1.7,f'{val*100:.1f}',ha='center',fontsize=9)
a.set(xticks=x,xticklabels=['Top quarter','Top decile'],ylabel='Mean fraction of assays (%)',ylim=(0,100),title='(b) Budget for 80% recall in every target');a.grid(axis='y',alpha=.2);a.legend(frameon=False,loc='upper center',fontsize=8)
fig.savefig(T/'figures/fig5_detection_budget.pdf');fig.savefig(W/'deliver/fig5_detection_budget.png',dpi=260);plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(8.2,3.2),layout='constrained')
for i,q in enumerate([.25,.1]):
 z=d[(d.high_fraction==q)&(d.budget==.25)&(d.policy=='magnetic')];a=ax[i]
 gem=z.frame.str.startswith('GEMAS_')|z.frame.isin(['FRA','GER','SPA','ITA'])
 a.scatter(100*z.loc[gem,'min_concentration'],100*z.loc[gem,'min_recall'],s=24,label='GEMAS frames',color='#4477AA',alpha=.8)
 a.scatter(100*z.loc[~gem,'min_concentration'],100*z.loc[~gem,'min_recall'],s=24,label='Other frames',color='#D45E00',alpha=.8)
 for f in ['HatchPointSurface','Loess']:
  r=z[z.frame==f].iloc[0];a.annotate('Hatch Point' if f.startswith('Hatch') else 'Loess',(100*r.min_concentration,100*r.min_recall),xytext=(-6,8),textcoords='offset points',ha='right',fontsize=8)
 a.set(xlim=(0,103),ylim=(-2,103),xlabel='Worst-target concentration retention (%)',ylabel='Worst-target relative detection recall (%)',title='(a) Top quarter' if i==0 else '(b) Top decile');a.grid(alpha=.15)
 if i==0:a.legend(frameon=False,loc='upper left')
fig.savefig(T/'figures/figS2_retention_detection.pdf');fig.savefig(W/'deliver/figS2_retention_detection.png',dpi=260);plt.close(fig)
# Main table uses three original frozen budgets; every pooled statistic is equal-frame mean.
def pp(x):return f'{x*100:.1f}'
lines=[r'\begin{table}[!htbp]\centering\small',r'\caption{Retrospective high-concentration detection (top-quarter labels). Each entry is the equal-frame mean (\%, 38 frames). All methods use the same rounded specimen budget. Oracle uses measured labels, and is not deployable.}\label{tab:det}',r'\begin{tabular}{lrrrrrr}\toprule',r'& \multicolumn{3}{c}{Worst-target recall} & \multicolumn{3}{c}{Mean target F1}\\',r'\cmidrule(lr){2-4}\cmidrule(lr){5-7} Nominal budget & 10\% &25\% &40\% &10\% &25\% &40\%\\\midrule']
for p in names:
 a=s[(s.high_fraction==.25)&(s.policy==p)].sort_values('budget')
 lines.append(names[p]+' & '+' & '.join([pp(x) for x in a.min_recall]+[pp(x) for x in a.mean_f1])+r'\\')
lines+=[r'\bottomrule\end{tabular}\end{table}'];(T/'detection_table.tex').write_text('\n'.join(lines))
# Full threshold summary in supplement (all metrics, policies and budgets).
lines=[r'\begin{longtable}{llrrrrrrr}',r'\caption{Relative detection audit: all matched budgets and both label fractions. Equal-frame means in percent; zero is probability of missing every high-concentration specimen for at least one target (for random, estimated over draws).}\label{tab:detfull}\\',r'\toprule Top & Policy & Budget & Min R & Mean R & Prec. & F1 & Zero & Conc.\\\midrule\endhead']
for q in [.25,.1]:
 for b in [.1,.25,.4]:
  for p in names:
   a=s[(s.high_fraction==q)&(s.budget==b)&(s.policy==p)].iloc[0]
   lines.append(f'{int(q*100)} & {names[p]} & {int(b*100)} & '+' & '.join(pp(a[k]) for k in ['min_recall','mean_recall','mean_precision','mean_f1','zero_min','min_concentration'])+r'\\')
lines+=[r'\bottomrule\end{longtable}'];(T/'detection_detail.tex').write_text('\n'.join(lines))
# 25% budget diagnostic for every frame, both thresholds and 80%-goal budget.
lines=[r'\begin{longtable}{lrrrrrrrr}',r'\caption{Per-frame detection and minimum assay count at both relative label thresholds. M/O: magnetic/oracle worst-target recall at the 25\% nominal budget, in percent. Final four columns are assay counts required to reach 80\% recall in all targets.}\label{tab:detframe}\\',r'\toprule & & \multicolumn{2}{c}{Top-quarter M/O} & \multicolumn{2}{c}{Top-decile M/O} & \multicolumn{2}{c}{Quarter $k$ M/O} & \multicolumn{1}{c}{Decile $k$ M/O}\\\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8} Frame & $n$ & M & O & M & O & M & O & M/O\\\midrule\endhead']
for f in sorted(d.frame.unique()):
 z=d[(d.frame==f)&(d.budget==.25)]
 vals=[z[(z.high_fraction==q)&(z.policy==p)].min_recall.iloc[0] for q in [.25,.1] for p in ['magnetic','detection_oracle']]
 a=m[(m.frame==f)&(m.high_fraction==.25)].iloc[0];b=m[(m.frame==f)&(m.high_fraction==.1)].iloc[0]
 lines.append(f.replace('_',r'\_')+' & '+str(a.n)+' & '+' & '.join(pp(v) for v in vals)+f' & {a.magnetic_k} & {a.upper} & {b.magnetic_k}/{b.upper}'+r'\\')
lines+=[r'\bottomrule\end{longtable}'];(T/'detection_frame.tex').write_text('\n'.join(lines))
# public summary only: pooled aggregates, never frame-specific controlled results or witness IDs
for f in ['detection_summary.csv','magnetic_curve_summary.csv','paired_detection_summary.csv']:
 shutil.copy(R/f,P/f)
mb=m.groupby('high_fraction',as_index=False).agg(frames=('frame','size'),mean_oracle_fraction=('oracle_fraction','mean'),mean_magnetic_fraction=('magnetic_fraction','mean'),median_oracle_fraction=('oracle_fraction','median'),median_magnetic_fraction=('magnetic_fraction','median'))
mb.to_csv(P/'minimum_budget_summary.csv',index=False)
print('presentation done')
