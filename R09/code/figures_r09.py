"""Generate journal-ready vector charts from archived metrics only."""
from pathlib import Path
import json,pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
W=Path(__file__).resolve().parents[2];O=W/'R09/results';T=W/'R09/tex/figures';T.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','figure.dpi':150,'pdf.fonttype':42})
c=['#1f5b4f','#dc9245','#7a8797','#385b96']
a=pd.read_csv(O/'robust_brackets.csv');n=pd.read_csv(O/'tightened_nominal.csv');b=pd.read_csv(O/'solver_benchmark.csv')
fig,ax=plt.subplots(1,2,figsize=(8.1,3.3),layout='constrained')
z=a.groupby('slack_relative')[['prior_gap','pass1_gap','gap']].mean()*100
x=np.arange(len(z));w=.23
for j,(col,label) in enumerate(zip(z.columns,['Initial bracket','Hybrid pass','Final cuts pass'])):ax[0].bar(x+(j-1)*w,z[col],w,color=c[j],label=label)
ax[0].set_xticks(x,['0%','10%','25%']);ax[0].set(xlabel='Robust relative slack',ylabel='Mean objective gap (pp)',title='(a) Same feasible family');ax[0].legend(fontsize=8,frameon=False)
z=b.groupby('method').gap.mean().reindex(['compact','cuts','hybrid'])*100
ax[1].bar(z.index,z,color=[c[2],c[0],c[3]]);ax[1].set(ylabel='Mean final gap (pp)',title='(b) Matched requested solver cap');ax[1].set_xticks(range(3),['Compact','Cuts','Hybrid'])
for i,v in enumerate(z):ax[1].text(i,v+.4,f'{v:.2f}',ha='center',fontsize=9)
fig.savefig(T/'solver_r09.pdf');plt.close(fig)
p=pd.read_csv(O/'new_transfer/policies.csv');o=pd.read_csv(O/'hatch_oracle.csv')
fig,ax=plt.subplots(figsize=(7.3,3.8),layout='constrained')
for pol,label,col,marker in [('magnetic','Magnetic / chosen nominal / robust',c[0],'o'),('nom_rank_rf','Alternative rank RF',c[3],'s'),('random_mean','Mean random',c[2],'^')]:
 z=p[p.policy==pol];ax.plot(z.budget*100,z.actual_min*100,label=label,marker=marker,color=col,lw=2)
ax.plot(o.budget*100,o.oracle*100,label='Exact hindsight maximin',marker='D',color=c[1],lw=2,ls='--')
ax.set(xticks=[10,25,40],xlabel='Assay budget (% of 20 specimens)',ylabel='Measured worst-target retention (%)',ylim=(65,102));ax.grid(axis='y',alpha=.25);ax.legend(frameon=False,loc='lower right',fontsize=8)
fig.savefig(T/'hatch_r09.pdf');plt.close(fig)
p=pd.read_csv(O/'pilot_width_diagnostic.csv');z=p.groupby('multiplier').agg(coverage=('covered','mean'),switches=('direct_gate','mean'))
fig,ax=plt.subplots(figsize=(6.7,3.4),layout='constrained');ax.plot(z.index,z.coverage*100,marker='o',color=c[0],lw=2,label='Observed whole-box coverage');ax.plot(z.index,z.switches*100,marker='s',color=c[1],lw=2,label='Strict switch fraction');ax.axvline(1,color='#6d7780',ls=':',lw=1.4);ax.set(xlabel='Multiplier of empirical log width (diagnostic)',ylabel='Share of 126 conditions (%)',ylim=(-3,103));ax.grid(axis='y',alpha=.25);ax.legend(frameon=False,loc='center right')
fig.savefig(T/'pilot_width_r09.pdf');plt.close(fig)
