from pathlib import Path
import pandas as pd, matplotlib.pyplot as plt, numpy as np
p=Path(__file__).parent; r=p/'results_r02'; out=p/'figures';out.mkdir(exist_ok=True)
t=pd.read_csv(r/'source_transfer.csv'); c=pd.read_csv(r/'chemical_summary.csv')
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,ax=plt.subplots(1,2,figsize=(7.0,2.8),layout='constrained')
for rule,color,style in [('joint','#146c57','-'),('POWER_only','#56636a','--'),('ERA5_only','#bd802a','-.'),('magnetic_proximity','#8b4f80',':')]:
 q=t[t.rule==rule];ax[0].plot(q.k,100*q.joint_min,marker='o',ms=3,color=color,ls=style,label={'joint':'Joint','POWER_only':'POWER only','ERA5_only':'ERA5 only','magnetic_proximity':'Magnetic + proximity'}[rule])
ax[0].set(xticks=[4,8,12,16],ylim=(76,101),xlabel='Assay count (Mafraq)',ylabel='Worst proxy utility (%)',title='(a) Across both climate products');ax[0].grid(alpha=.2);ax[0].legend(fontsize=7,loc='lower right')
rows=c.query("budget_fraction==.25")
targets=[('Mafraq','F1'),('Mafraq','NR'),('Mafraq','SUM'),('Amman-Airport','archived_concentration')]
for i,(rule,color,label) in enumerate([('magnetic','#56636a','Magnetic'),('proximity','#bd802a','Proximity'),('magnetic_proximity','#8b4f80','Hybrid'),('joint','#146c57','Joint climate')]):
 vals=[]
 for site,tgt in targets:
  q=rows[(rows.site==site)&(rows.target==tgt)&(rows.rule==rule)];vals.append(100*q.mean_retention.iloc[0] if len(q) else np.nan)
 ax[1].bar(np.arange(4)+(i-1.5)*.19, vals,width=.18,color=color,label=label)
ax[1].set(xticks=np.arange(4),xticklabels=['F1','NR','SUM','Amman'],ylim=(0,100),ylabel='Mean chemical retention (%)',title='(b) Approximately 25% assay budget');ax[1].grid(axis='y',alpha=.2);ax[1].legend(fontsize=7,ncol=2,loc='lower left');fig.savefig(out/'r02_decision.pdf',bbox_inches='tight');fig.savefig(out/'r02_decision.png',dpi=200,bbox_inches='tight')
