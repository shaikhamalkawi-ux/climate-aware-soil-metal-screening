"""Render the two manuscript figures from audited climate and retention tables."""
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
Path('figures').mkdir(exist_ok=True)
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':180})
c=pd.read_csv('data/mafraq_daily_1991_2025.csv');c['year']=c.date.astype(str).str[:4].astype(int)
a=c.groupby('year').agg(mean_temp=('T2M','mean'),hot_days=('T2M_MAX',lambda x:(x>=35).sum()),precip=('PRECTOTCORR','sum'))
fig,axes=plt.subplots(2,1,figsize=(7,3.8),sharex=True,layout='constrained')
for ax,col,label,co in zip(axes,['mean_temp','hot_days'],['Mean temperature (°C)','Days Tmax ≥ 35°C'],['#B65337','#276778']):
 ax.plot(a.index,a[col],color=co,lw=1.4,marker='o',markersize=2.3);ax.set_ylabel(label)
 for lo,hi in [(1991,2005),(2011,2025)]:
  vals=a.loc[lo:hi,col];ax.hlines(vals.mean(),lo,hi,color='#222',linestyle='--',lw=1.3);ax.axvspan(lo,hi,alpha=.075,color=co)
 ax.grid(axis='y',alpha=.22)
axes[-1].set_xlabel('Year');fig.savefig('figures/climate_series.pdf');fig.savefig('figures/climate_series.png',dpi=200);plt.close(fig)
R=pd.read_csv('results/summary_unflagged.csv');R=R[(R.k==8)&R.rule.isin(['magnetic','proximity','hybrid_recent','robust'])];U=pd.read_csv('results/proxy_utility_comparisons.csv')
fig,axes=plt.subplots(1,2,figsize=(7.1,3.1),layout='constrained')
colors=['#556f8c','#b67946','#218e89','#28454a']
for i,(rule,label) in enumerate(zip(['magnetic','proximity','hybrid_recent','robust'],['Magnetic','Proximity','Hybrid','Robust'])):
 d=R[R.rule==rule].set_index('target').loc[['F1','NR','SUM']]
 axes[0].bar(np.arange(3)+(i-1.5)*.18,100*d.retention,.17,label=label,color=colors[i])
 d=U[U.rule==rule]
 axes[1].plot(d.k,100*d.worst_case_proxy_utility,label=label,color=colors[i],marker=['o','s','v','D'][i],lw=1.5)
axes[0].set_xticks(np.arange(3),['F1','NR','SUM']);axes[0].set_ylim(0,100);axes[0].set_ylabel('Mean chemical retention (%)\n7 unflagged elements, k = 8')
axes[1].set_ylim(65,102);axes[1].set_xticks([4,8,12,16]);axes[1].set_xlabel('Assay budget k');axes[1].set_ylabel('Worst-case proxy utility (%)');axes[1].legend(fontsize=8,loc='lower right');axes[0].grid(axis='y',alpha=.2);axes[1].grid(axis='y',alpha=.2)
fig.savefig('figures/decision_results.pdf');fig.savefig('figures/decision_results.png',dpi=200);plt.close(fig)
