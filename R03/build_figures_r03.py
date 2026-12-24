from pathlib import Path
import pandas as pd,numpy as np,matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
a=pd.read_csv(P/'results_r03/proxy_transfer.csv');b=pd.read_csv(P/'results_r03/chemical_summary.csv')
fig,ax=plt.subplots(1,2,figsize=(7.12,3.0),layout='constrained')
colors={'joint':'#26684e','magnetic':'#a64b2a','mean_hybrid':'#365f91'}
for i,(frame,title) in enumerate([('Portugal_all','36 sites / 2 products'),('Portugal_matched','24 sites / 3 products')]):
 for r,col in colors.items():
  q=a[(a.frame==frame)&(a.rule==r)];s=b[(b.frame==frame)&(b.rule==r)]
  ax[i].plot(q.k,100*q.min_proxy,marker='o',color=col,label=r.replace('_',' ')+' (proxy)')
  ax[i].plot(s.k,100*s.mean_retention,marker='s',linestyle='--',color=col,label=r.replace('_',' ')+' (chemical)')
 ax[i].set(title=title,xlabel='Assay budget',ylabel='Utility / retention (%)',xticks=q.k,ylim=(30,102));ax[i].grid(alpha=.2)
ax[1].legend(fontsize=6.7,loc='lower right',ncol=1)
fig.savefig(P/'figures/portugal_decision.pdf',bbox_inches='tight')
