import pandas as pd,numpy as np,matplotlib.pyplot as plt
from pathlib import Path
P=Path(__file__).resolve().parent; (P/'figures').mkdir(exist_ok=True);r=pd.read_csv(P/'results/chemical_envelopes.csv');fig,ax=plt.subplots(1,2,figsize=(7.1,2.85),layout='constrained')
for a,(f,k,title) in zip(ax,[('Yunfu',20,'Yunfu, China: 20 / 53'),('Louisiana_horizons',18,'Louisiana, USA: 18 / 72')]):
 g=r[(r.frame==f)&(r.k==k)].reset_index(drop=True);x=np.arange(len(g));a.vlines(x,100*g.near_min,100*g.near_max,color='#a8c9bc',linewidth=7,label='Within 1 pp of optimum');a.vlines(x,100*g.exact_min,100*g.exact_max,color='#19634d',linewidth=3,label='Exact-optimal envelope');a.scatter(x,100*g.returned,color='#19634d',s=19,zorder=3,label='Returned optimal');a.scatter(x,100*g.magnetic,marker='D',s=22,color='#9a3927',zorder=4,label='Magnetic baseline');a.set(xticks=x,xticklabels=g.metal,ylabel='Historical retention (%)',title=title,ylim=(45,102));a.grid(axis='y',alpha=.23);a.tick_params(labelsize=8);a.title.set_fontsize(9)
ax[1].legend(loc='lower right',fontsize=6.8);fig.savefig(P/'figures/r04_envelopes.pdf',bbox_inches='tight')
