"""Matched non-climate equal-weight magnetic + proximity reference."""
import pandas as pd,numpy as np
from analyze import load_soil,load_climate,climate_score,rank,pick,tie_retention,retention,ROOT,BUDGETS,ELEMENTS,TARGETS,PERIODS,SEASONS
s=load_soil()
score=.5*rank(s.xlf)+.5*rank(-s.distance_m)
rows=[];utils=[];sels=[]
c=load_climate(); origin=(s.loc[s.distance_m==0,'lat'].mean(),s.loc[s.distance_m==0,'lon'].mean())
A=np.array([.5*rank(s.xlf)+.5*rank(climate_score(s,c[c.date.dt.year.between(lo,hi)&c.date.dt.month.isin(months)],origin)) for lo,hi in PERIODS.values() for months in SEASONS.values()])
for k in BUDGETS:
 ix=pick(score,k)
 B=A/np.sort(A,axis=1)[:,-k:].sum(axis=1)[:,None]
 utils.append(dict(k=k,rule='mag_prox',worst_case_proxy_utility=B[:,ix].sum(axis=1).min()))
 sels.append(dict(k=k,rule='mag_prox',selected_ids=','.join(map(str,s.id.iloc[ix]))))
 for m in ELEMENTS:
  for t in TARGETS:
   y=s[f'{m}_{t}'].to_numpy()
   lo,hi=tie_retention(score,y,k)
   rows.append(dict(k=k,rule='mag_prox',metal=m,target=t,retention=retention(ix,y,k),cutoff_min=lo,cutoff_max=hi,uniform_mean=k*y.mean()/np.sort(y)[-k:].sum(),flagged_metal=m in ['Cd','Cr'],above_uniform_mean=retention(ix,y,k)>k*y.mean()/np.sort(y)[-k:].sum()))
d=pd.DataFrame(rows);assert len(d)==108
d.to_csv(ROOT/'results/ablation_magnetic_proximity.csv',index=False)
pd.DataFrame(utils).to_csv(ROOT/'results/ablation_proxy_utility.csv',index=False)
pd.DataFrame(sels).to_csv(ROOT/'results/ablation_selections.csv',index=False)
print(d.query('not flagged_metal').groupby(['k','target']).retention.mean().unstack().to_string())
print(d.query('k==8 and metal=="Cu"').to_string(index=False))
