"""Recompute two practitioner examples from archived R17 and source-specific frozen evidence.
No fit, no optimization rerun, no changes to R17 inputs/results. Public output aggregates only."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import csv,json,hashlib,numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'R18';B=ROOT/'baseline'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return pd.read_csv(p,dtype=str)
def select(frozen,frame,budget,policy):
 q=frozen[(frozen.frame==frame)&(frozen.budget.astype(float)==budget)&(frozen.policy==policy)]
 assert len(q)==1
 return set(q.iloc[0].selected_ids.split(';'))
def topk(vals,k):return sum(sorted(vals,reverse=True)[:k])
def array(p,ids,metals,field):
 return p.pivot(index='id',columns='metal',values=field).reindex(index=ids,columns=metals).to_numpy()
def evaluate(name,d,p,lists,budget,budget_k,policies):
 ids=d.id.tolist(); y=d.iloc[:,[d.columns.get_loc(x) for x in p.metal.unique()]].to_numpy();ms=p.metal.unique().tolist();n=len(ids);k=budget_k
 L=array(p,ids,ms,'lower');U=array(p,ids,ms,'upper');v=array(p,ids,ms,'predicted_score')
 # Fractions for exact input-value comparisons.
 Y=[[F(x) for x in row] for row in y];LL=[[F(x) for x in row] for row in L];UU=[[F(x) for x in row] for row in U]
 chosen={z:select(lists,name,budget,z) for z in policies};mag=chosen['magnetic'];mag_inds=set(i for i,x in enumerate(ids) if x in mag)
 assert len(mag_inds)==k and all(len(z)==k and z<=set(ids) for z in chosen.values())
 order=sorted(range(n),key=lambda i:(-float(d.mag.iloc[i]),i))
 assert set(order[:k])==mag_inds
 def calc(S):
  out=[]; a=[];pos=[]
  for j,m in enumerate(ms):
   lo=[x[j] for x in LL];up=[x[j] for x in UU];yy=[x[j] for x in Y]
   a.append(sum(yy[i] for i in S)/topk(yy,k))
   out.append(sum(lo[i] for i in S)/topk([lo[i] if i in S else up[i] for i in range(n)],k))
   # rigorous simultaneous dominance sign via worst numerator; divide by upper D for nonneg, lower D for negative
   diff=sum(lo[i] for i in S-mag_inds)-sum(up[i] for i in mag_inds-S)
   pos.append(diff/(topk(up,k) if diff>=0 else topk(lo,k)))
  return a,out,pos
 boundary=all(min(LL[i][j] for i in mag_inds)>=max(LL[i][j] for i in set(range(n))-mag_inds) and min(UU[i][j] for i in mag_inds)>=max(UU[i][j] for i in set(range(n))-mag_inds) and min(F(v[i,j]) for i in mag_inds)>=max(F(v[i,j]) for i in set(range(n))-mag_inds) for j in range(len(ms)))
 rows=[]
 for z,Sids in chosen.items():
  S=set(i for i,x in enumerate(ids) if x in Sids);a,r,b=calc(S);rows.append(dict(policy=z,k=k,common_with_magnetic=len(S&mag_inds),same_set=S==mag_inds,measured_worst=float(min(a)),corner_worst=float(min(r)),worst_target=ms[a.index(min(a))],conservative_pair_lower=float(max(F(-1),min(b))),strict_all_targets=all(t>0 for t in b)))
 return dict(frame=name,n=n,k=k,budget=budget,targets=len(ms),boundary=boundary,policies=rows),chosen,Y,LL,UU
d=read(ROOT/'R07/R06/private/GEMAS.csv');d=d[d.COUNTRY=='GER'].rename(columns={'ID':'id'}).reset_index(drop=True)
p=read(ROOT/'R07/R06/results/forecast_private.csv');p=p[p.frame=='GER'];lists=read(B/'R07/R06/results/frozen_lists_private.csv')
g,ids,Y,L,U=evaluate('GER',d,p,lists,.4,58,['magnetic','robust','nominal'])
f=read(ROOT/'R17/results/robust_brackets.csv');w=read(ROOT/'R17/private/robust_witnesses.csv');q=f[(f.frame=='GER')&(f.budget.astype(float)==.4)&(f.slack_relative.astype(float)==.25)&(f.metal.isin(['CU','NI']))]
assert len(q)==4 and q.k.astype(int).eq(58).all()
extrema=[]
for _,r in q.iterrows():
 s=w[(w.frame=='GER')&(w.budget.astype(float)==.4)&(w.slack_relative.astype(float)==.25)&(w.metal==r.metal)&(w.direction==r.direction)];assert len(s)==1
 S=set(s.iloc[0].selected_ids.split(';'));idx={i for i,x in enumerate(d.id) if x in S};assert len(idx)==58
 m=p.metal.unique().tolist();c=m.index(r.metal);y=[z[c] for z in Y];value=sum(y[i] for i in idx)/topk(y,58)
 score=min(sum(L[i][j] for i in idx)/topk([L[i][j] if i in idx else U[i][j] for i in range(len(d))],58) for j in range(len(m)))
 assert score>=F(r.threshold) and abs(float(value)-float(r.witness))<1e-12
 extrema.append(dict(metal=r.metal,direction=r.direction,measured_witness=float(value),outer_bound=float(r.outer_bound),gap=float(r.gap),box_lower=float(score),threshold=float(r.threshold)))
g['extrema']=extrema;g['relative_slack']=.25
g['reference_corner']=g['policies'][1]['corner_worst'];assert abs(g['reference_corner']*.75-float(q.threshold.iloc[0]))<2e-8
# Real Hatch Point: same magnetic/chosen model lists, with independently enumerated measured oracle at 10%.
base=B/'R09/R09';dh=read(base/'private/HatchPointSurface.csv');ph=read(base/'results/new_transfer/forecast_private.csv');lh=read(base/'results/new_transfer/frozen_lists_private.csv')
h,idh,Yh,_,_=evaluate('HatchPointSurface',dh,ph,lh,.1,2,['magnetic','robust','nominal','nom_rank_rf'])
den=[topk([y[j] for y in Yh],2) for j in range(len(Yh[0]))]
oracle=max(min(sum(Yh[i][j] for i in s)/den[j] for j in range(len(den))) for s in combinations(range(len(Yh)),2))
h['measured_oracle']=float(oracle);h['enumerated_lists']=190
for row in h['policies']:
 if row['policy']=='nom_rank_rf':
  for field in ('corner_worst','conservative_pair_lower','strict_all_targets'): row.pop(field)
  row['note']='Nonchosen RF; measured-label result only. Its own frozen forecast box is not evaluated here.'
s=read(base/'results/real_direct_sensitivity.csv');s=s[(s.frame=='HatchPointSurface')&(s.budget.astype(float)==.1)&(s.policy=='nom_rank_rf')] if 'policy' in s else s
# Columns are schema-dependent; preserve two documented endpoints, explicitly retrospective.
h['measurement_centered_stress']=[dict(relative_box=float(z.relative_box),sharp_lower=float(z.sharp_lower),sharp_upper=float(z.sharp_upper)) for _,z in s.iterrows() if float(z.relative_box) in (.01,.05)]
assert len(h['measurement_centered_stress'])==2
r0=read(base/'results/new_transfer/policies.csv')
for case,raw in [(g,read(B/'R07/R06/results/policies.csv')),(h,r0)]:
 for row in case['policies']:
  x=raw[(raw.frame==case['frame'])&(raw.budget.astype(float)==case['budget'])&(raw.policy==row['policy'])]
  assert len(x)==1
  assert abs(float(x.iloc[0].actual_min)-row['measured_worst'])<1e-10
  if row['policy'] in ('magnetic','robust','nominal'):assert abs(float(x.iloc[0].box_min)-row['corner_worst'])<1e-10
# Use the public-data numeric susceptibility only, pseudonymous labels, no chemistry/locations/forecasts.
demo=pd.DataFrame({'id':[f'HP-{i+1:02d}' for i in range(len(dh))],'mag':dh.mag})
demo.to_csv(R/'public/hatch_magnetic_demo.csv',index=False)
# Controlled reproducible inputs to simple browser planner, excluding actual chemistry (and all climate fields).
for name,dz,pz,ch in [('Germany',d,p,ids),('HatchPoint',dh,ph,idh)]:
 z=pd.DataFrame({'id':dz.id,'mag':dz.mag,'candidate':[int(x in ch['robust']) for x in dz.id]})
 for a in pz.metal.unique():
  pp=pz[pz.metal==a].set_index('id').reindex(dz.id);z[a+'_lo']=pp.lower.to_numpy();z[a+'_hi']=pp.upper.to_numpy()
 z.to_csv(R/f'private/{name}_forecast_input.csv',index=False)
# Public evidence only aggregate, not selected IDs or per-specimen forecast values.
payload={'germany':g,'hatch_point':h,'source':'R17 frozen archive; German GEMAS and USGS OFR 2009-1219. Retrospective only.'}
(R/'results/examples.json').write_text(json.dumps(payload,indent=2));(R/'public/examples.json').write_text(json.dumps(payload,indent=2))
print(json.dumps(payload,indent=2))
