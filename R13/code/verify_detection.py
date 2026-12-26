"""Independent integer-feasibility verification (same HiGHS engine, distinct formulation).
Checks every saved witness and asks whether the next strictly better rational recall
or one fewer assay is feasible. Exact labels use sorted descending Python values.
Run with controlled archive layout; no raw/ID outputs are published."""
from pathlib import Path
from fractions import Fraction
import math,json
import numpy as np,pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csr_matrix
from detection_audit import load_frozen,W,PR,O
w=pd.read_csv(PR/'detection_witnesses.csv',dtype={'selected_ids':str})
rows=[]; t0=0
def feasibility(B,req,k):
 n,m=B.shape
 a=np.vstack([np.ones(n),B.T])
 r=milp(np.zeros(n),integrality=np.ones(n),bounds=Bounds(np.zeros(n),np.ones(n)),constraints=LinearConstraint(csr_matrix(a),np.r_[k,req],np.r_[k,np.full(m,np.inf)]),options={'time_limit':10.})
 return int(r.status)
for f,stage,d,m,y,order,groups,lists,ids in load_frozen():
 for q in w[w.frame==f].itertuples():
  n=len(d);r=math.ceil(n*q.high_fraction-1e-10)
  cut=np.array([sorted(y[:,a],reverse=True)[r-1] for a in range(y.shape[1])]);B=(y>=cut).astype(int);h=B.sum(0)
  selected=q.selected_ids.split(';');j=d.index.get_indexer(selected)
  assert len(j)>0 and len(set(j))==len(j) and (j>=0).all()
  count=B[j].sum(0);k=len(j)
  if q.objective=='max_min_detection':
   expected=len(lists[q.budget]['magnetic']);assert k==expected
   exact=min(Fraction(int(c),int(z)) for c,z in zip(count,h))
   assert abs(float(exact)-q.lower)<1e-10
   grid=sorted({Fraction(int(c),int(z)) for z in h for c in range(int(z)+1)})
   larger=[u for u in grid if u>exact]
   if not larger:status=2;reason='unit_ceiling'
   else:
    nextv=larger[0];req=np.array([(nextv.numerator*int(a)+nextv.denominator-1)//nextv.denominator for a in h])
    status=feasibility(B,req,k);reason='next_grid_infeasible' if status==2 else 'not_verified'
  else:
   req=np.array([(4*int(a)+4)//5 for a in h]);assert (count>=req).all() and k==int(q.upper)
   if k-1<int(req.max()):status=2;reason='count_ceiling'
   else:status=feasibility(B,req,k-1);reason='one_fewer_infeasible' if status==2 else 'not_verified'
  rows.append(dict(frame=f,high_fraction=q.high_fraction,objective=q.objective,budget=q.budget,status=status,check=reason))
v=pd.DataFrame(rows);v.to_csv(O/'independent_detection_verification.csv',index=False)
assert len(v)==304
qa={'checks':len(v),'verified':int((v.status==2).sum()),'not_verified':int((v.status!=2).sum()),'solver':'HiGHS; independent integer-feasibility models, not exact arithmetic'}
(O/'independent_detection_qa.json').write_text(json.dumps(qa,indent=2));print(json.dumps(qa))
assert qa['not_verified']==0
