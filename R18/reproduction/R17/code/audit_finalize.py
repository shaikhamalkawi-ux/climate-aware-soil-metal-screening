"""Independent exact recomputation of rank bound certificates, synthetic tests,
and monotone merge of numerical brackets. Does not claim symbolic solver dual verification."""
import sys,math,json,itertools
from fractions import Fraction as Q
from pathlib import Path
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'R17'
sys.path.insert(0,str(ROOT/'R15/code'))
from targeted_refinement import input_frame,AS,KEY
B0=pd.read_csv(ROOT/'R16/results/robust_brackets.csv');W0=pd.read_csv(ROOT/'R16/private/robust_witnesses.csv',dtype={'selected_ids':str})
def toints(vals):
 a=list(map(Q, vals));d=math.lcm(*(v.denominator for v in a));return [int(v*d) for v in a]
def best(v,P,q):return sum(sorted(v[j] for j in P)[:q])
def synthetic():
 rng=np.random.default_rng(1701);sets=0;count_test=0;lag_tests=0;direct_tests=0
 for case in range(90):
  n=int(rng.integers(5,11));k=int(rng.integers(1,n//2+1))
  l=sorted(map(int,rng.integers(1,30,n)),reverse=True);u=sorted(map(int,rng.integers(35,90,n)),reverse=True)
  c=list(map(int,rng.integers(-20,35,n)));t=Q(int(rng.integers(1,9)),10);lam=Q(int(rng.integers(0,17)),5)
  subs=list(itertools.combinations(range(n),k));ub=int(np.median([sum(c[i] for i in S) for S in subs]))
  for tup in subs:
   S=set(tup);v=[l[i] if i in S else u[i] for i in range(n)]
   D=sum(sorted(v,reverse=True)[:k]);N=sum(l[i] for i in S);cost=sum(c[i] for i in S);sets+=1
   for r in range(1,n):
    q=len(S&set(range(r)));bound=best(c,range(r),q)+best(c,range(r,n),k-q)
    assert bound<=cost
    if cost<=ub:assert bound<=ub
    count_test+=1
   h=sorted(set(range(n))-S)[k-1]+1;P=range(h-1);T=range(h,n);q=h-k
   w=[t.denominator*l[i]+(t.numerator*u[i] if i<h else 0) for i in range(n)];rhs=t.numerator*sum(u[:h])
   assert (N>=t*D)==(sum(w[i] for i in S)>=rhs)
   adj=[c[i]-lam*w[i] for i in range(n)]
   lb=best(adj,P,q)+best(adj,T,k-q)+lam*rhs
   if N>=t*D:assert lb<=cost;lag_tests+=1
   # adversarial top-k valid for arbitrary T, select independent random T and actual maximizer
   for A in [tuple(rng.choice(n,k,replace=False)),sorted(range(n),key=lambda i:v[i],reverse=True)[:k]]:
    left=N+t*sum((u[i]-l[i]) for i in A if i in S)
    if N>=t*D:assert left>=t*sum(u[i] for i in A);direct_tests+=1
 return dict(subsets=sets,objective_prefix_checks=count_test,feasible_rank_lagrange_checks=lag_tests,feasible_corner_cut_checks=direct_tests)
def audit_rank():
 files=sorted((R/'audit').glob('rank_*.csv'));q=pd.concat([pd.read_csv(f,dtype=str) for f in files],ignore_index=True)
 checks=0;exclusions=0;exact_idx=set();rows=[]
 for f,g in q.groupby(q['index'].astype(int).map(B0.frame)):
  d,ms,LL,UU=input_frame(f);n=len(d);raw={}
  for a in ms:
   v=toints(list(LL[a])+list(UU[a]));l=v[:n];u=v[n:];p=sorted(range(n),key=lambda i:(-l[i],-u[i],i));raw[a]=(l,u,p)
  for (ix,metal),q2 in g.groupby(['index','metal']):
   i=int(ix);r=B0.loc[i];k=int(r.k);t=Q(AS.loc[i,'threshold']);l,u,p=raw[metal];assert max(l)<min(u) and all(u[x]>=u[y] for x,y in zip(p,p[1:]))
   y=toints(d[r.metal]);dy=sum(sorted(y,reverse=True)[:k]);c=[v if r.direction=='min' else -v for v in y]
   hs=[]
   for h in range(k,min(2*k,n)+1):
    take=h-k;left=k-take
    if left>n-h:continue
    S=set(p[:take]+p[h:h+left]);N=sum(l[j] for j in S);D=sum(sorted([l[j] if j in S else u[j] for j in range(n)],reverse=True)[:k])
    if N>=t*D:hs.append(h)
   assert sorted(q2.h.astype(int).tolist())==hs,(ix,metal)
   lb=[];ub=int(q2.incumbent.iloc[0]);assert all(int(x)==ub for x in q2.incumbent)
   for z in q2.to_dict('records'):
    h=int(z['h']);q_=h-k;P=p[:h-1];T=p[h:];dw=t.denominator*sum(sorted(u,reverse=True)[:k])
    assert int(z['objective_den'])==dy
    cheap=best(c,P,q_)+best(c,T,k-q_)
    a=Q(float(z['multiplier'])).limit_denominator(1000000)*Q(dy,dw)
    w=[t.denominator*l[j] for j in range(n)]
    for j in p[:h]:w[j]+=t.numerator*u[j]
    rhs=t.numerator*sum(u[j] for j in p[:h]);cv=[c[j]-a*w[j] for j in range(n)]
    v=max(Q(cheap),best(cv,P,q_)+best(cv,T,k-q_)+a*rhs)
    assert v==Q(int(z['bound_num']),int(z['bound_den'])),(i,metal,h,v,z)
    ex=math.ceil(v)>ub;assert ex==(z['excluded']=='True')
    checks+=1;exclusions+=ex;lb.append(math.ceil(v))
   if min(lb)>=ub:exact_idx.add(i)
   rows.append(dict(index=i,metal=metal,rank_cases=len(lb),exclusions=sum(x>ub for x in lb),dual_min_integer=min(lb),cutoff_integer=ub,exact_proof=min(lb)>=ub))
 pd.DataFrame(rows).to_csv(R/'audit/independent_rank_audit.csv',index=False)
 return dict(rank_bounds_verified=checks,rank_exclusions_verified=int(exclusions),independent_exact_indices=sorted(exact_idx))
def finalize():
 a=pd.concat([pd.read_csv(p) for p in sorted((R/'results/jobs').glob('*.csv'))],ignore_index=True)
 w=pd.concat([pd.read_csv(p,dtype={'selected_ids':str}) for p in sorted((R/'private/jobs').glob('*.csv'))],ignore_index=True)
 assert a['index'].is_unique and w['index'].is_unique and set(a['index'])==set(w['index'])==set(B0[B0.gap>1e-5].index)
 a=a.set_index('index');w=w.set_index('index')
 qa=audit_rank();qa.update(synthetic())
 from audit_breakpoints import recompute as audit_breakpoints,synthetic as synthetic_breakpoints
 second=pd.concat([pd.read_csv(p) for p in sorted((R/'results/second').glob('*.csv'))],ignore_index=True).set_index('index')
 w2=pd.concat([pd.read_csv(p,dtype={'selected_ids':str}) for p in sorted((R/'private/second').glob('*.csv'))],ignore_index=True).set_index('index')
 assert second.index.is_unique and second.index.equals(w2.index) and set(second.index)==set(a[a.gap>1e-5].index)
 qa.update(audit_breakpoints());qa.update(synthetic_breakpoints())
 assert set(second[second.exact].index)==set(qa['breakpoint_exact_indices'])
 assert set(a[a.exact].index)==set(qa['independent_exact_indices'])
 B=B0.copy();W=W0.copy()
 for new,old in [('R16_gap','gap'),('R16_bound','outer_bound'),('R16_witness','witness')]:B[new]=B[old]
 B['R17_method']='retained_R16'
 checks=[];bad=[];nn=0;maxerr=0
 for f,g in B.groupby('frame'):
  d,ms,LL,UU=input_frame(f);n=len(d);raw=[]
  for metal in ms:
   z=toints(list(LL[metal])+list(UU[metal]));raw.append((z[:n],z[n:],toints(d[metal])))
  for i,r in g.iterrows():
   k=int(r.k);t=Q(AS.loc[i,'threshold']);sg=1 if r.direction=='min' else -1;col=ms.index(r.metal);ys=raw[col][2];den=sum(sorted(ys,reverse=True)[:k])
   candidates=[(W0.loc[i,'selected_ids'],'retained_R16')]
   if i in a.index:
    assert all(a.loc[i,z]==r[z] for z in KEY)
    candidates.append((w.loc[i,'selected_ids'],a.loc[i,'method']))
   if i in second.index:
    assert all(second.loc[i,z]==r[z] for z in KEY)
    candidates.append((w2.loc[i,'selected_ids'],second.loc[i,'method']))
   winner=None
   for ids,method in candidates:
    jj=d.index.get_indexer(ids.split(';'));assert len(jj)==len(set(jj))==k and min(jj)>=0
    S=set(jj);vals=[Q(sum(l[j] for j in S),sum(sorted([l[j] if j in S else u[j] for j in range(n)],reverse=True)[:k])) for l,u,_ in raw]
    score=min(vals);obj=Q(sum(ys[j] for j in S),den);nn+=1
    if method=='retained_R16':
     maxerr=max(maxerr,abs(float(obj)-r.witness));assert abs(float(obj)-r.witness)<1e-8
    if score<t:bad.append(dict(index=i,method=method,deficiency=float(t-score)));continue
    if winner is None or sg*obj<sg*winner[0]:winner=(obj,score,ids,method)
   assert winner is not None
   obj,score,ids,method=winner;ob=float(obj);bd=sg*r.outer_bound
   if i in a.index:
    bd=max(bd,sg*a.loc[i,'outer_bound'])
    # An exact rank proof relies on the cutoff being attained by a checked feasible witness.
    if a.loc[i,'exact']:assert sg*ob<=sg*a.loc[i,'witness']+1e-12
    B.loc[i,'R17_method']=a.loc[i,'method']
   if i in second.index:
    bd=max(bd,sg*second.loc[i,'outer_bound'])
    if second.loc[i,'exact']:assert sg*ob<=sg*second.loc[i,'witness']+1e-12
    B.loc[i,'R17_method']=second.loc[i,'method']
   if bd>sg*ob+1e-7:raise AssertionError((i,bd,ob))
   bd=min(bd,sg*ob);gap=sg*ob-bd
   assert gap<=r.gap+1e-7
   B.loc[i,['outer_bound','witness','gap','conditional_score']]=[sg*bd,ob,gap,float(score)];W.loc[i,'selected_ids']=ids
   checks.append(dict(index=i,objective_fraction=str(obj),threshold_margin=float(score-t),source=method))
 B.to_csv(R/'results/robust_brackets.csv',index=False);W.to_csv(R/'private/robust_witnesses.csv',index=False)
 assert not bad, 'A candidate violated exact feasibility; the cutoff-dependent bounds must be revisited.'
 pd.DataFrame(checks).to_csv(R/'audit/exact_final_witnesses.csv',index=False);pd.DataFrame(bad,columns=['index','method','deficiency']).to_csv(R/'audit/rejected_witnesses.csv',index=False)
 top=B.loc[B0.nlargest(10,'gap').index];top.to_csv(R/'results/top10_R16_before_after.csv',index=False);B[B.gap>1e-5].sort_values('gap',ascending=False).to_csv(R/'results/remaining_open.csv',index=False)
 old=B.R16_gap;gap=B.gap;last=B.loc[gap.idxmax()]
 summary=dict(total=len(B),attempted=len(a),closed_before=int((old<=1e-5).sum()),closed_now=int((gap<=1e-5).sum()),open_now=int((gap>1e-5).sum()),mean_before_pp=float(100*old.mean()),mean_now_pp=float(100*gap.mean()),median_now_pp=float(100*gap.median()),max_before_pp=float(100*old.max()),max_now_pp=float(100*gap.max()),new_exact=int(a.exact.sum()+second.exact.sum()),new_numeric=int((gap<=1e-5).sum()-(old<=1e-5).sum()-a.exact.sum()-second.exact.sum()),second_attempted=len(second),second_closed=int((second.gap<=1e-5).sum()),improved=int((gap<old-1e-7).sum()),objectives_prefix_cuts=int(a.objective_prefix_cuts.sum()+second.objective_prefix_cuts.sum()),rank_cases_tested=int(a.rank_cases_tested.sum()),rank_cases_excluded=int(a.rank_cases_excluded.sum()),full_witness_checks=len(checks),exact_candidate_checks=nn,exact_invalid_candidates=len(bad),min_exact_threshold_margin=float(pd.DataFrame(checks).threshold_margin.min()),top10_closed=int((top.gap<=1e-5).sum()),top10_mean_before_pp=float(100*top.R16_gap.mean()),top10_mean_now_pp=float(100*top.gap.mean()),largest_remaining={z:float(last[z]) if z in ['budget','slack_relative','gap'] else last[z] for z in KEY+['gap']},**qa)
 (R/'results/summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':finalize()
