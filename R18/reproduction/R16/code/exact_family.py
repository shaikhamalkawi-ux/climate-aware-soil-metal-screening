"""R16 exhaustive rational single-target uniqueness scan of all open R15 families."""
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'R15/code'))
from targeted_refinement import *
BASE=pd.read_csv(ROOT/'R15/results/robust_brackets.csv')
BASES=pd.read_csv(ROOT/'R15/results/robust_brackets.csv',dtype=str)
WBASE=pd.read_csv(ROOT/'R15/private/robust_witnesses.csv',dtype={'selected_ids':str})
R16=ROOT/'R16';assert BASE[KEY].equals(WBASE[KEY])
def run():
 result=[];wits=[];certs=[];scan=[]
 for (f,b,s),g in BASE[BASE.gap>1e-5].groupby(KEY[:3]):
  k=int(g.k.iloc[0]);t=Q(AS.loc[g.index[0],'threshold']);assert all(Q(AS.loc[i,'threshold'])==t for i in g.index)
  z=exact_group(f,k,t);scan.append(dict(frame=f,budget=b,slack=s,n_open=len(g),unique=bool(z is not None)))
  if z is None:continue
  j,cert,vs=z;certs.append(cert|dict(budget=b,slack=s,open_count=len(g)))
  d,ms,L,U=input_frame(f)
  for i,r in g.iterrows():
   y=list(map(Q,d[r.metal]));obj=sum(y[i] for i in j)/sum(sorted(y,reverse=True)[:k]);v=float(obj);sig=1 if r.direction=='min' else -1
   assert sig*v>=sig*r.outer_bound-1e-7 and sig*v<=sig*r.witness+1e-7
   result.append(dict(index=int(i),**{c:r[c] for c in KEY},k=k,threshold=float(t),old_bound=r.outer_bound,old_witness=r.witness,old_gap=r.gap,outer_bound=v,witness=v,gap=0.,conditional_score=float(min(vs.values())),method='exact_rational_unique_family',exact_objective=str(obj)))
   wits.append(dict(index=int(i),selected_ids=';'.join(d.index[j])))
  print('PROVED',f,b,s,cert['locking_metal'],cert['exclusion_margin'],len(g),flush=True)
 pd.DataFrame(result).to_csv(R16/'results/exact_new.csv',index=False);pd.DataFrame(wits).to_csv(R16/'private/exact_ids.csv',index=False);pd.DataFrame(scan).to_csv(R16/'results/exact_scan.csv',index=False)
 (R16/'results/exact_certificates.json').write_text(json.dumps(certs,indent=2))
 print('new closures',len(result),'families',len(certs),flush=True)
if __name__=='__main__':run()
