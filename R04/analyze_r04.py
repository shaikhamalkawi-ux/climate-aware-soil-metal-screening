"""R04: all-optimal and one-point-near-optimal chemical envelopes.
Chemistry is never used for policy selection; extrema are retrospective diagnostics.
Integer proxy cutoffs derived from exact rational candidate objectives.
"""
from pathlib import Path
from fractions import Fraction
import json, hashlib, math, itertools
import numpy as np, pandas as pd
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.stats import rankdata
import openpyxl
P=Path(__file__).resolve().parent
D=P/'data'; O=P/'results'; O.mkdir(exist_ok=True)
FRACS=[.125,.25,.375,.5]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def midrank_int(x):return np.rint(2*rankdata(x,method='average')-1).astype(int)
def parse():
 yfile=D/'yunfu_magnetic.xlsx'; lfile=D/'louisiana.xlsx'
 assert sha(yfile)=='14e848baa0bb1303b99579c7628290ff976a088e3caa0796ee1e9732a7ae8d2c'
 assert sha(lfile)=='6a1f1c337100cb21aebc5e6eda55a6d583d4c00e7c6ba72368e46136a0cfd51a'
 rows=[]
 for sh in openpyxl.load_workbook(yfile,data_only=True):
  assert sh.title in ['North','East','South']
  for i,r in enumerate(sh.values,1):
   if not str(r[0]).startswith('YL'):continue
   rec={'ID':r[0],'sector':sh.title,'source_row':i}
   rec.update(dict(zip(['KLF','ARM','SIRM','HIRM','IRM20'],r[1:6])))
   rec.update(dict(zip(['Cr','Co','Ni','Cu','Zn','Pb','Fe2O3'],r[11:18])))
   rows.append(rec)
 c=pd.DataFrame(rows).sort_values('ID').reset_index(drop=True)
 assert len(c)==53 and c.ID.nunique()==53 and c.groupby('sector').size().to_dict()=={'East':14,'North':14,'South':25}
 c.to_csv(D/'yunfu_samples.csv',index=False)
 rows=[]; group=None
 for i,r in enumerate(openpyxl.load_workbook(lfile,data_only=True)['dataset'].values,1):
  if i>2 and isinstance(r[0],str):group=r[0]
  if not isinstance(r[0],int):continue
  assert group and isinstance(r[3],(int,float)) and r[3]>0
  rec={'ID':str(r[0]),'group':group,'depth':r[1],'horizon':r[2],'source_row':i,'mass_g':r[3],'KLF':r[8],'NRM':r[6],'Ms_per_g':r[10]/r[3],'Mr_per_g':r[11]/r[3]}
  rec.update(dict(zip(['Cr','Mn','Fe','Cu','Zn','As','Pb'],r[23:30])));rows.append(rec)
 l=pd.DataFrame(rows)
 assert len(l)==72 and l.ID.nunique()==72
 l.to_csv(D/'louisiana_horizons.csv',index=False)
 shallow=l.groupby('group',sort=False).head(1).reset_index(drop=True)
 assert shallow.depth.str.startswith('0-').all()
 return c,l,shallow
def obj(W,den,ix):return min(Fraction(int(x),int(y)) for x,y in zip(W[:,ix].sum(1),den))
def constraints(W,den,k,q,strict=False):
 a=np.array([(q.numerator*int(d)//q.denominator+1 if strict else -((-q.numerator*int(d))//q.denominator)) for d in den])
 return LinearConstraint(np.vstack([np.ones(W.shape[1]),W]),np.r_[k,a],np.r_[k,np.full(len(a),np.inf)]),a
def solve_linear(W,den,k,q,c,strict=False):
 con,a=constraints(W,den,k,q,strict)
 r=milp(np.asarray(c,float),integrality=np.ones(W.shape[1]),bounds=Bounds(0,1),constraints=con,options={'mip_rel_gap':0.,'time_limit':45})
 if r.status==2:return None,r
 assert r.success and (r.mip_gap or 0)<1e-9,(r.status,r.message)
 ix=np.flatnonzero(r.x>.5);assert len(ix)==k and np.all(W[:,ix].sum(1)>=a)
 return ix,r
def optimize(W,k):
 n=W.shape[1];den=np.sort(W,axis=1)[:,-k:].sum(1)
 B=W/den[:,None]
 mat=np.vstack([np.r_[np.ones(n),0.],np.c_[B,-np.ones(len(W))]])
 r=milp(np.r_[np.zeros(n),-1.],integrality=np.r_[np.ones(n),0.],bounds=Bounds(0,1),constraints=LinearConstraint(mat,np.r_[k,np.zeros(len(W))],np.r_[k,np.full(len(W),np.inf)]),options={'mip_rel_gap':0.,'time_limit':60})
 assert r.success and (r.mip_gap or 0)<1e-9,r.message
 ix=np.flatnonzero(r.x[:n]>.5);q=obj(W,den,ix)
 # A strict improvement must raise every integer row sum above floor(q*d).
 # If numerics give a better solution, repeat; exact rational objective increases.
 checks=0
 while True:
  j,rr=solve_linear(W,den,k,q,np.zeros(n),True);checks+=1
  if j is None:break
  assert obj(W,den,j)>q
  ix=j;q=obj(W,den,ix)
  assert checks<100
 return ix,q,den,checks
def ties(score,y,k):
 cut=np.sort(score)[-k];h=score>cut;t=np.sort(y[score==cut]);m=k-h.sum()
 d=np.sort(y)[-k:].sum();return (y[h].sum()+t[:m].sum())/d,(y[h].sum()+t[-m:].sum())/d
def brute(W,den,k,q,targets):
 # independent integer feasibility enumeration for tractable frames.
 n=W.shape[1];cnt=math.comb(n,k)
 if cnt>800000:return None
 lower=constraints(W,den,k,q)[1];strict=constraints(W,den,k,q,True)[1]
 near=constraints(W,den,k,max(Fraction(0),q-Fraction(1,100)))[1]
 result={m:{'exact':[1.,0.],'near':[1.,0.]} for m in targets}
 n_opt=n_near=n_strict=seen=0
 it=itertools.combinations(range(n),k)
 while (batch:=list(itertools.islice(it,10000))):
  ix=np.array(batch);s=W[:,ix].sum(2);opt=np.all(s>=lower[:,None],axis=0);nr=np.all(s>=near[:,None],axis=0)
  n_opt+=int(opt.sum());n_near+=int(nr.sum());n_strict+=int(np.all(s>=strict[:,None],axis=0).sum());seen+=len(ix)
  for m,y in targets.items():
   d=np.sort(y)[-k:].sum()
   for name,t in [('exact',opt),('near',nr)]:
    if t.any():
     val=y[ix[t]].sum(1)/d;result[m][name][0]=min(result[m][name][0],float(val.min()));result[m][name][1]=max(result[m][name][1],float(val.max()))
 assert seen==cnt and n_strict==0 and n_opt>0
 return {'sets':cnt,'exact_count':n_opt,'near_count':n_near,'strict_count':n_strict,'bounds':result}
def run():
 c,l,shallow=parse()
 ps=pd.read_csv(D/'portugal_sites.csv'); pscore=pd.read_csv(D/'portugal_scenario_scores.csv')
 frames=[]
 for name in ['Portugal_all','Portugal_matched']:
  q=pscore[pscore.frame==name]
  tab=q.pivot(index=['source','epoch','season'],columns='id',values='proxy')
  st=ps.set_index('ID').loc[tab.columns].rename_axis('ID').reset_index();n=len(st)
  W=np.rint(tab.values*4*n).astype(int)
  assert np.max(abs(W-tab.values*4*n))<1e-9
  frames.append((name,st,W,['CD','CO','CR','CU','FE','MN','NI','PB','ZN'],st.SUSCEPTIBI.values,['|'.join(x) for x in tab.index]))
 for name,s,cols,met in [('Yunfu',c,['KLF','ARM','SIRM','HIRM','IRM20'],['Cr','Co','Ni','Cu','Zn','Pb']),('Louisiana_horizons',l,['KLF','NRM','Ms_per_g','Mr_per_g'],['Cr','Mn','Fe']),('Louisiana_shallow',shallow,['KLF','NRM','Ms_per_g','Mr_per_g'],['Cr','Mn','Fe'])]:
  assert np.isfinite(s[cols].to_numpy(float)).all()
  W=np.stack([midrank_int(s[x]) for x in cols]);frames.append((name,s,W,met,s.KLF.values,cols))
 results=[]; cert=[]; chosen=[]; audits=[]; all_scores=[]
 for name,s,W,met,mag,labels in frames:
  n=len(s);ids=s.ID.astype(str).to_numpy();assert np.min(W)>0
  for z,lab in zip(W,labels):
   all_scores.extend(dict(frame=name,scenario=lab,id=id,integer_rank=int(r)) for id,r in zip(ids,z))
  targets={m:s[m].to_numpy(float) for m in met};assert all((v>0).all() and np.isfinite(v).all() for v in targets.values())
  for f in FRACS:
   k=math.floor(n*f+.5);ix,q,den,checks=optimize(W,k);near=max(Fraction(0),q-Fraction(1,100));Q=float(q)
   magix=np.lexsort((np.arange(n),-np.asarray(mag,float)))[:k]
   avgix=np.lexsort((np.arange(n),-W.mean(0)))[:k]
   sets={'maximin':ix,'magnetic':magix,'mean_rank':avgix}
   # Use R03's originally returned list for direct reconciliation if present.
   if name.startswith('Portugal'):
    prior=pd.read_csv(D/'portugal_selections.csv');p=prior[(prior.frame==name)&(prior.k==k)&(prior.rule=='joint')].iloc[0]
    j=np.array([list(ids).index(z) for z in p.ids.split(',')]);assert obj(W,den,j)==q
    sets['R03_joint']=j
   for policy,j in sets.items():chosen.append(dict(frame=name,n=n,k=k,policy=policy,proxy=float(obj(W,den,j)),ids=','.join(ids[j])))
   b=brute(W,den,k,q,targets); cert.append(dict(frame=name,n=n,k=k,scenarios=len(W),q_numerator=q.numerator,q_denominator=q.denominator,q=Q,strict_improvement='infeasible (HiGHS)',strict_checks=checks,magnetic_proxy=float(obj(W,den,magix)),mean_proxy=float(obj(W,den,avgix)),exhaustive_sets=b['sets'] if b else 0,exact_count=b['exact_count'] if b else None,near_count=b['near_count'] if b else None))
   for m,y in targets.items():
    d=np.sort(y)[-k:].sum();maglo,maghi=ties(mag,y,k);magr=y[magix].sum()/d;v=y[ix].sum()/d
    row=dict(frame=name,n=n,k=k,metal=m,magnetic=magr,magnetic_min=maglo,magnetic_max=maghi,mean_rank=y[avgix].sum()/d,returned=v,uniform=k*y.mean()/d)
    if 'R03_joint' in sets:row['r03_returned']=y[sets['R03_joint']].sum()/d
    for key,threshold in [('exact',q),('near',near)]:
     jj,rr=solve_linear(W,den,k,threshold,y/d);ll,ss=solve_linear(W,den,k,threshold,-y/d)
     assert jj is not None and ll is not None
     lo,hi=y[jj].sum()/d,y[ll].sum()/d
     assert lo<=v+1e-10<=hi+2e-10
     row[key+'_min']=lo;row[key+'_max']=hi
     row[key+'_preference']='all robust better' if lo>maghi+1e-10 else 'all magnetic better' if hi<maglo-1e-10 else 'unresolved'
     row[key+'_min_ids']=','.join(ids[jj]);row[key+'_max_ids']=','.join(ids[ll]);row[key+'_min_proxy']=float(obj(W,den,jj));row[key+'_max_proxy']=float(obj(W,den,ll))
     if b:
      assert np.allclose([lo,hi],b['bounds'][m][key],rtol=0,atol=1e-9),(name,k,m,key,lo,hi,b['bounds'][m][key])
    results.append(row)
   print(name,n,k,round(Q,5),b and (b['sets'],b['exact_count'],b['near_count']),flush=True)
   if b:audits.append(dict(frame=name,k=k,**{key:v for key,v in b.items() if key!='bounds'}))
 pd.DataFrame(results).to_csv(O/'chemical_envelopes.csv',index=False)
 pd.DataFrame(cert).to_csv(O/'proxy_certificates.csv',index=False)
 pd.DataFrame(chosen).to_csv(O/'selections.csv',index=False)
 pd.DataFrame(all_scores).to_csv(O/'integer_scores.csv',index=False)
 (O/'exhaustive.json').write_text(json.dumps(audits,indent=2))
 censored={m:int((~l[m].map(lambda x:isinstance(x,(int,float)))).sum()) for m in ['Cr','Mn','Fe','Cu','Zn','As','Pb']}
 qa={'status':'PASS','frames':len(frames),'budgets':len(cert),'target_budget_cells':len(results),'extrema_MILP':len(results)*4,'exhaustive_lists':sum(x['sets'] for x in audits),'exhaustive_frames_budgets':len(audits),'Yunfu_unique':len(c),'Louisiana_horizons':len(l),'Louisiana_groups':len(shallow),'Louisiana_censored':censored,'source_hashes':{f:sha(D/f) for f in ['yunfu_magnetic.xlsx','louisiana.xlsx']},'strict_improvement_infeasible_checks':sum(x['strict_checks'] for x in cert)}
 (O/'qa.json').write_text(json.dumps(qa,indent=2));print(json.dumps(qa,indent=2))
if __name__=='__main__':run()
