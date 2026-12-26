"""Fixed-list evaluation of pilot-only local scale. No new list fitting/optimization.
Source-excluded empirical max scores; no claim exchangeability or deployment coverage."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import json,sys,math
import numpy as np,pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import Ridge
W=Path(__file__).resolve().parents[2];P=W/'R09/results';O=W/'R10/results'
sys.path.insert(0,str(W/'R09/code'))
from theory_pilot import get,cheap,R
refs={'R06':W/'R06/results','R07':W/'R07/results/new_transfer','R08':W/'R08/results/new_transfer','R09':P/'new_transfer'}
fore={f:pd.read_csv(p/'forecast_private.csv',dtype={'id':str}) for f,p in refs.items()}
archive=pd.read_csv(P/'pilot_lists_private.csv',dtype={'pilot_ids':str,'candidate_ids':str,'baseline_ids':str})
old=pd.read_csv(P/'pilot_calibration.csv');cases=[];sc=[];checks=0
def predscale(prior,mag,pil,yp):
    n=len(mag);rank=(rankdata(mag)-.5)/n;X=np.c_[2*rank-1,(2*rank-1)**2];d=np.log(yp)-np.log(prior[pil])
    model=Ridge(alpha=1).fit(X[pil],d);pred=np.exp(np.log(prior)+model.predict(X));pred[pil]=yp
    loo=[]
    for i in range(len(pil)):
        ix=np.arange(len(pil))!=i
        mod=Ridge(alpha=1).fit(X[pil][ix],d[ix])
        loo.append(np.abs(d[i]-mod.predict(X[pil][i:i+1])[0]))
    target=np.maximum(.25,np.median(loo,axis=0))
    distance=np.min(abs(rank[:,None]-rank[pil][None,:]),axis=1)
    scale=(1+2*distance[:,None])*target[None,:]
    return pred,scale
for ii,r in archive.iterrows():
    f=r.frame;g=fore[r.stage];d,m,prior,L,U,Y,mag=get(f,g[g.frame==f])
    pil,a,b=[d.index.get_indexer(r[x].split(';')) for x in ['pilot_ids','candidate_ids','baseline_ids']]
    assert min(pil)>=0 and min(a)>=0 and min(b)>=0 and len(a)==len(b)==r.k
    other=np.setdiff1d(np.arange(len(d)),pil);pred,scale=predscale(prior,mag,pil,Y[pil])
    altered=Y.copy();altered[other]*=37;pp,ss=predscale(prior,mag,pil,altered[pil])
    assert np.array_equal(pp,pred) and np.array_equal(ss,scale);checks+=1
    er=np.abs(np.log(Y[other])-np.log(pred[other]));raw=float(er.max());assert abs(raw-r.score)<1e-10
    score=float((er/scale[other]).max())
    key=dict(frame=f,budget=float(r.budget),share=float(r.share),calibration_source=bool(r.calibration_source),n=int(r.n),k=int(r.k),h=int(r.h))
    sc.append(dict(**key,raw_score=raw,scaled_score=score,median_pilot_scale=float(np.median(scale[other]))))
    cases.append((key,Y,pred,scale,pil,other,a,b,score))
scores=pd.DataFrame(sc);scores.to_csv(O/'calibration_scaled_scores.csv',index=False)
rows=[];fallbacks=[]
for key,Y,p,scale,pil,other,a,b,score in cases:
    f=key['frame'];actual=float(R(Y,a).min()-R(Y,b).min());same=set(a)==set(b)
    for alpha in [.2,.1]:
        z=scores[(scores.calibration_source)&(scores.frame!=f)&np.isclose(scores.budget,key['budget'])&np.isclose(scores.share,key['share'])]
        M=len(z);j=math.ceil((M+1)*(1-alpha)-1e-12)
        prev=old[(old.frame==f)&np.isclose(old.budget,key['budget'])&np.isclose(old.share,key['share'])&np.isclose(old.alpha,alpha)]
        assert len(prev)==1;prev=prev.iloc[0]
        assert abs(prev.actual-actual)<1e-9 and int(prev.M)==M
        for method in ['global','pilot_scaled']:
            q=float(np.sort(z.raw_score if method=='global' else z.scaled_score)[j-1]) if j<=M else np.inf
            if method=='global':
                assert (np.isinf(q) and pd.isna(prev.q)) or abs(q-prev.q)<1e-8
            if not np.isfinite(q):
                rows.append(dict(**key,method=method,alpha=alpha,M=M,q=np.nan,finite=False,mean_log_width=np.nan,max_log_width=np.nan,covered=None,cell_coverage=None,gate=False,paired_lower=np.nan,direct_lower=np.nan,actual=actual,harmful_switch=False));continue
            if method=='global':
                # Reuse archived calculations, no rerun.
                rows.append(dict(**key,method=method,alpha=alpha,M=M,q=q,finite=True,mean_log_width=q,max_log_width=q,covered=bool(prev.covered),cell_coverage=float(prev.cell_coverage),gate=bool(prev.direct_gate),paired_lower=float(prev.paired_lower),direct_lower=float(prev.direct_lower),actual=actual,harmful_switch=bool(prev.direct_gate and actual<-1e-8)))
                continue
            width=q*scale;L=p*np.exp(-width);U=p*np.exp(width);L[pil]=U[pil]=Y[pil]
            er=np.abs(np.log(Y[other])-np.log(p[other]));cov=(er<=width[other]+1e-12)
            try:
                pl,dl,w,og=(0.,0.,0.,False) if same else cheap(L,U,a,b,True)
            except AssertionError as err:
                # Ill-conditioned very wide box: use a conservative algebraic paired lower, not an unverified LP value.
                pl,dl,w,og=cheap(L,U,a,b,False)
                fallbacks.append(dict(**key,alpha=alpha,reason=str(err)))
            gate=dl>1e-8
            if cov.all():assert dl<=actual+1e-6 and not(gate and actual<-1e-8)
            rows.append(dict(**key,method=method,alpha=alpha,M=M,q=q,finite=True,mean_log_width=float(width[other].mean()),max_log_width=float(width[other].max()),covered=bool(cov.all()),cell_coverage=float(cov.mean()),gate=gate,paired_lower=pl,direct_lower=dl,actual=actual,harmful_switch=bool(gate and actual<-1e-8)))
a=pd.DataFrame(rows);a.to_csv(O/'calibration_compare.csv',index=False)
agg=[]
for split,dat in [('all',a),('external_only',a[~a.calibration_source])]:
 for (method,alpha),g in dat.groupby(['method','alpha']):
  g0=g[g.finite]
  agg.append(dict(split=split,method=method,alpha=alpha,rows=len(g),finite=len(g0),covered=int(g0.covered.sum()),coverage=float(g0.covered.mean()) if len(g0) else None,mean_log_width=float(g0.mean_log_width.mean()) if len(g0) else None,mean_max_width=float(g0.max_log_width.mean()) if len(g0) else None,gate=int(g.gate.sum()),harmful=int(g.harmful_switch.sum())))
ag=pd.DataFrame(agg);ag.to_csv(O/'calibration_summary.csv',index=False)
(O/'calibration_qa.json').write_text(json.dumps(dict(conditions=len(cases),leakage_checks=checks,comparisons=len(a),calibration_source_count=int(scores[scores.calibration_source].frame.nunique()),archived_global_verified=True,conservative_fallbacks=len(fallbacks),notes='fixed pilot/list, leave evaluated source out; scale determined by pilot-only LOO residual and distance to pilot ranks; no exchangeability or probabilistic guarantees'),indent=2))
pd.DataFrame(fallbacks).to_csv(O/'calibration_lp_fallbacks.csv',index=False)
print(ag.to_string(index=False))
