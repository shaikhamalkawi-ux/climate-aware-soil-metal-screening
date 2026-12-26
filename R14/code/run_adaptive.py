"""Controlled replay: never passes hidden values to the selection routine."""
from pathlib import Path
import sys,time,json,hashlib
import numpy as np,pandas as pd
from assay_audit import *
W=Path(__file__).resolve().parents[2];sys.path.insert(0,str(W/'R13/code'))
from detection_audit import load_frozen, labels, metric
O=W/'R14/results';P=W/'R14/private'
policies=['magnetic','random','pilot_magnetic','pilot_adaptive','audit_magnetic','audit_adaptive']
def seed_for(f,rep,step):return int.from_bytes(hashlib.sha256(f'R14|{f}|{rep}|{step}'.encode()).digest()[:8],'little')
class Ledger:
    def __init__(self,y):
        self.__hidden=y;self.observed=np.full_like(y,np.nan);self.order=[];self.audit_n=0;self.trace=[]
    def reveal(self,idx,kind):
        idx=np.array(idx,int);assert len(set(idx))==len(idx) and np.isnan(self.observed[idx]).all()
        self.observed[idx]=self.__hidden[idx];self.order.extend(idx.tolist());self.audit_n+=len(idx)*(kind=='audit')
        self.trace.extend((int(i),kind) for i in idx)
        return self.observed[idx].copy()
def run(f,d,y,mag,policy,rep,labels_by_q):
    n,m=y.shape;order=rank_order(mag);led=Ledger(y);prev=0;rows=[];trace=[];coverage=[];cert=None
    if policy.startswith(('pilot','audit')):led.reveal(pilot(order),'pilot')
    if policy=='random':random_order=np.random.default_rng(seed_for(f,rep,-1)).permutation(n)
    first_true={q:None for q in Q};first_cert={q:None for q in Q};checks=0
    for step,stage in enumerate(STAGES):
        k=k_for(n,stage)
        if k!=prev:
            a=0;prior=None;rec=[]
            if policy in ('magnetic','random'):
                led.reveal((order if policy=='magnetic' else random_order)[prev:k],'rank' if policy=='magnetic' else 'random')
            else:
                a_policy=policy.startswith('audit');adapt=policy.endswith('adaptive')
                b,a=next_batch(mag,led.observed,k,adapt,a_policy)
                # Independent invariance check: planning receives a copy with the same masked values.
                assert np.array_equal(b,next_batch(mag,led.observed.copy(),k,adapt,a_policy)[0]);checks+=1
                led.reveal(b,'exploit')
                if a:
                    prior=led.observed.copy();r=np.flatnonzero(np.isnan(prior).all(1))
                    audit=np.random.default_rng(seed_for(f,rep,step)).choice(r,a,replace=False)
                    vals=led.reveal(audit,'audit')
                    cert,rec=certificate(n,prior,vals)
                    for jj,z,t,A,x,L,U,N,aa,tail in rec:
                        # post-selection private evaluation only; no feedback to policy
                        true=int((y[r,z]>=t).sum());coverage.append((f,rep,policy,stage,jj,z,L,U,true,int(L<=true<=U)))
                elif a_policy:
                    cert=np.array([[max(0.,1-(n-k)/h_for(n,q))]*m for q in Q])
            assert len(led.order)==k and np.isfinite(led.observed).all(1).sum()==k
            for i,kind in led.trace[len(trace):]:trace.append((i,kind,stage))
        j=np.array(led.order,int)
        for qi,q in enumerate(Q):
            B=labels_by_q[q];me=metric(y,B,j);r=me['min_recall'];lower=float(cert[qi].min()) if cert is not None else np.nan
            true_vec=B[j].sum(0)/B.sum(0)
            viol=int(np.any(cert[qi]>true_vec+1e-12)) if cert is not None else -1
            if r>=.8-1e-12 and first_true[q] is None:first_true[q]=stage
            if np.isfinite(lower) and lower>=.8-1e-12 and first_cert[q] is None:first_cert[q]=stage
            rows.append(dict(frame=f,rep=rep,policy=policy,n=n,targets=m,stage=stage,k=k,audit_n=led.audit_n,q=q,lower=lower,coverage_violation=viol,**me))
        prev=k
    return rows,[(f,rep,policy,i+1,str(d.index[j]),kind,stage) for i,(j,kind,stage) in enumerate(trace)],coverage,checks
def main():
    t=time.time();rows=[];tr=[];cov=[];count=0;nf=0;nrows=0;nmet=0
    for f,stage,d,m,y,order,groups,lists,ids in load_frozen():
        nf+=1;nrows+=len(d);nmet+=len(m);mag=d.mag.to_numpy(float);Bs={q:labels(y,q)[0] for q in Q}
        for pol in policies:
            for rep in (range(10) if pol in ['random','audit_magnetic','audit_adaptive'] else range(1)):
                rr,tt,cc,ch=run(f,d,y,mag,pol,rep,Bs);rows.extend(rr);tr.extend(tt);cov.extend(cc);count+=ch
        print(f,nf,len(rows),'elapsed',round(time.time()-t,1),flush=True)
    df=pd.DataFrame(rows);df.to_csv(P/'adaptive_outcomes.csv',index=False)
    pd.DataFrame(tr,columns=['frame','rep','policy','sequence','id','phase','stage']).to_csv(P/'adaptive_traces.csv',index=False)
    C=pd.DataFrame(cov,columns=['frame','rep','policy','stage','cutoff','target','lower_count','upper_count','true_count','covered']);C.to_csv(P/'audit_count_checks.csv',index=False)
    metrics=['min_recall','mean_recall','mean_f1','mean_precision','all_detected','min_concentration','lower','audit_n','k','coverage_violation']
    # Aggregate replicate means WITHIN frame, then equal frame means.
    ff=df.groupby(['frame','policy','q','stage'],as_index=False)[metrics].mean();ff.to_csv(P/'adaptive_frame_means.csv',index=False)
    pooled=ff.groupby(['policy','q','stage'],as_index=False)[metrics].mean();pooled['frames']=nf;pooled.to_csv(O/'adaptive_summary.csv',index=False)
    st=[]
    for (f,p,q,r),g in df.groupby(['frame','policy','q','rep']):
        g=g.sort_values('stage');a=g[g.min_recall>=.8-1e-12].iloc[0]
        b=g[g.lower>=.8-1e-12]
        st.append(dict(frame=f,policy=p,q=q,rep=r,true_fraction=a.k/a.n,true_stage=a.stage,cert_fraction=(b.iloc[0].k/b.iloc[0].n if len(b) else np.nan),cert_stage=(b.iloc[0].stage if len(b) else np.nan),cert_true_recall=(b.iloc[0].min_recall if len(b) else np.nan),cert_stop_violation=(int(b.iloc[0].min_recall<.8-1e-12) if len(b) else np.nan),cert_before_full=(float(b.iloc[0].k<b.iloc[0].n) if len(b) else np.nan)))
    st=pd.DataFrame(st);st.to_csv(P/'stopping.csv',index=False)
    cols=['true_fraction','true_stage','cert_fraction','cert_stage','cert_true_recall','cert_stop_violation','cert_before_full']
    sf=st.groupby(['frame','policy','q'],as_index=False)[cols].mean();sf.groupby(['policy','q'],as_index=False)[cols].mean().to_csv(O/'stopping_summary.csv',index=False)
    # Pairwise contrasts use frame averages, not repetitions as independent campaigns.
    a=ff.pivot(index=['frame','q','stage'],columns='policy',values='min_recall')
    pp=[]
    for p,b in [('pilot_adaptive','pilot_magnetic'),('audit_adaptive','audit_magnetic'),('pilot_adaptive','magnetic'),('audit_adaptive','magnetic')]:
        for (q,s),g in (a[p]-a[b]).groupby(level=['q','stage']):
            pp.append(dict(q=q,stage=s,policy=p,baseline=b,mean_delta=g.mean(),wins=int((g>1e-12).sum()),ties=int((abs(g)<=1e-12).sum()),losses=int((g< -1e-12).sum())))
    pd.DataFrame(pp).to_csv(O/'paired_summary.csv',index=False)
    audit=df[df.policy.str.startswith('audit')]; paths=audit.groupby(['frame','rep','policy']).coverage_violation.max()
    qc={'frames':nf,'evaluated_specimens':nrows,'frame_target_panels':nmet,'policy_trajectories':int(df.groupby(['frame','rep','policy']).ngroups),'outcome_rows':len(df),'mask_planning_checks':count,'audit_count_intervals':len(C),'count_interval_violations':int((C.covered==0).sum()),'audit_trajectories':int(len(paths)),'any_recall_bound_violation_paths':int((paths>0).sum()),'recall_bound_checks':len(audit),'recall_bound_violations':int((audit.coverage_violation>0).sum()),'certificate_stop_violations':int(st.cert_stop_violation.sum()),'elapsed_seconds':time.time()-t}
    (O/'qa.json').write_text(json.dumps(qc,indent=2));print(json.dumps(qc,indent=2))
if __name__=='__main__':main()
