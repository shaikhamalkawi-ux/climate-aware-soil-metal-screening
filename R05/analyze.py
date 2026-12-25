from pathlib import Path
import json,itertools,math,hashlib,time,os
from fractions import Fraction
import numpy as np,pandas as pd
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.stats import rankdata
from scipy.spatial.distance import cdist
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
P=Path(__file__).resolve().parent;D=P/'data';O=Path(os.environ.get('RESULTS_DIR',str(P/'results')));O.mkdir(parents=True,exist_ok=True)
METALS=['CD','CO','CR','CU','FE','MN','NI','PB','ZN']
TESTS=['FRA','SPA','GER','ITA'];FRACS=[.1,.25,.4];SLACK=[0,.01,.05]
SEED=20261225;ALPHAS=[.1,1,10,100,1000]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def top(a,k,ids):return np.lexsort((ids,-a))[:k]
def den(W,k):return np.sort(W,axis=0)[-k:].sum(0)
def score(W,d,j):return min(Fraction(int(a),int(b)) for a,b in zip(W[j].sum(0),d))
def constraint(W,k,d,t,strict=False):
    num,dem=t.numerator,t.denominator
    rhs=np.array([num*int(x)//dem+1 if strict else -((-num*int(x))//dem) for x in d],dtype=np.int64)
    return LinearConstraint(np.vstack([np.ones(len(W)),W.T]),np.r_[k,rhs],np.r_[k,np.full(W.shape[1],np.inf)]),rhs
def solve(W,k,d,t,c,strict=False,limit=15):
    con,rhs=constraint(W,k,d,t,strict)
    r=milp(np.asarray(c,float),integrality=np.ones(len(W)),bounds=Bounds(0,1),constraints=con,options={'mip_rel_gap':0,'time_limit':limit})
    if r.x is None:return None,r
    j=np.flatnonzero(r.x>.5)
    if len(j)!=k or not (W[j].sum(0)>=rhs).all():return None,r
    return j,r
def optimum(W,k,limit=30):
    n,m=W.shape;d=den(W,k);assert (d>0).all()
    A=np.vstack([np.r_[np.ones(n),0.],np.c_[W.T/d[:,None],-np.ones(m)]])
    r=milp(np.r_[np.zeros(n),-1.],integrality=np.r_[np.ones(n),0.],bounds=Bounds(0,1),constraints=LinearConstraint(A,np.r_[k,np.zeros(m)],np.r_[k,np.full(m,np.inf)]),options={'mip_rel_gap':0,'time_limit':limit})
    if r.x is None:raise RuntimeError(r.message)
    j=np.flatnonzero(r.x[:n]>.5);assert len(j)==k
    q=score(W,d,j);st='undetermined';tries=0
    for tries in range(1,5):
        l,s=solve(W,k,d,q,np.zeros(n),True,limit=limit)
        if s.status==2:st='infeasible';break
        if l is None:break
        assert score(W,d,l)>q;j=l;q=score(W,d,j)
    return j,q,d,st,int(r.status),float(getattr(r,'mip_gap',np.nan)),tries
def fit_predict(train,test,features,folds,cv_rows,label):
    X=train[features].to_numpy(float);T=test[features].to_numpy(float);Y=np.log(train[METALS].to_numpy(float))
    best=None;alpha_losses=[]
    for alpha in ALPHAS:
        errors=[]
        for fit,val in folds:
            sc=StandardScaler().fit(X[fit]);lr=Ridge(alpha=alpha).fit(sc.transform(X[fit]),Y[fit])
            err=lr.predict(sc.transform(X[val]))-Y[val];errors.extend(np.mean(err**2,axis=1))
        loss=float(np.mean(errors));alpha_losses.append((alpha,loss))
        cv_rows.append({'country':test.COUNTRY.iloc[0],'model':label,'alpha':alpha,'blocked_log_mse':loss})
        if best is None or loss<best[0]:best=(loss,alpha)
    sc=StandardScaler().fit(X);lr=Ridge(alpha=best[1]).fit(sc.transform(X),Y)
    # Duan correction from train residuals; cancels from each target normalized oracle.
    smear=np.exp(Y-lr.predict(sc.transform(X))).mean(0)
    pred=np.exp(lr.predict(sc.transform(T)))*smear
    assert np.isfinite(pred).all() and (pred>0).all()
    W=np.maximum(1,np.rint(pred/pred.max(0)*10000)).astype(np.int64)
    return pred,W,best[1]
def getfolds(train):
    X=train[['XLAEA','YLAEA']].to_numpy();folds=[]
    for u,v in GroupKFold(n_splits=5).split(train,groups=train.block):
        # buffer against nearby validation site, across block borders
        mind=cdist(X[u],X[v]).min(1);fit=u[mind>=100000]
        assert len(fit)>30 and set(train.block.iloc[fit]).isdisjoint(train.block.iloc[v])
        folds.append((fit,v))
    return folds
def idsstr(ids,j):return ','.join(map(str,ids[j]))
def bootstrap(Y,j,mag,blocks,oracle,seed):
    B=np.unique(blocks);M=np.stack([blocks==x for x in B]).astype(float);rng=np.random.default_rng(seed)
    # Conditional fixed list influence: preserve original full-country denominator.
    counts=rng.multinomial(len(B),np.full(len(B),1/len(B)),size=2000)
    a=np.zeros(len(Y));a[j]=1;b=np.zeros(len(Y));b[mag]=1
    va=counts@(M@(Y*a[:,None]))/oracle;vb=counts@(M@(Y*b[:,None]))/oracle
    delta=va.min(1)-vb.min(1)
    return np.quantile(delta,[.025,.975]),len(B)
def brute_small(W,Y,ids,k):
    j,q,d,st,_,_,_=optimum(W,k);assert st=='infeasible'
    J=np.array(list(itertools.combinations(range(len(W)),k)))
    S=W[J].sum(1);Q=np.min(S/d,axis=1);assert abs(Q.max()-float(q))<1e-12
    ys=Y[J].sum(1)/den(Y,k);rows=[]
    for slack in SLACK:
        t=max(Fraction(0),q-Fraction(str(slack)));_,rhs=constraint(W,k,d,t)
        keep=(S>=rhs).all(1); assert keep.any()
        for m in range(len(METALS)):
            lo,r=solve(W,k,d,t,Y[:,m]/den(Y,k)[m]);hi,s=solve(W,k,d,t,-Y[:,m]/den(Y,k)[m])
            assert r.status==s.status==0 and np.allclose([ys[keep,m].min(),ys[keep,m].max()],[Y[lo,m].sum()/den(Y,k)[m],Y[hi,m].sum()/den(Y,k)[m]],atol=1e-9,rtol=0)
        rows.append({'k':k,'n':len(W),'enumerated':len(J),'slack':slack,'family_count':int(keep.sum()),'q':float(q),'bounds_verified':len(METALS)*2})
    return rows
def main():
    S=pd.read_csv(D/'sites.csv')
    # Optional climate features ONLY if separately joined and source dates validated.
    climate=D/'precollection_climate.csv';hasclimate=climate.exists()
    if hasclimate:
        C=pd.read_csv(climate);assert C.ID.nunique()==len(S) and set(C.ID)==set(S.ID);assert C.period_end.max()<=2005
        S=S.merge(C[['ID','wind','rain','temp','drywind']],on='ID',validate='one_to_one');assert S[['wind','rain','temp','drywind']].notna().all().all()
    features=['mag1','mag2']+(['wind','rain','temp'] if hasclimate else [])
    cv=[];splits=[];predictions=[];policies=[];scores=[];env=[];boots=[];cert=[];small=[];rand=[];censor=[]
    for cidx,c in enumerate(TESTS):
        if os.environ.get('TEST_COUNTRY') and c!=os.environ['TEST_COUNTRY']:continue
        train=S[S.COUNTRY!=c].reset_index(drop=True)
        test=S[S.COUNTRY==c].reset_index(drop=True);ids=test.ID.to_numpy();n=len(test)
        assert set(train.ID).isdisjoint(ids) and c not in set(train.COUNTRY)
        # Training data exclude any site within 100 km of *held-out* sites, using only coordinates.
        keep=cdist(train[['XLAEA','YLAEA']],test[['XLAEA','YLAEA']]).min(1)>=100000
        excluded=train.ID[~keep].tolist();train=train[keep].reset_index(drop=True)
        folds=getfolds(train);print(c,'training',len(train),'excluded',len(excluded),'test',n,flush=True)
        for i,(u,v) in enumerate(folds):
            splits.append({'country':c,'fold':i+1,'train_count':len(u),'validation_count':len(v),'validation_blocks':','.join(sorted(set(train.block.iloc[v]))),'outer_buffer_excluded_ids':','.join(map(str,excluded)),'fold_train_ids':idsstr(train.ID.to_numpy(),u),'fold_validation_ids':idsstr(train.ID.to_numpy(),v)})
        specs={'joint':features}
        specs.update({'drop_'+f:[x for x in features if x!=f] for f in features})
        # Separate non-climate geographic covariate sensitivity only if all ALT values known.
        if S.ALT.notna().all() and (S.ALT>-100).all(): specs['magnetic_plus_elevation']=features+['ALT']
        fits={}
        for label,ft in specs.items():
            pred,W,alpha=fit_predict(train,test,ft,folds,cv,label);fits[label]=(pred,W,alpha)
            for m,t in enumerate(METALS):
                predictions.extend({'country':c,'model':label,'ID':int(x),'metal':t,'predicted':float(y),'integer_score':int(w),'alpha':alpha} for x,y,w in zip(ids,pred[:,m],W[:,m]))
        # No held-out chemistry is referenced until every policy below is frozen on predictors.
        frozen={}
        for fi,f in enumerate(FRACS):
            k=int(math.floor(n*f+.5)); assert 0<k<n
            jointW=fits['joint'][1];mag=top(test.SUSCEPTIBI.to_numpy(),k,ids)
            p={'magnetic1':mag,'magnetic2':top(test.SUSCEPTI_1.to_numpy(),k,ids),'magnetic_rank_mix':top(rankdata(test.SUSCEPTIBI)+rankdata(test.SUSCEPTI_1),k,ids),'predicted_mean_rank':top(rankdata(jointW,axis=0).mean(1),k,ids)}
            if hasclimate:
                p['climate_only']=top(test.drywind.to_numpy(),k,ids)
                p['magnetic_climate_mix']=top(rankdata(test.SUSCEPTIBI)+rankdata(test.drywind),k,ids)
            opt={}
            for label,(_,W,alpha) in fits.items():
                j,q,d,status,solver,gap,checks=optimum(W,k,15 if label=='joint' else 8)
                p[label]=j;opt[label]=(q,d,status)
                cert.append({'country':c,'fraction':f,'n':n,'k':k,'model':label,'q':float(q),'q_num':q.numerator,'q_den':q.denominator,'strict_improvement':status,'solver_status':solver,'solver_gap':gap,'checks':checks,'alpha':alpha})
                print(c,k,label,round(float(q),5),status,flush=True)
            rng=np.random.default_rng(SEED+cidx*100+fi);random=np.stack([rng.choice(n,k,replace=False) for _ in range(1000)])
            frozen[f]=(k,p,opt,random)
        # All lists now frozen; evaluate on actual held-out chemistry only.
        Y=test[METALS].to_numpy(float);blocks=test.block.to_numpy()
        for fi,(f,(k,p,opt,random)) in enumerate(frozen.items()):
            W=fits['joint'][1];q,d,status=opt['joint'];oracle=den(Y,k); assert (oracle>0).all()
            mag=p['magnetic1'];mag_ret=Y[mag].sum(0)/oracle
            for label,j in p.items():
                act=Y[j].sum(0)/oracle;pr=W[j].sum(0)/d
                pol={'country':c,'n':n,'fraction':f,'k':k,'rule':label,'selected_ids':idsstr(ids,j),'predicted_min':float(pr.min()),'actual_min':float(act.min()),'actual_mean':float(act.mean()),'worst_metal':METALS[int(act.argmin())],'delta_min_vs_mag':float(act.min()-mag_ret.min()),'jaccard_vs_mag':len(set(j)&set(mag))/len(set(j)|set(mag))}
                policies.append(pol)
                scores.extend({'country':c,'n':n,'fraction':f,'k':k,'rule':label,'metal':m,'predicted_retention':float(a),'actual_retention':float(b),'delta_vs_mag':float(b-mm)} for m,a,b,mm in zip(METALS,pr,act,mag_ret))
            rr=Y[random].sum(1)/oracle
            rmin=rr.min(1)
            rand.append({'country':c,'fraction':f,'k':k,'repeats':len(rr),'mean_min':rmin.mean(),'q025':np.quantile(rmin,.025),'q975':np.quantile(rmin,.975),'win_rate_vs_joint':np.mean(rmin>=Y[p['joint']].sum(0).__truediv__(oracle).min())})
            interval,nb=bootstrap(Y,p['joint'],mag,blocks,oracle,SEED+cidx*100+fi)
            boots.append({'country':c,'fraction':f,'k':k,'blocks':nb,'repeats':2000,'delta_min':(Y[p['joint']].sum(0)/oracle).min()-mag_ret.min(),'q025_conditional':interval[0],'q975_conditional':interval[1]})
            # Actual chemical envelope among prediction-near-optimal lists.
            # Actual chemistry is an audit objective only after all lists are frozen.
            for slack in SLACK:
                t=max(Fraction(0),q-Fraction(str(slack)))
                for vi,m in enumerate(METALS):
                    y=Y[:,vi]/oracle[vi];lo,r=solve(W,k,d,t,y,limit=8);hi,h=solve(W,k,d,t,-y,limit=8)
                    # witness always from joint list when numerical solver does not return one
                    if lo is None:lo=p['joint']
                    if hi is None:hi=p['joint']
                    lov,hiv=float(y[lo].sum()),float(y[hi].sum())
                    if lov>hiv+1e-9: raise AssertionError((c,k,slack,m,lov,hiv))
                    elo=lov if r.status==0 else max(0.,float(getattr(r,'mip_dual_bound',0) or 0))
                    ehi=hiv if h.status==0 else min(1.,-float(getattr(h,'mip_dual_bound',-1) or -1))
                    # Numerical bounds annotated; never claim sharp if optimum or extrema unresolved.
                    magcut=np.sort(test.SUSCEPTIBI.to_numpy())[-k];x=test.SUSCEPTIBI.to_numpy();chosen=x>magcut;tied=np.sort(y[x==magcut]);rem=k-chosen.sum()
                    maglo=y[chosen].sum()+tied[:rem].sum();maghi=y[chosen].sum()+tied[-rem:].sum()
                    exact=status=='infeasible' and r.status==0 and h.status==0
                    pref='magnetic' if exact and hiv<maglo-1e-10 else 'joint' if exact and lov>maghi+1e-10 else 'unresolved'
                    env.append({'country':c,'fraction':f,'k':k,'metal':m,'slack':slack,'threshold':float(t),'q_certified':status=='infeasible','min_witness':lov,'max_witness':hiv,'min_outer_bound':elo,'max_outer_bound':ehi,'min_status':r.status,'max_status':h.status,'sharp_numerical':exact,'magnetic_min':maglo,'magnetic_max':maghi,'preference':pref,'min_ids':idsstr(ids,lo),'max_ids':idsstr(ids,hi)})
                print(c,k,'envelopes slack',slack,flush=True)
            core=[i for i,m in enumerate(METALS) if m not in ['CD','CO','NI']]
            a=Y[p['joint']].sum(0)/oracle
            censor.append({'country':c,'fraction':f,'k':k,'excluded_targets':'CD,CO,NI (possible floor sensitivity; not identified censoring)','joint_min_remaining':a[core].min(),'magnetic_min_remaining':mag_ret[core].min(),'delta':a[core].min()-mag_ret[core].min()})
        # Independent exact enumeration of small chemistry-blind ordered ID subset
        cut=np.argsort(ids)[:12];W=fits['joint'][1][cut]
        for k in [1,3,5]:
            for row in brute_small(W,Y[cut],ids[cut],k):small.append({'country':c,**row})
        # Save each completed country, permitting audit of partial failures.
        for name,rows in [('cv',cv),('split_ledger',splits),('predictions',predictions),('policies',policies),('retention',scores),('envelopes',env),('bootstrap',boots),('certificates',cert),('exhaustive',small),('random',rand),('low_floor_sensitivity',censor)]:
            pd.DataFrame(rows).to_csv(O/f'{name}.csv',index=False)
        print('COMPLETED',c,flush=True)
    QA={'climate_included':hasclimate,'countries':sorted(set(x['country'] for x in cert)),'budgets':len(set((x['country'],x['fraction']) for x in cert)),'model_certificates':len(cert),'strict_infeasible':sum(r['strict_improvement']=='infeasible' for r in cert),'envelopes':len(env),'sharp_numerical':sum(r['sharp_numerical'] for r in env),'extrema_success':sum(r['min_status']==0 for r in env)+sum(r['max_status']==0 for r in env),'small_problems':len(small)//3,'enumerated_lists_unique':sum(r['enumerated'] for r in small if r['slack']==0),'brute_force_extrema_verified':sum(r['bounds_verified'] for r in small),'random_draws':len(rand)*1000,'conditional_bootstrap_draws':len(boots)*2000}
    (O/'qa.json').write_text(json.dumps(QA,indent=2));print(json.dumps(QA,indent=2),flush=True)
if __name__=='__main__':main()
