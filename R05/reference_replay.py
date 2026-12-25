from analyze import *
S=pd.read_csv(D/'sites.csv');S=S[S.COUNTRY=='PTG'].set_index('ID')
x=pd.read_csv(D/'r04_portugal_scenario_scores.csv');x=x[x.frame=='Portugal_all']
X=x.pivot(index=['source','epoch','season'],columns='id',values='proxy')
S=S.loc[X.columns];W=np.rint(X.values.T*4*len(S)).astype(int);assert np.max(abs(X.values.T*4*len(S)-W))<1e-8
Y=S[METALS].to_numpy();k=9;qref=pd.read_csv(D/'r04_proxy_certificates.csv').query("frame=='Portugal_all' and k==9").iloc[0]
j,q,d,st,_,_,_=optimum(W,k);assert st=='infeasible' and q==Fraction(int(qref.q_numerator),int(qref.q_denominator))
e=pd.read_csv(D/'r04_chemical_envelopes.csv').query("frame=='Portugal_all' and k==9").set_index('metal')
rows=[]
for slack in [0,.01]:
  t=q-Fraction(str(slack))
  for i,m in enumerate(METALS):
    y=Y[:,i]/den(Y,k)[i];lo,r=solve(W,k,d,t,y);hi,h=solve(W,k,d,t,-y)
    assert r.status==h.status==0
    key='exact' if not slack else 'near';err=max(abs(y[lo].sum()-e.loc[m,key+'_min']),abs(y[hi].sum()-e.loc[m,key+'_max']))
    assert err<1e-8
    rows.append(dict(metal=m,slack=slack,lower=y[lo].sum(),upper=y[hi].sum(),max_abs_error=err))
pd.DataFrame(rows).to_csv(O/'r04_reference_replay.csv',index=False);print('R04 rational optimum',q,'18 envelope pairs replayed, max error',max(x['max_abs_error'] for x in rows))
