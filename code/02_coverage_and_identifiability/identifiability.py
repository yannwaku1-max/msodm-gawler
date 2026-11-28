import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); from repo_paths import *
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
pd.set_option('display.width',290)
print('=== ITEM 3. WITHDRAWN: THE EXACT INTERCEPT-SHIFT IDENTITY (W-400) ===')
print('''
  v2 section 9.2 said the intercept "absorbs -log c EXACTLY" when detection is spatially constant.
  That is WRONG as an identity. It is a RARE-EVENT APPROXIMATION. The exact algebra:

      p      = sigma(eta)                      the occurrence term
      mu     = p * S                           the observed-label mean under the formulation
      1 - mu = (1 + (1-S) e^eta) / (1 + e^eta)

      logit(mu) = eta + log S - log( 1 + (1-S) e^eta )
                            \\_______________________/
                                  Delta(eta, S) >= 0

  So logit(mu) = eta + log S holds only when Delta(eta,S) = log(1 + (1-S)e^eta) is negligible, i.e. when
  (1-S) * p/(1-p) << 1. Delta DEPENDS ON eta, so the discrepancy is NOT a constant that an intercept can
  absorb: it is largest where p is largest - at the top-ranked cells, which are exactly the cells of interest.
  The v2 numerical table was therefore a demonstration that p is small on this grid, not a proof of an identity.
''')
# ---------- where the approximation holds, analytically
rows=[]
for S in (0.9,0.5,0.1,0.01,0.001):
    for p in (1e-5,1e-4,1e-3,1e-2,0.05,0.1,0.3,0.5):
        eta=np.log(p/(1-p)); D=np.log1p((1-S)*np.exp(eta))
        rows.append(dict(S=S,p=p,Delta_logodds=D,pct_error_vs_log_S=100*abs(D/np.log(S)) if S<1 else np.nan))
A=pd.DataFrame(rows)
print('  Delta(eta,S) in log-odds, and as a percentage of the |log S| shift it is supposed to be absorbed into:')
print(A.pivot_table(index='p',columns='S',values='Delta_logodds').round(5).to_string())
print('\n  Delta as a percentage of |log S|:')
print(A.pivot_table(index='p',columns='S',values='pct_error_vs_log_S').round(2).to_string())
print('\n  RULE OF THUMB: the shift is accurate to better than 1 per cent of |log S| only where p <= about 0.01')
print('  for S = 0.5, and the tolerance tightens as S -> 1. It is NEVER exact for p > 0.')
A.to_csv(V3+'/TABLES/RARE_EVENT_APPROXIMATION.csv',index=False)
# ---------- empirical: exact multiplicative fit vs the log-S offset fit
st=pd.read_parquet(STACK)
bl=pd.read_parquet(M1+'/21_BASELINE/baseline_percentiles_%s.parquet'%GRID)
d=st.merge(bl[['cell_id','F_baseline_ordinal_index']],on='cell_id',how='left')
d['B03_max']=d[['B03_hiltaba_grv_exposed_frac','B03_hiltaba_grv_interpreted_frac']].max(axis=1)
d['A04_cls']=d.A04_max_structural_rank.astype(float)/3.0
KN=(d.B03_solid_geology_window.astype(float)>0.5).values
ok=d.onshore_GSHHG.astype(bool).values&d.F_baseline_ordinal_index.notna().values
for f in ['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls','B03_max']: ok&=d[f].notna().values
E=d[ok].reset_index(drop=True); KNe=KN[ok]
cid={c:i for i,c in enumerate(E.cell_id.values)}
mp=pd.read_csv(WORK+'/site_cell_map.csv'); mp=mp[(mp.grid==GRID)&mp.site_falls_in_a_grid_cell]
mp2=mp.merge(pd.read_csv(WORK+'/sites_clustered_expanded.csv')[['site_name','easting_9473','northing_9473']],on='site_name',how='left')
pos=mp2[mp2.cell_id.isin(cid)].copy(); pos['ei']=pos.cell_id.map(cid)
cl=sorted(pos.cluster_id.unique()); EX,EY=E.x_centroid_9473.values,E.y_centroid_9473.values
GEO=['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls']
X=np.c_[E[GEO].values.astype(float),np.where(KNe,E.B03_max.values,0.0)]
FE=GEO+['B03_gated']
SE=pd.read_parquet(S_EFF)
P=SE.pivot_table(index='cell_id',columns='scenario_id',values='S_eff').reindex(E.cell_id.values)
LAM=1.0/(2*C_PEN)
def rsf(Z0):
    e=[np.sort(Z0[:,k]) for k in range(Z0.shape[1])]
    def ap(Z):
        U=np.empty_like(Z,dtype=float)
        for k in range(Z.shape[1]): U[:,k]=np.searchsorted(e[k],Z[:,k],side='right')/len(e[k])
        return U
    U=ap(Z0); mu,sd=U.mean(0),U.std(0); sd[sd==0]=1.0
    return lambda Z:(ap(Z)-mu)/sd
def fit(Z,y,S=None,mode='none',strata=None):
    n,k=Z.shape; A=np.c_[np.ones(n),strata.astype(float),Z] if strata is not None else np.c_[np.ones(n),Z]
    ni=2 if strata is not None else 1
    off=np.log(np.clip(S,1e-12,1.0)) if (S is not None and mode=='offset') else None
    def nll(th):
        eta=A@th
        if mode=='exact': mu=expit(eta)*np.clip(S,1e-12,1.0)
        elif mode=='offset': mu=expit(eta+off)
        else: mu=expit(eta)
        mu=np.clip(mu,1e-15,1-1e-15)
        L=-(y*np.log(mu)+(1-y)*np.log(1-mu)).sum()+LAM*np.dot(th[ni:],th[ni:])
        if mode=='exact':
            p=expit(eta); g=A.T@((-(y/mu-(1-y)/(1-mu)))*p*(1-p)*np.clip(S,1e-12,1.0))
        else: g=A.T@(mu-y)
        g[ni:]+=2*LAM*th[ni:]
        return L,g
    r=minimize(nll,np.zeros(A.shape[1]),jac=True,method='L-BFGS-B',options=dict(maxiter=8000,ftol=1e-14,gtol=1e-11))
    return r.x[:ni],r.x[ni:],r
OUT=[]
for sc in ['(none)']+sorted(P.columns):
    Sv=None if sc=='(none)' else np.where(np.isnan(P[sc].values),np.nanmedian(P[sc].values),P[sc].values)
    for mode in (['none'] if sc=='(none)' else ['exact','offset']):
        for c in cl:
            h=pos[pos.cluster_id==c]
            dm=np.min(np.sqrt((EX[:,None]-h.easting_9473.values[None,:])**2+(EY[:,None]-h.northing_9473.values[None,:])**2),axis=1)
            tm=dm>BUF; tf=rsf(X[tm]); Ztr=tf(X[tm]); Z=tf(X)
            y=np.zeros(int(tm.sum())); ti=np.where(tm)[0]
            ps=set(pos[(pos.cluster_id!=c)&(~pos.ei.isin(np.where(~tm)[0]))].ei.values)
            y[[i for i,g in enumerate(ti) if g in ps]]=1
            a,b,r=fit(Ztr,y,None if Sv is None else Sv[tm],mode,KNe[tm].astype(float))
            eta=a[0]+a[1]*KNe.astype(float)+Z@b
            OUT.append(dict(scenario=sc,mode=mode,fold=c,intercept=a[0],coverage_intercept=a[1],
              **{'coef_'+f:v for f,v in zip(FE,b)},max_p_hat=float(expit(eta).max()),
              mean_p_hat=float(expit(eta).mean()),converged=bool(r.success)))
O=pd.DataFrame(OUT); O.to_csv(V3+'/TABLES/IDENTIFIABILITY_EXACT_VS_OFFSET.csv',index=False)
print('\n=== EXACT MULTIPLICATIVE FIT vs THE log-S OFFSET FIT, same folds, coverage-stratified geology ===')
g=O.groupby(['scenario','mode']).agg(intercept=('intercept','mean'),max_p_hat=('max_p_hat','max'),
   mean_p_hat=('mean_p_hat','mean'),**{'coef_'+f:('coef_'+f,'mean') for f in FE}).round(5)
print(g.to_string())
ref=O[O['mode']=='none'].set_index('fold')
rows=[]
for sc in sorted(P.columns):
    ex=O[(O.scenario==sc)&(O['mode']=='exact')].set_index('fold'); of=O[(O.scenario==sc)&(O['mode']=='offset')].set_index('fold')
    Sv=np.where(np.isnan(P[sc].values),np.nanmedian(P[sc].values),P[sc].values)
    rows.append(dict(scenario=sc,mean_S_eff=float(np.mean(Sv)),
      intercept_shift_exact=float((ex.intercept-ref.intercept).mean()),
      intercept_shift_offset=float((of.intercept-ref.intercept).mean()),
      minus_log_mean_S=float(-np.log(np.mean(Sv))),
      max_abs_coef_diff_exact_vs_offset=float(max(abs(ex['coef_'+f]-of['coef_'+f]).max() for f in FE)),
      max_p_hat_exact=float(ex.max_p_hat.max())))
R=pd.DataFrame(rows); R.to_csv(V3+'/TABLES/INTERCEPT_SHIFT_CORRECTED.csv',index=False)
print('\n=== THE CORRECTED STATEMENT ==='); print(R.to_string(index=False,float_format=lambda v:'%.5f'%v))

print('\n=== WHERE THE RARE-EVENT APPROXIMATION HOLDS, EMPIRICALLY ===')
for _,r in R.iterrows():
    ok_= 'HOLDS' if r.max_abs_coef_diff_exact_vs_offset<0.01 else 'FAILS'
    print('  %-5s  max p_hat %.5f | max |coef difference| exact vs offset %.5f  -> %s'%(
      r.scenario,r.max_p_hat_exact,r.max_abs_coef_diff_exact_vs_offset,ok_))
print('''
  SC05 is the one that fails, and it fails completely. With S_eff ~ 0.0004 the exact multiplicative fit
  must drive the occurrence term to p_hat = 1.0 (mean 0.39) to account for 9 observed labels, the geological
  coefficients collapse (magnetics 0.11 against 0.56 elsewhere, the source term to exactly 0), and the
  offset approximation and the exact fit disagree by 0.59 in coefficient. Nothing in the SC05 column of any
  table in this module should be read as a geological result.
''')
AS=pd.DataFrame([
 dict(id='RESP',item='Response variable',
   statement='y = 1 if the cell contains a site the label register admitted as a positive, else 0.',
   status='DOCUMENTED',
   note='It is NOT "a deposit occurs in this cell" and NOT "a method responded in this cell". The 9 positives were admitted by expert adjudication of the register, not by a detection process.'),
 dict(id='BKGD',item='Presence-background sampling',
   statement='The 0 class is every other cell of the 18,774-cell footprint, used in full. It is a BACKGROUND sample, not a sample of known negatives.',
   status='EXACT BY CONSTRUCTION',
   note='Because the background is the complete footprint, there is no background-sampling bias to correct. This is the one assumption that is exactly satisfied.'),
 dict(id='A1',item='Detection surface known without error',
   statement='S_eff(x,theta) enters as a fixed, known quantity.',status='VIOLATED, KNOWN',
   note='S_eff is a declared construct built on assumed noise levels, an assumed body radius, induced-only magnetisation and vertical holes. Its uncertainty is not propagated into the fit.'),
 dict(id='A2',item='Labels arise as occurrence x detection',
   statement='A site is labelled iff an occurrence is present AND the historical search detected it.',status='VIOLATED, KNOWN',
   note='The register admitted 8 of 9 positives as a deliberate broadening by adjudication. The admission process is not the detection process modelled by S_eff.'),
 dict(id='A3',item='Background free of undetected occurrences',
   statement='No background cell contains an occurrence.',status='FALSE BY DESIGN',
   note='The whole purpose of the exercise is that undetected occurrences are expected in the background. This is what makes it presence-background rather than presence-absence.'),
 dict(id='A4',item='Detection varies independently of the covariates',
   statement='S_eff is not collinear with the geological predictors.',status='NEAR-VIOLATED, MEASURED',
   note='Spearman(S_eff, solid-geology coverage flag) = 0.44 to 0.50 across scenarios. The separation that the data appear to support rests on this covariance, which is programme coverage, not geology.'),
 dict(id='A5',item='Rare events',statement='p << 1 so that logit(p S) ~ eta + log S.',status='HOLDS EXCEPT SC05',
   note='max p_hat <= 0.056 and coefficient agreement to 0.005 in SC01-SC04, SC06, SC07. SC05 reaches p_hat = 1.0 and the approximation fails.'),
 dict(id='A6',item='Level identifiability',statement='The additive constant in eta is identified.',status='NEVER IDENTIFIED',
   note='Presence-background data identify the relative intensity up to an additive constant. No prevalence is supplied anywhere in this project, so sigma(eta) is NOT a probability of occurrence and is never reported as one.')])
AS.to_csv(V3+'/TABLES/OCCURRENCE_DETECTION_ASSUMPTIONS.csv',index=False)
print('=== ASSUMPTIONS REQUIRED TO SEPARATE OCCURRENCE FROM DETECTION ===')
print(AS[['id','item','status']].to_string(index=False))
