import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); from repo_paths import *
import numpy as np, pandas as pd, itertools
from math import comb
from scipy.optimize import minimize
from scipy.special import expit
pd.set_option('display.width',290)
st=pd.read_parquet(STACK)
bl=pd.read_parquet(M1+'/21_BASELINE/baseline_percentiles_%s.parquet'%GRID)
d=st.merge(bl[['cell_id','F_baseline_ordinal_index']],on='cell_id',how='left')
d['B03_max']=d[['B03_hiltaba_grv_exposed_frac','B03_hiltaba_grv_interpreted_frac']].max(axis=1)
d['A04_cls']=d.A04_max_structural_rank.astype(float)/3.0
KNOWN=(d.B03_solid_geology_window.astype(float)>0.5).values
ok=d.onshore_GSHHG.astype(bool).values&d.F_baseline_ordinal_index.notna().values
for f in ['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls','B03_max','I_Hayward']: pass
for f in ['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls','B03_max']: ok&=d[f].notna().values
E=d[ok].reset_index(drop=True); KN=KNOWN[ok]
cid={c:i for i,c in enumerate(E.cell_id.values)}
mp=pd.read_csv(WORK+'/site_cell_map.csv'); mp=mp[(mp.grid==GRID)&mp.site_falls_in_a_grid_cell]
mp2=mp.merge(pd.read_csv(WORK+'/sites_clustered_expanded.csv')[['site_name','easting_9473','northing_9473']],on='site_name',how='left')
pos=mp2[mp2.cell_id.isin(cid)].copy(); pos['ei']=pos.cell_id.map(cid)
EX,EY=E.x_centroid_9473.values,E.y_centroid_9473.values
GEO=['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls']
print('=== ITEM 2. B03: MISSING-DATA TREATMENT AND THREE MODELS WITH DIFFERENT APPLICABILITY ===')
print('  footprint %d cells | source rock MAPPED in %d (%.2f%%) | UNKNOWN in %d (%.2f%%)'%(
  len(E),int(KN.sum()),100*KN.mean(),int((~KN).sum()),100*(~KN).mean()))
print('  labelled positives: %d total | inside the mapped window %d | outside %d'%(
  len(pos),int(pos.ei.isin(np.where(KN)[0]).sum()),int(pos.ei.isin(np.where(~KN)[0]).sum())))
print('\n  DOCUMENTED MISSING-DATA TREATMENT FOR THE SOURCE TERM')
print('   state          : B03 is observed only inside the solid-geology interpretation window. Outside it the')
print('                    quantity is UNKNOWN - it was never mapped at that scale - not zero.')
print('   declared index : the K2 weight is WITHHELD. C_K2 = NaN, W_inf falls by 0.20. Nothing is imputed.')
print('   fitted models  : three admissible treatments, used below, and one inadmissible one.')
print('     T1 complete-case  : fit and evaluate only where the source term is observed  -> model G2')
print('     T2 stratification : the coverage state enters as a NUISANCE STRATUM INTERCEPT, free to shift the')
print('                         baseline, NOT free to act as a geological covariate               -> model G3')
print('     T3 omission       : drop the source term entirely and say so                          -> model G1')
print('     INADMISSIBLE      : zero-filling the unknown as a measured absence of source rock. This is what v1')
print('                         did, and it is why the v2 corrected-encoding model is RECLASSIFIED below as a')
print('                         COVERAGE DIAGNOSTIC rather than a geological model.')
LAM=1.0/(2*C_PEN)
def rsf(X):
    e=[np.sort(X[:,k]) for k in range(X.shape[1])]
    def ap(Z):
        U=np.empty_like(Z,dtype=float)
        for k in range(Z.shape[1]): U[:,k]=np.searchsorted(e[k],Z[:,k],side='right')/len(e[k])
        return U
    U=ap(X); mu,sd=U.mean(0),U.std(0); sd[sd==0]=1.0
    return lambda Z:(ap(Z)-mu)/sd
def fitpen(Z,y,pen,strata=None):
    """logistic; pen[k] is the ridge weight on slope k; strata = 0/1 vector giving a SECOND free intercept."""
    n,k=Z.shape
    A=np.c_[np.ones(n),Z] if strata is None else np.c_[np.ones(n),strata.astype(float),Z]
    nint=1 if strata is None else 2
    pen=np.asarray(pen,float)
    def nll(th):
        mu=np.clip(expit(A@th),1e-12,1-1e-12)
        L=-(y*np.log(mu)+(1-y)*np.log(1-mu)).sum()+np.sum(pen*th[nint:]**2)
        g=A.T@(mu-y); g[nint:]+=2*pen*th[nint:]
        return L,g
    r=minimize(nll,np.zeros(A.shape[1]),jac=True,method='L-BFGS-B',options=dict(maxiter=8000,ftol=1e-14,gtol=1e-11))
    return r.x[:nint],r.x[nint:]
def run(name,sub,FE,X,pen=None,strata=None,score_cols=None,note=''):
    ids=np.where(sub)[0]; remap={g:i for i,g in enumerate(ids)}
    p=pos[pos.ei.isin(ids)].copy(); p['si']=p.ei.map(remap)
    cl=sorted(p.cluster_id.unique()); xs,ys=EX[sub],EY[sub]; Xs=X[sub]
    S=None if strata is None else strata[sub]
    pen=np.full(X.shape[1],LAM) if pen is None else np.asarray(pen,float)
    CO=[];PR=[]
    for c in cl:
        h=p[p.cluster_id==c]
        dm=np.min(np.sqrt((xs[:,None]-h.easting_9473.values[None,:])**2+(ys[:,None]-h.northing_9473.values[None,:])**2),axis=1)
        tm=dm>BUF; tf=rsf(Xs[tm]); Ztr=tf(Xs[tm]); Z=tf(Xs)
        y=np.zeros(int(tm.sum())); ti=np.where(tm)[0]
        ps=set(p[(p.cluster_id!=c)&(~p.si.isin(np.where(~tm)[0]))].si.values)
        y[[i for i,g in enumerate(ti) if g in ps]]=1
        a,b=fitpen(Ztr,y,pen,None if S is None else S[tm])
        keep=np.ones(len(b),bool)
        if score_cols is not None: keep=np.array([f in score_cols for f in FE])
        eta=Z[:,keep]@b[keep]
        rk=eta.argsort().argsort()/(len(eta)-1)
        CO.append(dict(model=name,fold=c,n_train=int(tm.sum()),n_pos=int(y.sum()),
          **{'intercept_%d'%i:float(v) for i,v in enumerate(a)},**{'coef_'+f:float(v) for f,v in zip(FE,b)}))
        for _,r in p[p.cluster_id==c].iterrows():
            PR.append(dict(model=name,cluster=c,site_name=r.site_name,pct=float(rk[int(r.si)])))
    CO=pd.DataFrame(CO);PR=pd.DataFrame(PR)
    cc=[x for x in CO.columns if x.startswith('coef_')]
    O=CO[cc].values
    print('\n  %s'%name)
    if note: print('    %s'%note)
    print('    %d cells | %d positives | %d clusters | held-out mean %.4f  median %.4f  min %.4f'%(
      int(sub.sum()),len(p),len(cl),PR.pct.mean(),PR.pct.median(),PR.pct.min()))
    print(pd.DataFrame({'mean':O.mean(0),'sd':O.std(0,ddof=1),'sign_stable':(O>0).all(0)|(O<0).all(0)},
          index=[c[5:] for c in cc]).round(4).to_string())
    return CO,PR
X=E[GEO+['B03_max']].values.astype(float)
Xk=np.c_[X,KN.astype(float)]
ALLCO=[];ALLPR=[]
# D0 coverage diagnostic (v2 M2c, relabelled)
co,pr=run('D0_coverage_diagnostic',np.ones(len(E),bool),GEO+['B03_gated','B03_known'],
    np.c_[E[GEO].values.astype(float),np.where(KN,E.B03_max.values,0.0),KN.astype(float)],
    note='NOT a geological model. Retained to measure how much apparent signal is mapping coverage.')
ALLCO.append(co);ALLPR.append(pr)
# G1 no B03
co,pr=run('G1_geology_without_source',np.ones(len(E),bool),GEO,E[GEO].values.astype(float),
    note='T3 omission. Applicable over the whole footprint; silent about source rock.')
ALLCO.append(co);ALLPR.append(pr)
# G2 within supported geology
co,pr=run('G2_within_supported_geology',KN,GEO+['B03_max'],X,
    note='T1 complete-case. Applicable ONLY inside the solid-geology interpretation window, where B03 is observed.')
ALLCO.append(co);ALLPR.append(pr)
# G3 coverage-stratified: coverage gets a free INTERCEPT, no geological coefficient
co,pr=run('G3_coverage_stratified',np.ones(len(E),bool),GEO+['B03_gated'],
    np.c_[E[GEO].values.astype(float),np.where(KN,E.B03_max.values,0.0)],
    strata=KN.astype(float),score_cols=set(GEO+['B03_gated']),
    note='T2 stratification. Coverage shifts the baseline through a second intercept and receives NO geological coefficient.')
ALLCO.append(co);ALLPR.append(pr)
# G3b sensitivity: coverage kept as a covariate but heavily penalised
co,pr=run('G3b_coverage_penalised_x100',np.ones(len(E),bool),GEO+['B03_gated','B03_known'],
    np.c_[E[GEO].values.astype(float),np.where(KN,E.B03_max.values,0.0),KN.astype(float)],
    pen=[LAM,LAM,LAM,LAM,LAM*100],
    note='sensitivity: the coverage flag kept as a covariate but penalised 100x. Shows how much of D0 rests on it.')
ALLCO.append(co);ALLPR.append(pr)
CO=pd.concat(ALLCO);PR=pd.concat(ALLPR)
CO.to_csv(V3+'/TABLES/COVERAGE_MODELS_COEFFICIENTS.csv',index=False)
PR.to_csv(V3+'/TABLES/COVERAGE_MODELS_HELDOUT.csv',index=False)
print('\n=== HELD-OUT SUMMARY ===')
g=PR.groupby('model').pct.agg(['count','mean','median','min']).round(4)
print(g.to_string())
print('\n  NOTE: G2 is scored on a DIFFERENT footprint (%d cells) from the others (%d). Its percentiles are'%(int(KN.sum()),len(E)))
print('  percentiles WITHIN the mapped window and are NOT comparable cell for cell with the full-footprint models.')

print('\n=== WHAT THE COVERAGE FLAG WAS WORTH ===')
piv=PR[PR.model!='G2_within_supported_geology'].pivot_table(index=['cluster','site_name'],columns='model',values='pct')
cm=piv.groupby(level=0).mean()
print(cm.round(4).to_string())
print('\n  cluster-level mean held-out percentile:')
for m in cm.columns: print('    %-32s %.4f'%(m,cm[m].mean()))
gap=cm['D0_coverage_diagnostic'].mean()-cm['G3_coverage_stratified'].mean()
print('\n  D0 minus G3 = %+.4f. That gap is what an UNRESTRICTED geological coefficient on mapping'%gap)
print('  availability was worth. G3 shifts the same information into a nuisance intercept and keeps it out')
print('  of the geological score; the apparent performance falls accordingly.')
print('  direction over the 6 clusters, D0 vs G3: better in %d, worse in %d'%(
  int((cm.D0_coverage_diagnostic>cm.G3_coverage_stratified).sum()),int((cm.D0_coverage_diagnostic<cm.G3_coverage_stratified).sum())))
print('  With 6 clusters the smallest attainable two-sided exact p is 0.0312; no significance is claimed here.')
AP=pd.DataFrame([
 dict(model='D0_coverage_diagnostic',treatment='zero-fill WITH a free known-flag',footprint='full, 18774 cells',
   heldout_mean=round(float(cm.D0_coverage_diagnostic.mean()),4),
   applicability='DIAGNOSTIC ONLY. Measures how much apparent ranking is mapping coverage. Must not be used to rank ground or to support a geological statement.'),
 dict(model='G1_geology_without_source',treatment='omission (T3)',footprint='full, 18774 cells',
   heldout_mean=round(float(cm.G1_geology_without_source.mean()),4),
   applicability='Ranking over the whole footprint, silent about source rock. Use where a source statement is not required; it makes none.'),
 dict(model='G2_within_supported_geology',treatment='complete case (T1)',footprint='mapped window only, 5429 cells',
   heldout_mean=round(float(PR[PR.model=="G2_within_supported_geology"].pct.mean()),4),
   applicability='Ranking INSIDE the solid-geology interpretation window only, using the observed source value. Percentiles are within that window and are not comparable cell for cell with the full-footprint models. 8 of 9 positives; 5 clusters.'),
 dict(model='G3_coverage_stratified',treatment='stratification (T2)',footprint='full, 18774 cells',
   heldout_mean=round(float(cm.G3_coverage_stratified.mean()),4),
   applicability='PREFERRED full-footprint geological ranking. Coverage shifts the baseline but receives no geological coefficient. Compare cells within a coverage stratum; across strata the baseline differs by construction.'),
 dict(model='G3b_coverage_penalised_x100',treatment='stratification by heavy penalty',footprint='full, 18774 cells',
   heldout_mean=round(float(cm.G3b_coverage_penalised_x100.mean()),4),
   applicability='Sensitivity on G3. Shows the result does not depend on the exact device used to restrain the coverage term.')])
AP.to_csv(V3+'/TABLES/MODEL_APPLICABILITY.csv',index=False)
print('\n=== APPLICABILITY ==='); print(AP[['model','treatment','footprint','heldout_mean']].to_string(index=False))
