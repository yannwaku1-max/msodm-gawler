import os; exec(open(os.path.expanduser('~/v2/p0.py')).read())
import numpy as np, pandas as pd, json
from scipy.optimize import minimize
from scipy.special import expit
pd.set_option('display.width',290)
st=pd.read_parquet(os.path.expanduser('~/v2/hay_percell_craton5km.parquet'))
bl=pd.read_parquet(M1+'/21_BASELINE/baseline_percentiles_%s.parquet'%GRID)
d=st.merge(bl[['cell_id','F_baseline_ordinal_index','support_weight_informed']],on='cell_id',how='left')
d['B03_max']=d[['B03_hiltaba_grv_exposed_frac','B03_hiltaba_grv_interpreted_frac']].max(axis=1)
d['A04_cls']=d.A04_max_structural_rank.astype(float)/3.0
wb=d.B03_solid_geology_window.astype(float)>0.5
d['B03_known']=wb.astype(float); d['B03_gated']=np.where(wb,d.B03_max,0.0)
for c in ['I_Hayward']: d[c+'_known']=d[c].notna().astype(float); d[c+'_f']=d[c].fillna(0.0)
GEO=['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls','B03_gated','B03_known']
GEOH=GEO+['I_Hayward_f','I_Hayward_known']
ok=d.onshore_GSHHG.astype(bool)&d.F_baseline_ordinal_index.notna()
for f in set(GEOH): ok&=d[f].notna()
E=d[ok].reset_index(drop=True); cid2i={c:i for i,c in enumerate(E.cell_id.values)}
mp=pd.read_csv(WORK+'/site_cell_map.csv'); mp=mp[(mp.grid==GRID)&mp.site_falls_in_a_grid_cell]
mp2=mp.merge(pd.read_csv(WORK+'/sites_clustered_expanded.csv')[['site_name','easting_9473','northing_9473']],on='site_name',how='left')
pos=mp2[mp2.cell_id.isin(cid2i)].copy(); pos['ei']=pos.cell_id.map(cid2i)
clusters=sorted(pos.cluster_id.unique()); EX,EY=E.x_centroid_9473.values,E.y_centroid_9473.values
SE=pd.read_csv(V2+'/DETECTION/det_S_eff.csv',comment='#',low_memory=False)
P=SE.pivot_table(index='cell_id',columns='scenario_id',values='S_eff')
SCEN=sorted(P.columns)
Sm=P.reindex(E.cell_id.values)
print('=== ITEM 7. GEOLOGY WITHOUT MSODM vs THE SAME GEOLOGY WITH THE OCCURRENCE-OBSERVATION FORMULATION ===')
print('  footprint %d cells | positives %d | clusters %d | detection scenarios %s'%(len(E),len(pos),len(clusters),SCEN))
print('  S_eff coverage on the footprint: %s'%{s:'%.4f missing'%float(Sm[s].isna().mean()) for s in SCEN})
print('\n  S_eff on the footprint (the observation model, NOT a probability of discovery):')
print(Sm.describe().loc[['mean','50%','min','max']].round(5).to_string())
print('\n  Spearman(S_eff, each geological covariate) - if these are ~0 the detection level enters the intercept alone:')
CR=pd.DataFrame({s:{f:round(float(pd.Series(Sm[s].values).corr(pd.Series(E[f].values),method='spearman')),4) for f in GEO} for s in SCEN})
print(CR.to_string())
def rsf(X):
    e=[np.sort(X[:,k]) for k in range(X.shape[1])]
    def ap(Z):
        U=np.empty_like(Z,dtype=float)
        for k in range(Z.shape[1]): U[:,k]=np.searchsorted(e[k],Z[:,k],side='right')/len(e[k])
        return U
    U=ap(X); mu,sd=U.mean(0),U.std(0); sd[sd==0]=1.0
    return (lambda Z:(ap(Z)-mu)/sd)
LAM=1.0/(2*C_PEN)
def fit(Z,y,S=None):
    n,k=Z.shape; A=np.c_[np.ones(n),Z]
    def nll(th):
        eta=A@th; p=expit(eta); mu=p if S is None else p*S
        mu=np.clip(mu,1e-12,1-1e-12)
        L=-(y*np.log(mu)+(1-y)*np.log(1-mu)).sum()+LAM*np.dot(th[1:],th[1:])
        dmu=-(y/mu-(1-y)/(1-mu)); dp=p*(1-p); g=A.T@(dmu*(dp if S is None else dp*S))
        g[1:]+=2*LAM*th[1:]
        return L,g
    r=minimize(nll,np.zeros(k+1),jac=True,method='L-BFGS-B',options=dict(maxiter=4000,ftol=1e-14,gtol=1e-10))
    return r.x[0],r.x[1:],r
FE=GEO; X=E[FE].values.astype(float)
ROWS=[];PRED=[];SITEROWS=[]
tg=pd.read_csv(TGT+'/TARGET_REGISTER_v2.csv',comment='#',low_memory=False)
SITES={'OLYMPIC DAM':(464479.49,-3321565.27),'PROMINENT HILL':(342170.35,-3236542.92)}
for t in ('NGEA-V2-050','NGEA-V2-026'):
    r=tg[tg.target_id==t].iloc[0]; SITES[t]=(float(r.centroid_easting_9473),float(r.centroid_northing_9473))
SIDX={nm:int(np.argmin(np.hypot(EX-x,EY-y))) for nm,(x,y) in SITES.items()}
FOLD={}
for c in clusters:
    h=pos[pos.cluster_id==c]
    dmin=np.min(np.sqrt((EX[:,None]-h.easting_9473.values[None,:])**2+(EY[:,None]-h.northing_9473.values[None,:])**2),axis=1)
    FOLD[c]=dmin>BUF
def run(name,Svec):
    out=[]
    for c in clusters:
        tm=FOLD[c]; tf=rsf(X[tm]); Ztr=tf(X[tm]); Z=tf(X)
        y=np.zeros(int(tm.sum())); ti=np.where(tm)[0]
        ps=set(pos[(pos.cluster_id!=c)&(~pos.ei.isin(np.where(~tm)[0]))].ei.values)
        y[[i for i,g in enumerate(ti) if g in ps]]=1.0
        S=None if Svec is None else np.clip(Svec[tm],1e-9,1.0)
        a,b,r=fit(Ztr,y,S); eta=a+Z@b; rk=eta.argsort().argsort()/(len(eta)-1)
        out.append((c,a,b,eta,rk,int(y.sum()),r.success))
    return out
BASE=run('G_geology_no_MSODM',None)
for c,a,b,eta,rk,np_,okf in BASE:
    ROWS.append(dict(model='G_geology_no_MSODM',scenario='(none)',fold=c,intercept=a,converged=okf,
      **{'beta_'+f:v for f,v in zip(FE,b)}))
    for _,r in pos[pos.cluster_id==c].iterrows():
        PRED.append(dict(model='G_geology_no_MSODM',scenario='(none)',cluster=c,site_name=r.site_name,pct=float(rk[int(r.ei)])))
    for s,i in SIDX.items(): SITEROWS.append(dict(model='G_geology_no_MSODM',scenario='(none)',fold=c,site=s,pct=float(rk[i])))
Bref={c:b for c,a,b,_,_,_,_ in BASE}; Aref={c:a for c,a,b,_,_,_,_ in BASE}
Eref={c:eta for c,a,b,eta,_,_,_ in BASE}
SUM=[]
for sc in SCEN:
    Sv=Sm[sc].values.astype(float)
    if np.isnan(Sv).any(): Sv=np.where(np.isnan(Sv),np.nanmedian(Sv),Sv)
    R=run('GO_'+sc,Sv); db=[];dsp=[];da=[]
    for c,a,b,eta,rk,np_,okf in R:
        ROWS.append(dict(model='GO_geology_with_occurrence_observation',scenario=sc,fold=c,intercept=a,converged=okf,
          **{'beta_'+f:v for f,v in zip(FE,b)}))
        db.append(np.max(np.abs(b-Bref[c]))); da.append(a-Aref[c])
        dsp.append(pd.Series(eta).corr(pd.Series(Eref[c]),method='spearman'))
        for _,r in pos[pos.cluster_id==c].iterrows():
            PRED.append(dict(model='GO_geology_with_occurrence_observation',scenario=sc,cluster=c,site_name=r.site_name,pct=float(rk[int(r.ei)])))
        for s,i in SIDX.items(): SITEROWS.append(dict(model='GO_geology_with_occurrence_observation',scenario=sc,fold=c,site=s,pct=float(rk[i])))
    SUM.append(dict(scenario=sc,mean_S_eff=float(np.nanmean(Sv)),sd_S_eff=float(np.nanstd(Sv)),
      mean_intercept_shift_vs_G=float(np.mean(da)),minus_log_mean_S_eff=float(-np.log(np.nanmean(Sv))),
      max_abs_slope_change=float(np.max(db)),min_spearman_rank_vs_G=float(np.min(dsp))))
SUM=pd.DataFrame(SUM)
print('\n=== IDENTIFIABILITY: what the occurrence-observation layer changes, by scenario ===')
print(SUM.to_string(index=False,float_format=lambda v:'%.5f'%v))
# constant-detection analytic check
print('\n=== EXACT NON-IDENTIFIABILITY CHECK: a spatially CONSTANT detection probability c ===')
c0=clusters[0]; tm=FOLD[c0]; tf=rsf(X[tm]); Ztr=tf(X[tm])
y=np.zeros(int(tm.sum())); ti=np.where(tm)[0]
ps=set(pos[(pos.cluster_id!=c0)&(~pos.ei.isin(np.where(~tm)[0]))].ei.values)
y[[i for i,g in enumerate(ti) if g in ps]]=1.0
rr=[]
for cc in (1.0,0.5,0.1,0.01,0.001):
    a,b,_=fit(Ztr,y,np.full(len(Ztr),cc))
    rr.append(dict(constant_detection_c=cc,intercept=a,intercept_minus_log_c=a+np.log(cc),
      max_abs_slope_diff_vs_c1=float(np.max(np.abs(b-Bref[c0]))) ))
print(pd.DataFrame(rr).to_string(index=False,float_format=lambda v:'%.6f'%v))
CO=pd.DataFrame(ROWS); PR=pd.DataFrame(PRED); SI=pd.DataFrame(SITEROWS)
CO.to_csv(V2+'/TABLES/MSODM_COMPARISON_COEFFICIENTS.csv',index=False)
PR.to_csv(V2+'/TABLES/MSODM_COMPARISON_HELDOUT.csv',index=False)
SI.to_csv(V2+'/TABLES/MSODM_COMPARISON_SITES.csv',index=False)
SUM.to_csv(V2+'/TABLES/MSODM_IDENTIFIABILITY_SUMMARY.csv',index=False)
print('\n=== HELD-OUT PERFORMANCE, identical folds ===')
g=PR.groupby(['model','scenario']).pct.agg(['mean','median','min']).round(4)
print(g.to_string())
print('\n=== THE FOUR SITES, mean over the six folds ===')
print(SI.pivot_table(index='site',columns=['model','scenario'],values='pct').round(4).to_string())
