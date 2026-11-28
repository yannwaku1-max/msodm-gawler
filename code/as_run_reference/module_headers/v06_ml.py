import os; exec(open(os.path.expanduser('~/v2/p0.py')).read())
import numpy as np, pandas as pd, json, itertools
from sklearn.linear_model import LogisticRegression
from math import comb
pd.set_option('display.width',280)
st=pd.read_parquet(os.path.expanduser('~/v2/hay_percell_craton5km.parquet'))
bl=pd.read_parquet(M1+'/21_BASELINE/baseline_percentiles_%s.parquet'%GRID)
d=st.merge(bl[['cell_id','F_baseline_ordinal_index','support_weight_informed']],on='cell_id',how='left')
d['B03_max']=d[['B03_hiltaba_grv_exposed_frac','B03_hiltaba_grv_interpreted_frac']].max(axis=1)
d['A04_cls']=d.A04_max_structural_rank.astype(float)/3.0
# corrected B03 encoding: value only where the solid-geology window says it was mapped, plus an explicit known-flag
win_b=d.B03_solid_geology_window.astype(float)>0.5
d['B03_known']=win_b.astype(float)
d['B03_gated']=np.where(win_b,d.B03_max,0.0)     # 0 carried ONLY alongside B03_known=0, so the model can separate them
hay=d.I_Hayward.notna()
print('=== FOOTPRINT ARITHMETIC BEFORE ANY FIT ===')
mp=pd.read_csv(WORK+'/site_cell_map.csv'); mp=mp[(mp.grid==GRID)&mp.site_falls_in_a_grid_cell]
pos_ids=set(mp.cell_id)
print('  craton cells %d | inside the Hayward drawing window %d (%.1f%%)'%(len(d),int(hay.sum()),100*hay.mean()))
inhay=d[d.cell_id.isin(pos_ids)&hay]
print('  labelled positive sites inside the Hayward drawing window: %d of %d  -> %s'%(
  len(inhay),len(pos_ids),sorted(mp[mp.cell_id.isin(inhay.cell_id)].site_name) if len(inhay) else 'NONE'))
BASE=['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls','B03_max']
HAYF=['hay_dist_major_m','hay_dist_mixed_m','hay_density_10km_w']
MODELS={'M2_all_admissible_geology':BASE,
        'M2c_B03_corrected_encoding':['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls','B03_gated','B03_known'],
        'M2c_minus_SOURCE':['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls'],
        'M2H_plus_hayward_constituents':BASE+HAYF,
        'M2H_minus_hayward':BASE,
        'M2I_plus_hayward_composite':BASE+['I_Hayward']}
ALL=sorted(set(sum(MODELS.values(),[])))
ok=d.onshore_GSHHG.astype(bool)&d.F_baseline_ordinal_index.notna()
for f in ALL: ok&=d[f].notna()
E=d[ok].reset_index(drop=True)
print('  COMMON footprint with the Hayward features required finite: %d cells'%len(E))
mp2=mp.merge(pd.read_csv(WORK+'/sites_clustered_expanded.csv')[['site_name','easting_9473','northing_9473']],on='site_name',how='left')
cid2i={c:i for i,c in enumerate(E.cell_id.values)}
pos=mp2[mp2.cell_id.isin(cid2i)].copy(); pos['ei']=pos.cell_id.map(cid2i)
print('  positives inside it: %d -> %s'%(len(pos),sorted(pos.site_name)))
if len(pos)<3:
    print('''
  STOP. The Hayward drawing window contains too few labelled positives to fit or score a model on a
  footprint that requires the Hayward features. A leave-one-cluster-out comparison on this footprint
  is NOT constructible, and no such comparison is reported. The honest alternative, taken below, is to
  carry the Hayward features on the FULL footprint with an explicit known-flag, exactly as the
  corrected B03 encoding does, so that "outside the drawing window" is a state the model can see
  rather than a value it must invent.''')
# ---- fall back to the missing-indicator design on the FULL footprint
for c in HAYF+['I_Hayward']:
    d[c+'_known']=d[c].notna().astype(float); d[c+'_f']=d[c].fillna(0.0)
MODELS2={'M2_all_admissible_geology':BASE,
 'M2c_B03_corrected_encoding':['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls','B03_gated','B03_known'],
 'M2c_minus_SOURCE':['A03_cba_mean_um_s2','A01_vrtp_mean_nT','A04_cls'],
 'M2H_hayward_constituents_with_known_flag':BASE+['hay_dist_major_m_f','hay_dist_mixed_m_f','hay_density_10km_w_f','I_Hayward_known'],
 'M2I_hayward_composite_with_known_flag':BASE+['I_Hayward_f','I_Hayward_known']}
ALL2=sorted(set(sum(MODELS2.values(),[])))
ok2=d.onshore_GSHHG.astype(bool)&d.F_baseline_ordinal_index.notna()
for f in ALL2: ok2&=d[f].notna()
E=d[ok2].reset_index(drop=True); cid2i={c:i for i,c in enumerate(E.cell_id.values)}
pos=mp2[mp2.cell_id.isin(cid2i)].copy(); pos['ei']=pos.cell_id.map(cid2i)
clusters=sorted(pos.cluster_id.unique())
print('\n  COMMON footprint, missing-indicator design: %d cells | positives %d in %d clusters'%(len(E),len(pos),len(clusters)))
EX,EY=E.x_centroid_9473.values,E.y_centroid_9473.values
def rsf(X):
    e=[np.sort(X[:,k]) for k in range(X.shape[1])]
    def ap(Z):
        U=np.empty_like(Z,dtype=float)
        for k in range(Z.shape[1]): U[:,k]=np.searchsorted(e[k],Z[:,k],side='right')/len(e[k])
        return U
    U=ap(X); mu,sd=U.mean(0),U.std(0); sd[sd==0]=1.0
    return (lambda Z:(ap(Z)-mu)/sd),mu,sd
R=[];CO=[];SH=[]
for nm,FE in MODELS2.items():
    X=E[FE].values.astype(float)
    for c in clusters:
        h=pos[pos.cluster_id==c]
        dmin=np.min(np.sqrt((EX[:,None]-h.easting_9473.values[None,:])**2+(EY[:,None]-h.northing_9473.values[None,:])**2),axis=1)
        tm=dmin>BUF; trp=pos[(pos.cluster_id!=c)&(~pos.ei.isin(np.where(~tm)[0]))]
        tf,mu,sd=rsf(X[tm]); Ztr=tf(X[tm]); y=np.zeros(len(Ztr),int)
        ti=np.where(tm)[0]; ps=set(trp.ei.values); y[[i for i,g in enumerate(ti) if g in ps]]=1
        m=LogisticRegression(penalty='l2',C=C_PEN,solver='lbfgs',max_iter=20000,tol=1e-10,fit_intercept=True).fit(Ztr,y)
        Z=tf(X); eta=m.decision_function(Z); rk=eta.argsort().argsort()/(len(eta)-1); zb=Ztr.mean(0)
        for _,r in h.iterrows():
            R.append(dict(model=nm,cluster=c,site_name=r.site_name,pct=round(float(rk[int(r.ei)]),4)))
            SH.append(dict(model=nm,cluster=c,site_name=r.site_name,**{'phi_'+f:round(float(v),4) for f,v in zip(FE,m.coef_[0]*(Z[int(r.ei)]-zb))}))
        CO.append(dict(model=nm,cluster=c,n_pos=int(y.sum()),intercept=round(float(m.intercept_[0]),4),
          **{'coef_'+f:round(float(w),4) for f,w in zip(FE,m.coef_[0])},**{'mu_'+f:round(float(v),4) for f,v in zip(FE,mu)},**{'sd_'+f:round(float(v),4) for f,v in zip(FE,sd)}))
R=pd.DataFrame(R);CO=pd.DataFrame(CO);SH=pd.DataFrame(SH)
R.to_csv(V2+'/TABLES/HELDOUT_PREDICTIONS_v2.csv',index=False); CO.to_csv(V2+'/TABLES/FOLD_COEFFICIENTS_v2.csv',index=False); SH.to_csv(V2+'/TABLES/HELDOUT_SHAP_v2.csv',index=False)
print('\n=== HELD-OUT PERFORMANCE, identical folds and footprint ===')
g=R.groupby('model').pct.agg(['mean','median','min']).join(R.groupby(['model','cluster']).pct.mean().groupby('model').mean().rename('cluster_mean'))
print(g.round(4).to_string())
print('\n=== CLUSTER-LEVEL PAIRED TESTS vs M2 (n=%d clusters, exact) ==='%len(clusters))
piv=R.pivot_table(index=['cluster','site_name'],values='pct',columns='model').groupby('cluster').mean()
ref='M2_all_admissible_geology'; dif=piv.sub(piv[ref],axis=0).drop(columns=[ref]); n=len(dif)
rows=[]
for m in dif.columns:
    v=dif[m].values; nb=int((v>0).sum()); nw=int((v<0).sum()); k=max(nb,nw)
    ps=min(1.0,2*sum(comb(n,i) for i in range(k,n+1))/2**n)
    obs=abs(v.mean()); pp=sum(1 for s in itertools.product([1,-1],repeat=n) if abs(np.mean(np.array(s)*v))>=obs-1e-15)/2**n
    rows.append(dict(model=m,mean_cluster_diff=v.mean(),clusters_better=nb,clusters_worse=nw,p_exact_sign=ps,p_exact_perm=pp))
T=pd.DataFrame(rows).sort_values('p_exact_perm'); T['p_holm']=np.maximum.accumulate(np.minimum((len(T)-np.arange(len(T)))*T.p_exact_perm.values,1.0))
print(T.round(4).to_string(index=False))
print('  minimum attainable two-sided exact p with n=%d clusters is %.4f - nothing here can reach 0.05.'%(n,2/2**n))
print('\n=== FITTED COEFFICIENTS, Hayward features (ML estimates them; the 0.40 index weight is NOT imposed) ===')
for nm in ('M2H_hayward_constituents_with_known_flag','M2I_hayward_composite_with_known_flag','M2c_B03_corrected_encoding'):
    c=CO[CO.model==nm]; cc=[x for x in c.columns if x.startswith('coef_') and c[x].notna().any()]
    print('\n  %s'%nm)
    print(pd.DataFrame({'mean':c[cc].mean(),'sd':c[cc].std(ddof=1),'min':c[cc].min(),'max':c[cc].max(),
      'sign_stable':(c[cc]>0).all().values|(c[cc]<0).all().values}).round(4).to_string())
print('\n=== GROUPED SHAP (exact linear), by observation family ===')
GRP={'GRAVITY':['phi_A03_cba_mean_um_s2'],'MAGNETICS':['phi_A01_vrtp_mean_nT'],'STRUCTURE_M4':['phi_A04_cls'],
     'SOURCE':['phi_B03_max','phi_B03_gated','phi_B03_known'],
     'HAYWARD':['phi_hay_dist_major_m_f','phi_hay_dist_mixed_m_f','phi_hay_density_10km_w_f','phi_I_Hayward_f','phi_I_Hayward_known']}
for nm in MODELS2:
    s=SH[SH.model==nm]
    out={}
    for gname,cols in GRP.items():
        cc=[c for c in cols if c in s.columns and s[c].notna().any()]
        if cc: out[gname]=float(s[cc].abs().sum(axis=1).mean())
    tot=sum(out.values()) or 1
    print('  %-44s %s'%(nm,{k:'%.1f%%'%(100*v/tot) for k,v in out.items()}))
