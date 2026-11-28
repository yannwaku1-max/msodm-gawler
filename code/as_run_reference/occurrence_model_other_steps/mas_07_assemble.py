"""22_MODEL_ASSESSMENT step 7 - HELDOUT_CLUSTER_RESULTS.csv, SENSITIVITY_RESULTS.csv,
capture-at-area summary. Every capture figure carries its area denominator."""
import sys, os, json
sys.path.insert(0, os.path.expanduser('~/.local/lib/python3.10/site-packages'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mas_00_paths import *
import numpy as np, pandas as pd

AREAS=[1,2,5,10,20]; NDOM=18774; CELL_KM2=25.0
R = pd.read_csv(WORK+'/heldout_raw.csv')
cr = pd.read_csv(OUT+'/CLUSTER_REGISTER_v2.csv'); cr = cr[cr.label_set=='expanded']
sxy = pd.read_csv(WORK+'/sites_clustered_expanded.csv')[['site_name','timing_age_class','facies_iron_oxide','core_positive','spatial_scope']]
R = R.merge(sxy, on='site_name', how='left')
R.insert(0,'grid','craton_5km')
R.insert(1,'evaluation_domain','onshore craton_5km cells with the baseline defined and all three ML predictors valid')
R['n_domain_cells_denominator']=NDOM
R['domain_area_km2_denominator']=NDOM*CELL_KM2
R['label_set']='expanded'
R['reviewer_approval_of_this_label']='pending'
R['output_scale']='relative ordinal percentile within the evaluation domain; NOT a probability of occurrence'
R.to_csv(OUT+'/HELDOUT_CLUSTER_RESULTS.csv', index=False)

# per-cluster roll-up (best-ranked site in the cluster) + capture at area
rows=[]
for c,g in R.groupby('held_out_cluster_id'):
    b=g.loc[g.ml_percentile.idxmax()]; bb=g.loc[g.baseline_percentile.idxmax()]
    rows.append(dict(held_out_cluster_id=c, sites='|'.join(sorted(g.site_name)), n_sites=len(g),
        n_training_positive_sites=int(g.n_training_positive_sites.iloc[0]),
        ml_percentile_best_site=round(float(g.ml_percentile.max()),4),
        baseline_percentile_best_site=round(float(g.baseline_percentile.max()),4),
        ml_percentile_worst_site=round(float(g.ml_percentile.min()),4),
        baseline_percentile_worst_site=round(float(g.baseline_percentile.min()),4),
        **{f'ml_captured_in_top_{a}pct': bool(g[f'ml_in_top_{a}pct'].any()) for a in AREAS},
        **{f'baseline_captured_in_top_{a}pct': bool(g[f'baseline_in_top_{a}pct'].any()) for a in AREAS}))
CL=pd.DataFrame(rows); CL.to_csv(WORK+'/cluster_rollup.csv',index=False)
print(CL.to_string()); print()
cap=[]
for a in AREAS:
    cap.append(dict(top_area_fraction_pct=a, n_cells_in_top=int(round(NDOM*a/100)),
        area_km2_in_top=round(NDOM*a/100*CELL_KM2,0), n_domain_cells_denominator=NDOM,
        domain_area_km2_denominator=NDOM*CELL_KM2,
        ml_clusters_captured=int(CL[f'ml_captured_in_top_{a}pct'].sum()),
        baseline_clusters_captured=int(CL[f'baseline_captured_in_top_{a}pct'].sum()),
        n_heldout_clusters=len(CL),
        ml_sites_captured=int(R[f'ml_in_top_{a}pct'].sum()),
        baseline_sites_captured=int(R[f'baseline_in_top_{a}pct'].sum()), n_heldout_sites=len(R)))
CAP=pd.DataFrame(cap); CAP.to_csv(WORK+'/capture_at_area.csv',index=False)
print(CAP.to_string()); print()
print('mean held-out cluster percentile (best site): ML %.4f  baseline %.4f  difference %.4f'
      %(CL.ml_percentile_best_site.mean(), CL.baseline_percentile_best_site.mean(),
        CL.ml_percentile_best_site.mean()-CL.baseline_percentile_best_site.mean()))
print('mean held-out SITE percentile: ML %.4f  baseline %.4f'%(R.ml_percentile.mean(), R.baseline_percentile.mean()))
print('median: ML %.4f baseline %.4f'%(CL.ml_percentile_best_site.median(), CL.baseline_percentile_best_site.median()))
print('clusters where ML ranks higher:', int((CL.ml_percentile_best_site>CL.baseline_percentile_best_site).sum()),
      '| baseline higher:', int((CL.baseline_percentile_best_site>CL.ml_percentile_best_site).sum()))
print('SD of a single-positive fold rank under the null = 0.2887; the mean difference above is %.3f of that'
      %(abs(CL.ml_percentile_best_site.mean()-CL.baseline_percentile_best_site.mean())/0.2887))
# fold coefficient stability
Cf=pd.read_csv(WORK+'/fold_coefficients.csv'); print(); print(Cf.to_string())
cc=[c for c in Cf.columns if c.startswith('coef_')]
print()
for c in cc:
    print(f'{c}: min {Cf[c].min():.3f} max {Cf[c].max():.3f} ratio {Cf[c].max()/max(1e-9,Cf[c].min()):.1f}x')
