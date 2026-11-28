"""22_MODEL_ASSESSMENT step 5 - sensitivity of the ML assessment. SENSITIVITY ONLY.
None of these runs is promoted to primary and none was used to choose the primary configuration."""
import sys, os, json
sys.path.insert(0, os.path.expanduser('~/.local/lib/python3.10/site-packages'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mas_00_paths import *
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist

GRID, BUF, C_PEN = 'craton_5km', 25000.0, 0.25
AREAS = [0.01, 0.02, 0.05, 0.10, 0.20]
st = pd.read_parquet(MOD + f'/20_PREDICTORS/predictor_stack_{GRID}.parquet')
bl = pd.read_parquet(MOD + f'/21_BASELINE/baseline_percentiles_{GRID}.parquet')
d = st.merge(bl[['cell_id','F_baseline_ordinal_index']], on='cell_id', how='left')
d['B03_max'] = d[['B03_hiltaba_grv_exposed_frac','B03_hiltaba_grv_interpreted_frac']].max(axis=1)
d['A04_cls'] = d['A04_max_structural_rank'].astype(float)/3.0
SETS = {
 'P_primary_A03_A04_B03'      : ['A03_cba_mean_um_s2','A04_cls','B03_max'],
 'V1_magnetics_A01_A04_B03'   : ['A01_vrtp_mean_nT','A04_cls','B03_max'],
 'V2_two_predictor_A03_A04'   : ['A03_cba_mean_um_s2','A04_cls'],
 'V3_five_predictor'          : ['A01_vrtp_mean_nT','A03_cba_mean_um_s2','D01_cba_hgm_um_s2_per_m','A04_cls','B03_max'],
 'V4_one_predictor_A04'       : ['A04_cls'],
}
mp = pd.read_csv(WORK+'/site_cell_map.csv'); mp = mp[(mp.grid==GRID)&mp.site_falls_in_a_grid_cell]
mp = mp.merge(pd.read_csv(WORK+'/sites_clustered_expanded.csv')[['site_name','easting_9473','northing_9473','timing_age_class']], on='site_name', how='left')

def recluster(sub, thr):
    xy = sub[['easting_9473','northing_9473']].values
    if len(xy)==1: return np.array(['Z01'])
    lab = fcluster(linkage(pdist(xy), method='single'), t=thr, criterion='distance')
    u = sorted(np.unique(lab), key=lambda v: (-(lab==v).sum(), xy[lab==v,0].min()))
    o = {v:f'Z{i:02d}' for i,v in enumerate(u,1)}
    return np.array([o[v] for v in lab])

def run(feats, sites, thr, tag, C=C_PEN, buf=BUF):
    ok = d.onshore_GSHHG.astype(bool) & d.F_baseline_ordinal_index.notna()
    for f in feats: ok &= d[f].notna()
    E = d[ok].reset_index(drop=True)
    cid2i = {c:i for i,c in enumerate(E.cell_id.values)}
    s = sites.copy(); s['ei'] = s.cell_id.map(cid2i); s = s[s.ei.notna()].reset_index(drop=True)
    s['ei'] = s.ei.astype(int); s['cl'] = recluster(s, thr)
    EXy = E[['x_centroid_9473','y_centroid_9473']].values; Xraw = E[feats].values.astype(float)
    cls = sorted(s.cl.unique()); out=[]
    if len(cls) < 2:
        return pd.DataFrame([dict(run=tag, held_out_cluster_id='NOT_CONSTRUCTIBLE', site_name='n/a',
            n_positive_sites=len(s), n_clusters=len(cls), n_training_positive_sites=0,
            ml_percentile=np.nan, note='fewer than 2 clusters: holding out the only cluster leaves zero training positives')])
    for c in cls:
        held = s[s.cl==c]
        dmin = np.min(np.sqrt(((EXy[:,None,:]-held[['easting_9473','northing_9473']].values[None,:,:])**2).sum(-1)),axis=1)
        tm = dmin > buf
        trp = s[(s.cl!=c) & (~s.ei.isin(np.where(~tm)[0]))]
        Xtr = Xraw[tm]; edges=[np.sort(Xtr[:,k]) for k in range(Xtr.shape[1])]
        ap = lambda X: np.column_stack([np.searchsorted(edges[k],X[:,k],side='right')/len(edges[k]) for k in range(X.shape[1])])
        Utr=ap(Xtr); mu,sd=Utr.mean(0),Utr.std(0); sd[sd==0]=1.0
        tf = lambda X: (ap(X)-mu)/sd
        y = np.zeros(int(tm.sum()),dtype=int); gi=np.where(tm)[0]; ps=set(trp.ei.values)
        y[[i for i,g in enumerate(gi) if g in ps]]=1
        if y.sum()==0:
            out.append(dict(run=tag, held_out_cluster_id=c, site_name='|'.join(sorted(held.site_name)),
                n_positive_sites=len(s), n_clusters=len(cls), n_training_positive_sites=0,
                ml_percentile=np.nan, note='zero training positives after the exclusion buffer')); continue
        m=LogisticRegression(penalty='l2',C=C,solver='lbfgs',max_iter=5000).fit(tf(Xtr),y)
        eta=m.decision_function(tf(Xraw)); r=eta.argsort().argsort()/(len(eta)-1)
        out.append(dict(run=tag, held_out_cluster_id=c, site_name='|'.join(sorted(held.site_name)),
            n_positive_sites=len(s), n_clusters=len(cls), n_training_positive_sites=int(y.sum()),
            ml_percentile=round(float(r[held.ei.values].max()),4),
            n_domain_cells=len(E), note=''))
    return pd.DataFrame(out)

allr=[]
# S5 predictor selection and complexity
for tag,f in SETS.items(): allr.append(run(f, mp, 10000, 'S5_predictors_'+tag))
# S4 cluster definition
for thr in [5000,25000,50000]:
    allr.append(run(SETS['P_primary_A03_A04_B03'], mp, thr, f'S4_linkage_{thr//1000}km'))
# S4b exclusion buffer
for b in [0.0,10000.0,52000.0]:
    allr.append(run(SETS['P_primary_A03_A04_B03'], mp, 10000, f'S4b_buffer_{int(b/1000)}km', buf=b))
# S5b penalty strength
for cpen,lab in [(0.0625,'priorSD_0p25'),(1.0,'priorSD_1p0'),(100.0,'near_unpenalised')]:
    allr.append(run(SETS['P_primary_A03_A04_B03'], mp, 10000, f'S5b_penalty_{lab}', C=cpen))
# S1 label set: core only
allr.append(run(SETS['P_primary_A03_A04_B03'], mp[mp.core_positive.astype(bool)], 10000, 'S1_core_only_n1'))
# S2 age-supported positives only (any attributable determination of any class)
agesup = mp[mp.timing_age_class != 'none_attributable_to_this_site']
allr.append(run(SETS['P_primary_A03_A04_B03'], agesup, 10000, 'S2_age_supported_only'))
# S1b expanded minus the core positive
allr.append(run(SETS['P_primary_A03_A04_B03'], mp[~mp.core_positive.astype(bool)], 10000, 'S1b_expanded_minus_core'))
S=pd.concat(allr,ignore_index=True); S.to_csv(WORK+'/sens_ml.csv',index=False)
print(S.to_string())
