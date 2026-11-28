"""22_MODEL_ASSESSMENT step 4 - the ONE bounded ML assessment.

Design, fixed in advance and not revised after seeing any result:
  * presence-background (positive-unlabelled). Background cells are NOT confirmed geological
    negatives. The output is a RELATIVE INTENSITY SCORE, never an occurrence probability.
  * model: L2-penalised logistic regression, 3 pre-specified predictors + unpenalised intercept.
    C = 0.25, i.e. a zero-mean Gaussian prior of SD 0.5 logits per standardised-predictor unit.
    Fixed from a prior-scale argument; NEVER tuned on any fold. No algorithm comparison is run.
  * predictors, one per independent method-dependency group, chosen a priori on geological grounds:
      A03 complete Bouguer anomaly   - the only held proxy sensitive to the hematite-dominant,
                                       magnetically quiet half of the inclusive target (8 of the 9
                                       expanded positives are hematite-dominant or mixed)
      A04 max structural rank        - pathway hierarchy; ordering rule contains no occurrence term
      B03 Hiltaba/GRV extent (max of exposed, interpreted) - magmatic source, a necessary condition
    Excluded a priori: A01 (magnetic amplitude - architecture role already carried by A03 and blind
    to the hematite-dominant half); D01 (same gravity parent field as A03); A05, D02 (same Module 4
    structure register as A04); A06 (valid on 20.9% of the grid); F01 (9.8%); E02 (not at 5 km,
    and a recorded leakage WATCH). ONE predictor per dependency group.
  * leakage control: for every fold, the held-out cluster's cells AND every cell within 25 km of
    any held-out site are removed from the training PRESENCES and from the training BACKGROUND.
    The rank transform and the standardisation are fitted on that training set only and applied
    unchanged to the held-out cells. There is no global fit before splitting and no feature
    selection inside the loop (the predictor set is fixed a priori, so there is nothing to leak).
"""
import sys, os, json
sys.path.insert(0, os.path.expanduser('~/.local/lib/python3.10/site-packages'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mas_00_paths import *
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression

GRID, BUF, C_PEN = 'craton_5km', 25000.0, 0.25
AREAS = [0.01, 0.02, 0.05, 0.10, 0.20]

st = pd.read_parquet(MOD + f'/20_PREDICTORS/predictor_stack_{GRID}.parquet')
bl = pd.read_parquet(MOD + f'/21_BASELINE/baseline_percentiles_{GRID}.parquet')
d  = st.merge(bl[['cell_id', 'F_baseline_ordinal_index', 'percentile_within_grid_onshore',
                  'support_component_count', 'support_weight_informed']], on='cell_id', how='left')
d['B03_max'] = d[['B03_hiltaba_grv_exposed_frac', 'B03_hiltaba_grv_interpreted_frac']].max(axis=1)
d['A04_cls'] = d['A04_max_structural_rank'].astype(float) / 3.0   # fixed a priori map 0,1/3,2/3,1
FEATS = ['A03_cba_mean_um_s2', 'A04_cls', 'B03_max']

ok = d.onshore_GSHHG.astype(bool) & d.F_baseline_ordinal_index.notna()
for f in FEATS: ok &= d[f].notna()
E = d[ok].reset_index(drop=True)
print('onshore', int(d.onshore_GSHHG.astype(bool).sum()),
      '| baseline defined', int((d.onshore_GSHHG.astype(bool) & d.F_baseline_ordinal_index.notna()).sum()),
      '| common ML+baseline evaluation domain', len(E))

mp = pd.read_csv(WORK + '/site_cell_map.csv')
mp = mp[(mp.grid == GRID) & mp.site_falls_in_a_grid_cell]
sxy = pd.read_csv(WORK + '/sites_clustered_expanded.csv')[['site_name','easting_9473','northing_9473']]
mp = mp.merge(sxy, on='site_name', how='left')
pos = mp.merge(E[['cell_id']].assign(in_domain=True), on='cell_id', how='left')
print('positives in the common domain:', int(pos.in_domain.fillna(False).sum()), 'of', len(pos))
print(pos[['site_name','cluster_id','cell_id','in_domain']].to_string())
pos = pos[pos.in_domain == True].reset_index(drop=True)
clusters = sorted(pos.cluster_id.unique())

cid2i = {c: i for i, c in enumerate(E.cell_id.values)}
pos['ei'] = pos.cell_id.map(cid2i)
EX, EY = E.x_centroid_9473.values, E.y_centroid_9473.values
Xraw = E[FEATS].values.astype(float)

def rank_std_fit(Xtr):
    """in-fold transform: rank-to-uniform against the TRAINING ecdf, then training mean/SD."""
    edges = [np.sort(Xtr[:, k]) for k in range(Xtr.shape[1])]
    def apply(X):
        U = np.empty_like(X, dtype=float)
        for k in range(X.shape[1]):
            U[:, k] = np.searchsorted(edges[k], X[:, k], side='right') / len(edges[k])
        return U
    Utr = apply(Xtr); mu, sd = Utr.mean(0), Utr.std(0); sd[sd == 0] = 1.0
    return (lambda X: (apply(X) - mu) / sd), mu, sd

def capture(score, idx, n):
    """percentile of each idx cell, and whether it is inside the top-q fraction of the n domain cells."""
    r = score.argsort().argsort() / (len(score) - 1)
    out = {}
    for i in idx:
        out[i] = dict(pct=float(r[i]),
                      caps={q: bool(r[i] >= 1.0 - q) for q in AREAS})
    return out

res, coefs = [], []
for c in clusters:
    held = pos[pos.cluster_id == c]
    hx, hy = held.easting_9473.values, held.northing_9473.values
    dmin = np.min(np.sqrt((EX[:, None] - hx[None, :])**2 + (EY[:, None] - hy[None, :])**2), axis=1)
    train_mask = dmin > BUF
    trp = pos[(pos.cluster_id != c) & (~pos.ei.isin(np.where(~train_mask)[0]))]
    Xtr_all = Xraw[train_mask]
    tf, mu, sd = rank_std_fit(Xtr_all)                       # fitted on training cells ONLY
    Ztr = tf(Xtr_all)
    ytr = np.zeros(len(Ztr), dtype=int)
    tr_idx = np.where(train_mask)[0]; pos_in_tr = set(trp.ei.values)
    ytr[[i for i, g in enumerate(tr_idx) if g in pos_in_tr]] = 1
    m = LogisticRegression(penalty='l2', C=C_PEN, solver='lbfgs', max_iter=5000, fit_intercept=True)
    m.fit(Ztr, ytr)
    eta = m.decision_function(tf(Xraw))                      # score EVERY domain cell with the fold model
    cap = capture(eta, held.ei.values, len(E))
    blp = E.percentile_within_grid_onshore.values
    bcap = capture(E.F_baseline_ordinal_index.values, held.ei.values, len(E))
    for _, r in held.iterrows():
        res.append(dict(fold_id=f'LOCO2_expanded_{GRID}_{c}', held_out_cluster_id=c,
                        site_name=r.site_name, cell_id=r.cell_id,
                        n_training_positive_sites=int(ytr.sum()),
                        n_training_cells=int(train_mask.sum()),
                        n_cells_removed_by_buffer=int((~train_mask).sum()),
                        ml_percentile=round(cap[r.ei]['pct'], 4),
                        baseline_percentile=round(bcap[r.ei]['pct'], 4),
                        **{f'ml_in_top_{int(q*100)}pct': cap[r.ei]['caps'][q] for q in AREAS},
                        **{f'baseline_in_top_{int(q*100)}pct': bcap[r.ei]['caps'][q] for q in AREAS}))
    coefs.append(dict(fold_id=f'LOCO2_expanded_{GRID}_{c}', n_training_positives=int(ytr.sum()),
                      intercept=round(float(m.intercept_[0]), 4),
                      **{f'coef_{f}': round(float(w), 4) for f, w in zip(FEATS, m.coef_[0])}))
    print(c, 'ntrp', int(ytr.sum()), 'coefs', np.round(m.coef_[0], 3), 'b', round(float(m.intercept_[0]), 2))

R = pd.DataFrame(res); R.to_csv(OUTDIR + '/heldout_raw.csv', index=False)
Cf = pd.DataFrame(coefs); Cf.to_csv(OUTDIR + '/fold_coefficients.csv', index=False)
json.dump(dict(grid=GRID, n_domain=len(E), feats=FEATS, C=C_PEN, buffer_m=BUF, areas=AREAS),
          open(OUTDIR + '/fit_meta.json', 'w'), indent=1)
print(); print(R.to_string())
