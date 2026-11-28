import os, time
import sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); from repo_paths import *
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.tree import DecisionTreeClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.neural_network import MLPClassifier

st = pd.read_parquet(M1 + '/20_PREDICTORS/predictor_stack_craton_5km.parquet')
bl = pd.read_parquet(M1 + '/21_BASELINE/baseline_percentiles_craton_5km.parquet')
d = st.merge(bl[['cell_id', 'F_baseline_ordinal_index']], on='cell_id', how='left')
d['B03_max'] = d[['B03_hiltaba_grv_exposed_frac', 'B03_hiltaba_grv_interpreted_frac']].max(axis=1)
d['A04_cls'] = d['A04_max_structural_rank'].astype(float) / 3.0
FEATS = ['A03_cba_mean_um_s2', 'A04_cls', 'B03_max']
ok = d.onshore_GSHHG.astype(bool) & d.F_baseline_ordinal_index.notna()
for f in FEATS: ok &= d[f].notna()
E = d[ok].reset_index(drop=True)
N = len(E); print('domain', N)
X = E[FEATS].values.astype(float)
EX, EY = E.x_centroid_9473.values, E.y_centroid_9473.values
cid2i = {c: i for i, c in enumerate(E.cell_id.values)}

lab = pd.read_csv(R + '/LABEL_AND_FOLD_TABLE.csv')
lab = lab[lab.eligibility_for_this_model.str.startswith('ELIGIBLE')].copy()
lab['ei'] = lab.cell_id_craton_5km.map(cid2i)
assert lab.ei.notna().all()
lab['ei'] = lab.ei.astype(int)
clusters = sorted(lab.cluster_id.unique())
BUF = 25000.0

def rank_std_fit(Xtr):
    edges = [np.sort(Xtr[:, k]) for k in range(Xtr.shape[1])]
    def apply(A):
        U = np.empty_like(A, dtype=float)
        for k in range(A.shape[1]):
            U[:, k] = np.searchsorted(edges[k], A[:, k], side='right') / len(edges[k])
        return U
    Utr = apply(Xtr); mu, sd = Utr.mean(0), Utr.std(0); sd[sd == 0] = 1.0
    return lambda A: (apply(A) - mu) / sd

MODELS = {
 'LOGISTIC  L2, C=0.25':   lambda: LogisticRegression(penalty='l2', C=0.25, solver='lbfgs', max_iter=5000, tol=1e-10),
 'REGRESSION TREE  depth 5': lambda: DecisionTreeClassifier(max_depth=5, random_state=0),
 'RANDOM FOREST  500 trees': lambda: RandomForestClassifier(n_estimators=500, random_state=0, n_jobs=4),
 'SVM  RBF kernel':         lambda: SVC(kernel='rbf', C=1.0, gamma='scale'),
 'NEURAL NET  1x8 hidden':  lambda: MLPClassifier(hidden_layer_sizes=(8,), max_iter=4000, random_state=0),
}

def complexity(name, m):
    if name.startswith('LOGISTIC'): return 4
    if name.startswith('REGRESSION'): return int(m.tree_.node_count)
    if name.startswith('RANDOM'): return int(sum(t.tree_.node_count for t in m.estimators_))
    if name.startswith('SVM'): return int(m.support_vectors_.shape[0])
    return int(sum(w.size for w in m.coefs_) + sum(b.size for b in m.intercepts_))

scores = {k: [] for k in MODELS}
rows = []
for c in clusters:
    held = lab[lab.cluster_id == c]
    hidx = held.ei.values
    dist = np.full(N, 1e18)
    for _, r in held.iterrows():
        dd = np.hypot(EX - r.easting_EPSG9473, EY - r.northing_EPSG9473)
        dist = np.minimum(dist, dd)
    drop = dist <= BUF
    tr = ~drop
    y = np.zeros(N); y[lab.ei.values] = 1.0
    ytr = y[tr]
    T = rank_std_fit(X[tr])
    Ztr, Zall = T(X[tr]), T(X)
    for name, mk in MODELS.items():
        t0 = time.time()
        m = mk().fit(Ztr, ytr)
        if hasattr(m, 'predict_proba') and not name.startswith('SVM'):
            sc = m.predict_proba(Zall)[:, 1]
        else:
            sc = m.decision_function(Zall)
        sc = np.asarray(sc, dtype=float)
        rk = sc.argsort().argsort() / (N - 1)
        pcts = rk[hidx]
        rows.append(dict(model=name, fold=c, n_train=int(tr.sum()), n_removed=int(drop.sum()),
                         n_pos_train=int(ytr.sum()), heldout_max=float(pcts.max()),
                         heldout_mean=float(pcts.mean()), complexity=complexity(name, m),
                         seconds=round(time.time() - t0, 2)))
        scores[name].append(sc)
    print('fold', c, 'done')

res = pd.DataFrame(rows)
summ = []
for name in MODELS:
    S = np.vstack(scores[name])
    rs = []
    for i in range(6):
        for j in range(i + 1, 6):
            rs.append(spearmanr(S[i], S[j]).statistic)
    sub = res[res.model == name]
    summ.append(dict(model=name,
                     heldout_mean_clusterMAX=round(sub.heldout_max.mean(), 4),
                     stability_median_rho=round(float(np.median(rs)), 4),
                     stability_min_rho=round(float(np.min(rs)), 4),
                     free_params_median=int(np.median(sub.complexity)),
                     needs_random_seed='no' if name.startswith(('LOGISTIC', 'SVM')) else 'yes'))
S = pd.DataFrame(summ)
print(S.to_string(index=False))
T = OUT + '/TABLES'
os.makedirs(T, exist_ok=True)
res.to_csv(T + '/POSTFREEZE_ALGORITHM_DEMONSTRATION_perfold.csv', index=False)
S.to_csv(T + '/POSTFREEZE_ALGORITHM_DEMONSTRATION_summary.csv', index=False)
np.save(os.path.join(OUTDIR, 'algorithm_scores.npy'), np.array([np.vstack(scores[k]) for k in MODELS]))
print('saved')
