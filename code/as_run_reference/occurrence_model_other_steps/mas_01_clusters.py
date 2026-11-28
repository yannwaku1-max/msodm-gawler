"""22_MODEL_ASSESSMENT step 1 - recompute clusters and folds from the reconciled labels.

Single linkage on distinct sites in EPSG:9473. The 10 km parameter is RETAINED from
09_SPATIAL_VALIDATION; its stated basis is CORRECTED here (see CLUSTER_AND_FOLD_RECALCULATION.md).
Core (n=1) and expanded (n=9) sets are clustered separately. 5/25/50 km reported for sensitivity.
"""
import sys, os, json
sys.path.insert(0, os.path.expanduser('~/.local/lib/python3.10/site-packages'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mas_00_paths import *
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist, squareform

p = pd.read_csv(WORK + '/positives_raw.csv')
p = p.sort_values('easting_9473').reset_index(drop=True)
XY = p[['easting_9473', 'northing_9473']].values

def cluster_at(xy, thr_m):
    if len(xy) == 1:
        return np.array([1])
    Z = linkage(pdist(xy), method='single')
    return fcluster(Z, t=thr_m, criterion='distance')

rows, sens = [], []
for setname, mask in [('core', p.core_positive.values.astype(bool)),
                      ('expanded', p.expanded_positive.values.astype(bool))]:
    sub = p[mask].reset_index(drop=True)
    xy = sub[['easting_9473', 'northing_9473']].values
    for thr in [5000, 10000, 25000, 50000]:
        lab = cluster_at(xy, thr)
        sens.append(dict(label_set=setname, linkage_threshold_m=thr, n_sites=len(sub),
                         n_clusters=int(len(np.unique(lab))),
                         n_singleton_clusters=int(sum(1 for u in np.unique(lab) if (lab == u).sum() == 1)),
                         max_cluster_size=int(max((lab == u).sum() for u in np.unique(lab))),
                         cluster_composition='; '.join(
                             '{' + '|'.join(sorted(sub.site_name[lab == u])) + '}' for u in np.unique(lab))))
    # primary: 10 km
    lab = cluster_at(xy, 10000)
    order = {}
    # name clusters by descending size then westernmost, stable
    uniq = sorted(np.unique(lab), key=lambda u: (-(lab == u).sum(), xy[lab == u, 0].min()))
    pref = 'XC' if setname == 'core' else 'XE'
    for i, u in enumerate(uniq, 1):
        order[u] = f'{pref}{i:02d}'
    cen = {}
    for u in uniq:
        m = lab == u
        cen[order[u]] = xy[m].mean(axis=0)
    for u in uniq:
        m = lab == u
        cid = order[u]
        names = sorted(sub.site_name[m])
        inner = 0.0 if m.sum() == 1 else float(squareform(pdist(xy[m])).max())
        # nearest other cluster, min inter-site (single-linkage) separation
        best, bestid = np.inf, ''
        for v in uniq:
            if v == u: continue
            d = float(np.min(np.sqrt(((xy[m][:, None, :] - xy[lab == v][None, :, :]) ** 2).sum(-1))))
            if d < best: best, bestid = d, order[v]
        rows.append(dict(
            label_set=setname, cluster_id=cid, n_sites=int(m.sum()),
            site_names='|'.join(names),
            centroid_x_9473=round(float(cen[cid][0]), 2), centroid_y_9473=round(float(cen[cid][1]), 2),
            max_internal_separation_m=round(inner, 1),
            nearest_other_cluster_id=bestid,
            nearest_other_cluster_min_site_separation_m=(None if not np.isfinite(best) else round(best, 1)),
            n_core_positive=int(sub.core_positive[m].astype(bool).sum()),
            n_expanded_positive=int(sub.expanded_positive[m].astype(bool).sum()),
            n_sites_inside_competition_feature0=int((sub.spatial_scope[m] == 'inside_competition_area_feature0').sum()),
            age_classes_present='|'.join(sorted(set(sub.timing_age_class[m]))),
            iron_oxide_facies='|'.join(sorted(set(sub.facies_iron_oxide[m]))),
            n_type_timing_disagreement=int(sub.type_timing_disagreement[m].astype(bool).sum()),
            reviewer_approval_of_member_labels='pending for every member site; no individual label is approved',
            clustering_rule='single linkage on distinct sites in EPSG:9473 at 10 km; one row per site in IOCG_LABEL_REGISTER_v2.csv, no record duplicates present in the reconciled register',
            distance_parameter_basis='10 km RETAINED from 09_SPATIAL_VALIDATION; basis corrected - see CLUSTER_AND_FOLD_RECALCULATION.md s2. The superseded justification ("ODBC and Prominent Hill both 5-10 km across") does not reproduce and is withdrawn.',
            v1_cluster_ids_of_members='|'.join(sorted(set(sub.cluster_id_v1_context_only[m].astype(str))))))
    sub2 = sub.copy(); sub2['cluster_id'] = [order[u] for u in lab]; sub2['label_set'] = setname
    sub2.to_csv(WORK + f'/sites_clustered_{setname}.csv', index=False)

cr = pd.DataFrame(rows)
cr.to_csv(OUT + '/CLUSTER_REGISTER_v2.csv', index=False)
pd.DataFrame(sens).to_csv(WORK + '/cluster_linkage_sensitivity.csv', index=False)
print(cr[['label_set','cluster_id','n_sites','site_names','max_internal_separation_m','nearest_other_cluster_id','nearest_other_cluster_min_site_separation_m']].to_string())
print()
print(pd.DataFrame(sens).to_string())
