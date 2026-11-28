"""22_MODEL_ASSESSMENT step 3 - SPATIAL_FOLD_REGISTER_v2.csv and the estimability arithmetic.
Geological clusters are preserved intact across folds. No fold is scored here."""
import sys, os, json
sys.path.insert(0, os.path.expanduser('~/.local/lib/python3.10/site-packages'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mas_00_paths import *
import numpy as np, pandas as pd

mp  = pd.read_csv(WORK + '/site_cell_map.csv')
sx  = pd.read_csv(WORK + '/sites_clustered_expanded.csv')
dom = {}
for g in GRIDS:
    d = pd.read_parquet(MOD + f'/20_PREDICTORS/predictor_stack_{g}.parquet',
                        columns=['cell_id','onshore_GSHHG','in_competition_area'])
    dom[g] = dict(n_cells=len(d), n_onshore=int(d.onshore_GSHHG.astype(bool).sum()),
                  n_competition=int(d.in_competition_area.astype(bool).sum()))
print(json.dumps(dom, indent=1))

BUF = 25000.0   # primary exclusion buffer, see CLUSTER_AND_FOLD_RECALCULATION.md s4
rows, arith = [], []

for setname in ['core', 'expanded']:
    sites = pd.read_csv(WORK + f'/sites_clustered_{setname}.csv')
    for g in GRIDS:
        m = mp[(mp.grid == g) & mp.site_falls_in_a_grid_cell & mp.site_name.isin(sites.site_name)]
        m = m[m.cell_onshore.astype(str) == 'True']
        if setname == 'core':
            m = m[m.core_positive.astype(bool)]
        clusters = sorted(m.cluster_id.unique())
        npos, ncl = len(m), len(clusters)
        ppf = [int((m.cluster_id == c).sum()) for c in clusters]
        if ncl < 2:
            rows.append(dict(label_set=setname, grid=g, fold_scheme='F2v2_leave_one_cluster_out',
                scheme_parameter='single linkage 10 km; 25 km training-exclusion buffer',
                fold_id='NOT_CONSTRUCTIBLE', held_out_cluster_id='n/a', held_out_sites='n/a',
                n_positive_sites_held_out=0, n_clusters_in_training=0, n_positive_sites_in_training=0,
                single_positive_fold=False, n_domain_cells=dom[g]['n_onshore'],
                note=f'{npos} positive site(s) in {ncl} cluster(s) have a cell on this grid. '
                     f'Leave-one-cluster-out needs >=2 clusters: holding out the only cluster leaves '
                     f'ZERO positives in training. Not constructible.'))
        else:
            for c in clusters:
                held = m[m.cluster_id == c]
                rows.append(dict(label_set=setname, grid=g, fold_scheme='F2v2_leave_one_cluster_out',
                    scheme_parameter='single linkage 10 km; 25 km training-exclusion buffer',
                    fold_id=f'LOCO2_{setname}_{g}_{c}', held_out_cluster_id=c,
                    held_out_sites='|'.join(sorted(held.site_name)),
                    n_positive_sites_held_out=len(held),
                    n_clusters_in_training=ncl - 1,
                    n_positive_sites_in_training=npos - len(held),
                    single_positive_fold=bool(len(held) == 1),
                    n_domain_cells=dom[g]['n_onshore'],
                    note='geological cluster held out intact; all cells within 25 km of any held-out '
                         'site are removed from the training background as well as from training presences'))
        arith.append(dict(label_set=setname, grid=g,
            n_positive_sites_with_a_cell=npos, n_clusters_with_a_cell=ncl,
            positives_per_cluster=';'.join(map(str, ppf)),
            n_loco_folds=(0 if ncl < 2 else ncl),
            n_single_positive_folds=(0 if ncl < 2 else sum(1 for v in ppf if v == 1)),
            fraction_single_positive_folds=(None if ncl < 2 else round(sum(1 for v in ppf if v == 1)/ncl, 4)),
            min_positives_in_any_training_fold=(0 if ncl < 2 else int(npos - max(ppf))),
            max_free_parameters_supported_at_1_event_per_parameter=(0 if ncl < 2 else int(npos - max(ppf))),
            loco_constructible=bool(ncl >= 2),
            n_domain_cells_onshore=dom[g]['n_onshore'],
            sd_of_single_positive_fold_rank='0.2887 = sqrt(1/12), the SD of a uniform rank',
            pooled_se_if_folds_were_independent=(None if ncl < 2 else round(0.2887/np.sqrt(ncl), 4)),
            folds_are_not_independent=(None if ncl < 2 else
                f'each training set shares {ncl-1} of {ncl} clusters with every other; '
                'the effective number of independent replicates is below the fold count and is not estimated here')))

# F5 NGEA in/out, expanded, craton grid (the only grid carrying all nine)
mm = mp[(mp.grid == 'craton_5km') & mp.site_falls_in_a_grid_cell]
inn = mm[mm.cell_in_competition_area.astype(str) == 'True']
out = mm[mm.cell_in_competition_area.astype(str) == 'False']
for fid, held, tr in [('F5v2_NGEA_IN', inn, out), ('F5v2_NGEA_OUT', out, inn)]:
    rows.append(dict(label_set='expanded', grid='craton_5km', fold_scheme='F5v2_NGEA_area_holdout',
        scheme_parameter='competition extent feature 0', fold_id=fid,
        held_out_cluster_id='|'.join(sorted(held.cluster_id.unique())),
        held_out_sites='|'.join(sorted(held.site_name)),
        n_positive_sites_held_out=len(held), n_clusters_in_training=len(tr.cluster_id.unique()),
        n_positive_sites_in_training=len(tr), single_positive_fold=False,
        n_domain_cells=dom['craton_5km']['n_onshore'],
        note='reported for composition only; XE02 Oak Dam straddles the boundary (Oak Dam West inside, '
             'Oak Dam East outside), so this scheme SPLITS a geological cluster and is therefore NOT '
             'used for any evaluation in this module'))

fr = pd.DataFrame(rows); fr.to_csv(OUT + '/SPATIAL_FOLD_REGISTER_v2.csv', index=False)
ar = pd.DataFrame(arith); ar.to_csv(WORK + '/estimability_arithmetic.csv', index=False)
json.dump(dict(domains=dom, buffer_m=BUF), open(WORK+'/domains.json','w'), indent=1)
print(); print(ar.to_string())
print(); print(fr[fr.label_set=='expanded'][['grid','fold_id','held_out_sites','n_positive_sites_held_out','n_clusters_in_training','n_positive_sites_in_training','single_positive_fold']].to_string())
