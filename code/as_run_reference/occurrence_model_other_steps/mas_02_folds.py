"""22_MODEL_ASSESSMENT step 2 - fold composition from the recomputed clusters, and the
site->cell mapping on each grid. No fold is scored here."""
import sys, os, json
sys.path.insert(0, os.path.expanduser('~/.local/lib/python3.10/site-packages'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mas_00_paths import *
import numpy as np, pandas as pd

sx = pd.read_csv(WORK + '/sites_clustered_expanded.csv')
sc = pd.read_csv(WORK + '/sites_clustered_core.csv')

# ---- site -> cell on each grid (nearest cell centre; cell must exist in the stack) ----
maprows = []
for g in GRIDS:
    d = pd.read_parquet(MOD + f'/20_PREDICTORS/predictor_stack_{g}.parquet',
                        columns=['cell_id','cell_size_m','x_centroid_9473','y_centroid_9473',
                                 'in_competition_area','in_craton','onshore_GSHHG'])
    cs = float(d.cell_size_m.iloc[0])
    gx = d.x_centroid_9473.values; gy = d.y_centroid_9473.values
    for _, r in sx.iterrows():
        dd = np.hypot(gx - r.easting_9473, gy - r.northing_9473)
        j = int(np.argmin(dd))
        inside = dd[j] <= (cs * 0.7071)   # within the nearest cell's footprint
        maprows.append(dict(grid=g, cell_size_m=cs, site_name=r.site_name, cluster_id=r.cluster_id,
                            core_positive=bool(r.core_positive), expanded_positive=bool(r.expanded_positive),
                            cell_id=(str(d.cell_id.iloc[j]) if inside else None),
                            dist_to_nearest_cell_centre_m=round(float(dd[j]), 1),
                            site_falls_in_a_grid_cell=bool(inside),
                            cell_onshore=(bool(d.onshore_GSHHG.iloc[j]) if inside else None),
                            cell_in_competition_area=(bool(d.in_competition_area.iloc[j]) if inside else None),
                            cell_in_craton=(bool(d.in_craton.iloc[j]) if inside else None)))
mp = pd.DataFrame(maprows)
mp.to_csv(WORK + '/site_cell_map.csv', index=False)
print(mp.to_string())
print()
for g in GRIDS:
    s = mp[mp.grid == g]
    print(g, 'sites with a cell:', int(s.site_falls_in_a_grid_cell.sum()), '/9',
          '| onshore:', int(s.cell_onshore.fillna(False).astype(bool).sum()),
          '| in competition area:', int(s.cell_in_competition_area.fillna(False).astype(bool).sum()))
