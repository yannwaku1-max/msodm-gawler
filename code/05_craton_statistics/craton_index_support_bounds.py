"""Craton-scale statistics quoted in the MSODM paper (5 km craton grid, onshore cells). Read-only on project data."""
import os, sys, numpy as np, pandas as pd, geopandas as gpd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); from repo_paths import *
from scipy.spatial import cKDTree
st = pd.read_parquet(STACK)
b = pd.read_parquet(os.path.join(DATA, "21_BASELINE", "baseline_percentiles_craton_5km.parquet"))
d = st[["cell_id","x_centroid_9473","y_centroid_9473","onshore_GSHHG"]].merge(b, on="cell_id")
on = d[d.onshore_GSHHG_x == 1].copy() if "onshore_GSHHG_x" in d else d[d.onshore_GSHHG == 1].copy()
print("onshore cells", len(on), "area km2", len(on)*25)
# --- basement-intersecting drillholes (state depth-to-basement compilation)
h = pd.read_csv(os.path.join(DATA, "basement_top_points.csv"))
g = gpd.GeoDataFrame(h, geometry=gpd.points_from_xy(h.Lon, h.Lat), crs="EPSG:7844").to_crs(CRS)
hx, hy = g.geometry.x.values, g.geometry.y.values
cx, cy = on.x_centroid_9473.values, on.y_centroid_9473.values
# cell containing each hole
col = np.round((hx - cx.min())/5000).astype(int); row = np.round((hy - cy.min())/5000).astype(int)
key_h = set(zip(col, row)); key_c = list(zip(np.round((cx-cx.min())/5000).astype(int), np.round((cy-cy.min())/5000).astype(int)))
has = np.array([k in key_h for k in key_c])
tree = cKDTree(np.c_[hx, hy]); dist, _ = tree.query(np.c_[cx, cy])
print("holes total", len(h), "cover median/p90 (m)", h.Cover_Thickness_m.median(), h.Cover_Thickness_m.quantile(.9))
print("onshore cells with >=1 basement-intersecting hole: %d (%.2f%%)" % (has.sum(), 100*has.mean()))
for r in (5000, 10000, 25000):
    print("cells with centre farther than %d km from any basement hole: %.2f%%" % (r/1000, 100*(dist > r).mean()))
print("median distance cell centre to nearest basement hole (km): %.1f" % (np.median(dist)/1000))
on["has_bh"] = has; on["dist_bh_km"] = dist/1000
# --- support strata and bounds of the craton index
F = on.F_baseline_ordinal_index.values; W = on.support_weight_informed.values
on["L"] = F*W; on["U"] = F*W + 1 - W
print("F quantiles", np.round(np.quantile(F, [0, .25, .5, .75, 1]), 3))
print(on.support_weight_informed.value_counts().sort_index().to_frame("cells").assign(pct=lambda t: 100*t.cells/len(on)).round(2))
for k in ("C_K1","C_K2","C_K4","C_K6"): print(k, "observed in", on[k].notna().sum(), "cells = %.1f%%" % (100*on[k].notna().mean()))
# --- pairwise separability: equal W and non-overlapping [L,U]
tot_pairs = len(on)*(len(on)-1)//2; sep = 0; same = 0
for w, q in on.groupby("support_weight_informed"):
    f = np.sort(q.F_baseline_ordinal_index.values); n = len(f); same += n*(n-1)//2
    thr = (1-w)/w   # |dF| must exceed this
    j = np.searchsorted(f, f + thr, side="right"); s = int((n - j).sum()); sep += s
    print("W=%.2f n=%d threshold dF>%.3f separable pairs %d" % (w, n, thr, s))
print("pairs total %d; same-support %d (%.1f%%); separable %d (%.4f%% of all pairs)" % (tot_pairs, same, 100*same/tot_pairs, sep, 100*sep/tot_pairs))
# --- top 5 % of F: support composition
top = on[on.percentile_within_grid_onshore >= 0.95]
print("top 5%% cells %d; W composition:" % len(top)); print((top.support_weight_informed.value_counts(normalize=True).sort_index()*100).round(1))
print("top-5%% cells with basement hole in cell: %.2f%%; farther than 10 km from one: %.1f%%" % (100*top.has_bh.mean(), 100*(top.dist_bh_km > 10).mean()))
# --- the nine deposits on the index
lab = pd.read_csv(os.path.join(R, "LABEL_AND_FOLD_TABLE.csv"))
m = lab.merge(on, left_on="cell_id_craton_5km", right_on="cell_id", how="left")
out = m[["site_name","cluster_id","F_baseline_ordinal_index","percentile_within_grid_onshore","support_weight_informed","L","U","dist_bh_km","baseline_percentile","ml_percentile"]].round(4)
print(out.to_string())
on[["cell_id","x_centroid_9473","y_centroid_9473","F_baseline_ordinal_index","support_weight_informed","L","U","percentile_within_grid_onshore","has_bh","dist_bh_km"]].to_parquet(os.path.join(OUTDIR, "craton_index_support.parquet"))
out.to_csv(os.path.join(OUTDIR, "deposits_on_craton_index.csv"), index=False)
