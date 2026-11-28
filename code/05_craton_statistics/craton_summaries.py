"""Supplementary craton statistics for the MSODM paper (read-only on project data)."""
import os, sys, numpy as np, pandas as pd, geopandas as gpd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); from repo_paths import *
W = DATA
on = pd.read_parquet(os.path.join(W, "craton_index_support.parquet"))
# 1. separability without the equal-support condition: pair (i,j) separable iff L_i > U_j or L_j > U_i
L = on.L.values; U = np.sort(on.U.values); n = len(on)
sep_any = int(np.searchsorted(U, L, side="left").sum())      # number of j with U_j < L_i, summed over i
tot = n*(n-1)//2
print("pairs %d; non-overlapping intervals (any support): %d = %.3f%%" % (tot, sep_any, 100*sep_any/tot))
# 2. share of onshore cells inside the modern airborne magnetic survey (cells where SC01 S_eff exceeds the gravity-only value)
s = pd.read_parquet(S_EFF, columns=["cell_id","scenario_id","S_eff"])
s1 = s[s.scenario_id=="SC01"].merge(on[["cell_id"]], on="cell_id")
floor = s1.S_eff.min(); print("SC01 floor", floor, "onshore cells", len(s1))
print("onshore cells with S_eff(SC01) > floor+0.3 (modern magnetics credited): %.1f%%" % (100*(s1.S_eff > floor+0.3).mean()))
print("onshore cells above floor at all: %.1f%%" % (100*(s1.S_eff > floor+1e-6).mean()))
for sc in ["SC01","SC03","SC06","SC04","SC05","SC07"]:
    q = s[s.scenario_id==sc].merge(on[["cell_id"]], on="cell_id").S_eff
    print(sc, "onshore mean %.4f median %.4f p10 %.4f p90 %.4f" % (q.mean(), q.median(), q.quantile(.1), q.quantile(.9)))
# 3. cover statistics of basement-reaching holes inside the craton outline
h = pd.read_csv(os.path.join(DATA, "basement_top_points.csv"))
g = gpd.GeoDataFrame(h, geometry=gpd.points_from_xy(h.Lon, h.Lat), crs="EPSG:7844").to_crs(CRS)
_c = gpd.read_file(os.path.join(DATA, "gawler_craton_outline_EPSG9473.geojson")).set_crs(CRS, allow_override=True); cr = _c.union_all() if hasattr(_c, "union_all") else _c.unary_union
inside = g[g.within(cr)]
print("holes inside craton outline: %d; cover median %.1f m, p75 %.1f, p90 %.1f, share > 100 m %.1f%%, > 300 m %.1f%%" % (len(inside), inside.Cover_Thickness_m.median(), inside.Cover_Thickness_m.quantile(.75), inside.Cover_Thickness_m.quantile(.9), 100*(inside.Cover_Thickness_m>100).mean(), 100*(inside.Cover_Thickness_m>300).mean()))
# 4. top-5% vs all cells comparisons
top = on[on.percentile_within_grid_onshore >= 0.95]
print("W<=0.50 share: top5 %.1f%%, all %.1f%%" % (100*(top.support_weight_informed<=0.5).mean(), 100*(on.support_weight_informed<=0.5).mean()))
print(">10 km from basement hole: top5 %.1f%%, all %.1f%%" % (100*(top.dist_bh_km>10).mean(), 100*(on.dist_bh_km>10).mean()))
# 5. criterion scores at the nine deposits
b = pd.read_parquet(os.path.join(DATA, "21_BASELINE", "baseline_percentiles_craton_5km.parquet"))
lab = pd.read_csv(os.path.join(R, "LABEL_AND_FOLD_TABLE.csv"))
m = lab.merge(b, left_on="cell_id_craton_5km", right_on="cell_id")
print(m[["site_name","C_K1","C_K2","C_K4","C_K6","s_A01","s_A03","s_A04","s_A06","s_D01","s_D02"]].round(2).to_string())
print("craton medians", b[b.onshore_GSHHG==1][["C_K1","C_K2","C_K4"]].median().round(2).to_dict())
