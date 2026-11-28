"""Figure 4 (revision 3, drafted journal style) - how the craton is observed: basement-reaching drillholes, magnetics, gravity.
Three whole-craton maps (EPSG:9473, frame gm.FRAME), explanation strip below. Flat classes only; no colour bars."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd, geopandas as gpd, matplotlib.pyplot as plt
import geomap as gm, mapstyle as ms, fig236_common as cm, ab_common as ab

gm.setup(); FR = gm.FRAME
fig, axs, sx, FW, FH = ab.three_panels(22.0)

# ---------------- A. drillholes that reach basement, four classes of cover thickness
ax = axs[0]; ab.panel_frame(ax, 0, "A")
d = pd.read_csv(os.path.join(ms.S2, "28_LEAPFROG_3D_v1", "02_SURFACE_POINTS", "basement_top_points.csv"), usecols=["Lon", "Lat", "Cover_Thickness_m"])
g = gpd.GeoDataFrame(d, geometry=gpd.points_from_xy(d.Lon, d.Lat), crs="EPSG:7844").to_crs(gm.CRS)      # Lon/Lat declared GDA2020
d["x"] = g.geometry.x; d["y"] = g.geometry.y
inf = d[(d.x >= FR[0]) & (d.x <= FR[1]) & (d.y >= FR[2]) & (d.y <= FR[3]) & d.Cover_Thickness_m.notna()].copy()
gi = gpd.GeoDataFrame(inf, geometry=gpd.points_from_xy(inf.x, inf.y), crs=gm.CRS)
inf["in_craton"] = gi.within(ms.craton().geometry.union_all()).values
D_B = [-np.inf, 10, 50, 200, np.inf]; D_L = ["< 10 m", "10–50 m", "50–200 m", "> 200 m"]
D_C = ["#f2c84b", "#e8842c", "#b03a2e", "#2b3a7a"]; D_S = [1.0, 1.6, 2.4, 3.4]
inf["cls"] = np.digitize(inf.Cover_Thickness_m, D_B[1:-1], right=False)       # 0: <10, 1: 10-<50, 2: 50-<200, 3: >=200
print(f"A: holes in file {len(d)}; with cover thickness inside frame {len(inf)}; inside craton outline {int(inf.in_craton.sum())}; "
      f"cover thickness range in frame {inf.Cover_Thickness_m.min():.1f}..{inf.Cover_Thickness_m.max():.1f} m")
for k in range(4):
    q = inf[inf.cls == k]
    ax.scatter(q.x, q.y, s=D_S[k], marker="o", facecolor=D_C[k], edgecolor="none", zorder=8+k, rasterized=True)
    print(f"   class {D_L[k]:9s}: in frame {len(q):6d}, inside craton outline {int(q.in_craton.sum()):6d}")
ab.overlays(ax, faults=False); ab.furniture(ax)

def classes(v, pcts, step):
    p = np.percentile(v, pcts); b = [float(np.round(x/step)*step) for x in p]; return p, b
def read(path, scale=1.0):
    a, ext, crs, res, shp = cm.read_decimated(path, 1400); assert crs.to_epsg() == 9473
    a = np.ma.filled(a.astype("float32"), np.nan)*scale
    m = ab.craton_mask(a.shape, ext) & np.isfinite(a)
    ny, nx = a.shape; xs = ext[0]+(np.arange(nx)+0.5)*(ext[1]-ext[0])/nx; ys = ext[3]-(np.arange(ny)+0.5)*(ext[3]-ext[2])/ny
    fm = np.outer((ys >= FR[2]) & (ys <= FR[3]), (xs >= FR[0]) & (xs <= FR[1])) & np.isfinite(a)
    return a, ext, m, fm, res, shp
PCT = [10, 35, 65, 90]

# ---------------- B. reduced-to-pole TMI, five flat classes
ax = axs[1]; ab.panel_frame(ax, 1, "B")
a, ext, m, fm, res, shp = read(os.path.join(cm.PKG, "03_geophysics_observed", "KAT_RTP_TMI_CRATON_800M_9473.tif"))
p, T_B = classes(a[m], PCT, 50.0)
print(f"B: CRS EPSG:9473, native cell {res}, decimated read {shp}; valid cells in frame {int(fm.sum())}, inside craton outline {int(m.sum())}; "
      f"in-craton percentiles 10/35/65/90 = {np.round(p, 1).tolist()} nT -> breaks {T_B} nT; in-craton range {a[m].min():.0f}..{a[m].max():.0f} nT")
bb = [-1e9]+T_B+[1e9]; print("   in-craton cells per class", [int(((a[m] >= lo) & (a[m] < hi)).sum()) for lo, hi in zip(bb[:-1], bb[1:])])
gm.classed_raster(ax, a, ext, bb, gm.DIV5); ax.set_xlim(FR[0], FR[1]); ax.set_ylim(FR[2], FR[3])
ms.land().boundary.plot(ax=ax, color="#4d4d4d", linewidth=0.35, zorder=14)
ab.overlays(ax); ab.furniture(ax)

# ---------------- C. complete Bouguer anomaly (um s-2 / 10 = mGal), five flat classes
ax = axs[2]; ab.panel_frame(ax, 2, "C")
a, ext, m, fm, res, shp = read(os.path.join(cm.PKG, "03_geophysics_observed", "GRV_CBA_CRATON_400M_9473_ONSHORE.tif"), 0.1)
p, G_B = classes(a[m], PCT, 5.0)
print(f"C: CRS EPSG:9473, native cell {res}, decimated read {shp}; valid cells in frame {int(fm.sum())}, inside craton outline {int(m.sum())}; "
      f"in-craton percentiles 10/35/65/90 = {np.round(p, 1).tolist()} mGal -> breaks {G_B} mGal; in-craton range {a[m].min():.0f}..{a[m].max():.0f} mGal")
bb = [-1e9]+G_B+[1e9]; print("   in-craton cells per class", [int(((a[m] >= lo) & (a[m] < hi)).sum()) for lo, hi in zip(bb[:-1], bb[1:])])
gm.classed_raster(ax, a, ext, bb, gm.SEQ_COOL); ax.set_xlim(FR[0], FR[1]); ax.set_ylim(FR[2], FR[3])
ab.overlays(ax); ab.furniture(ax)

# ---------------- explanation strip
def f(v): return ("%d" % v).replace("-", "−")
def labs(b): return ["< "+f(b[0])]+[f(b[i])+" to "+f(b[i+1]) for i in range(3)]+["> "+f(b[3])]
x = 0.0; ab.head(sx, x, 1.5, "Cover thickness at drillholes")
ab.note(sx, x, 4.6, "that reach basement")
for k in range(4): ab.dsample(sx, x+(k % 2)*21, 8.4+(k//2)*3.9, D_L[k], size=D_S[k]*4, fc=D_C[k], ec="none", lw=0)
x = ab.PW+ab.GAP; ab.head(sx, x, 1.5, "Total magnetic intensity,")
ab.head(sx, x, 4.6, "reduced to pole (nT)")
for k, (c, s) in enumerate(zip(gm.DIV5, labs(T_B))): ab.swatch(sx, x+(k % 2)*27, 8.4+(k//2)*3.9, c, s)
x = 2*(ab.PW+ab.GAP); ab.head(sx, x, 1.5, "Bouguer gravity anomaly (mGal)")
for k, (c, s) in enumerate(zip(gm.SEQ_COOL, labs(G_B))): ab.swatch(sx, x+(k % 2)*27, 5.3+(k//2)*3.9, c, s)
ab.lsample(sx, 0, 16.6, "Limit of the Gawler Craton", color=gm.INK, lw=1.0, ls=(0, (4, 1.5)))
ab.dsample(sx, 0, 20.5, "Iron oxide Cu–Au deposit")
ab.lsample(sx, 2*(ab.PW+ab.GAP), 17.4, "First-order fault or shear zone (b, c)", color="#555555", lw=0.5)
gm.save(fig, "fig4_observation"); print("figure %.0f x %.0f mm" % (FW, FH))
