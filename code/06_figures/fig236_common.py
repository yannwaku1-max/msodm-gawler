"""Helpers shared by fig2_framework.py, fig3_observation.py, fig6_favourability.py.
Reads only; all layers are taken in the CRS declared by the file and reprojected to EPSG:9473."""
import os, numpy as np, pandas as pd, geopandas as gpd
import matplotlib.patheffects as pe
import mapstyle as ms

PKG = os.path.join(ms.S2, "21_ML_OCCURRENCE_MODELLING_v2", "31_FINAL_PACKAGE_v2", "data")
LABELS = os.path.join(ms.S2, "21_ML_OCCURRENCE_MODELLING_v2", "09_ML_AUDIT", "REPRODUCIBILITY_PACKAGE",
                      "LABEL_AND_FOLD_TABLE.csv")
DEPOSITS = os.path.join(PKG, "02_geology_chronology", "local_deposits.gpkg")
AUS = os.path.join(ms.S2, "17_GEOPHYSICS_ACQUISITION_v1", "boundaries", "GSHHG_land_f_australia_EPSG4326.geojson")
PERCELL = os.path.join(ms.S2, "24_PROXY_INTEGRATION_AND_INFLUENCE_v3", "TABLES", "percell_index_v3_2p5km.parquet")
BLUE = "#0b3d91"

def halo(w=1.6, c="white"):
    return [pe.withStroke(linewidth=w, foreground=c)]

def nice(name):
    return " ".join(w.capitalize() for w in name.split())

def iocg9():
    """The nine IOCG sites used to fit the occurrence model (authoritative label table, EPSG:9473 columns)."""
    t = pd.read_csv(LABELS)[["site_name", "easting_EPSG9473", "northing_EPSG9473"]]
    t.columns = ["name", "x", "y"]
    t["label"] = t["name"].map(nice)
    assert len(t) == 9
    return t

def context_deposits():
    """Context deposits from the SARIG mines and mineral occurrences layer (declared CRS EPSG:7853),
    de-duplicated on MINERAL_DEPOSIT_NO, one point per deposit."""
    want = {5136: ("Moonta", "cuau"), 7300: ("Wallaroo", "cuau"), 3024: ("Wirrda Well", "barren"),
            3046: ("Challenger", "au"), 399: ("Tarcoola", "au"), 3129: ("Tunkillia", "au")}
    d = gpd.read_file(DEPOSITS, layer="mines_and_mineral_occurrences_all", columns=["MINERAL_DEPOSIT_NO", "DEPOSIT_NAME"])
    assert d.crs.to_epsg() == 7853, d.crs
    d = d[d["MINERAL_DEPOSIT_NO"].isin(list(want))].drop_duplicates("MINERAL_DEPOSIT_NO").to_crs(ms.CRS)
    d["label"] = d["MINERAL_DEPOSIT_NO"].map(lambda k: want[k][0])
    d["cls"] = d["MINERAL_DEPOSIT_NO"].map(lambda k: want[k][1])
    d["x"] = d.geometry.x; d["y"] = d.geometry.y
    assert len(d) == 6, len(d)
    return d[["MINERAL_DEPOSIT_NO", "DEPOSIT_NAME", "label", "cls", "x", "y"]].reset_index(drop=True)

STAR_FC = "#f2c200"; STAR_LABEL = "IOCG deposit used to fit the occurrence model (n = 9)"
def stars(ax, t, s=30, s_od=70, fc=STAR_FC, ec="k", lw=0.4, z=40):
    od = t["name"].eq("OLYMPIC DAM")
    ax.scatter(t.x[~od], t.y[~od], marker="*", s=s, fc=fc, ec=ec, lw=lw, zorder=z)
    ax.scatter(t.x[od], t.y[od], marker="*", s=s_od, fc=fc, ec=ec, lw=lw, zorder=z+1)

def read_decimated(path, max_dim=1100):
    """Decimated read (nearest-neighbour subsampling, no smoothing) -> masked array, extent, crs."""
    import rasterio
    from rasterio.enums import Resampling
    with rasterio.open(path) as r:
        f = max(r.height, r.width) / max_dim
        h, w = int(round(r.height / f)), int(round(r.width / f))
        a = r.read(1, out_shape=(h, w), resampling=Resampling.nearest).astype("float32")
        nd = r.nodata; b = r.bounds; crs = r.crs; res = r.res
    a = np.ma.masked_where((a == nd) | ~np.isfinite(a), a)
    return a, (b.left, b.right, b.bottom, b.top), crs, res, (h, w)

def small_scale_bar(ax, length_km=200, loc=(0.05, 0.04), frame=ms.FRAME, fs=5.5):
    """Scale bar for small panels: end labels only (the mapstyle bar's three labels collide below ~60 mm width)."""
    from matplotlib.patches import Rectangle
    w = frame[1]-frame[0]; h = frame[3]-frame[2]
    x0 = frame[0]+loc[0]*w; y0 = frame[2]+loc[1]*h; L = length_km*1000; t = 0.009*h
    ax.add_patch(Rectangle((x0, y0), L/2, t, fc="k", ec="k", lw=0.4, zorder=50))
    ax.add_patch(Rectangle((x0+L/2, y0), L/2, t, fc="w", ec="k", lw=0.4, zorder=50))
    ax.text(x0, y0+t*1.7, "0", ha="center", va="bottom", fontsize=fs, zorder=50, path_effects=halo(1.2))
    ax.text(x0+L, y0+t*1.7, f"{length_km} km", ha="center", va="bottom", fontsize=fs, zorder=50, path_effects=halo(1.2))
