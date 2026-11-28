"""Common cartographic style for the MSODM paper craton-scale figures.
All maps: EPSG:9473 (GDA2020 Australian Albers), axes in km, Frame A.
Import: sys.path.insert(0, <this dir>); import mapstyle as ms
"""
import os, numpy as np, geopandas as gpd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrow
ROOT = os.environ.get("MSODM_PROJECT_ROOT", os.path.join(os.environ.get("HOME", ""), "mnt", "NGEA competiton"))   # folder holding the source geodata (docs/DATA_SOURCES.md)
S2 = os.path.join(ROOT, "NGEA_GEOLOGICAL_STAGE2_v1")
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "outputs", "figures"); os.makedirs(OUT, exist_ok=True)
CRS = "EPSG:9473"
FRAME = (-320000, 670000, -3960000, -2845000)   # xmin, xmax, ymin, ymax (m) - whole Gawler Craton
MM = 1/25.4
FULL_W = 180*MM      # full page width, inches
SEA = "#e8eef3"; LAND = "#f7f6f2"; CRATON_EDGE = "#222222"
M4 = os.path.join(S2, "18_MODULE4_REGIONAL_TO_NGEA_GEOLOGY_v1", "20_GPKG", "MODULE4_REGIONAL_EPSG9473.gpkg")
M25 = os.path.join(S2, "25_TOP5_TARGETS_AND_PROSPECTIVITY_v1", "GIS", "01_GEOPACKAGE", "M25_TOP5_EPSG9473.gpkg")
LANDFILE = os.path.join(S2, "17_GEOPHYSICS_ACQUISITION_v1", "boundaries", "GSHHG_land_f_gawler_region_EPSG4326.geojson")
CRATON_GDB = os.path.join(ROOT, "Geology", "gawler_craton_outline_GDA2020_gdb", "gawler_craton_outline.gdb")

def setup():
    mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.labelsize": 7,
        "axes.titlesize": 8, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
        "axes.linewidth": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none", "figure.dpi": 150,
        "savefig.dpi": 400, "mathtext.default": "regular"})

_cache = {}
def land():
    if "land" not in _cache:
        g = gpd.read_file(LANDFILE).to_crs(CRS)
        _cache["land"] = g
    return _cache["land"]
def craton():
    if "craton" not in _cache:
        _cache["craton"] = gpd.read_file(CRATON_GDB, layer="Gawler_Craton_Outline").to_crs(CRS)
    return _cache["craton"]
def competition():
    if "comp" not in _cache:
        _cache["comp"] = gpd.read_file(M25, layer="competition_boundary").to_crs(CRS)
    return _cache["comp"]
def first_order_faults():
    """First-order FAULTS only (drops domain-envelope and compilation-limit lines)."""
    if "fo" not in _cache:
        g = gpd.read_file(M4, layer="04_structure_hierarchy__first_order")
        k = g["structure_kind"].astype(str).str.lower()
        g = g[~(k.str.contains("envelope") | k.str.contains("compilation limit"))]
        _cache["fo"] = g
    return _cache["fo"]

def km(ax):
    f = mpl.ticker.FuncFormatter(lambda v, p: f"{v/1000:.0f}")
    ax.xaxis.set_major_formatter(f); ax.yaxis.set_major_formatter(f)
    ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(200000))
    ax.yaxis.set_major_locator(mpl.ticker.MultipleLocator(200000))

def basemap(ax, frame=FRAME, land_fill=True, craton_outline=True, footprint=False, labels="both",
            scalebar=True, north=True, sb_len_km=200, zorder_land=0):
    """Draw sea, land, optional craton outline / assessment footprint, km ticks, scale bar, north arrow."""
    ax.set_facecolor(SEA)
    if land_fill:
        land().plot(ax=ax, facecolor=LAND, edgecolor="#8a8a8a", linewidth=0.3, zorder=zorder_land)
    if craton_outline:
        craton().boundary.plot(ax=ax, color=CRATON_EDGE, linewidth=0.9, zorder=20)
    if footprint:
        competition().boundary.plot(ax=ax, color="#0b3d91", linewidth=0.8, linestyle=(0, (4, 2)), zorder=21)
    ax.set_xlim(frame[0], frame[1]); ax.set_ylim(frame[2], frame[3]); ax.set_aspect("equal")
    km(ax)
    ax.tick_params(length=2, width=0.5, direction="out")
    if labels in ("both", "x"): ax.set_xlabel("Easting (km)")
    else: ax.set_xticklabels([])
    if labels in ("both", "y"): ax.set_ylabel("Northing (km)")
    else: ax.set_yticklabels([])
    if scalebar: scale_bar(ax, frame, sb_len_km)
    if north: north_arrow(ax, frame)

def scale_bar(ax, frame=FRAME, length_km=200, loc=(0.05, 0.035)):
    w = frame[1]-frame[0]; h = frame[3]-frame[2]
    x0 = frame[0]+loc[0]*w; y0 = frame[2]+loc[1]*h; L = length_km*1000; t = 0.008*h
    ax.add_patch(Rectangle((x0, y0), L/2, t, fc="k", ec="k", lw=0.4, zorder=50))
    ax.add_patch(Rectangle((x0+L/2, y0), L/2, t, fc="w", ec="k", lw=0.4, zorder=50))
    for d, s in ((0, "0"), (L/2, f"{length_km//2}"), (L, f"{length_km} km")):
        ax.text(x0+d, y0+t*1.6, s, ha="center", va="bottom", fontsize=5.5, zorder=50)

def north_arrow(ax, frame=FRAME, loc=(0.94, 0.875)):
    """Grid north of EPSG:9473; true north deviates by < 3 degrees across the frame."""
    w = frame[1]-frame[0]; h = frame[3]-frame[2]
    x = frame[0]+loc[0]*w; y = frame[2]+loc[1]*h
    ax.annotate("", xy=(x, y+0.055*h), xytext=(x, y), arrowprops=dict(arrowstyle="-|>", lw=0.8, color="k", shrinkA=0, shrinkB=0), zorder=50)
    ax.text(x, y+0.06*h, "N", ha="center", va="bottom", fontsize=7, fontweight="bold", zorder=50)

def panel_letter(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="right", va="bottom")

def grid_image(ax, x, y, v, cell, cmap="viridis", vmin=None, vmax=None, norm=None, zorder=5, alpha=1.0):
    """Rasterise cell-centre points (x, y in m, regular lattice of size `cell`) and draw with imshow."""
    x = np.asarray(x); y = np.asarray(y); v = np.asarray(v, float)
    x0, x1, y0, y1 = x.min(), x.max(), y.min(), y.max()
    nx = int(round((x1-x0)/cell))+1; ny = int(round((y1-y0)/cell))+1
    a = np.full((ny, nx), np.nan)
    a[np.round((y1-y)/cell).astype(int), np.round((x-x0)/cell).astype(int)] = v
    return ax.imshow(np.ma.masked_invalid(a), extent=(x0-cell/2, x1+cell/2, y0-cell/2, y1+cell/2), cmap=cmap,
                     vmin=vmin, vmax=vmax, norm=norm, interpolation="nearest", zorder=zorder, alpha=alpha)

def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight", facecolor="white")
    print("saved", name)
