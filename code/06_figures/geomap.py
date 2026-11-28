"""Journal geological-map style for the MSODM paper (hand-drafted Economic Geology look):
white land, thin black linework, flat pastel fills, latitude/longitude ticks on a neatline frame,
plain boxed-symbol explanation set beside the map, simple line scale bar and north arrow.
No matplotlib colour bars, no axis titles, no in-figure headings other than panel letters.
Import: sys.path.insert(0, <this dir>); import geomap as gm
"""
import os, numpy as np, geopandas as gpd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap, BoundaryNorm
from pyproj import Transformer
import mapstyle as ms            # paths and cached layers only
ROOT, S2, OUT, CRS, FRAME, M4, M25 = ms.ROOT, ms.S2, ms.OUT, ms.CRS, ms.FRAME, ms.M4, ms.M25
MM = 1/25.4
SEA = "#e3edf5"; LAND = "#ffffff"; INK = "#1a1a1a"; GREY = "#8c8c8c"
FS = 6.5             # body text of maps and explanations (pt)
# flat pastel unit colours
C_GRV = "#f6d9a6"; C_HILTABA = "#f4a6a0"; C_OLDER = "#e9e4ee"
DEP_FC = "#d7191c"   # IOCG deposit symbol (red dot, black rim)
# five-class sequential pastels (light to strong), colour-blind safe (yellow-orange-brown and blue-purple)
SEQ_WARM = ["#fff7e0", "#fde0a2", "#f9b45c", "#e07b2c", "#a94a16"]
SEQ_COOL = ["#f3f6fb", "#cfdcee", "#9db7dc", "#6488c1", "#2f5597"]
DIV5 = ["#5e7fb8", "#c3d0e6", "#f7f7f7", "#f3c49a", "#d2691e"]
_t_ll2xy = Transformer.from_crs("EPSG:7844", CRS, always_xy=True)
_t_xy2ll = Transformer.from_crs(CRS, "EPSG:7844", always_xy=True)

def setup():
    mpl.rcParams.update({"font.family": ["Liberation Sans", "Nimbus Sans", "DejaVu Sans"], "font.size": FS,
        "axes.linewidth": 0.7, "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.dpi": 400,
        "hatch.linewidth": 0.3, "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans",
        "mathtext.it": "Liberation Sans:italic", "mathtext.bf": "Liberation Sans:bold"})

def _edge_ticks(frame, step):
    """Positions where meridians cross the bottom edge and parallels cross the left edge of the frame."""
    x0, x1, y0, y1 = frame
    lon0, lat0 = _t_xy2ll.transform(x0, y0); lon1, lat1 = _t_xy2ll.transform(x1, y1)
    lons = np.arange(np.floor(min(lon0, lon1)/step)*step-2*step, max(lon0, lon1)+3*step, step)
    lats = np.arange(np.floor(min(lat0, lat1)/step)*step-2*step, max(lat0, lat1)+3*step, step)
    def cross(vals, is_lon, edge, lo, hi, const):
        out = []
        for v in vals:
            s = np.linspace(-45, -20, 2000) if is_lon else np.linspace(125, 145, 2000)
            xs, ys = (_t_ll2xy.transform(np.full_like(s, v), s) if is_lon else _t_ll2xy.transform(s, np.full_like(s, v)))
            a, b = (ys, xs) if edge in ("bottom", "top") else (xs, ys)       # a = coordinate fixed by the edge
            o = np.argsort(a); p = np.interp(const, a[o], b[o])
            if lo < p < hi: out.append((p, v))
        return out
    return {"bottom": cross(lons, True, "bottom", x0, x1, y0), "top": cross(lons, True, "top", x0, x1, y1),
            "left": cross(lats, False, "left", y0, y1, x0), "right": cross(lats, False, "right", y0, y1, x1)}

def frame(ax, frame=FRAME, step=2, labels=("bottom", "left"), fs=None, sea=True, land=True, coast=True):
    """Neatline frame with outward latitude/longitude ticks; no axis titles; sea tint and coastline."""
    fs = fs or FS-0.5
    ax.set_xlim(frame[0], frame[1]); ax.set_ylim(frame[2], frame[3]); ax.set_aspect("equal")
    ax.set_facecolor(SEA if sea else LAND)
    if land: ms.land().plot(ax=ax, facecolor=LAND, edgecolor="none", zorder=0)
    if coast: ms.land().boundary.plot(ax=ax, color=GREY, linewidth=0.35, zorder=30)
    t = _edge_ticks(frame, step)
    ax.set_xticks([p for p, _ in t["bottom"]]); ax.set_yticks([p for p, _ in t["left"]])
    ax.set_xticklabels([f"{v:.0f}°E" for _, v in t["bottom"]] if "bottom" in labels else [], fontsize=fs)
    ax.set_yticklabels([f"{abs(v):.0f}°S" for _, v in t["left"]] if "left" in labels else [], fontsize=fs)
    ax.tick_params(direction="out", length=2.5, width=0.6, pad=1.5, top=False, right=False)
    # ticks on top / right edges at their own crossing positions (unlabelled)
    L = 0.012*(frame[3]-frame[2])
    for p, _ in t["top"]: ax.plot([p, p], [frame[3], frame[3]-L], color=INK, lw=0.6, zorder=60, clip_on=False)
    for p, _ in t["right"]: ax.plot([frame[1], frame[1]-L], [p, p], color=INK, lw=0.6, zorder=60, clip_on=False)
    for s in ax.spines.values(): s.set_zorder(61)

def craton_outline(ax, lw=1.0, **k):
    ms.craton().boundary.plot(ax=ax, color=INK, linewidth=lw, zorder=k.pop("zorder", 25), **k)

def scale_bar(ax, length_km=200, loc=(0.06, 0.05), frame=FRAME, fs=None):
    """Thin line scale bar with end and mid ticks."""
    fs = fs or FS-0.5
    w = frame[1]-frame[0]; h = frame[3]-frame[2]; x0 = frame[0]+loc[0]*w; y0 = frame[2]+loc[1]*h; Lm = length_km*1000; t = 0.012*h
    ax.plot([x0, x0+Lm], [y0, y0], color=INK, lw=0.9, zorder=70, solid_capstyle="butt")
    for d in (0, Lm/2, Lm): ax.plot([x0+d, x0+d], [y0, y0+t], color=INK, lw=0.9, zorder=70)
    ax.text(x0, y0+t*1.5, "0", ha="center", va="bottom", fontsize=fs, zorder=70)
    ax.text(x0+Lm, y0+t*1.5, f"{length_km} km", ha="center", va="bottom", fontsize=fs, zorder=70)

def north_arrow(ax, loc=(0.93, 0.88), frame=FRAME, size=0.07, fs=None):
    fs = fs or FS+1
    w = frame[1]-frame[0]; h = frame[3]-frame[2]; x = frame[0]+loc[0]*w; y = frame[2]+loc[1]*h
    ax.annotate("", xy=(x, y+size*h), xytext=(x, y), arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.5", lw=0.9, color=INK), zorder=70)
    ax.text(x, y+size*h*1.05, "N", ha="center", va="bottom", fontsize=fs, fontweight="bold", zorder=70)

def panel_letter(ax, s, loc=(0.035, 0.955)):
    """Lowercase panel letter (journal style) inside the top-left corner, on a white square."""
    ax.text(loc[0], loc[1], s.lower(), transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="top", zorder=80,
            bbox=dict(boxstyle="square,pad=0.25", fc="white", ec=INK, lw=0.6))

def deposits(ax, x, y, size=16, fc=DEP_FC, marker="o", zorder=40, **k):
    return ax.scatter(x, y, s=size, marker=marker, facecolor=fc, edgecolor=INK, linewidth=0.5, zorder=zorder, **k)

def label(ax, x, y, s, dx=0, dy=0, bold=False, italic=False, fs=None, ha="left", va="center", leader=False, color=INK, rot=0, halo=True, zorder=45):
    import matplotlib.patheffects as pe
    kw = dict(fontsize=fs or FS, fontweight="bold" if bold else "normal", fontstyle="italic" if italic else "normal",
              ha=ha, va=va, color=color, rotation=rot, zorder=zorder)
    if halo: kw["path_effects"] = [pe.withStroke(linewidth=1.6, foreground="white")]
    if leader: ax.plot([x, x+dx], [y, y+dy], color=INK, lw=0.4, zorder=zorder-1)
    return ax.text(x+dx, y+dy, s, **kw)

def classed_grid(ax, x, y, v, cell, bounds, colors, zorder=5):
    """Draw a regular grid as flat colour classes (no continuous ramp). bounds has len(colors)+1 edges."""
    x = np.asarray(x); y = np.asarray(y); v = np.asarray(v, float)
    x0, x1, y0, y1 = x.min(), x.max(), y.min(), y.max()
    nx = int(round((x1-x0)/cell))+1; ny = int(round((y1-y0)/cell))+1
    a = np.full((ny, nx), np.nan); a[np.round((y1-y)/cell).astype(int), np.round((x-x0)/cell).astype(int)] = v
    cmap = ListedColormap(colors); norm = BoundaryNorm(bounds, cmap.N, clip=True)
    return ax.imshow(np.ma.masked_invalid(a), extent=(x0-cell/2, x1+cell/2, y0-cell/2, y1+cell/2), cmap=cmap, norm=norm,
                     interpolation="nearest", zorder=zorder)

def classed_raster(ax, arr, extent, bounds, colors, zorder=5):
    cmap = ListedColormap(colors); norm = BoundaryNorm(bounds, cmap.N, clip=True)
    return ax.imshow(np.ma.masked_invalid(arr), extent=extent, cmap=cmap, norm=norm, interpolation="nearest", zorder=zorder)

def box(color, label, hatch=None, ec=INK):
    return Patch(facecolor=color, edgecolor=ec, linewidth=0.5, hatch=hatch, label=label)
def line(label, color=INK, lw=0.8, ls="-"):
    return Line2D([], [], color=color, lw=lw, ls=ls, label=label)
def dot(label, fc=DEP_FC, marker="o", ms_=4.2, ec=INK):
    return Line2D([], [], marker=marker, ls="", mfc=fc, mec=ec, mew=0.5, ms=ms_, label=label)
def heading(text):
    return Line2D([], [], ls="", label=text)

def explanation(ax_or_fig, handles, loc="upper left", anchor=(0, 1), title=None, ncol=1, fs=None, **k):
    """Plain explanation: small rectangular colour boxes and line samples, no frame. Handles made by heading() are set bold."""
    fs = fs or FS
    leg = ax_or_fig.legend(handles=handles, loc=loc, bbox_to_anchor=anchor, frameon=False, fontsize=fs, ncol=ncol,
                           handlelength=2.0, handleheight=1.15, labelspacing=0.45, borderaxespad=0, columnspacing=1.6,
                           handletextpad=0.7, title=title, title_fontsize=fs+0.5, alignment="left", **k)
    for h, t in zip(handles, leg.get_texts()):
        if isinstance(h, Line2D) and h.get_linestyle() == "None" and h.get_marker() in (None, "None", ""):
            t.set_fontweight("bold"); t.set_position((-22, 0))
    if title: leg.get_title().set_fontweight("bold")
    return leg

def classes_legend(bounds, colors, fmt="{:.2f}", unit="", first_open=False, last_open=False):
    """Explanation boxes for classed_grid: 'a – b' labels."""
    hs = []
    for i, c in enumerate(colors):
        a, b = bounds[i], bounds[i+1]
        if i == 0 and first_open: lab = "< " + fmt.format(b)
        elif i == len(colors)-1 and last_open: lab = "> " + fmt.format(a)
        else: lab = fmt.format(a) + "–" + fmt.format(b)
        hs.append(box(c, lab + (" " + unit if unit else "")))
    return hs

def inset_australia(ax, bounds=(0.035, 0.03, 0.2, 0.2), frame=FRAME):
    """Small locator map of Australia with the map frame as a black rectangle."""
    f = os.path.join(S2, "17_GEOPHYSICS_ACQUISITION_v1", "boundaries", "GSHHG_land_f_australia_EPSG4326.geojson")
    au = gpd.read_file(f).to_crs(CRS); au["geometry"] = au.geometry.simplify(8000)
    ia = ax.inset_axes(bounds); au.plot(ax=ia, facecolor="#d9d9d9", edgecolor=GREY, linewidth=0.3)
    ia.add_patch(Rectangle((frame[0], frame[2]), frame[1]-frame[0], frame[3]-frame[2], fc="none", ec=INK, lw=0.9))
    b = au.total_bounds; ia.set_xlim(b[0]-1e5, b[2]+1e5); ia.set_ylim(b[1]-1e5, b[3]+1e5)
    ia.set_xticks([]); ia.set_yticks([]); ia.set_aspect("equal"); ia.set_facecolor("white")
    for s in ia.spines.values(): s.set_linewidth(0.6)
    ia.text(0.5, 0.62, "AUSTRALIA", transform=ia.transAxes, ha="center", va="center", fontsize=FS-1.5)
    return ia

def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight", pad_inches=0.03, facecolor="white")
    print("saved", name)
