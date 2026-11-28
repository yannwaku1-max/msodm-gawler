"""Figure 8 (revision 3, drafted journal style) - lithospheric architecture: Moho depth contours; MT resistivity at 35 and 150 km.
Three whole-craton maps (EPSG:9473, frame gm.FRAME), explanation strip below. Flat classes only; no colour bars."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use("Agg")
import numpy as np, rasterio, matplotlib.pyplot as plt, matplotlib.patheffects as pe, matplotlib.tri as mtri
from rasterio.warp import reproject, Resampling
from rasterio.transform import from_origin
from pyproj import Transformer
import geomap as gm, mapstyle as ms, fig236_common as cm, ab_common as ab

gm.setup(); FR = gm.FRAME
PKG5 = os.path.join(cm.PKG, "05_geophysics_modelled")
fig, axs, sx, FW, FH = ab.three_panels(17.0)

# ---------------- A. Moho depth: contours on the 0.5 degree nodes (cell centres) transformed to EPSG:9473; no resampling
with rasterio.open(os.path.join(PKG5, "AuSREM_Moho_depth_Gawler.tif")) as r:
    assert r.crs.to_epsg() == 4326
    mo = r.read(1).astype(float); mo[mo == r.nodata] = np.nan
    lon = r.bounds.left+(np.arange(r.width)+0.5)*r.res[0]; lat = r.bounds.top-(np.arange(r.height)+0.5)*r.res[1]
    print("Moho grid", mo.shape, "cell", r.res, "CRS EPSG:4326")
LON, LAT = np.meshgrid(lon, lat)
MX, MY = Transformer.from_crs("EPSG:4326", gm.CRS, always_xy=True).transform(LON, LAT)
ok = np.isfinite(mo); inf = ok & (MX > FR[0]) & (MX < FR[1]) & (MY > FR[2]) & (MY < FR[3])
land = ms.land().geometry.union_all()
from shapely import contains_xy
onl = inf & contains_xy(land, MX, MY)
incr = inf & contains_xy(ms.craton().geometry.union_all(), MX, MY)
print(f"Moho: nodes {ok.sum()}, in frame {inf.sum()} range {mo[inf].min():.1f}..{mo[inf].max():.1f} km; onshore in frame {onl.sum()} range {mo[onl].min():.1f}..{mo[onl].max():.1f}; "
      f"inside craton outline {incr.sum()} range {mo[incr].min():.1f}..{mo[incr].max():.1f} km")
tri = mtri.Triangulation(MX[ok], MY[ok]); z = mo[ok]
M_B = [-1e3, 35, 40, 45, 1e3]; M_C = gm.SEQ_COOL[:4]
ax = axs[0]; ab.panel_frame(ax, 0, "A")
# fills and contours are shown onshore only (clipped to the GSHHG land polygon): offshore the grid falls to oceanic values across the margin
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from shapely.geometry import box
def land_clip(ax):
    g = land.intersection(box(FR[0], FR[2], FR[1], FR[3])); vs, cs_ = [], []
    for p in getattr(g, "geoms", [g]):
        for ring in [p.exterior]+list(p.interiors):
            xy = np.asarray(ring.coords); vs.append(xy); cs_ += [Path.MOVETO]+[Path.LINETO]*(len(xy)-2)+[Path.CLOSEPOLY]
    pp = PathPatch(Path(np.vstack(vs), cs_), fc="none", ec="none", transform=ax.transData); ax.add_patch(pp); return pp
clipper = land_clip(ax)
def clip(cs):
    try: cs.set_clip_path(clipper)
    except Exception:
        for c in cs.collections: c.set_clip_path(clipper)
clip(ax.tricontourf(tri, z, levels=M_B, colors=M_C, zorder=5))
minor = [l for l in np.arange(10, 54, 2) if l % 4]; index = [l for l in np.arange(12, 54, 4)]
cm_ = ax.tricontour(tri, z, levels=minor, colors=gm.INK, linewidths=0.3, zorder=12); clip(cm_)
ci = ax.tricontour(tri, z, levels=index, colors=gm.INK, linewidths=0.75, zorder=13); clip(ci)
CLAB = [(-150, -3165), (60, -3130), (405, -3215), (420, -3085), (30, -3420), (170, -3530), (420, -3600), (-230, -3320)]   # km, hand-chosen label sites onshore
cl = ax.clabel(ci, fmt="%d", fontsize=5.5, inline=True, inline_spacing=2, manual=[(x*1e3, y*1e3) for x, y in CLAB])
for t in cl: t.set_zorder(46); t.set_path_effects([pe.withStroke(linewidth=1.2, foreground='white')]); print("   contour label %s at x %.0f y %.0f km" % (t.get_text(), t.get_position()[0]/1e3, t.get_position()[1]/1e3))
print("Moho contours: interval 2 km, index every 4 km", index)
ms.land().boundary.plot(ax=ax, color=gm.GREY, linewidth=0.35, zorder=14)
io = ab.overlays(ax); ab.furniture(ax)
NAMED = {"OLYMPIC DAM": ("Olympic Dam", -11, 9, "right"), "PROMINENT HILL": ("Prominent Hill", -10, 10, "right"),
         "CARRAPATEENA": ("Carrapateena", -12, -22, "right"), "HILLSIDE": ("Hillside", -11, 0, "right")}
for _, q in io.iterrows():
    if q["name"] in NAMED:
        s, dx, dy, ha = NAMED[q["name"]]; gm.label(ax, q.x+dx*1e3, q.y+dy*1e3, s, ha=ha, fs=5.5)

# ---------------- B, C. MT resistivity: EPSG:28353 10 km -> EPSG:9473 10 km, nearest neighbour
def mt(depth):
    with rasterio.open(os.path.join(PKG5, f"GDP00037_MT_log10_resistivity_{depth}km_10km.tif")) as r:
        assert r.crs.to_epsg() == 28353 and r.res == (10000.0, 10000.0)
        a = r.read(1).astype("float32"); a[(a == r.nodata) | ~np.isfinite(a)] = -9999.0
        x0, y1 = FR[0]-40000, FR[3]+40000; nx = int((FR[1]-FR[0]+80000)/10000); ny = int((FR[3]-FR[2]+80000)/10000)
        dst = np.full((ny, nx), -9999.0, "float32")
        reproject(a, dst, src_transform=r.transform, src_crs=r.crs, src_nodata=-9999.0, dst_transform=from_origin(x0, y1, 10000, 10000),
                  dst_crs=gm.CRS, dst_nodata=-9999.0, resampling=Resampling.nearest)
        dst = np.where(dst == -9999.0, np.nan, dst); ext = (x0, x0+nx*10000, y1-ny*10000, y1)
        yc = y1-(np.arange(ny)+0.5)*10000; xc = x0+(np.arange(nx)+0.5)*10000; XX, YY = np.meshgrid(xc, yc)
        okf = np.isfinite(dst) & (XX > FR[0]) & (XX < FR[1]) & (YY > FR[2]) & (YY < FR[3])
        cr = ab.craton_mask(dst.shape, ext) & np.isfinite(dst)
        v = dst[okf]; cnt = [int(((v >= lo) & (v < hi)).sum()) for lo, hi in zip(R_B[:-1], R_B[1:])]
        print(f"MT {depth} km: CRS EPSG:28353, source valid {int((a != -9999).sum())}; cells in frame {int(okf.sum())}, range {v.min():.2f}..{v.max():.2f}; "
              f"in craton {int(cr.sum())}, range {dst[cr].min():.2f}..{dst[cr].max():.2f}; class counts in frame {cnt}; northern limit y = {YY[np.isfinite(dst)].max()/1000+5:.0f} km")
        return dst, ext
R_B = [-1e3, 1.5, 2.0, 2.5, 3.0, 1e3]; R_C = gm.SEQ_WARM[::-1]
for i, (depth, let) in enumerate(((35, "B"), (150, "C")), start=1):
    ax = axs[i]; ab.panel_frame(ax, i, let)
    a, ext = mt(depth); gm.classed_raster(ax, a, ext, R_B, R_C)
    ax.set_xlim(FR[0], FR[1]); ax.set_ylim(FR[2], FR[3])
    ms.land().boundary.plot(ax=ax, color=gm.GREY, linewidth=0.35, zorder=14)
    ab.overlays(ax); ab.furniture(ax)
    ax.text(40e3, -2952e3, "no model", fontsize=5.5, fontstyle="italic", ha="center", va="center", zorder=46,
            path_effects=[pe.withStroke(linewidth=1.4, foreground="white")])

# ---------------- explanation strip
x = 0.0; ab.head(sx, x, 1.5, "Moho depth (km)")
for k, (c, s) in enumerate(zip(M_C, ["< 35", "35–40", "40–45", "> 45"])): ab.swatch(sx, x+(k % 2)*19, 5.3+(k//2)*3.9, c, s)
ab.lsample(sx, x, 13.1, "Depth contour (interval 2 km)", color=gm.INK, lw=0.75)
x = ab.PW+ab.GAP; ab.head(sx, x, 1.5, "Resistivity, log$_{10}$ (Ω m)")
for k, (c, s) in enumerate(zip(R_C, ["< 1.5", "1.5–2.0", "2.0–2.5", "2.5–3.0", "> 3.0"])): ab.swatch(sx, x+(k % 3)*19, 5.3+(k//3)*3.9, c, s)
ab.note(sx, x, 13.1, "b, 35 km depth; c, 150 km depth")
x = 2*(ab.PW+ab.GAP)+4; ab.lsample(sx, x, 1.5, "First-order fault or shear zone", color="#555555", lw=0.5)
ab.lsample(sx, x, 5.3, "Limit of the Gawler Craton", color=gm.INK, lw=1.0, ls=(0, (4, 1.5)))
ab.dsample(sx, x, 9.2, "Iron oxide Cu–Au deposit")
gm.save(fig, "fig8_architecture"); print("figure %.0f x %.0f mm; panel scale 1:%d" % (FW, FH, round((FR[1]-FR[0])*1000/ab.PW)))
