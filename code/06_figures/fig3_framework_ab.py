"""Figure 3 (revision 3, drafted journal style) - geological framework of the Gawler Craton.
One whole-craton map (EPSG:9473, frame gm.FRAME) with the explanation in a column to the right.
Data are read in the CRS declared by each file; nothing is resampled. Style: geomap.py (not edited)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use("Agg")
import numpy as np, geopandas as gpd, matplotlib.pyplot as plt, matplotlib.patheffects as pe
from shapely.ops import linemerge
from shapely.geometry import Point
from pyproj import Transformer
import geomap as gm, mapstyle as ms, fig236_common as cm

gm.setup()
F = gm.FRAME
MAPW = 120.0; MAPH = MAPW*(F[3]-F[2])/(F[1]-F[0]); L, B, T, GAP, EXW = 9.0, 6.0, 1.5, 3.0, 48.0
FW = L+MAPW+GAP+EXW; FH = B+MAPH+T
fig = plt.figure(figsize=(FW*gm.MM, FH*gm.MM))
ax = fig.add_axes([L/FW, B/FH, MAPW/FW, MAPH/FH])
gm.frame(ax, step=2)

# ---------------- map units (M4, interpreted solid geology, D3 only)
su = gpd.read_file(ms.M4, layer="03_magmatic__suites_D3_interpreted"); assert su.crs.to_epsg() == 9473
C_STP, C_TUN, C_PPN, C_DON, C_OTH = "#cfe3c3", "#c9d9ee", "#ddd0e8", "#f3ecb4", "#d9d9d9"
OTHER = ["dutton", "glenloth", "muckanippie", "munjeela", "nuyts", "spilsby"]
UNITS = [("donington", C_DON, 2.0), ("peter_pan", C_PPN, 2.2), ("tunkillia", C_TUN, 2.4), ("st_peter", C_STP, 2.6),
         (OTHER, C_OTH, 2.8), ("grv", gm.C_GRV, 3.0), ("hiltaba", gm.C_HILTABA, 4.0)]
LANDG = ms.land()[["geometry"]]
for key, col, z in UNITS:
    q = su[su.suite_key.isin(key if isinstance(key, list) else [key])]
    qc = gpd.clip(q, LANDG); qc = qc[qc.geom_type.isin(["Polygon", "MultiPolygon"])]      # drawing only: fills shown onshore, sea keeps the plain tint
    print("   drawn onshore: %d of %d polygons, %.0f of %.0f km2" % (len(qc), len(q), qc.area.sum()/1e6, q.area.sum()/1e6))
    qc.plot(ax=ax, facecolor=col, edgecolor="#3a3a3a", linewidth=0.25, zorder=z)
    print("unit %-12s polygons %4d area %8.0f km2" % (key if isinstance(key, str) else "other", len(q), q.area.sum()/1e6))
for k in OTHER: print("   grouped:", k, len(su[su.suite_key == k]), su[su.suite_key == k].age_field_as_recorded.unique())

# ---------------- structure
DRAW2 = False     # second-order faults (1,347 traces) clutter the map at 1:8,250,000 and are of uneven density: omitted
if DRAW2:
    s2 = gpd.read_file(ms.M4, layer="04_structure_hierarchy__second_order"); assert s2.crs.to_epsg() == 9473
    k2 = s2.structure_kind.astype(str).str.lower()
    s2 = s2[~(k2.str.contains("envelope") | k2.str.contains("fold"))]
    s2.plot(ax=ax, color="#555555", linewidth=0.3, zorder=8); print("second-order faults drawn", len(s2))
fo = ms.first_order_faults(); fo.plot(ax=ax, color=gm.INK, linewidth=0.8, zorder=10); print("first-order faults", len(fo))
hay = gpd.read_file(ms.M25, layer="hayward_traces_interpreted"); assert hay.crs.to_epsg() == 9473
C_HAY = "#4d4d4d"; LS_HAY = (0, (3.5, 1.8))
hay.plot(ax=ax, color=C_HAY, linewidth=0.55, linestyle=LS_HAY, zorder=11); print("corridor traces", len(hay))
gm.craton_outline(ax, lw=1.2, linestyle=(0, (6, 2)))

# ---------------- hand-placed names (lon/lat GDA2020 -> EPSG:9473 by pyproj; every position printed and tested land/sea)
T_ = Transformer.from_crs("EPSG:7844", gm.CRS, always_xy=True)
land = ms.land().geometry.union_all() if hasattr(ms.land().geometry, "union_all") else ms.land().unary_union
def sp(s, n=1):                       # letter-spaced capitals
    return (" "*3).join((" "*n).join(w) for w in s.split(" "))
GEO = [  # text, lon, lat, rot, fontsize, expected ("sea"/"land")
    ("GREAT AUSTRALIAN BIGHT", 131.4, -35.35, 0, 6.5, "sea"),
    ("EYRE\nPENINSULA", 135.45, -33.75, 0, 6.0, "land"),
    ("YORKE\nPENINSULA", 137.62, -34.75, 0, 5.5, "land"),
    ("SPENCER\nGULF", 136.68, -34.52, 0, 5.5, "sea"),
    ("GAWLER RANGES", 135.6, -32.45, 0, 6.0, "land"),
    ("STUART\nSHELF", 137.35, -32.4, 0, 6.0, "land"),
]
C_GEO = "#4a6480"
for txt, lon, lat, rot, fs, exp in GEO:
    x, y = T_.transform(lon, lat); on = "land" if land.contains(Point(x, y)) else "sea"
    print("NAME %-24s lon %.2f lat %.2f -> x %.1f km y %.1f km  [%s, expected %s]" % (txt.replace("\n", " "), lon, lat, x/1e3, y/1e3, on, exp))
    assert on == exp, txt
    ax.text(x, y, "\n".join(sp(l) for l in txt.split("\n")), fontsize=fs, color=C_GEO, ha="center", va="center", rotation=rot,
            linespacing=1.15, zorder=32, path_effects=None if exp == "sea" else [pe.withStroke(linewidth=1.4, foreground="white")])
PROV = [("Olympic Cu–Au Province", 138.9, -32.9, 90, 7.0), ("Central Gawler\ngold province", 133.88, -30.17, 0, 6.5)]
for txt, lon, lat, rot, fs in PROV:
    x, y = T_.transform(lon, lat)
    print("PROVINCE %-28s lon %.2f lat %.2f -> x %.1f km y %.1f km rot %d" % (txt.replace("\n", " "), lon, lat, x/1e3, y/1e3, rot))
    ax.text(x, y, txt, fontsize=fs, fontweight="bold", fontstyle="italic", color=gm.INK, ha="center", va="center", rotation=rot,
            rotation_mode="anchor", linespacing=1.05, zorder=33, path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])

# ---------------- named shear zones, italic, along the trace
def along(geom, t, span=25000):
    g = linemerge(geom) if geom.geom_type != "LineString" else geom
    if g.geom_type != "LineString": g = max(g.geoms, key=lambda q: q.length)
    d = t*g.length; p = g.interpolate(d); a = g.interpolate(max(d-span, 0)); b = g.interpolate(min(d+span, g.length))
    ang = np.degrees(np.arctan2(b.y-a.y, b.x-a.x))
    if ang > 90: ang -= 180
    if ang < -90: ang += 180
    return p, ang
SZ = {  # name: (fraction along trace, perpendicular offset km (+ = left of reading direction), text)
    "Karari Shear Zone": (0.62, 9, "Karari SZ"), "Tallacootra Shear Zone": (0.5, 9, "Tallacootra SZ"),
    "Coorabie Shear Zone": (0.5, 9, "Coorabie SZ"), "Yarlbrinda Shear Zone": (0.72, 9, "Yarlbrinda SZ"),
    "Yerda Shear Zone": (0.5, 9, "Yerda SZ"), "Koonibba Shear Zone": (0.3, 9, "Koonibba SZ"),
    "Colona Shear Zone": (0.5, 9, "Colona SZ"), "Bulgunnia Shear Zone": (0.2, 9, "Bulgunnia SZ")}
import json
SZ_XY = {"Karari Shear Zone": (94.6, -3208.8, 37), "Yarlbrinda Shear Zone": (250.0, -3462.0, 88)}
_o = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig3_framework_ab_sz.json")
if os.path.exists(_o): SZ.update({k: tuple(v) for k, v in json.load(open(_o)).items()})
for nm, (t, off, short) in SZ.items():
    g = fo[fo.structure_name == nm]
    if g.empty: print("MISSING", nm); continue
    geom = max(g.geometry, key=lambda q: q.length)
    p, ang = along(geom, t); n = np.radians(ang+90); tx, ty = p.x+off*1e3*np.cos(n), p.y+off*1e3*np.sin(n)
    if nm in SZ_XY:                                  # explicit position beside the trace (km, degrees); distance to the trace printed
        tx, ty, ang = SZ_XY[nm][0]*1e3, SZ_XY[nm][1]*1e3, SZ_XY[nm][2]
        p = geom.interpolate(geom.project(Point(tx, ty))); print("   explicit; nearest trace point %.1f km away" % (p.distance(Point(tx, ty))/1e3))
    print("SZ %-24s trace point x %.1f y %.1f km, text x %.1f y %.1f km, rot %.0f, trace length %.0f km" % (short, p.x/1e3, p.y/1e3, tx/1e3, ty/1e3, ang, geom.length/1e3))
    ax.text(tx, ty, short, fontsize=5.5, fontstyle="italic", rotation=ang, rotation_mode="anchor", ha="center", va="center",
            color=gm.INK, zorder=34, path_effects=[pe.withStroke(linewidth=1.4, foreground="white")])

# ---------------- deposits
io = cm.iocg9(); cx = cm.context_deposits()
od = io.name.eq("OLYMPIC DAM")
gm.deposits(ax, io.x[~od], io.y[~od], size=15); gm.deposits(ax, io.x[od], io.y[od], size=34, zorder=41)
C_AU, C_CUAU = "#f4d21f", "#f28e2b"
q = cx[cx.cls == "au"]; gm.deposits(ax, q.x, q.y, size=15, fc=C_AU)
q = cx[cx.label == "Moonta"]; gm.deposits(ax, q.x, q.y, size=15, fc=C_CUAU, marker="s")
q = cx[cx.label == "Wallaroo"]; gm.deposits(ax, q.x, q.y, size=15, fc=C_CUAU, marker="s")
q = cx[cx.cls == "barren"]; gm.deposits(ax, q.x, q.y, size=15, fc="white")
DEP = {  # label: (dx km, dy km, ha, va, leader)
    "Olympic Dam": (-13, 9, "right", "center", False), "Prominent Hill": (10, -11, "left", "center", False),
    "Oak Dam West": (-56, -1, "right", "center", True), "Oak Dam East": (36, 34, "left", "center", True),
    "Khamsin": (-72, -15, "right", "center", True), "Fremantle\nDoctor": (44, 5, "left", "center", True),
    "Carrapateena": (-66, -36, "right", "center", True), "Punt Hill": (44, -6, "left", "center", True),
    "Hillside": (11, 0, "left", "center", False), "Wirrda Well": (-32, 6, "right", "center", True),
    "Moonta–\nWallaroo": (-12, 0, "right", "center", False), "Challenger": (0, 13, "center", "center", False),
    "Tarcoola": (-11, 6, "right", "center", False), "Tunkillia": (-11, -4, "right", "center", False)}
_d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig3_framework_ab_dep.json")
if os.path.exists(_d): DEP.update({k: tuple(v) for k, v in json.load(open(_d)).items()})
def dl(x, y, s):
    dx, dy, ha, va, leader = DEP[s]
    if leader:
        ax.plot([x, x+dx*1e3], [y, y+dy*1e3], color=gm.INK, lw=0.4, zorder=38)
        gm.label(ax, x+dx*1e3+(4e3 if ha == "left" else -4e3), y+dy*1e3, s, ha=ha, va=va, bold=(s == "Olympic Dam"))
    else: gm.label(ax, x+dx*1e3, y+dy*1e3, s, ha=ha, va=va, bold=(s == "Olympic Dam"))
for _, r in io.iterrows(): dl(r.x, r.y, r.label.replace("Fremantle Doctor", "Fremantle\nDoctor")); print("IOCG %-17s x %.1f y %.1f km" % (r.label, r.x/1e3, r.y/1e3))
for _, r in cx.iterrows():
    print("context %-12s (%s, no. %d, %s) x %.1f y %.1f km" % (r.label, r.DEPOSIT_NAME, r.MINERAL_DEPOSIT_NO, r.cls, r.x/1e3, r.y/1e3))
    if r.label == "Wallaroo": continue
    dl(r.x, r.y, "Moonta–\nWallaroo" if r.label == "Moonta" else r.label)

gm.scale_bar(ax, 200, loc=(0.05, 0.035)); gm.north_arrow(ax, loc=(0.935, 0.885)); ia = gm.inset_australia(ax, bounds=(0.03, 0.775, 0.2, 0.2)); ia.texts[0].set_position((0.47, 0.74)); ia.texts[0].set_fontsize(5.5)
ms.land().boundary.plot(ax=ax, color="#5f6f80", linewidth=0.5, zorder=31)      # coastline restated above the offshore part of the interpreted units

# ---------------- explanation (column to the right, no frame)
H = [gm.heading("Mesoproterozoic (ca. 1595–1575 Ma)"), gm.box(gm.C_GRV, "Gawler Range Volcanics"), gm.box(gm.C_HILTABA, "Hiltaba Suite"),
     gm.heading("Paleoproterozoic intrusive suites"), gm.box(C_STP, "St Peter Suite"), gm.box(C_TUN, "Tunkillia Suite"),
     gm.box(C_PPN, "Peter Pan Supersuite"), gm.box(C_DON, "Donington Suite"),
     gm.heading("Other units"), gm.box(C_OTH, "Minor igneous suites (Archean\nto Mesoproterozoic)"),
     gm.box("white", "Other basement and cover\n(not differentiated)"),
     gm.heading("Structure"), gm.line("First-order fault or shear zone", lw=0.8)]
if DRAW2: H.append(gm.line("Second-order fault", color="#555555", lw=0.3))
H += [gm.line("Interpreted structural corridor\n(Hayward and Skirrow, 2010)", color=C_HAY, lw=0.55, ls=LS_HAY),
     gm.line("Limit of the Gawler Craton", lw=1.2, ls=(0, (6, 2))),
     gm.heading("Mineral deposits"), gm.dot("Iron oxide Cu–Au deposit"), gm.dot("Iron-oxide prospect", fc="white"),
     gm.dot("Cu–Au deposit", fc=C_CUAU, marker="s", ms_=3.8), gm.dot("Gold deposit", fc=C_AU)]
lax = fig.add_axes([(L+MAPW+GAP)/FW, B/FH, EXW/FW, MAPH/FH]); lax.axis("off")
gm.explanation(lax, H, anchor=(0.10, 1.0))
gm.save(fig, "fig3_gawler_framework")
print("map scale 1:%d; figure %.0f x %.0f mm" % (round((F[1]-F[0])*1000/MAPW), FW, FH))
