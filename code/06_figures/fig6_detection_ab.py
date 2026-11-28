"""fig5_detection (revision 3, drafted journal style) - detection capability S_eff of the exploration record, six scenarios,
whole craton (5 km grid, 18,774 onshore cells), and per-method detection probability. Data and checks as fig4_detection.py."""
import os, sys, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geomap as gm, figcommon as fc, ab_draft as ab
gm.setup()
DET = os.path.join(fc.V2, "DETECTION")
se = pd.read_csv(os.path.join(DET, "det_S_eff.csv"), usecols=["cell_id", "scenario_id", "S_eff"])
st = pd.read_parquet(fc.STACK, columns=["cell_id", "x_centroid_9473", "y_centroid_9473", "onshore_GSHHG"])
sc = pd.read_csv(os.path.join(DET, "det_scenarios.csv")).set_index("scenario_id")
pim = pd.read_csv(os.path.join(DET, "det_p_im.csv"), usecols=["cell_id", "method_id", "scenario_id", "p_im"])
pim = pim[(pim.cell_id == "uniform") & pim.method_id.isin(["GP01", "GP04"])]
dist = pd.read_csv(os.path.join(fc.V3, "TABLES", "DETECTION_SCENARIO_DISTRIBUTIONS.csv")).set_index("scenario_id")
d = se.merge(st, on="cell_id", how="left", validate="m:1")
assert d.x_centroid_9473.notna().all() and len(d) == 26841*7
sites = fc.sites(); assert len(sites) == 9
MIN = {"magnetite_dominant": "magnetite", "hematite_dominant": "hematite", "mixed_barren": "barren iron oxide"}
PAN = [("A", "SC01", "Shallow magnetite body", 0.49), ("B", "SC03", "Shallow hematite body", 0.54),
       ("C", "SC07", "Giant hematite breccia complex", 0.77), ("D", "SC06", "Mid-depth hematite breccia", 0.24),
       ("E", "SC04", "Deep hematite body", 0.14), ("F", "SC05", "Small, deep hematite body", 0.0004)]
def fmt_mean(m): return f"{m:.2f}" if m >= 0.005 else f"{m:.4f}"
BOUNDS = [0, 0.05, 0.2, 0.4, 0.6, 0.8, 1.0000001]
COLS = gm.SEQ_WARM + ["#6b2c0c"]          # SEQ_WARM extended by one darker step
CLAB = ["< 0.05", "0.05–0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", "> 0.8"]

W, L, gap = 180.0, 9.0, 3.0
w = (W-L-2*gap-0.5)/3; h = w*fc.ASPECT
top1 = 1.0; top2 = top1+h+gap; ex_top = top2+h+7.0; ex_h = 9.0; g_top = ex_top+ex_h+7.0; gh = 40.0
H = g_top+gh+12.0
F = ab.MMFig(W, H); rep = []
for k, (let, sid, nm, exp) in enumerate(PAN):
    r, c = divmod(k, 3)
    labs = tuple(x for x, ok in (("bottom", r == 1), ("left", c == 0)) if ok)
    ax = ab.map_axes(F, L+c*(w+gap), (top1, top2)[r], w, labs)
    q = d[d.scenario_id == sid]; on = q[q.onshore_GSHHG]; assert len(on) == 18774
    gm.classed_grid(ax, on.x_centroid_9473, on.y_centroid_9473, on.S_eff, 5000, BOUNDS, COLS)
    ab.finish_map(ax, let, sites, sb_loc=(0.045, 0.135))
    row = sc.loc[sid]; m_on = on.S_eff.mean()
    assert fmt_mean(m_on) == fmt_mean(exp), (sid, m_on)
    ax.text(0.03, 0.02, f"{nm}\ntop {int(row.depth_to_top_m)} m, radius {int(row.horizontal_radius_m)} m; mean {fmt_mean(m_on)}",
            transform=ax.transAxes, fontsize=ab.SMALL, ha="left", va="bottom", linespacing=1.2, zorder=75)
    cnt = np.histogram(on.S_eff.values, bins=BOUNDS)[0]; assert cnt.sum() == 18774
    rep.append((let, sid, int(row.depth_to_top_m), int(row.horizontal_radius_m), m_on, q.S_eff.mean(), dist.loc[sid, "S_eff_mean"], on.S_eff.min(), on.S_eff.max(), cnt.tolist()))
# explanation strip
S = ab.Strip(F, L, ex_top, W-L, ex_h)
S.text(0, 1.6, "Detection capability of the exploration record")
S.boxes(0, 6.0, list(zip(COLS, CLAB)))
x2 = 118.0
S.line(x2, 1.6, "Limit of the Gawler Craton", lw=1.0, ls=ab.DASH)
S.dot(x2+1.4, 6.0, "Iron oxide Cu–Au (IOCG) deposit")

# G
gl = 15.0; ax = F.ax(gl, g_top, W-gl-2, gh); ab.chart(ax); ab.chart_letter(ax, "G", dx_mm=-gl+1.0)
ids = [f"SC0{i}" for i in range(1, 9)]; xs = np.array(list(range(7))+[8.0], float)
bw = 0.36; YMIN = 3e-6; pvals = {}
STY = {"GP01": dict(fc="black"), "GP04": dict(fc="white")}
for j, mth in enumerate(("GP01", "GP04")):
    v = pim[pim.method_id == mth].set_index("scenario_id").p_im.reindex(ids); assert v.notna().all(); pvals[mth] = v
    xx = xs+(j-0.5)*bw
    ax.bar(xx, v.values-YMIN, bw*0.92, bottom=YMIN, edgecolor="black", linewidth=0.6, zorder=3, **STY[mth])
    for x0, val in zip(xx, v.values):
        s = fc.sig2(val)
        if "e-" in s: a, b = s.split("e-"); s = f"{a} × 10$^{{-{b}}}$"
        wide = len(s) > 5
        ax.text(x0+((bw*0.46 if j == 0 else -bw*0.46) if wide else 0), val*1.22, s, ha=("right" if j == 0 else "left") if wide else "center",
                va="bottom", fontsize=ab.SMALL, zorder=4)
ax.plot([7.0, 7.0], [YMIN, 3], color=gm.INK, lw=0.4, zorder=1)
ax.set_yscale("log"); ax.set_ylim(YMIN, 3); ax.set_xlim(-0.6, 10.3)
ax.set_yticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]); ax.set_yticklabels(["0.00001", "0.0001", "0.001", "0.01", "0.1", "1"])
ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
ax.set_ylabel("Detection probability", fontsize=gm.FS)
ax.set_xticks(xs)
ax.set_xticklabels([f"{i}\n{MIN[sc.loc[i,'assemblage']]}\ntop {int(sc.loc[i,'depth_to_top_m'])} m" for i in ids], fontsize=6)
ax.tick_params(axis="x", length=0)
ax.legend(handles=[gm.box("black", "Airborne magnetics"), gm.box("white", "Regional gravity")], loc="upper left", bbox_to_anchor=(0.845, 0.98),
          frameon=False, fontsize=gm.FS, handlelength=1.7, handleheight=1.0, labelspacing=0.4, borderaxespad=0)
gm.save(F.fig, "fig5_detection")
print(f"panel width {w:.2f} mm -> 1:{fc.scale_denominator(w):,.0f}; figure {W} x {H:.1f} mm; classes {CLAB}")
print("panel scenario top_m radius_m mean_onshore mean_all table_mean_all min_on max_on class_counts")
for r in rep: print(r[0], r[1], r[2], r[3], f"{r[4]:.6f}", f"{r[5]:.6f}", f"{r[6]:.6f}", f"{r[7]:.4f}", f"{r[8]:.4f}", r[9])
print(pd.DataFrame(pvals).to_string())
