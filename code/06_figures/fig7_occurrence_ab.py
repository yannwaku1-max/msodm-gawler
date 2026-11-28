"""fig6_occurrence (revision 3, drafted journal style) - occurrence model and mapping coverage, 5 km craton grid (18,774 fitted cells).
Data and checks as fig5_occurrence.py."""
import os, sys, re, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geomap as gm, figcommon as fc, ab_draft as ab
gm.setup()
T3 = os.path.join(fc.V3, "TABLES"); T2 = os.path.join(fc.V2, "TABLES")
m = pd.read_csv(os.path.join(T3, "MAP_RELEASE_ML_5km.csv"))
st = pd.read_parquet(fc.STACK, columns=["cell_id", "col", "row", "x_centroid_9473", "y_centroid_9473", "onshore_GSHHG", "B03_solid_geology_window"])
ho = pd.read_csv(os.path.join(T3, "COVERAGE_MODELS_HELDOUT.csv"))
app = pd.read_csv(os.path.join(T3, "MODEL_APPLICABILITY.csv")).set_index("model")
idn = pd.read_csv(os.path.join(T2, "MSODM_IDENTIFIABILITY_SUMMARY.csv"))
lab = fc.sites(); assert len(lab) == 9
# ---- checks
j = m.merge(st, on="cell_id", validate="1:1")
assert len(j) == 18774 and j.onshore_GSHHG.all()
assert np.abs(j.x-j.x_centroid_9473).max() < 1 and np.abs(j.y-j.y_centroid_9473).max() < 1
dre = (m.pct_D0-m.pct_G3-m.coverage_effect).abs().max(); print(f"max |pct_D0 - pct_G3 - coverage_effect| = {dre:.3e}"); assert dre < 1e-9
chk = ho.merge(lab, on="site_name"); assert (chk.cluster == chk.cluster_id).all()
ORDER = ["D0_coverage_diagnostic", "G1_geology_without_source", "G3b_coverage_penalised_x100", "G3_coverage_stratified", "G2_within_supported_geology"]
EXPECT = dict(zip(ORDER, [0.865, 0.840, 0.826, 0.726, 0.683])); stat = {}
print("model n_sites n_clusters mean_of_cluster_means mean_of_sites file_heldout_mean expected")
for k, e in EXPECT.items():
    q = ho[ho.model == k]; g = q.groupby("cluster").pct
    stat[k] = g.mean().mean()
    print(k, len(q), g.ngroups, f"{stat[k]:.4f}", f"{q.pct.mean():.4f}", app.loc[k, "heldout_mean"], e)
    assert abs(stat[k]-e) < 0.0005, k
MD = os.path.join(fc.V2, "PROXY_INTEGRATION_AND_INFLUENCE_v2.md"); cd = []
for line in open(MD, encoding="utf-8"):
    mm = re.match(r"^\|\s*([01]\.\d{3})\s*\|\s*([−-]\d+\.\d+)\s*\|\s*([−-]\d+\.\d+)\s*\|\s*(\d+\.\d+)\s*\|\s*$", line)
    if mm: cd.append((float(mm.group(1)), float(mm.group(2).replace("−", "-"))))
cd = pd.DataFrame(cd, columns=["c", "intercept"]); print(cd.to_string()); assert len(cd) == 5 and cd.c.iloc[0] == 1.0
# ---- limit of solid-geology interpretation: outer edges of the window cells
wc = st[st.B03_solid_geology_window == 1]
def window_edges(d, cell=5000.0):
    h = cell/2; cells = {(round(x), round(y)) for x, y in zip(d.x_centroid_9473, d.y_centroid_9473)}; seg = []
    for (x, y) in cells:
        if (round(x-cell), y) not in cells: seg.append([(x-h, y-h), (x-h, y+h)])
        if (round(x+cell), y) not in cells: seg.append([(x+h, y-h), (x+h, y+h)])
        if (x, round(y+cell)) not in cells: seg.append([(x-h, y+h), (x+h, y+h)])
        if (x, round(y-cell)) not in cells: seg.append([(x-h, y-h), (x+h, y-h)])
    return seg
SEG = window_edges(wc); print("window cells", len(wc), "of which fitted", int(j.B03_solid_geology_window.sum()), "edge segments", len(SEG))

PB = [0, 0.50, 0.75, 0.90, 0.95, 1.0000001]; PL = ["< 0.50", "0.50–0.75", "0.75–0.90", "0.90–0.95", "> 0.95"]
DB = [-1, -0.1, 0.1, 0.3, 0.5, 1]; DL = ["< −0.1", "−0.1 to 0.1", "0.1 to 0.3", "0.3 to 0.5", "> 0.5"]
PAN = [("A", "pct_D0", PB, gm.SEQ_WARM), ("B", "pct_G3", PB, gm.SEQ_WARM), ("C", "coverage_effect", DB, ["#9db7dc", "#f7f7f7", "#fde0a2", "#f0a04b", "#b5551a"])]
W, L, gap = 180.0, 9.0, 3.0
w = (W-L-2*gap-0.5)/3; h = w*fc.ASPECT
top1 = 1.0; ex_top = top1+h+7.0; ex_h = 18.0; d_top = ex_top+ex_h+7.0; dh = 42.0
H = d_top+dh+11.0
F = ab.MMFig(W, H)
for k, (let, col, B, C) in enumerate(PAN):
    ax = ab.map_axes(F, L+k*(w+gap), top1, w, ("bottom", "left") if k == 0 else ("bottom",))
    gm.classed_grid(ax, m.x, m.y, m[col], 5000, B, C)
    ax.add_collection(LineCollection(SEG, colors=gm.INK, linewidths=0.8, zorder=24, capstyle="projecting"))
    ab.finish_map(ax, let, lab)
    cnt = np.histogram(m[col].values, bins=B)[0]; assert cnt.sum() == 18774
    print(f"panel {let}: {col} n={m[col].notna().sum()} range {m[col].min():.4f}..{m[col].max():.4f} class counts {cnt.tolist()}")
S = ab.Strip(F, L, ex_top, W-L, ex_h)
S.text(0, 1.6, "Percentile rank of fitted occurrence score")
S.boxes(0, 6.0, list(zip(gm.SEQ_WARM, PL)))
S.text(0, 11.6, "Difference in percentile rank, model D0 minus model G3")
S.boxes(0, 16.0, list(zip(["#9db7dc", "#f7f7f7", "#fde0a2", "#f0a04b", "#b5551a"], DL)))
x2 = 112.0
S.line(x2, 3.0, "Limit of solid-geology interpretation", lw=0.8)
S.line(x2, 8.2, "Limit of the Gawler Craton", lw=1.0, ls=ab.DASH)
S.dot(x2+1.4, 13.4, "Iron oxide Cu–Au (IOCG) deposit")

# ---- D
SHORT = ["D0\nzero-filled +\nindicator", "G1\nsource\nomitted", "G3b\nindicator\npenalised", "G3\ncoverage\nstratum", "G2\nmapped window\nonly"]
dl = 15.0; dw = 70.0
axd = F.ax(dl, d_top, dw, dh); ab.chart(axd); ab.chart_letter(axd, "D", dx_mm=-dl+1.0)
rng = np.random.default_rng(0)
for i, k in enumerate(ORDER):
    q = ho[ho.model == k].sort_values("pct")
    off = np.linspace(-0.17, 0.17, len(q))[rng.permutation(len(q))]
    axd.scatter(i-0.08+off, q.pct, s=10, facecolor="white", edgecolor="black", linewidth=0.6, zorder=3, clip_on=False)
    v = stat[k]
    axd.plot([i-0.34, i+0.22], [v, v], color="black", lw=1.8, zorder=4, solid_capstyle="butt")
    axd.text(i+0.26, v, f"{v:.3f}", fontsize=ab.SMALL, va="center", ha="left")
axd.set_xlim(-0.6, 4.75); axd.set_ylim(0.2, 1.0); axd.spines["left"].set_bounds(0.2, 1.0); axd.set_xticks(range(5)); axd.set_xticklabels(SHORT, fontsize=ab.SMALL+0.2)
axd.tick_params(axis="x", length=0); axd.set_ylabel("Held-out percentile rank", fontsize=gm.FS)
axd.plot([0.0], [0.30], marker="o", ls="", mfc="white", mec="black", mew=0.6, ms=3.2); axd.text(0.17, 0.30, "IOCG deposit, held out", fontsize=ab.SMALL, va="center")
axd.plot([-0.14, 0.14], [0.24, 0.24], color="black", lw=1.8, solid_capstyle="butt"); axd.text(0.17, 0.24, "Mean of cluster means", fontsize=ab.SMALL, va="center")
# ---- E
el = dl+dw+15.0; ew = 33.0
axe = F.ax(el, d_top, ew, dh); ab.chart(axe); ab.chart_letter(axe, "E", dx_mm=-12.0)
lc = np.log(cd.c.values); a0 = cd.intercept.iloc[0]
xx = np.array([lc.min()-0.4, 0.3]); axe.plot(xx, a0-xx, color="black", lw=0.7, ls=(0, (4, 2)), zorder=2)
axe.scatter(lc, cd.intercept, s=13, facecolor="black", edgecolor="black", linewidth=0.4, zorder=3)
axe.set_xlabel("ln $c$", fontsize=gm.FS, labelpad=2); axe.set_ylabel("Fitted intercept", fontsize=gm.FS)
axe.set_xlim(xx[0], 0.5); axe.set_ylim(-9.5, -0.5); axe.set_xticks([-6, -4, -2, 0])
axe.text(-3.0, a0+3.0+0.9, "slope −1", fontsize=ab.SMALL, ha="left", va="bottom")
axe.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, p: f"{v:.0f}".replace("-", "−"))); axe.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, p: f"{v:.0f}".replace("-", "−")))
# ---- F
fl = el+ew+18.0; fw = W-2-fl
axf = F.ax(fl, d_top, fw, dh); ab.chart(axf); ab.chart_letter(axf, "F", dx_mm=-15.0)
axf.scatter(range(7), idn.min_spearman_rank_vs_G, s=13, facecolor="black", edgecolor="black", linewidth=0.4, zorder=3, clip_on=False)
axf.set_xticks(range(7)); axf.set_xticklabels([s.replace("SC0", "") for s in idn.scenario], fontsize=6); axf.set_ylim(0.98, 1.0); axf.set_xlim(-0.5, 6.5)
axf.set_xlabel("Scenario (SC01–SC07)", fontsize=gm.FS, labelpad=2)
axf.set_yticks([0.98, 0.985, 0.99, 0.995, 1.0]); axf.yaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%.3f"))
axf.set_ylabel("Minimum Spearman correlation", fontsize=gm.FS)
print(idn[["scenario", "min_spearman_rank_vs_G"]].to_string())
gm.save(F.fig, "fig6_occurrence")
print(f"panel width {w:.2f} mm; figure {W} x {H:.1f} mm")
