"""fig7_support (revision 3, drafted journal style) - favourability F, evidence support W and upper bound U on the 5 km craton grid
(18,774 onshore cells), and the nine IOCG deposits with their bounds. Data: work/craton_index_support.parquet,
work/deposits_on_craton_index.csv (written by craton_stats.py). Checks as fig7_support.py."""
import os, sys, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geomap as gm, figcommon as fc, ab_draft as ab
gm.setup()
WORK = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "data", "derived")
g = pd.read_parquet(os.path.join(WORK, "craton_index_support.parquet"))
dep = pd.read_csv(os.path.join(WORK, "deposits_on_craton_index.csv"))
sites = fc.sites(); assert len(g) == 18774 and len(dep) == 9 and len(sites) == 9
F_, W_, L_, U_ = (g[c].values.astype(float) for c in ("F_baseline_ordinal_index", "support_weight_informed", "L", "U"))
assert np.allclose(L_, F_*W_) and np.allclose(U_, F_*W_+1-W_)
CLS = [0.45, 0.50, 0.65, 0.70]; assert np.allclose(np.unique(W_), CLS, atol=1e-6), np.unique(W_)
q25, q50, q75 = np.quantile(F_, [0.25, 0.5, 0.75])
print(f"F range {F_.min():.4f}..{F_.max():.4f}; quartiles {q25:.4f} {q50:.4f} {q75:.4f}; U range {U_.min():.4f}..{U_.max():.4f}; L range {L_.min():.4f}..{L_.max():.4f}")
assert (round(q25, 3), round(q50, 3), round(q75, 3)) == (0.340, 0.493, 0.615)
FB = [0, q25, q50, q75, 0.75, 1.0000001]; FL = ["< 0.34", "0.34–0.49", "0.49–0.62", "0.62–0.75", "> 0.75"]
WB = [0.40, 0.475, 0.575, 0.675, 0.75]
WCOL = ["#efe9d8", "#f6dc86", "#b3d0ea", "#c7a6d4"]      # four distinct soft pastels, not a ramp
WL = ["0.45  architecture and pathways", "0.50  + preservation", "0.65  + source", "0.70  + source and preservation"]
UB = [0, 0.6, 0.7, 0.8, 0.9, 1.0000001]; UL = ["< 0.6", "0.6–0.7", "0.7–0.8", "0.8–0.9", "> 0.9"]
PAN = [("A", F_, FB, gm.SEQ_WARM), ("B", W_, WB, WCOL), ("C", U_, UB, gm.SEQ_COOL)]
W, L0, gap = 180.0, 9.0, 3.0
w = (W-L0-2*gap-0.5)/3; h = w*fc.ASPECT
top1 = 1.0; ex_top = top1+h+7.0; ex_h = 19.0; d_top = ex_top+ex_h+7.0; dh = 44.0
H = d_top+dh+10.0
F = ab.MMFig(W, H)
for k, (let, val, B, C) in enumerate(PAN):
    ax = ab.map_axes(F, L0+k*(w+gap), top1, w, ("bottom", "left") if k == 0 else ("bottom",))
    gm.classed_grid(ax, g.x_centroid_9473, g.y_centroid_9473, val, 5000, B, C)
    ab.finish_map(ax, let, sites)
    cnt = np.histogram(val, bins=B)[0]; assert cnt.sum() == 18774, cnt.sum()
    print(f"panel {let}: range {val.min():.4f}..{val.max():.4f}; class counts {cnt.tolist()}")
S = ab.Strip(F, L0, ex_top, W-L0, ex_h)
S.text(0, 1.6, "Favourability")
S.boxes(0, 6.0, list(zip(gm.SEQ_WARM, FL)))
S.text(0, 11.6, "Upper bound on favourability")
S.boxes(0, 16.0, list(zip(gm.SEQ_COOL, UL)))
xw = 88.0
S.text(xw, 1.6, "Evidence support")
for i, (c, l) in enumerate(zip(WCOL, WL)): S.box(xw, 6.0+i*3.9, c, l)
xl = 132.5
S.line(xl, 6.0, "Limit of the Gawler Craton", lw=1.0, ls=ab.DASH, length=6.0)
S.dot(xl+0.9, 9.9, "IOCG deposit")

# ---- D
d = dep.sort_values("F_baseline_ordinal_index", ascending=False).reset_index(drop=True)
assert set(np.round(d.support_weight_informed, 2)) <= {0.65, 0.70}, d.support_weight_informed.unique()
dl = 15.0; axd = F.ax(dl, d_top, W-dl-20, dh); ab.chart(axd); ab.chart_letter(axd, "D", dx_mm=-dl+1.0)
for q, s in ((q25, "lower quartile"), (q50, "median"), (q75, "upper quartile")):
    axd.axhline(q, color=gm.GREY, lw=0.5, ls=(0, (4, 2)), zorder=1)
    axd.text(1.008, q, s, transform=axd.get_yaxis_transform(), fontsize=ab.SMALL, va="center", ha="left")
def bar(x, lo, hi, fill):
    axd.plot([x, x], [lo, hi], color="black", lw=0.8, zorder=2, solid_capstyle="butt")
    for v in (lo, hi): axd.plot([x-0.09, x+0.09], [v, v], color="black", lw=0.8, zorder=2)
for i, r in d.iterrows():
    bar(i, r.L, r.U, None)
    axd.scatter([i], [r.F_baseline_ordinal_index], s=20, facecolor="black" if round(r.support_weight_informed, 2) == 0.65 else "white",
                edgecolor="black", linewidth=0.7, zorder=4)
axd.set_xlim(-0.6, 8.6); axd.set_ylim(0, 1); axd.set_xticks(range(9))
axd.set_xticklabels(["\n".join(" ".join(p.capitalize() for p in n.split()).rsplit(" ", 1)) for n in d.site_name], fontsize=6)
axd.tick_params(axis="x", length=0); axd.set_ylabel("Favourability", fontsize=gm.FS)
ex = -0.38
axd.scatter([ex], [0.155], s=20, facecolor="black", edgecolor="black", linewidth=0.7); axd.text(ex+0.14, 0.155, "Favourability, evidence support 0.65", fontsize=ab.SMALL, va="center")
axd.scatter([ex], [0.095], s=20, facecolor="white", edgecolor="black", linewidth=0.7); axd.text(ex+0.14, 0.095, "Favourability, evidence support 0.70", fontsize=ab.SMALL, va="center")
axd.plot([ex, ex], [0.012, 0.058], color="black", lw=0.8)
for v in (0.012, 0.058): axd.plot([ex-0.05, ex+0.05], [v, v], color="black", lw=0.8)
axd.text(ex+0.14, 0.035, "Lower and upper bounds", fontsize=ab.SMALL, va="center")
gm.save(F.fig, "fig7_support")
print(f"figure {W} x {H:.1f} mm; W palette {dict(zip(CLS, WCOL))}")
print(d[["site_name", "F_baseline_ordinal_index", "support_weight_informed", "L", "U"]].to_string())
