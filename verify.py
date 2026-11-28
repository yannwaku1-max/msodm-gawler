"""Check the repository outputs against the tables and numbers of record.

Run after run_all.sh (or after any single script). Two kinds of check:
  1. every table a script wrote to outputs/ is compared with its copy of record in results/;
  2. the headline numbers quoted in the paper are recomputed from data/derived and outputs/.
Exit status is 0 only if every check that could be run passes.
"""
import os, sys
import numpy as np, pandas as pd

REPO = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(REPO, "data", "derived"); RES = os.path.join(REPO, "results"); OUT = os.path.join(REPO, "outputs")
ok = True; ran = 0

def report(name, passed, detail=""):
    global ok, ran
    ran += 1; ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + name + ("   " + detail if detail else ""))

def same_table(rel_out, rel_res, tol=1e-9):
    a, b = os.path.join(OUT, rel_out), os.path.join(RES, rel_res)
    if not os.path.exists(a):
        print("SKIP  " + rel_out + "   not yet produced"); return
    x, y = pd.read_csv(a), pd.read_csv(b)
    if x.shape != y.shape:
        report(rel_out, False, f"shape {x.shape} against {y.shape}"); return
    num = [c for c in y.select_dtypes("number").columns if c != "seconds"]   # run time is not a result
    dmax = float((x[num] - y[num]).abs().max().max()) if len(num) else 0.0
    txt = [c for c in y.columns if c not in num and c != "seconds"]
    same_txt = all((x[c].astype(str) == y[c].astype(str)).all() for c in txt)
    report(rel_out, dmax <= tol and same_txt, f"max abs difference {dmax:.2e}")

def close(name, value, expected, tol):
    report(name, abs(value - expected) <= tol, f"{value:.4g} (paper {expected:g})")

print("== tables written by the scripts against the tables of record")
for t in ("COVERAGE_MODELS_HELDOUT", "COVERAGE_MODELS_COEFFICIENTS", "INTERCEPT_SHIFT_CORRECTED",
          "IDENTIFIABILITY_EXACT_VS_OFFSET", "RARE_EVENT_APPROXIMATION"):
    same_table(f"TABLES/{t}.csv", f"coverage_and_identifiability/{t}.csv")
for t in ("DETECTION_SCENARIO_DISTRIBUTIONS", "DETECTION_UNRESOLVED_COVERAGE"):
    same_table(f"TABLES/{t}.csv", f"detection/{t}.csv")
for t in ("POSTFREEZE_ALGORITHM_DEMONSTRATION_summary", "POSTFREEZE_ALGORITHM_DEMONSTRATION_perfold"):
    same_table(f"TABLES/{t}.csv", f"algorithm_comparison/{t}.csv", tol=5e-4)
same_table("deposits_on_craton_index.csv", "craton/deposits_on_craton_index.csv", tol=1e-6)

print("\n== frozen occurrence model (Section 5.4, Table 3)")
p = os.path.join(OUT, "heldout_raw.csv")
if os.path.exists(p):
    h = pd.read_csv(p)
    cm = h.groupby("held_out_cluster_id")[["ml_percentile", "baseline_percentile"]].mean()
    close("held-out statistic, fitted model", cm.ml_percentile.mean(), 0.76, 0.005)
    close("held-out statistic, knowledge-driven index", cm.baseline_percentile.mean(), 0.72, 0.005)
    report("index higher than model in 4 of 6 clusters", int((cm.baseline_percentile > cm.ml_percentile).sum()) == 4)
    fc = pd.read_csv(os.path.join(OUT, "fold_coefficients.csv")); rec = pd.read_csv(os.path.join(RES, "occurrence_model", "FOLD_COEFFICIENTS.csv"))
    cols = [c for c in fc.columns if c.startswith("coef_") or c == "intercept"]
    report("fold coefficients equal the record", float((fc[cols] - rec[cols]).abs().max().max()) < 1e-9)
    for c, k in (("coef_A04_cls", 1.8), ("coef_A03_cba_mean_um_s2", 3.3), ("coef_B03_max", 9.9)):
        close("fold range of " + c, fc[c].max() / fc[c].min(), k, 0.06)
else:
    print("SKIP  outputs/heldout_raw.csv not yet produced")

print("\n== treatments of unmapped source (Table 3)")
p = os.path.join(OUT, "TABLES", "COVERAGE_MODELS_HELDOUT.csv")
if os.path.exists(p):
    c = pd.read_csv(p); s = c.groupby(["model", "cluster"]).pct.mean().groupby("model").mean()
    for key, exp in (("D0", 0.865), ("G1", 0.840), ("G3b", 0.826), ("G3_", 0.726), ("G2", 0.683)):
        m = [k for k in s.index if k.startswith(key)]
        close("mean of cluster means, " + m[0], s[m[0]], exp, 0.0015)

print("\n== detection capability (Section 5.2)")
se = pd.read_parquet(os.path.join(D, "det_S_eff.parquet"), columns=["cell_id", "scenario_id", "S_eff"])
st = pd.read_parquet(os.path.join(D, "20_PREDICTORS", "predictor_stack_craton_5km.parquet"), columns=["cell_id", "onshore_GSHHG"])
on = se.merge(st, on="cell_id"); on = on[on.onshore_GSHHG.astype(bool)]
report("onshore fitted cells = 18,774", on.cell_id.nunique() == 18774)
m = on.groupby("scenario_id").S_eff.mean()
for sc, exp, tol in (("SC01", 0.49, 0.005), ("SC02", 0.71, 0.005), ("SC03", 0.54, 0.005), ("SC06", 0.24, 0.005),
                     ("SC04", 0.14, 0.005), ("SC05", 4e-4, 5e-5), ("SC07", 0.77, 0.005)):
    close("mean detection capability, " + sc, m[sc], exp, tol)
pim = pd.read_parquet(os.path.join(D, "det_p_im.parquet")); u = pim[pim.cell_id == "uniform"].set_index(["method_id", "scenario_id"]).p_im
close("airborne magnetics, SC01", float(u["GP01", "SC01"]), 0.68, 0.005)
close("airborne magnetics, barren scenario SC08", float(u["GP01", "SC08"]), 0.55, 0.005)

print("\n== favourability, support and bounds (Section 5.5)")
g = pd.read_parquet(os.path.join(D, "craton_index_support.parquet")); F, W = g.F_baseline_ordinal_index, g.support_weight_informed
q = F.quantile([0.25, 0.5, 0.75]).values
for name, v, e in (("lower quartile", q[0], 0.34), ("median", q[1], 0.49), ("upper quartile", q[2], 0.62), ("maximum", F.max(), 0.92)):
    close("favourability " + name, v, e, 0.006)
for w, e in ((0.45, 0.61), (0.50, 0.07), (0.65, 0.25), (0.70, 0.07)):
    close(f"share of cells with support {w:.2f}", float((np.isclose(W, w)).mean()), e, 0.006)
close("cells with a basement-reaching drillhole", float(g.has_bh.mean()), 0.129, 0.001)
close("cells more than 10 km from one", float((g.dist_bh_km > 10).mean()), 0.60, 0.006)
close("cells more than 25 km from one", float((g.dist_bh_km > 25).mean()), 0.33, 0.006)
L, U = np.sort(g.L.values), np.sort(g.U.values); n = len(g)
sep = int((n - np.searchsorted(L, g.U.values, side="right")).sum())          # ordered pairs with L_j > U_i
close("pairs of cells with non-overlapping intervals, per cent", 100.0 * sep / (n * (n - 1) / 2), 0.12, 0.005)

print(f"\n{ran} checks run; " + ("all passed" if ok else "AT LEAST ONE FAILED"))
sys.exit(0 if ok else 1)
