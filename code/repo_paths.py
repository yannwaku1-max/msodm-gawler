"""Paths and frozen constants for the MSODM Gawler repository.

Every script in code/ imports this module. All inputs are read from data/derived and results/
inside the repository; everything a script writes goes to outputs/ and never overwrites a
table of record in results/.
"""
import os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(REPO, "data", "derived")
RESULTS = os.path.join(REPO, "results")
OUTDIR = os.path.join(REPO, "outputs")
os.makedirs(os.path.join(OUTDIR, "TABLES"), exist_ok=True)

# names used by the scripts as they were run
M1 = MOD = DATA                                   # predictor stack and knowledge-driven index
STACK = os.path.join(DATA, "20_PREDICTORS", "predictor_stack_craton_5km.parquet")
WORK = os.path.join(RESULTS, "occurrence_model")  # site-to-cell map, clustered sites (read only)
R = os.path.join(RESULTS, "occurrence_model")     # label and fold table
V3 = OUTDIR                                       # tables written by the coverage and identifiability scripts
T = os.path.join(OUTDIR, "TABLES")
S_EFF = os.path.join(DATA, "det_S_eff.parquet")
P_IM = os.path.join(DATA, "det_p_im.parquet")

# frozen settings of the models of record
GRID = "craton_5km"; GRIDS = ["craton_5km"]; CRS = "EPSG:9473"
BUF = 25000.0          # spatial buffer around held-out clusters, metres
C_PEN = 0.25           # inverse L2 penalty of the logistic model
AREAS = [0.01, 0.02, 0.05, 0.10, 0.20]
TOL = 1e-10
OUT = OUTDIR
