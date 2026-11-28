# MSODM – Mineral-System Occurrence–Detection Model, Gawler Craton demonstration

Code, derived data and tables of record for

> Mpaka, Y. W., Diakondua, R., Tresor, H., & Kula, D.-M. Mineral-system occurrence–detection modelling separates geological favourability
> from exploration visibility. Submitted to *Natural Resources Research*.

The model treats the occurrence of a mineral deposit, its detection by each exploration method and
the placement of exploration tests as separate processes that share one latent state. This
repository holds the craton-scale demonstration on public data for iron oxide copper–gold systems
in the Gawler Craton, South Australia (5 km grid, 26,841 cells, 18,774 onshore fitted cells,
EPSG:9473).

## What runs from a clean copy

Everything below reads only `data/derived/` and `results/`, writes only to `outputs/`, and has
been run from this folder. The tables it writes are identical to the tables of record.

| Step | Script | Paper |
|---|---|---|
| Frozen occurrence model, six spatial folds | `code/01_occurrence_model/fit_occurrence_model.py` | Section 5.4, Table 3 |
| Five treatments of unmapped source rock | `code/02_coverage_and_identifiability/coverage_variants.py` | Section 5.4, Fig. 7a–d |
| Rare-event limit, constant detection, joint fit | `code/02_coverage_and_identifiability/identifiability.py` | Sections 2.6, 5.3, Fig. 7e, f |
| Detection-capability distributions | `code/03_detection/detection_summaries.py` | Section 5.2 |
| Five learning algorithms on identical folds | `code/04_algorithm_comparison/algorithm_comparison.py` | Section 5.4 |
| Favourability, support, bounds, deposits | `code/05_craton_statistics/*.py` | Sections 5.1, 5.5, Fig. 8d |
| Check of every number against the record | `verify.py` | all |

```
pip install -r requirements.txt
bash run_all.sh        # about five minutes
python verify.py       # 44 checks
```

## What needs the source geodata

The six map figures (`code/06_figures/fig3` to `fig8`) draw geology, structures, drillholes and
geophysical grids that are too large to hold here. They read the open-file products listed in
`docs/DATA_SOURCES.md` from the folder named by the environment variable `MSODM_PROJECT_ROOT`.
Figures 1 and 2 (`fig1_cartoon.py`, `fig2_schematic.py`) need no data.

## What is not yet in the repository

See `docs/STATUS.md`. In short: the script that computed the per-method detection probabilities
from the forward models was not kept, so `data/derived/det_p_im.parquet` and
`det_S_eff.parquet` are provided as computed, with the assumptions in
`results/detection/det_assumptions.md`; and the scripts that built the predictor stack and the
knowledge-driven index from the source data are held as run (`code/as_run_reference/`), with the
paths of the working session.

## Layout

```
code/                 scripts, numbered in the order of the paper
  repo_paths.py       paths and frozen constants used by every script
  as_run_reference/   scripts kept as they were run; not wired to this layout
data/derived/         model grid, predictors, index, detection tables, drillhole table
results/              tables of record, one folder per step
outputs/              written by the scripts; safe to delete
docs/                 results-to-code map, data sources, status
verify.py  run_all.sh  requirements.txt  CITATION.cff  LICENSE
```

## Data and licence

Source data are open-file products of the Geological Survey of South Australia (SARIG) and
Geoscience Australia, released under Creative Commons Attribution licences; `docs/DATA_SOURCES.md`
lists each one. The code is released under the MIT licence. Derived tables in `data/derived/` and
`results/` are released under CC BY 4.0.

## Use of AI

A large language model (Claude, Anthropic) assisted with code development and figure production.
The authors verified all outputs and are responsible for the method and its results.
