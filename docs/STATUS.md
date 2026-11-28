# Status of the repository

Checked on 2026-11-28 with Python 3.10.12 and the package versions in `requirements.txt`.

## Reproduced from this folder

`run_all.sh` followed by `verify.py`: 44 checks, all passed. The tables written to
`outputs/TABLES` equal the tables of record in `results/` to the last digit (run time excepted),
and the fold coefficients of the frozen occurrence model equal the record.

Figures 6 and 8 (`fig6_detection_ab.py`, `fig8_support_ab.py`) were run from this folder with
`MSODM_PROJECT_ROOT` pointing at the source geodata. Figures 3, 4, 5 and 7 use the same modules
and were run from the working folder, not yet from this one.

## Gaps to close before the repository is deposited

1. **Detection forward model.** The script that computed the per-method detection probabilities
   (`det_p_im`) and the capability of the record (`det_S_eff`) from the declared scenarios was
   not kept with the project. The two tables are provided as computed. The criterion, the
   acquisition geometry and every assumption are in `results/detection/det_assumptions.md`, and
   the `basis` column of `det_p_im` states the calculation row by row. The script has to be
   rewritten from that record and shown to return the same values.
2. **Predictor stack and knowledge-driven index.** The scripts that built
   `predictor_stack_craton_5km.parquet` and `baseline_percentiles_craton_5km.parquet` from the
   source grids and geology are in `code/as_run_reference/predictors_and_index/` as they were
   run. They carry the paths of the working session and have not been run from this folder.
3. **Other steps of the occurrence-model module** (clustering of sites, fold construction, fold
   register, sensitivity runs, assembly) are in `code/as_run_reference/occurrence_model_other_steps/`
   in the same state. Their outputs are in `results/occurrence_model/`.
4. **Source geodata for the map figures** are not redistributed here; `docs/DATA_SOURCES.md`
   and `docs/MAP_DATA_MANIFEST.md` list them. A reader needs the same folder layout or must edit
   the paths at the head of `code/06_figures/mapstyle.py` and `figcommon.py`.
5. **Version control and DOI.** The folder is not yet a git repository and has no DOI.

`_to_delete/` holds two files left by a failed write; it can be removed.
