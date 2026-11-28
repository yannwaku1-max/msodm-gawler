# Where each result of the paper comes from

| Result in the paper | Value | Script | Table |
|---|---|---|---|
| Onshore fitted cells | 18,774 (469,350 km²) | `05_craton_statistics/craton_index_support_bounds.py` | `data/derived/craton_index_support.parquet` |
| Cells with a basement-reaching drillhole | 12.9% | same | same (`has_bh`) |
| Cells more than 10 km / 25 km from one | 60% / 33% | same | same (`dist_bh_km`) |
| Cover thickness in craton drillholes | median 13 m, p90 60 m | `05_craton_statistics/craton_summaries.py` | `results/craton/craton_stats2_output.txt` |
| Mean detection capability by scenario | 0.49, 0.71, 0.54, 0.14, 4 × 10⁻⁴, 0.24, 0.77 (SC01–SC07) | `03_detection/detection_summaries.py` | `results/detection/DETECTION_SCENARIO_DISTRIBUTIONS.csv` |
| Detection probability by method | Fig. 6g | (forward model; see `docs/STATUS.md`) | `data/derived/det_p_im.parquet`, rows `cell_id = uniform` |
| Frozen model, held-out statistic | 0.76 (index 0.72) | `01_occurrence_model/fit_occurrence_model.py` | `results/occurrence_model/RESULTS.csv` |
| Coefficient ranges over folds | × 1.8, × 3.3, × 9.9 | same | `results/occurrence_model/FOLD_COEFFICIENTS.csv` |
| Treatments of unmapped source | 0.865, 0.840, 0.826, 0.726, 0.683 | `02_coverage_and_identifiability/coverage_variants.py` | `results/coverage_and_identifiability/COVERAGE_MODELS_HELDOUT.csv` |
| Mapping-indicator and source coefficients | +0.76 ± 0.14, −0.09 ± 0.15 | same | `…/COVERAGE_MODELS_COEFFICIENTS.csv` |
| Intercepts under constant detection | −8.70 to −1.48 | `02_coverage_and_identifiability/identifiability.py` | `…/RARE_EVENT_APPROXIMATION.csv` |
| Rank correlation with and without detection | ≥ 0.994 (0.984 for SC05) | same | `…/IDENTIFIABILITY_EXACT_VS_OFFSET.csv`, `INTERCEPT_SHIFT_CORRECTED.csv` |
| Five learning algorithms | 0.80, 0.59, 0.69, 0.70, 0.49 | `04_algorithm_comparison/algorithm_comparison.py` | `results/algorithm_comparison/*summary.csv` |
| Favourability quartiles and maximum | 0.34, 0.49, 0.62; 0.92 | `05_craton_statistics/craton_index_support_bounds.py` | `data/derived/craton_index_support.parquet` |
| Evidence support classes | 0.45, 0.50, 0.65, 0.70 in 61, 7, 25, 7% of cells | same | same |
| Pairs of cells with non-overlapping intervals | 0.12% | `verify.py` | same |
| Deposits on the index | Fig. 8d | `05_craton_statistics/craton_index_support_bounds.py` | `results/craton/deposits_on_craton_index.csv` |

## Figures

| Paper | Script in `code/06_figures` | File written to `outputs/figures` |
|---|---|---|
| Fig. 1 | `fig1_cartoon.py` | `fig1_cartoon` |
| Fig. 2 | `fig2_schematic.py` | `fig1_msodm_concept` |
| Fig. 3 | `fig3_framework_ab.py` | `fig3_gawler_framework` |
| Fig. 4 | `fig4_architecture_ab.py` | `fig8_architecture` |
| Fig. 5 | `fig5_observation_ab.py` | `fig4_observation` |
| Fig. 6 | `fig6_detection_ab.py` | `fig5_detection` |
| Fig. 7 | `fig7_occurrence_ab.py` | `fig6_occurrence` |
| Fig. 8 | `fig8_support_ab.py` | `fig7_support` |

The file names follow an earlier figure order; the scripts carry the numbers of the paper.
