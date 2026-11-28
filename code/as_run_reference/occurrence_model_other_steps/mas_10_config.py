import sys, os, json
sys.path.insert(0, os.path.expanduser('~/.local/lib/python3.10/site-packages'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mas_00_paths import *
import pandas as pd
Cf = pd.read_csv(WORK+'/fold_coefficients.csv')
cfg = {
 "module": "21_ML_OCCURRENCE_MODELLING_v1", "step": "22_MODEL_ASSESSMENT",
 "generated": "2026-10-12", "analysis_crs": "EPSG:9473",
 "method": "Mineral-System Occurrence-Detection Model, Mpaka et al., in preparation (MSODM)",
 "project_lead": "Yann Waku Mpaka",
 "headline": "Exactly ONE model was fitted, on ONE grid, once. No algorithm tournament and no hyperparameter search were run. The model was NOT retained; see MODEL_DECISION.md.",
 "reviewer_label_approval": "pending on every row of IOCG_LABEL_REGISTER_v2.csv; no individual label is approved and nothing here implies approval",
 "nothing_fitted_on": {
   "competition_1km": "NO MODEL FITTED. 3 expanded positive sites have a cell; 3 clusters; every LOCO fold has 2 training positives against 4 free parameters. Also no admissible density proxy exists at 1 km, so the predictor set would be blind to the hematite-dominant facies of 7 of the 9 positives.",
   "corridor_2p5km": "NO MODEL FITTED. 2 expanded positive sites have a cell; 2 clusters; every LOCO fold has 1 training positive.",
   "core_positive_set_all_grids": "NO MODEL FITTED. 1 site, 1 cluster; leave-one-cluster-out is NOT CONSTRUCTIBLE because holding out the only cluster leaves zero training positives."
 },
 "fitted_model": {
  "grid": "craton_5km", "label_set": "expanded (9 sites, 6 clusters at 10 km single linkage)",
  "estimator": "sklearn.linear_model.LogisticRegression",
  "model_class": "L2-penalised logistic regression, linear in 3 standardised predictors",
  "sampling_design": "presence-background (positive-unlabelled)",
  "sampling_design_statement": "Background cells are drawn from the whole onshore domain and are NOT confirmed geological negatives. No cell is asserted to be barren. The 55 uncertain_candidate_unlabelled and 7 excluded sites are NOT entered as zeros.",
  "output_quantity": "linear predictor eta, read as a RELATIVE INTENSITY SCORE and reported as its percentile rank within the evaluation domain",
  "output_is_not": ["an occurrence probability", "a likelihood", "a posterior", "a calibrated chance of anything", "a quantity that may be substituted into a Bayesian posterior-occurrence equation as a prior"],
  "why_not_a_probability": "Calibration would require a known constant labelling rate c and a detection model p(theta). STOP_CONDITION_ASSESSMENT.md conditions 1, 5 and 6 establish that c is non-constant and not estimable from held data, that the denominator varies by a factor of 13 between two defensible grids, and that no detection model exists. The relabelling does not change any of the three.",
  "predictors": [
    {"id": "A03", "column": "A03_cba_mean_um_s2", "dependency_group": "gravity (1 dependency group with a recorded application from 4 gravity grids)", "effective_support_m": 2500, "valid_pct_on_grid": 71.3125, "direction": "high favourable", "geological_basis": "density architecture; the held density contrast for the target is +160 to +2290 kg/m3 with the giant hematite breccia systems at the high end. The ONLY held proxy that responds to the hematite-dominant, magnetically quiet half of the inclusive target, which is 7 of the 9 reconciled positives."},
    {"id": "A04", "column": "A04_max_structural_rank", "transform": "fixed ordered class v/3 -> 0, 0.3333, 0.6667, 1", "dependency_group": "Module 4 structure register", "effective_support_m": 5000, "valid_pct_on_grid": 100.0, "direction": "high favourable", "geological_basis": "pathway hierarchy. The ordering rule depends only on length, connected-component size, named-structure length, basin-bounding status and proximity to an intrusive margin; DATA_LEAKAGE_AUDIT.md L7 checked and cleared it of every occurrence-derived field."},
    {"id": "B03", "column": "max(B03_hiltaba_grv_exposed_frac, B03_hiltaba_grv_interpreted_frac)", "dependency_group": "magmatic suite map", "effective_support_m": 5000, "valid_pct_on_grid": 100.0, "direction": "high favourable", "geological_basis": "magmatic source and heat engine; the target definition is Hiltaba-age and the type deposit is hosted in the Roxby Downs Granite. max not mean, because averaging an outcrop-constrained observation with a sub-cover interpretation is forbidden by the register."}
  ],
  "predictors_excluded_a_priori": {
    "A01 VRTP magnetic amplitude": "architecture role already carried by A03; amplitude alone addresses only the magnetite-dominant facies, which is 1 of the 9 reconciled positives",
    "D01 CBA horizontal gradient": "same gravity parent field as A03 - one predictor per dependency group",
    "A05 first-order intersection count": "same Module 4 structure register as A04",
    "D02 distance to >=2nd-order structure": "same Module 4 structure register as A04",
    "A06 distance to Hayward trace": "valid on 20.85% of the grid; nodata stays nodata and is never filled",
    "F01 cover thickness 10 km": "valid on 9.84% of the grid",
    "E02 eTh": "not populated at 5 km; and a recorded leakage WATCH at rho = -0.322 against distance to the nearest known IOCG positive",
    "E01 radiometric K": "INADMISSIBLE - fails the register's bias screen at rho = -0.546",
    "E04 mapped iron-oxide alteration": "part of the TARGET DEFINITION, not a predictor of it",
    "every observation-bias feature OB01-OB15": "forbidden in the geological model by construction; OB01 cover-as-detection is deliberately absent so it is never in the same term as F01-as-preservation"
  },
  "n_free_parameters": 4, "parameter_breakdown": "1 unpenalised intercept + 3 penalised coefficients",
  "events_per_parameter": "1.5 to 2.0 (6 to 8 training positives over 4 parameters), against a conventional minimum of 10",
  "regularisation": {
    "penalty": "L2 (ridge)", "sklearn_C": 0.25,
    "equivalent_prior": "zero-mean Gaussian, SD 0.5 logits per standardised-predictor unit, on each coefficient",
    "intercept_penalised": False,
    "intercept_rationale": "the intercept absorbs the background prevalence, which is a property of the grid and the domain and not of geology; penalising it would shrink an arbitrary quantity",
    "how_chosen": "FIXED A PRIORI from the prior-scale argument above, before any fit. NEVER tuned on any fold, inner or outer. No search was run.",
    "varied_afterwards_as_sensitivity_only": "prior SD 0.25, 0.5 (primary), 1.0 and near-unpenalised; held-out cluster percentiles moved by less than 0.04 and the primary value was not changed"
  },
  "solver": "lbfgs", "max_iter": 5000,
  "evaluation": {
    "scheme": "F2v2 leave-one-IOCG-cluster-out, 6 folds, geological clusters held out intact",
    "training_exclusion_buffer_m": 25000,
    "buffer_basis": "the largest round value that leaves all six clusters intact; the binding constraint is XE01 to XE02 at 26808.6 m. It is BELOW the 52 km correlation length of the complete Bouguer anomaly and no buffer satisfies both constraints - see CLUSTER_AND_FOLD_RECALCULATION.md s4.",
    "what_the_buffer_removes": "all cells within 25 km of any held-out site, from the training PRESENCES and from the training BACKGROUND alike",
    "evaluation_domain_cells": 18774,
    "evaluation_domain_definition": "onshore craton_5km cells with the baseline defined AND all three ML predictors valid; identical for both methods so the comparison is on equal terms",
    "area_denominator_km2": 469350.0,
    "capture_area_fractions_pct": [1, 2, 5, 10, 20],
    "statistic_reported": "percentile rank of the held-out site's cell within the evaluation domain, and whether it falls inside the top q fraction of the domain",
    "no_interval_attached": "A single-positive fold's rank statistic has SD sqrt(1/12) = 0.2887. Pooling 6 folds gives 0.1179 only if they were independent, and each training set shares 5 of 6 clusters with every other. No confidence or credible interval is attached. The earlier +/-0.15 figure is withdrawn and not reused."
  },
  "leakage_control": {
    "no_global_fit_before_splitting": "the rank-to-uniform transform and the standardisation are fitted on the training cells of each fold only (rank_std_fit() builds its ECDF edges from Xraw[train_mask]) and applied unchanged to the held-out cells",
    "no_feature_selection_anywhere": "the 3 predictors are fixed a priori on geological grounds, so there is no selection step to leak - a stronger guarantee than in-fold selection on 6 events",
    "no_observation_bias_feature_in_the_model": "verified; the intersection of the model's feature ids with OB01-OB15 is empty",
    "irreducible_leakage_that_remains": "the labels themselves. 100% of positives lie within 2 km of a mineral drillhole against 23.0% of background (DATA_LEAKAGE_AUDIT.md L1). This is in the dependent variable and no feature engineering removes it."
  },
  "fold_coefficients": Cf.to_dict(orient='records'),
  "fold_coefficient_stability": {
    "coef_A03_min_max_ratio": "0.111 to 0.366, 3.3x",
    "coef_A04_min_max_ratio": "0.324 to 0.584, 1.8x",
    "coef_B03_min_max_ratio": "0.035 to 0.342, 9.9x",
    "reading": "The coefficients are NOT individually interpretable. B03 varies by a factor of 9.9 depending only on which geological cluster is held out. The two folds with the fewest training positives (XE01 at 6, XE02 at 7) produce the largest A03 and B03 coefficients. No coefficient is reported as a measure of the geological importance of its predictor."
  }
 }
}
json.dump(cfg, open(OUT+'/MODEL_CONFIGURATION.json','w'), indent=1)
print('wrote MODEL_CONFIGURATION.json')
