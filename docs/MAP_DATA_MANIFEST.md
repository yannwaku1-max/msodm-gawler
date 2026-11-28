# MAP DATA MANIFEST — craton-scale figures, MSODM paper v2

Built 2026-11-28. Read-only audit of the project; nothing outside `MSODM_PAPER_v2/` was written or changed.
Every layer below was opened by `work/manifest_check.py` (69 opened, 0 failed; log `work/manifest_check_output.txt`).
CRS values are those declared in each file. Bounds are in EPSG:9473 (GDA2020 Australian Albers), km.
Geometry was checked on `work/craton_extent_check.png` (diagnostic, not a paper figure): all layers register, no CRS misplacement.

Path shorthand (all under `NGEA competiton/`):
- `S2` = `NGEA_GEOLOGICAL_STAGE2_v1`
- `M4` = `S2/18_MODULE4_REGIONAL_TO_NGEA_GEOLOGY_v1/20_GPKG/MODULE4_REGIONAL_EPSG9473.gpkg` (the same layers, without the numeric prefix, are also in `PKG/02_geology_chronology/module4_*_EPSG9473.gpkg`)
- `PKG` = `S2/21_ML_OCCURRENCE_MODELLING_v2/31_FINAL_PACKAGE_v2/data`
- `M1` = `S2/21_ML_OCCURRENCE_MODELLING_v1`
- `M25` = `S2/25_TOP5_TARGETS_AND_PROSPECTIVITY_v1/GIS/01_GEOPACKAGE`
- `V2`, `V3` = `S2/24_PROXY_INTEGRATION_AND_INFLUENCE_v2`, `_v3`
- `G17` = `S2/17_GEOPHYSICS_ACQUISITION_v1`
- `LF` = `S2/28_LEAPFROG_3D_v1`
- `G4` = `4 Geophysics`

## 0. Recommended common map frame (EPSG:9473, metres)

| | xmin | xmax | ymin | ymax | size |
|---|---|---|---|---|---|
| **Frame A — craton + province + whole 5 km grid (recommended)** | −320,000 | 670,000 | −3,960,000 | −2,845,000 | 990 × 1,115 km, aspect 0.888 (portrait) |
| Frame B — SARIG craton outline only, tighter | −135,000 | 670,000 | −3,955,000 | −2,865,000 | 805 × 1,090 km |

Basis: SARIG Gawler Craton outline x −98.9..634.2, y −3917.1..−2899.6 km; Gawler Province polygon and S1 domains x −285.5..634.2, y −3924.1..−2880.2 km; 5 km grid raster −290..610, −3925..−2880 km. Frame A leaves about 30–36 km on every side of the union. At 170 mm page width Frame A is about 1:5,800,000. The competition rectangle (−50..502, −3434..−2991 km) occupies about 22 % of Frame A.

## 1. Craton outline, domains, coastline

| Item | File :: layer | Format / CRS | Bounds (km) | Count | Symbolise by | Source as recorded | Extent |
|---|---|---|---|---|---|---|---|
| Gawler Craton outline (official) | `Geology/gawler_craton_outline_GDA2020_gdb/gawler_craton_outline.gdb` :: `Gawler_Craton_Outline` | FileGDB, EPSG:7844 | x −98.9..634.2, y −3917.1..−2899.6 | 2 polygons (main 530,334 km² + 1,692 km² northern outlier) | outline only (`NAME`) | SARIG, Dept for Energy and Mining, South Australia, CC BY 3.0 AU | WHOLE CRATON |
| Gawler Craton + Gawler Province named polygons | `M4` :: `01_boundaries__gawler_named_boundaries` | GPKG, EPSG:9473 | x −285.5..634.2, y −3924.1..−2880.2 | 2 (`Gawler Province` 705,202 km²; `Gawler Craton` 532,918 km²) | `NAME` | "SA geological provinces Archaean to early Mesoproterozoic compilation" (via Geology Map Package v1) | WHOLE CRATON |
| Domains (solid geology, Archaean–early Mesoproterozoic) | `M4` :: `02_domains__S1_solid_domain` | GPKG, EPSG:9473 (mixed Polygon/MultiPolygon/GeometryCollection — keep polygon parts only) | as above | 32 | `attribute_value` | derived from SARIG mesac562 solid geology, attribute `DOMAIN` | WHOLE CRATON |
| Provinces / subdomains | `M4` :: `02_domains__S2_solid_province` (13), `S3_solid_sg_province` (6), `S4_surface_2M_province` (34) | GPKG, EPSG:9473 | as above | 13 / 6 / 34 | `attribute_value` | same solid geology (`PROVINCE`, `SG_PROVINC`); 2M surface geology | WHOLE CRATON |
| Coastline / land mask | `G17/boundaries/GSHHG_land_f_gawler_region_EPSG4326.geojson` (full Australia: `GSHHG_land_f_australia_EPSG4326.geojson`) | GeoJSON, EPSG:4326 | x −503..1106, y −4086..−2600 | 1 multipolygon | fill / line | GSHHG full resolution level 1, Wessel & Smith (1996); lakes not subtracted | beyond craton |
| South Australian state border | **NOT FOUND** | | | | | | |

Notes on S1 domains — read before drawing:
- These are **domain-attribution envelopes**, not published domain boundaries. Module 4 states that no domain polygon layer exists in the source; each area is the union of solid-geology polygons carrying one `DOMAIN` value.
- Single-name domains present: Nawa, Nuyts, Gawler Range Volcanics, Noolyeana, ?Fowler, Olympic, Hughes, Cleve, Peake and Denison, ?Nuyts, Coober Pedy, Fisher, Spencer, Harris Greenstone, Wilgena, Coulta, Fregon Subdomain, plus six "Crustal element" slivers.
- **Christie, Fowler (unqueried), Mount Woods and Wilgena as a large area do not exist as single polygons**: they appear only inside multi-domain strings ("Chrisite, Wilgena, Harris Greenstone, Olympic" 41,380 km²; "Christie, Fowler, Wilgena, Nuyts, Mount Woods" 39,019 km²). One record has `<NULL>` (50,254 km²). Wilgena alone is 1,207 km², Coulta alone 306 km².
- The envelopes extend to the Gawler Province limit and offshore across the Bight; they are not clipped to the coast.
- "Olympic Cu–Au Province" as a published polygon: **NOT FOUND**. Only the `Olympic Domain` envelope (34,967 km²) is held.

## 2. Hiltaba Suite and Gawler Range Volcanics

| File :: layer | CRS | Bounds (km) | Count | Symbolise by | Source | Extent |
|---|---|---|---|---|---|---|
| `M4` :: `03_magmatic__magmatic_bodies_all_evidence_classes_tagged` (filter `suite_key` in `hiltaba`, `grv`) | EPSG:9473 | all suites x −280..568, y −3923..−2941; Hiltaba+GRV subset x 3..568, y −3836..−3050 | 5,601 bodies, 3,889 Hiltaba+GRV | `suite_key`, then `evidence` (mapped / interpreted / inferred), `dataset_id` | Module 4 from SARIG layers: D1 `regional_surface` 2M surface geology; D2 `detail_surface` 100K; D3 `solid_arch_early_polygons` (mesac562); D6 `ec_gawler_solid_polygons` (GDP00034) | D1 + D3 craton-wide; D2 competition + 50 km halo only; D6 eastern-central Gawler only (x 140..572, y −3500..−3152) |
| `M4` :: `03_magmatic__suites_D3_interpreted` | EPSG:9473 | x −280..562, y −3923..−3050 | 535 | `suite_key` | SARIG mesac562 solid geology | WHOLE CRATON — **best single consistent layer** |

Counts in the tagged layer: Hiltaba — D3 interpreted 276 (30,834 km²), D6 interpreted 25, D6 inferred 80, D1 mapped 275, D2 mapped 632. GRV — D3 interpreted 25 (61,015 km²), D6 interpreted 5, D6 inferred 14, D1 mapped 124, D2 mapped 2,433.
For a uniform craton map use **D3 only** (optionally D1 outcrop on top). D2 and D6 overlap D3 and are of unequal coverage; drawing all evidence classes together makes the competition area look better endowed than the rest. Other suite keys are available in the same layer (Donington, St Peter, Tunkillia, Peter Pan, etc.).

## 3. Structures and Hayward & Skirrow traces

| Item | File :: layer | CRS | Bounds (km) | Count | Symbolise by | Source | Extent |
|---|---|---|---|---|---|---|---|
| First-order structures | `M4` :: `04_structure_hierarchy__first_order` (identical copy `M25/M25_TOP5_EPSG9473.gpkg` :: `structures_first_order`) | EPSG:9473 | x −285.5..634.2, y −3936.6..−2880.2 | 80 | `structure_kind`, `structure_name`, `evidence`, `length_km` | Module 4 hierarchy from SARIG solid-geology time-slice faults, SADM ShearDisplacementStructureView (`3 Geology/Gawler_public_structures.gpkg`), GDP00034 faults | WHOLE CRATON |
| Second / third order | `M4` :: `04_structure_hierarchy__second_order`, `__third_order` | EPSG:9473 | x −268..634, y −3916..−2903 / x −276..634, y −3899..−2921 | 1,365 / 1,993 | `structural_order` | as above | WHOLE CRATON (density uneven: GDP00034 detail in the east) |
| Hayward traces | `M25/M25_TOP5_EPSG9473.gpkg` :: `hayward_traces_interpreted` | EPSG:9473 | x 166.6..626.4, y −3535.2..−3167.0 | 53 | `graphic_class`, `legend_meaning` | project georeferencing of Hayward structural-interpretation graphics (fields `slide`, `shape_id`; Module 4 register: 'Hayward-derived traces georeferenced to approximately 1 km'); `not_survey_grade` | eastern Gawler drawing window only |
| Hayward intersections | same gpkg :: `hayward_intersections_492` | EPSG:9473 | x 173.1..607.9, y −3507.8..−3167.2 | 492 | `class`, `w`, `conf_joint` | Module 24 v2 derivation | drawing window only |
| Corridor axes / bands | `M4` :: `07_corridors__corridor_axes` (23), `07_corridors__corridor_bands_published_50km_full_width` (23) | EPSG:9473 | axes x −1395..2382, y −3986..−2061; bands x −280..593, y −3642..−2940 | 23 / 23 | `corridor_name`, `corridor_kind` | Module 4 constructed axes operationalising published trends — not mapped structures | craton; **clip axes to the frame** |

**Warning on `first_order`.** Only 52 of the 80 features are faults: 31 interpreted time-slice faults, 14 fault / shear-zone traces, 7 geophysically interpreted basement faults. The other 28 are 26 "derived domain-attribution envelope boundary" lines and 2 "province / craton compilation limit" lines; filter them out with `structure_kind` before plotting faults.
Named first-order structures (12): Big Swamp Bore Fault, Bulgunnia Shear Zone, Cadney Park Fault, Colona Shear Zone, Coorabie Shear Zone, Karari Shear Zone, Koonibba Shear Zone, Middle Bore Fault, Oolabinna Shear Zone, Tallacootra Shear Zone, Yarlbrinda Shear Zone, Yerda Shear Zone. The remainder carry `NOT NAMED IN SOURCE`. Elizabeth Creek Fault, Torrens Hinge Zone and Kalinjala Shear Zone are **not** named in the first-order layer (not searched in lower orders).

## 4. Deposits

| File :: layer | CRS | Bounds (km) | Count | Symbolise by | Source | Extent |
|---|---|---|---|---|---|---|
| `Deposit_Craton.shp` (root, 2 Nov) | EPSG:9473 (.prj GDA2020 Australian Albers) | x 232.5..823.6, y −3787.1..−3012.7 | 71 points | `site_name_`, `v2_label_c`, `v2_facies_`, `cox_and_si`, `mindep_cla`, `in_ngea_co`, `declared_r` | project label register (IOCGS001–071), same content as `PKG/01_boundaries_support/NGEA_MAP_PACKAGE_v1.gpkg` :: `reviewed_site_register_pending` | eastern and central craton; IOCG candidates only |
| `PKG/02_geology_chronology/local_deposits.gpkg` :: `mines_and_mineral_occurrences_all` | EPSG:7853 | x −315..888, y −4187..−2817 | 8,865 points | `DEPOSIT_NAME`, `DEPOSIT_COMMODITIES`, `MAJOR_COMMODITY_CODE`, `MINDEP_CLASS_CODE`, `SIZE_TYPE_VALUE`, `STATUS_TYPE_VALUE`, `COX_AND_SINGER_CLASS`, `DISCOVERY_YEAR` | SARIG mines and mineral deposits | WHOLE STATE — **use this for commodity and class** |
| same gpkg :: `mineral_major_mines` | EPSG:7853 | x 21..813, y −3867..−3188 | 31 | `PROJECT_NAME`, `COMMODITIES`, `DEVELOPMENT_STATUS` | SARIG major mines and projects | whole state |
| `LF/09_TARGETS/deposits_CuAuU_named_points.csv` | EPSG:28353 (columns `East_MGA53_GDA94`, `North_MGA53_GDA94`) | x 54..492, y −3434..−3123 | 38 | `Name`, `Deposit_Class`, `Commodities`, `Active_Mine` | subset of the 742 SARIG records | competition rectangle only |

`Deposit_Craton.shp` has **no commodity field** and shapefile-truncated field names. Label classes: Olympic Dam = `core_positive`; Prominent Hill, Oak Dam West, Oak Dam East, Khamsin, Fremantle Doctor, Carrapateena, Punt Hill, Hillside = `expanded_positive` (the 9 fitted sites); 7 `excluded`; 55 `uncertain_candidate_unlabelled`. Wirrda Well is present (uncertain). **Moonta, Wallaroo, Challenger, Tarcoola and Tunkillia are not in it.**
All thirteen requested names are present in `mines_and_mineral_occurrences_all`, several with more than one record per deposit (e.g. Olympic Dam 4 rows, Prominent Hill 3): de-duplicate on `MINERAL_DEPOSIT_NO`. Useful exact names: `OLYMPIC DAM`, `PROMINENT HILL`, `CARRAPATEENA`, `OAK DAM WEST`, `OAK DAM EAST`, `KHAMSIN`, `WIRRDA WELL`, `PUNT HILL`, `HILLSIDE`, `MOONTA EASTERN LODE` (the "Significant to SA" Moonta record), `WALLAROO`, `CHALLENGER`, `TARCOOLA BLOCKS` (many small Tarcoola workings; the mine itself is `Tarcoola` in `mineral_major_mines`), `TUNKILLIA 223` / `TUNKILLIA 191` / `TUNKILLIA AREA 51`.

## 5. Cover thickness / depth to basement

| File | CRS | Bounds (km) | Count | Attribute | Source | Extent |
|---|---|---|---|---|---|---|
| `LF/02_SURFACE_POINTS/basement_top_points.csv` | lon/lat `Lon`,`Lat` GDA2020 (EPSG:7844); also MGA53 GDA94 and GDA2020 columns | x −296..883, y −4134..−2816 | 26,503 holes | `Cover_Thickness_m`, `Basement_RL_m`, `Strat_Name`, flags `In_NGEA`, `In_Gawler_Domains` | SARIG `drillholes_depthtobasement` (GDA2020), Dept for Energy and Mining | WHOLE STATE — **best craton cover layer (points)** |
| `LF/02_SURFACE_POINTS/08_archean_to_early_mesoproterozoic_top_points.csv` | EPSG:28353 columns `East_MGA53_GDA94`,`North_MGA53_GDA94` | x −296..868, y −3897..−2816 | 19,653 picks | `Top_Depth_m`, `Top_RL_m` | SARIG `dh_top_of_archean_to_early_mesoproterozoic` | whole state; a different hole set from the row above (Leapfrog register says difference them, do not merge) |
| `2 Drillholes_and+rock samples/Depth to crystalline basement/depth to crystalline basement/Depth To Crystalline Basement.gdb` :: `CrystallineBasementIntersectingDrillholes` (also `SeismicInterpretedBasement` 47,715 pts) | EPSG:4283 | x 7.6..458.0, y −3378..−3044 | 3,170 | `COVR_THICK`, `BASEMNT_RL` | supplied competition package | **competition area only** |
| 5 km grid columns `F01_cover_thickness_incell_m` (1,034 cells), `F01_cover_thickness_10km_m` (2,642 cells), `F01_n_basement_obs_*` in `M1/20_PREDICTORS/predictor_stack_craton_5km.parquet` | EPSG:9473 | grid | 26,841 cells | cover thickness; counts | built from the competition-area drillholes above | values only where observations exist (competition area) |

Gridded craton-wide cover-thickness surface: **NOT FOUND**. `WPA_DH_DTB.TIF` is a uint8 rendered image covering the WPA only (x −41..479, y −3412..−3020) and is not a quantitative grid. The Leapfrog `.obj` basement surfaces (`LF/06_SURFACES/09_basement_B_depth_to_basement.obj`) are an uncontrolled linear interpolation flagged as preview only. A craton cover map must therefore be drawn from the 26,503 points (points, or a declared interpolation with a support mask).

## 6. Potential-field grids

| File | CRS | Bounds (km) | Shape / cell | Units | Source | Extent |
|---|---|---|---|---|---|---|
| `PKG/03_geophysics_observed/KAT_RTP_TMI_CRATON_800M_9473.tif` | EPSG:9473 | x −403..855, y −4235..−2596 | 2048 × 1573, 800 m, nodata −99999 | nT | GA variable-RTP TMI, craton context extract (stride-10 of the national grid, about 0.00833° ≈ 900 m native in this extract) | WHOLE CRATON — **use for the magnetic panel** |
| `PKG/03_geophysics_observed/KAT_GRV_CBA_CRATON_800M_9473.tif` | EPSG:9473 | same | 2048 × 1573, 800 m | mGal | GA B4 2019 national gravity grid, complete Bouguer, eCat 133023 (native 0.00417° ≈ 400 m; effective resolution about 2.5 km) | WHOLE CRATON |
| `PKG/03_geophysics_observed/GRV_CBA_CRATON_400M_9473_ONSHORE.tif` (also `G17/20_PROCESSED_GRIDS/`) | EPSG:9473 | x −403..856, y −4235..−2596 | 4097 × 3147, 400 m | µm/s² (÷10 = mGal) | same GA B4; offshore set to NoData with GSHHG; a display copy | WHOLE CRATON — **use for the Bouguer panel** (read with `out_shape` about 1024 × 787) |
| `PKG/10_katona/KAT_GRV_RES2500_CRATON_800M_9473.tif`, `KAT_TMI_RES2500_CRATON_800M_9473.tif` (+ `_UC2500_`) | EPSG:9473 | x −403..855, y −4235..−2596 | 2048 × 1573, 800 m | mGal / nT | project derivative: field minus 2,500 m upward continuation (Module 21 Katona step) | WHOLE CRATON |
| `G17/craton_context/gawler_context_tmi_stride10.nc`, `_vrtp_stride10.nc`, `_vrtp_1vd_stride10.nc`, `_vrtp_UC4_8km_`, `_UC12_16km_` | **file declares an unnamed spherical GEOGCS**; project convention reads it as EPSG:4283 (FROZEN_CONFIG `crs_rule`) | 128.0–140.5° E, 38.5–24.0° S | 1741 × 1501, 0.00833° | nT | GA national TMI / VRTP products | whole craton; prefer the EPSG:9473 GeoTIFFs above |
| `G17/gravity/gawler_context_complete_bouguer_B4_400m.nc` | **no CRS in file** (assigned EPSG:4283 from `GRID_METADATA.json`) | 128–140.5° E, 38.5–24° S | 3480 × 3000, 0.00417° | µm/s² | GA eCat 133023 | whole craton, land and marine |

Native-resolution TMI (80 m `wpa_tmi_80m.nc`, `wpa_vrtp_80m.nc`, `KAT_RTP_TMI_ENV_200M_9473.tif`) exists **only for the WPA / 50 km envelope**. Craton-wide TMI at better than about 800–900 m is **NOT FOUND**; 800 m is ample for a page-size map (Frame A at 300 dpi and 170 mm is about 490 m per pixel).
Colour-stretch record from G13: common onshore Bouguer limits −1219.7 to +151.0 µm/s² (craton onshore 2nd–98th percentile).

## 7. Moho and MT resistivity

| File | CRS | Bounds (km) | Count / cell | Attribute | Source as recorded | Extent |
|---|---|---|---|---|---|---|
| `G4/NGEA_Gawler_lithospheric_architecture_targeting_package/deliverable/ml_grids/AuSREM_Moho_Gawler_points.csv` | lon/lat, EPSG:4283 per package | x −299..1096, y −4141..−2703 | 741 points, 0.5° | `moho_depth_km` (11–51 km) | "AusMoho2012 supplied with AuSREM" (AuSREM, ANU RSES) | WHOLE CRATON |
| `PKG/05_geophysics_modelled/AuSREM_Moho_depth_Gawler.tif` | EPSG:4326 | x −325..1124, y −4171..−2675 | 26 × 29, 0.5° (about 50 km) | km | same | WHOLE CRATON |
| `PKG/05_geophysics_modelled/GDP00037_MT_log10_resistivity_{35,60,100,150}km_10km.tif` (linear ohm m versions in `G4/NGEA_Gawler_lithosphere_targeting_stack_v2/deliverable/native_layers/`) | EPSG:28353 | x −236..853, y −3872..−3053 | 79 × 108, 10 km | log10(ohm m) | GDP00037, Thiel & Heinson Gawler AusLAMP MT inversion; linear in depth between native layers, then horizontal interpolation; station spacing 10–80 km, commonly about 50 km | most of the craton; **the model does not reach north of y ≈ −3053 km**, so the northern ~150 km of the craton (y −3053 to −2900 km: northern Nawa, Peake–Denison) has no MT slice |
| `G4/.../native_layers/GDP00037_MT_selected_depth_nodes.csv` | `x`,`y` EPSG:28353 (stack README) | x −226..844, y −3866..−3061 | 19,680 rows (4 depths × 4,920 nodes) | `depth_km`, `log10_resistivity` | same | as above |
| `PKG/05_geophysics_modelled/Gawler_architecture_predictors.gpkg` :: `mt_stations` | EPSG:28353 | x −178..933, y −4231..+2884 | 1,425 | `dataset`, `name` | station compilation | contains stray coordinates far outside Australia's south (y up to +2,884 km): clip to frame |

## 8. Nd isotopes, juvenile crust, geochronology

| File :: layer | CRS | Bounds (km) | Count / cell | Attribute | Source | Extent |
|---|---|---|---|---|---|---|
| `PKG/08_isotopes/SmNd_epsilon_2024_Gawler_EPSG4283.tif`, `SmNd_T2DM_Ma_2024_…`, `SmNd_residence_time_Ma_2024_…` | EPSG:4283 | x −299..1096, y −4141..−2703 | 1250 × 1400, 0.01° | εNd, T2DM (Ma), residence time (Ma) | Geoscience Australia Geochronology and Isotopes WCS, July 2024 release — a GA **interpolated** grid | WHOLE CRATON |
| `G4/Gawler_public_isotopes.gpkg` :: `ga_smnd` | EPSG:7844 | x −51..625, y −3898..−2960 | 711 points | Sm–Nd fields, `STRAT_UNIT_NAME` | GA isotope database | WHOLE CRATON (sparse in the west) |
| `S2/05_ISOTOPES/isotope_samples.csv` | lon/lat (`crs_as_found` per row; mostly GDA) | x −52..625, y −3898..−2942 | 2,389 rows | `isotope_system`, `value`, `model_age_Ma`, `magmatic_suite`, `source_reference` | project compilation (Reid & Payne 2017 Lu–Hf, GA Sm–Nd, others) | whole craton |
| `Gawler_juvenile_crust_GIS.zip` (root; contains `Gawler_juvenile_crust.gpkg` and `GeoTIFF_Albers/*.tif`: `hiltaba_epsilon_nd_t`, `hiltaba_juvenile_input_screen`, `all_felsic_tdm2_ma`, support masks) | not opened — **still zipped, no extracted copy found** | | | | project isotope atlas of 2026-10-08 | not verified |
| `PKG/02_geology_chronology/GEOCHRONOLOGY_ACQUISITION_PLAN.gpkg` :: `existing_dated_sites` | EPSG:9473 | x −283..828, y −3890..−2941 | 471 sites | `best_age_Ma`, `best_method_present`, `magmatic_suite`, `n_analyses_1620_1560` | project geochronology master (Module 1) from SARIG + GA | WHOLE CRATON |
| `S2/02_GEOCHRONOLOGY/geochron_sample_ages.csv` | lon/lat EPSG:7844 as supplied | same | 843 sample ages | `age_Ma`, `uncertainty_2sigma`, `dating_method_class`, `magmatic_suite`, `in_1620_1560_Ma_window`, `quality_flag` | same | WHOLE CRATON |
| `S2/16_HAYWARD_SKIRROW_CORRIDOR_v1/08_GIS/hiltaba_grv_corridor_tests.gpkg` :: `accepted_ages` | EPSG:9473 | x −258..742, y −3890..−3165 | 130 | `age_Ma`, `dating_method`, `suite` | Module 2 accepted Hiltaba/GRV ages | whole craton |

## 9. The 5 km craton grid and the occurrence model

Grid: `craton_5km`, EPSG:9473, 5,000 m cells, raster frame 209 rows × 180 columns, origin (−290,000, −2,880,000), bounds x −290..610, y −3925..−2880 km. 26,841 cells in the craton/province polygon; **18,774 fitted** (onshore by GSHHG and baseline defined); 8,067 offshore. `cell_id` = `craton_5km_<col>_<row>`.

| File | Rows × cols | Holds |
|---|---|---|
| `M1/20_PREDICTORS/predictor_stack_craton_5km.parquet` | 26,841 × 29 | `cell_id`, `col`, `row`, `x_centroid_9473`, `y_centroid_9473`, `in_competition_area`, `in_craton`, `in_corridor_band`, `onshore_GSHHG`; **A03** `A03_cba_mean_um_s2`; A01 `A01_vrtp_mean_nT`; **A04** `A04_max_structural_rank` (0 none 13,438; 1 third 2,243; 2 second 6,446; 3 first 4,714); **B03** `B03_hiltaba_grv_exposed_frac`, `B03_hiltaba_grv_interpreted_frac`, known-flag `B03_solid_geology_window` (1 in 5,429 cells); also D01, D02, A05, A06, F01 |
| `M1/21_BASELINE/baseline_percentiles_craton_5km.parquet` | 26,841 × 25 | `F_baseline_ordinal_index`, `percentile_within_grid_onshore`, `support_weight_informed`, `C_K1`, `C_K2`, `C_K4`, `C_K6`, `s_A01 … s_F01` |
| `V2/EXPORTS_FITTED_INPUTS/FITTED_INPUT_MATRIX_RAW.parquet` | 18,774 × 15 | the exact design matrix: `cell_id`, x, y, `A01_vrtp_mean_nT`, `A03_cba_mean_um_s2`, `A04_cls` (= rank/3), `B03_gated`, `B03_known`, `B03_max`, Hayward terms, `is_labelled_positive` |
| `V2/EXPORTS_FITTED_INPUTS/FOLD_TRAINING_MASK.parquet` | 18,774 × 7 | `train_fold_XE01 … XE06` (leave-one-cluster-out, 25 km buffer applied) |
| `V2/EXPORTS_FITTED_INPUTS/SUPPORT_MASKS.parquet` | 18,774 × 16 | window and finite-value flags |
| `S2/21_ML_OCCURRENCE_MODELLING_v2/09_ML_AUDIT/REPRODUCIBILITY_PACKAGE/LABEL_AND_FOLD_TABLE.csv` | 9 × 30 | the 9 label sites: `site_name`, `easting_EPSG9473`, `northing_EPSG9473`, `cell_id_craton_5km`, `cluster_id` (XE01–XE06), held-out fold, `ml_percentile`, `baseline_percentile`. Site-to-cell map: `…/site_and_cluster_tables/site_cell_map.csv` |
| `V3/TABLES/MAP_RELEASE_ML_5km.csv` | 18,774 × 9 | `cell_id`, `x`, `y`, **`pct_G3`**, **`pct_D0`**, `coverage_effect`, `S_eff_SC03`, `S_eff_SC05`, `S_eff_SC07` |
| `V2/TABLES/MSODM_COMPARISON_FULLGRID_SC03.csv` | 18,774 × 7 | `cell_id`, `x`, `y`, **`pct_G`**, **`pct_GO_SC03`**, `delta`, `S_eff_SC03` |
| `V3/TABLES/COVERAGE_MODELS_COEFFICIENTS.csv` | 29 fold rows | coefficients for D0, G1, G2, G3, G3b (per fold; `intercept_0`, `intercept_1` for G3) |
| `V2/TABLES/MSODM_COMPARISON_COEFFICIENTS.csv` | 48 fold rows | G (6 folds) and GO for SC01–SC07 (6 folds each) |
| `V2/EXPORTS_FITTED_INPUTS/FITTED_PARAMETERS_LONG.csv` | 156 rows | M2 family: coefficient, intercept, `mu_uniform`, `sd_uniform` per model × fold × feature |
| `…/REPRODUCIBILITY_PACKAGE/FOLD_COEFFICIENTS.csv` | 6 rows | the frozen three-predictor model (A03, A04, B03_max) |

**Which per-cell scores are stored:**
- **G** — stored (`pct_G`). `G_geology_no_MSODM` and `D0_coverage_diagnostic` have identical coefficients in every fold, so `pct_G` and `pct_D0` are the same model under two names.
- **GO** — stored for **SC03 only** (`pct_GO_SC03`). SC01, SC02, SC04–SC07: coefficients only.
- **D0** — stored (`pct_D0`).
- **G3** — stored (`pct_G3`, "mean held-out-fold percentile" on the release figure).
- **G1, G2, G3b** — **not stored per cell**; coefficients only. G2 is defined on the 5,429-cell window only.
- Frozen three-predictor model — per-cell not stored; 9 held-out site percentiles only.

**How to rebuild a missing surface** (`V2/EXPORTS_FITTED_INPUTS/TRANSFORMATION_AND_SHAP_SPECIFICATION.md`, verified there to reproduce held-out values exactly): for each fold c, take the training cells (`train_fold_c = 1`); for each feature, `u(v) = searchsorted(sorted training values, v, side='right') / n_train`; `z = (u − mean_train(u)) / sd_train(u)`; `eta = intercept + Σ coef·z`; percentile = rank of eta over the 18,774 cells / 18,773. `COVERAGE_MODELS_COEFFICIENTS.csv` gives coefficients and intercepts but **not** the mu/sd, so these must be recomputed from the matrix and mask (deterministic). GO additionally uses the scenario S_eff (`V2/DETECTION/det_S_eff.csv`); its exact entry into the linear predictor was not traced in this audit and must be read from the `V2/PROCESSING` scripts. Simpler and safer is to re-run the fit: scripts `V3/PROCESSING/w03_coverage.py` (D0, G1, G2, G3, G3b) and the V2 comparison script, L2 logistic, C = 0.25, lbfgs. The rule used to combine six folds into one map surface must be read from `w10_maprelease.py` before reproducing `pct_G3`.

**Do not use the 5 km GeoTIFFs in `V3/QGIS/01_GEOTIFF/` (`M24v3_D_*`, `_E_*`, `_F_*`) for craton figures**: they are 201 × 179 with bounds y −3885..−2880 km and drop the 27 southernmost fitted cells (southern Eyre and Yorke peninsulas, y < −3885 km). Values agree with the tables elsewhere (max difference 3e-8). Rasterise from the CSV tables instead.

## 10. Detection capability S_eff

| File | Grid / extent | Content |
|---|---|---|
| `V2/DETECTION/det_S_eff.csv` (24.7 MB, long format) | craton_5km, all 26,841 cells (incl. offshore) × 7 scenarios = 187,887 rows; join to coordinates on `cell_id` | `cell_id`, `scenario_id`, `S_eff`, group counts, `S_eff_lower_if_unknown_counted_as_not_applied`, `S_eff_upper_if_unknown_counted_as_applied`, `S_eff_upper_if_premGCAS_magnetics_credited_at_the_GCAS_value`, `unresolved_groups` |
| `V2/DETECTION/det_scenarios.csv` | 8 rows | scenario definitions SC01–SC08 (depth, radius, density contrast, susceptibility) |
| `V2/DETECTION/det_p_im.csv`, `det_D_ia.csv`, `det_assumptions.md` | | per-method detection probabilities and assumptions |
| `V3/TABLES/DETECTION_SCENARIO_DISTRIBUTIONS.csv` | | quantiles per scenario |

**Scenarios with per-cell S_eff: SC01–SC07 only. SC08 has no S_eff surface — NOT FOUND by design**: it is the barren iron-oxide discrimination scenario (Wirrda Well analogue) and feeds the false-positive rate, not detection.
S_eff medians / maxima: SC01 0.102 / 1.000; SC02 0.276 / 0.972; SC03 0.128 / 1.000; SC04 0.139 / 0.168; SC05 0.0004 / 0.005; SC06 0.226 / 0.417; SC07 0.477 / 1.000. S_eff is a **lower bound from the supported method subset** (Module 24 v3 §4), and more than half the cells sit at the floor value of each scenario; on the existing SC03 panel the high values form one large block that looks like a survey footprint, so a craton map will largely show survey coverage (source of the block not traced here).

## 11. WPA outline and competition boundary (inset locator)

| File :: layer | CRS | Bounds (km) | Count | Source |
|---|---|---|---|---|
| `NGEA2027_Architecture/00_REGISTER/gawler_reference_boundaries.gpkg` :: `wpa_outer_boundary` | EPSG:7853 | x −38.8..466.0, y −3410.5..−3021.3 | 1 polygon | supplied `8 Topography/WPA_OuterBoundary.zip` (raw `6 Land_acces_and_Administration/woomera prohibited area.zip` not extracted) |
| `M25/M25_TOP5_EPSG9473.gpkg` :: `competition_boundary` (also `M4` :: `01_boundaries__ngea_competition_area`; `G17/scope/NGEA_WPA_competition_extent_EPSG9473.geojson`) | EPSG:9473 | x −50.0..502.3, y −3434.3..−2990.9 | 1 polygon, 233,415.56 km² | project scope polygon (exact rectangle in EPSG:28353) |

## 12. Existing craton-scale figures (design reference; six viewed)

| File | One-line description |
|---|---|
| `S2/18_MODULE4_REGIONAL_TO_NGEA_GEOLOGY_v1/30_MAPS/M01_geological_domains_and_named_boundaries_regional.png` | Whole-craton domain map: filled S1 envelopes, province and craton outlines, GDP00034 hatch, competition box, masked sea, scale bar, north arrow, source footer — the closest template for a location/geology figure. |
| `S2/17_GEOPHYSICS_ACQUISITION_v1/30_FIGURES/G14_craton_competition_box.png` | Two-panel hillshaded onshore Bouguer over the whole craton window with the competition box and envelope; rainbow "Geosoft spectrum" ramp and a very heavy text column — good layout for extent, colour ramp should be replaced for a journal. |
| `S2/26_ML_TECHNICAL_ANNEX_v1/FIGURES/ML_F1_domain_and_labels.png` | The 5 km grid on the craton: fitted domain, solid-geology window, 9 labelled sites, with an Olympic Domain detail panel showing 25 km buffers — clean, minimal, already near publication style. |
| `V3/FIGURES/M24_F04_qualified_map_release.png` | Six-panel release: F, W_inf and Hayward ΔF at 2.5 km (competition only), coverage diagnostic, G3 ranking and S_eff SC03 at 5 km — but every panel is cropped to about x −70..650, y −3560..−2980 km, so none shows the whole craton. |
| `LF/08_SLIDE/FIG_craton_to_mantle_section.png` | NW–SE section, surface to 150 km: MT log10 resistivity from the four slices, Moho line, basement top, priority-area markers — true vertical scale, diverging blue–red ramp. |
| `S2/95_FIGURES/MAP3_craton_scale_magmatic_evolution.png` | Five small-multiple craton maps of dated bodies by age interval with method symbols and a 25 km no-data wash, plus an interval-width chart — useful small-multiple pattern for geochronology. |

Other craton-scale candidates not viewed: `G17/30_FIGURES/G02_craton_TMI_observed.png`, `G03_craton_VRTP_observed.png`, `G13_craton_onshore_Bouguer.png`; `…/30_MAPS/L01…L06_*_regional.png`; `S2/95_FIGURES/MAP1, MAP2, MAP4–MAP7`; `S2/26_…/FIGURES/ML_F2_predictors.png`. `outputs/09_figures/` holds only early competition-area figures.

## 13. Does F (and W_inf) exist craton-wide?

**No. The declared index of record exists only inside the 233,415 km² competition footprint.**

Evidence:
- Index of record: `V3/TABLES/percell_index_v3_2p5km.parquet` — 37,738 cells, x −51.2..501.2, y −3433.8..−2991.2 km (columns `F_v3`, `F_v3_hay`, `Winf_v3`, `L_v3`, `U_v3`, `C_K1 … C_K6`, `C_K3`, `C_K5a`, `C_K5b`, `I_Hayward`). The same footprint holds for `S2/22_K3_K5_INTEGRATION_v3/INTEGRATION/percell_components_v3_2p5km.parquet`, `S2/21_ML_OCCURRENCE_MODELLING_v2/05_ASSESSMENT/COMPONENT_EXPORTS/percell_components_v2_2p5km.parquet`, and every `M25/GEOTIFF/M25_*_2p5km.tif` (178 × 222, bounds −52.5..502.5, −3435..−2990 km, 37,738 valid cells).
- The v2 "5 km context" surfaces `…/05_ASSESSMENT/SURFACES/CONTEXT_F_v2_5km.tif` and `CONTEXT_Winf_v2_5km.tif` are also competition-only (89 × 112, −55..505, −3435..−2990 km, 9,532 cells).
- FROZEN_CONFIG states the 2.5 km grid "covers the competition polygon" and that the 5 km product is "regional context and a separate scenario … not interchangeable with the 2.5 km record".

What does exist craton-wide, on the 5 km grid (18,774 cells) — an **earlier, differently built index**, not the index of record:
- `M1/21_BASELINE/baseline_favourability_craton_5km.tif` and `F_baseline_ordinal_index` in `baseline_percentiles_craton_5km.parquet` (identical pixel values in `M1/23_PROSPECTIVITY/prospectivity_relative_craton_5km.tif`).
- `M1/23_PROSPECTIVITY/p1_information_support_Winf_craton_5km.tif` (W_inf takes only 0.45, 0.50, 0.65, 0.70) with `p1_lower_bound_` and `p1_upper_bound_craton_5km.tif`.
- `M1/29_REVISED_BASELINE/02_SURFACES/F_revised_craton_5km.tif` (the later Katona-revised v1 index; Pearson r 0.81 with the baseline, differences up to 0.62).

Components available craton-wide in that v1 build: **C_K1** 18,774 cells; **C_K4** 18,774; **C_K2** 6,119 (solid-geology window / exposed only); **C_K6** 2,642 (cover observations, competition area only); **C_K3, C_K5a, C_K5b: none**. Weights K1 0.25, K2 0.20, K4 0.20, K6 0.05 match the declared weights, but the proxies inside K1 and K4 are **not** the frozen v2/v3 ones: v1 K1 = A01 0.1875, A03 0.375, A04 0.25, A05 0.0625, A06 0.125 and K4 = D01 0.5, D02 0.5; the record uses K1 = magnetic group {A01 0.5, A02 0.5} × 0.30 + GRVRES 0.35 + S 0.35 and K4 = HGM 0.7 + A06 0.3.

What would be needed to compute the declared F over the craton with weights K1 0.25, K2 0.20, K3 0.20, K4 0.20, K5a 0.06, K5b 0.04, K6 0.05 (F = Σ w·C / Σ w over informed components; W_inf = Σ informed w; L = F·W_inf; U = L + 1 − W_inf):
1. **K1** — A01: rebuild from the craton VRTP (`gawler_context_vrtp_stride10.nc` or `KAT_RTP_TMI_CRATON_800M`), possible. **A02 is the blocker**: it is the within-cell standard deviation of the *native 80 m* 1VD, which exists for the WPA only; the craton has only the stride-10 (about 900 m) 1VD, a different support, so A02 would be a redefined proxy. GRVRES: `KAT_GRV_RES2500_CRATON_800M_9473.tif`, possible. S: recompute the continuous structural score from the Module 4 hierarchy with the frozen parameters, possible, but structure mapping density is strongly uneven across the craton.
2. **K2** — B03 from the Module 4 Hiltaba/GRV polygons; informed only in the solid-geology window as defined (5,429 of 18,774 cells at 5 km). Extending the window to the craton-wide D3 solid geology is a change of rule, not a recomputation.
3. **K3** — `CELLSCORES_K3_v3.csv` scores 8 cells of the competition grid (31 sample estimates in `K3_sample_estimates_v3.csv`; whether any lie outside the competition area was not checked). No craton-wide oxidation surface is held.
4. **K4** — HGM from the craton Bouguer grid, possible. A06 exists only inside the Hayward drawing window (5,594 cells at 5 km).
5. **K5a / K5b** — 29 and 40 cells, from HyLogger and petrographic adjudication of 76 sites inside the competition area. None outside.
6. **K6** — F01 from the state-wide `basement_top_points.csv` (26,503 holes) would extend it; the present F01 uses only competition-area holes.
7. All percentile transforms are "within-domain" ranks, so every score changes when the domain becomes the craton; the result would be a **new index on a new domain, to be frozen and labelled as such**, not an extension of the published F. Outside the competition area it would carry K1 + K4 (+ K2 in the window), i.e. W_inf ≈ 0.45–0.65, with K3 and K5 unknown everywhere.

Practical consequence for the figures: F, W_inf, L, U and the 82 candidate / 5 priority areas can only be shown as an inset or a competition-area panel placed inside the craton frame. The craton-wide quantities that can be mapped today are the 5 km fitted rankings (G/D0, GO-SC03, G3), the coverage effect, S_eff (SC01–SC07), the three model predictors, and the v1 baseline index if explicitly labelled as the earlier index.

## 14. NOT FOUND (no substitute made)

- South Australian state border.
- "Olympic Cu–Au Province" published polygon; Christie, Fowler (unqueried), Mount Woods as single domain polygons.
- Gridded craton-wide cover-thickness / depth-to-basement surface (points only).
- Craton-wide TMI at native (80–100 m) resolution (800 m craton product only).
- S_eff for SC08 (by design).
- Per-cell scores for G1, G2, G3b, GO SC01/02/04–07, and the frozen three-predictor model (coefficients held; refit or reconstruct).
- Declared F / W_inf on any grid beyond the competition footprint.
- MT resistivity north of y ≈ −3053 km.
- `Gawler_juvenile_crust_GIS.zip` contents: present but zipped and not opened.

## 15. Files written by this audit

`MSODM_PAPER_v2/work/manifest_check.py`, `manifest_check_output.txt`, `craton_extent_check.py`, `craton_extent_check.png`, `MAP_DATA_MANIFEST.md`, `_lsl.py` (layer lister), `ref_copies/` (three PNG copies made only so the hard-linked originals could be viewed). `pyarrow` was installed to the session's `~/.local` to read parquet; nothing in the project was modified.
