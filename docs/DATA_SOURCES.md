# Data sources

All source data are open-file products. Nothing in this repository is confidential.

| Product | Custodian | Used for |
|---|---|---|
| Gawler Craton outline; solid geology (Archaean to early Mesoproterozoic); 1:2,000,000 surface geology; faults and shear zones | Geological Survey of South Australia, SARIG (https://map.sarig.sa.gov.au), CC BY | craton limit, igneous suites, structural hierarchy, source criterion |
| Depth-to-basement drillhole compilation; mineral drillholes; mines and mineral occurrences | Geological Survey of South Australia, SARIG | observation audit, cover thickness, deposit register |
| Gawler Craton Airborne Survey and state total magnetic intensity grids | Geological Survey of South Australia; Geoscience Australia | magnetic criteria, detection of magnetic bodies |
| Gravity station compilation and Bouguer anomaly grid | Geoscience Australia (https://www.ga.gov.au/data-pubs) | gravity criteria, detection by gravity |
| AusLAMP magnetotelluric resistivity model | Geological Survey of South Australia; Geoscience Australia; University of Adelaide | lithospheric architecture (Fig. 4) |
| AusMoho depth, AuSREM | Kennett et al. (2011); Salmon et al. (2013) | lithospheric architecture (Fig. 4) |
| GSHHG coastline, full resolution | Wessel and Smith (1996) | land mask, onshore cells |

`docs/MAP_DATA_MANIFEST.md` gives, for every layer drawn in the figures, the file, layer name,
coordinate reference system, extent and feature count as held in the working project.

## Derived tables held in `data/derived`

| File | Content |
|---|---|
| `20_PREDICTORS/predictor_stack_craton_5km.parquet` | 26,841 cells: centroids, onshore flag, predictors and their coverage flags |
| `21_BASELINE/baseline_percentiles_craton_5km.parquet` | criterion scores, knowledge-driven index, support weight |
| `craton_index_support.parquet` | 18,774 onshore cells: favourability, support, bounds, distance to a basement-reaching drillhole |
| `det_S_eff.parquet` | detection capability of the record, cell by scenario, with bounds for unresolved groups |
| `det_p_im.parquet` | detection probability, method by scenario, with the basis of each value |
| `basement_top_points.csv` | drillholes that reach basement, with cover thickness (from the SARIG compilation) |
| `gawler_craton_outline_EPSG9473.geojson` | craton limit, reprojected from the SARIG outline |
| `deposits_on_craton_index.csv` | the nine deposits on the index |
