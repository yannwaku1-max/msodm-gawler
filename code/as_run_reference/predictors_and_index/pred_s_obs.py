import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
M21=os.path.join(S2,"21_ML_OCCURRENCE_MODELLING_v1"); PR=os.path.join(M21,"20_PREDICTORS")
GRIDN={"grid_competition_1km":"competition_1km","grid_corridor_2p5km":"corridor_2p5km","grid_craton_5km":"craton_5km"}
p=os.path.join(M4,"05_STRUCTURE","module4_structural_hierarchy_EPSG9473.gpkg")
fr=[pyogrio.read_dataframe(p,layer=L) for L in ["first_order","second_order","third_order","not_ordered"]]
d=pd.concat(fr); d=d[d.trace_resolvability=="single resolvable trace"]
print("resolvable entities used for the mapping-effort surface:",len(d))
STEP=100.0
seg=shapely.segmentize(shapely.union_all(d.geometry.values),STEP)
pts=shapely.get_coordinates(seg); print("densified vertices",len(pts))
cov=os.path.join(M4,"07_COVER_BIAS","module4_cover_observation_EPSG9473.gpkg")
sheets=pyogrio.read_dataframe(cov,layer="boundary__map_sheet_boundaries_250k")
for g,gn in GRIDN.items():
    G=GEOM[g]; N=G["ncol"]*G["nrow"]; cs=G["cs"]
    ix=np.floor((pts[:,0]-G["x_base"])/cs).astype(np.int64); iy=np.floor((pts[:,1]-G["y_base"])/cs).astype(np.int64)
    m=(ix>=0)&(ix<G["ncol"])&(iy>=0)&(iy<G["nrow"])
    cnt=np.bincount(iy[m]*G["ncol"]+ix[m],minlength=N)
    dens=(cnt*STEP/1000.0)/((cs/1000.0)**2)          # km of mapped trace per km2
    tr,_=tform(g)
    sh=np.zeros((G["nrow"],G["ncol"]),dtype="int32")
    from rasterio.features import rasterize as rz
    yr=np.zeros((G["nrow"],G["ncol"]),dtype="int32")
    sh=rz([(gg,i+1) for i,gg in enumerate(sheets.geometry.values)],out_shape=sh.shape,transform=tr,fill=0,dtype="int32")
    yv=pd.to_numeric(sheets.YEAR,errors="coerce").fillna(0).astype(int).values
    yr=rz([(gg,int(yv[i])) for i,gg in enumerate(sheets.geometry.values)],out_shape=yr.shape,transform=tr,fill=0,dtype="int32")
    st=pd.read_parquet(os.path.join(PR,f"predictor_stack_{gn}.parquet"))
    f=(st.row.values*G["ncol"]+st.col.values).astype(np.int64)
    out=st[["cell_id","grid"]].copy()
    out["OB10_mapped_structure_length_density_km_per_km2"]=dens[f].astype(np.float32)
    out["OB10_map_sheet_250k_index"]=to_lattice(sh,G).astype(np.int32)[f]
    out["OB10_map_sheet_250k_year"]=to_lattice(yr,G).astype(np.int32)[f]
    out.to_parquet(os.path.join(PR,f"OBSERVATION_SIDE_PAIRED_FEATURES_{gn}.parquet"),index=False)
    print(gn,"OB10 density: med %.3f p90 %.3f max %.3f km/km2 | cells inside a 250k sheet %d"%(
        np.median(out.OB10_mapped_structure_length_density_km_per_km2),
        np.percentile(out.OB10_mapped_structure_length_density_km_per_km2,90),
        out.OB10_mapped_structure_length_density_km_per_km2.max(),int((out.OB10_map_sheet_250k_index>0).sum())))
open(os.path.join(PR,"OBSERVATION_SIDE_PAIRED_FEATURES_README.md"),"w").write("""# Observation-side paired features - NOT geological predictors

`OBSERVATION_SIDE_PAIRED_FEATURES_{competition_1km,corridor_2p5km,craton_5km}.parquet`

These columns are **observation-bias features**, not geological predictors. They are written in a
**separate file** from `predictor_stack_*.parquet` and they are **not** in the geological predictor
stack and **not** in the baseline. Their only purpose here is to satisfy one admissibility condition
that `GEOLOGICAL_FEATURE_REGISTER.csv` places on a geological predictor:

> **D02** - *"ADMISSIBLE ONLY if computed on the second-order-and-higher subset and reported
> alongside OB10 mapping density."*

`D02_dist_to_ge2nd_order_m` must therefore never be read without `OB10` beside it: the register
records that mapping density steps measurably across shared 1:250,000 sheet edges (Module 4 WP7),
so part of any apparent structure in D02 is a compilation seam, not geology.

| column | meaning |
|---|---|
| `OB10_mapped_structure_length_density_km_per_km2` | total length of ALL 3,438 resolvable mapped structural traces (any order) per km2 of cell, by 100 m densification of the linework. This is a **mapping-effort** surface, which is why it is here and not in the predictor stack. |
| `OB10_map_sheet_250k_index` | 1-based index into `boundary__map_sheet_boundaries_250k` (0 = outside every held sheet polygon) |
| `OB10_map_sheet_250k_year` | survey year of that sheet (0 where absent), the field across which the mapping-density step is measured |

The remaining fourteen features of `05_BIAS_FEATURES/OBSERVATION_BIAS_FEATURE_REGISTER.csv`
(OB01-OB09, OB11-OB15) are **out of scope for this module step** and belong to the observation-side
deliverable. In particular **OB01 (cover thickness as a DETECTION variable)** is deliberately absent
here: the register requires OB01 and the preservation variable F01 to be defined separately and never
to appear in the same model term, and F01 is carried in the geological stack.
""")
print("wrote OBSERVATION_SIDE_PAIRED_FEATURES_README.md")
