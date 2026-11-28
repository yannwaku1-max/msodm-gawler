import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
import rasterio, pickle
from rasterio.crs import CRS
M21=os.path.join(S2,"21_ML_OCCURRENCE_MODELLING_v1"); OUT=os.path.join(M21,"21_BASELINE")
GRIDN={"grid_competition_1km":"competition_1km","grid_corridor_2p5km":"corridor_2p5km","grid_craton_5km":"craton_5km"}
PR=os.path.join(M21,"20_PREDICTORS"); ND=-9999.0
for g in GEOM:
    gn=GRIDN[g]; G=GEOM[g]; tr,_=tform(g)
    pc=pd.read_parquet(os.path.join(OUT,f"baseline_percentiles_{gn}.parquet"))
    d=pd.read_parquet(os.path.join(PR,f"predictor_stack_{gn}.parquet"))
    f=(d.row.values*G["ncol"]+d.col.values).astype(np.int64)
    for nm,vals,dsc in [("baseline_favourability",pc.F_baseline_ordinal_index.values.astype(np.float32),
                         "F_K,i expert-defined ORDINAL mineral-system favourability index (0-1). NOT a probability."),
                        ("baseline_support",pc.support_component_count.values.astype(np.float32),
                         "count of admissible mineral-system components with data in the cell (0-4 of 6; K3 oxidation and K5 trap are unsupported everywhere)")]:
        a=np.full(G["nrow"]*G["ncol"],ND,dtype=np.float32)
        v=vals.copy(); v[~np.isfinite(v)]=ND
        # Correction, 2026-10-12: offshore cells are nodata in EVERY layer, support included. Before this
        # date the support layer wrote support_component_count = 0 offshore, which is indistinguishable
        # from the meaningful onshore value 0 (= no admissible component has data in the cell). Offshore is
        # the project GSHHG mask, onshore_GSHHG == False. Onshore zeros, where they occur, are unchanged.
        v[~pc.onshore_GSHHG.values.astype(bool)]=ND
        a[f]=v
        A=np.flipud(a.reshape(G["nrow"],G["ncol"]))
        p=os.path.join(OUT,f"{nm}_{gn}.tif")
        with rasterio.open(p,"w",driver="GTiff",height=G["nrow"],width=G["ncol"],count=1,dtype="float32",
                           crs=CRS.from_epsg(9473),transform=tr,nodata=ND,compress="deflate") as dst:
            dst.write(A,1); dst.update_tags(1,DESCRIPTION=dsc)
            dst.update_tags(MODULE="21_ML_OCCURRENCE_MODELLING_v1",LAYER=nm,GRID=gn,CRS="EPSG:9473",
                SCALE_TYPE="ordinal",NOT_A_PROBABILITY="true",
                METHOD="Mpaka et al., in preparation (MSODM) - transparent mineral-system favourability baseline",
                UNSUPPORTED_COMPONENTS="K3 magmatic oxidation state; K5 hydrothermal alteration / trap",
                OFFSHORE_IS_NODATA="true - offshore cells carry nodata -9999, never 0 (correction 2026-10-12)")
        print("wrote",os.path.basename(p),"valid",int((A!=ND).sum()))
# cross-checks
cov=os.path.join(M4,"07_COVER_BIAS","module4_cover_observation_EPSG9473.gpkg")
F=np.load(os.path.join(CK,"f01.npz"))
g="grid_competition_1km"; G=GEOM[g]
d=pd.read_parquet(os.path.join(PR,"predictor_stack_competition_1km.parquet"))
f=(d.row.values*G["ncol"]+d.col.values).astype(np.int64)
from scipy.spatial import cKDTree
import pyogrio, shapely
dh=pyogrio.read_dataframe(cov,layer="basement_drillhole_intersections_observed")
gx=shapely.get_x(dh.geometry.values); gy=shapely.get_y(dh.geometry.values)
kt=cKDTree(np.c_[gx,gy]); dist,_=kt.query(np.c_[d.x_centroid_9473.values,d.y_centroid_9473.values])
print("\nCROSS-CHECK F01 | competition 1 km cells with a DIRECT drillhole basement intersection within 10 km: %.2f%% ; without: %.2f%% (register states AREA_NO_DIRECT_BASEMENT_OBS_10KM = 79.4917%% of the AREA without, area-weighted inside boundary feature 0; its matched cell-centre counterpart CELLS_NO_DIRECT_BASEMENT_OBS_10KM = 79.4901%%; W-04 CORRECTION 2026-10-12, supersedes AREA_MODULE4_THREE_NEGATIVE_CLASS = 75.0285%% as the headline; names added 2026-10-12)"%(
    100*(dist<=10000).mean(),100*(dist>10000).mean()))
print("CROSS-CHECK E02 | eTh valid over %.4f%% of the competition grid (register: all four radiometric channels valid together over 81.1074%%)"%(
    100*np.isfinite(d.E02_eth_mean_ppm.values).mean()))
print("CROSS-CHECK A01 | VRTP valid over %.2f%% of the competition grid (register: 100.00%%)"%(100*np.isfinite(d.A01_vrtp_mean_nT.values).mean()))
