import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
from scipy.spatial import cKDTree
cov=os.path.join(M4,"07_COVER_BIAS","module4_cover_observation_EPSG9473.gpkg")
dh=pyogrio.read_dataframe(cov,layer="basement_drillhole_intersections_observed")
sp=pyogrio.read_dataframe(cov,layer="seismic_interpreted_basement_points")
def xy(d):
    g=d.geometry.values; return shapely.get_x(g),shapely.get_y(g)
dx,dy=xy(dh); sx,sy=xy(sp)
dv=pd.to_numeric(dh.COVR_THICK,errors="coerce").values.astype(float)
sv=pd.to_numeric(sp.COVR_THICK,errors="coerce").values.astype(float)
m1=np.isfinite(dv)&(dv>=0); m2=np.isfinite(sv)&(sv>=0)
print("drillhole basement intersections with COVR_THICK",int(m1.sum()),"of",len(dv),
      "| range",float(np.nanmin(dv[m1])),float(np.nanmax(dv[m1])))
print("seismic basement points with COVR_THICK",int(m2.sum()),"of",len(sv),
      "| range",float(np.nanmin(sv[m2])),float(np.nanmax(sv[m2])))
PX=np.r_[dx[m1],sx[m2]]; PY=np.r_[dy[m1],sy[m2]]; PV=np.r_[dv[m1],sv[m2]]
SRC=np.r_[np.zeros(m1.sum(),np.int8),np.ones(m2.sum(),np.int8)]
kt=cKDTree(np.c_[PX,PY]); out={}
for g in ["grid_corridor_2p5km","grid_craton_5km","grid_competition_1km"]:
    cx,cy,G=centres(g); cs=G["cs"]
    # in-cell mean
    ix=np.floor((PX-G["x_base"])/cs).astype(np.int64); iy=np.floor((PY-G["y_base"])/cs).astype(np.int64)
    ok=(ix>=0)&(ix<G["ncol"])&(iy>=0)&(iy<G["nrow"]); f=iy[ok]*G["ncol"]+ix[ok]
    N=G["ncol"]*G["nrow"]
    n=np.bincount(f,minlength=N); s=np.bincount(f,weights=PV[ok],minlength=N)
    ndh=np.bincount(f[SRC[ok]==0],minlength=N)
    incell=np.where(n>0,s/np.maximum(n,1),np.nan).astype(np.float32)
    nb=kt.query_ball_point(np.c_[cx,cy],10000.0)
    k10=np.array([len(x) for x in nb],dtype=np.int32)
    v10=np.array([PV[x].mean() if len(x) else np.nan for x in nb],dtype=np.float32)
    out[f"{g}|F01_cover_thickness_incell_m"]=incell
    out[f"{g}|F01_cover_thickness_10km_m"]=v10
    out[f"{g}|F01_n_basement_obs_incell"]=n.astype(np.int32)
    out[f"{g}|F01_n_drillhole_obs_incell"]=ndh.astype(np.int32)
    out[f"{g}|F01_n_basement_obs_10km"]=k10
    print(g,"cells with in-cell obs",int((n>0).sum()),"| cells with obs within 10 km",int((k10>0).sum()),"of",N)
np.savez_compressed(os.path.join(CK,"f01.npz"),**out)
