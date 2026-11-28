import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
GR=os.path.join(S2,"21_ML_OCCURRENCE_MODELLING_v1","17_APPLICATION_REGISTER","06_GIS_LAYERS")
def mean_sd(tag,g):
    z=np.load(os.path.join(CK,f"{tag}__{g}.npz"))
    n,s,ss=z["n"],z["s"],z["ss"]
    m=np.where(n>0,s/np.maximum(n,1),np.nan)
    v=np.where(n>1,ss/np.maximum(n,1)-m**2,np.nan); v=np.where(v<0,0,v)
    return m.astype(np.float32),np.sqrt(v).astype(np.float32),n.astype(np.int32)
ST=np.load(os.path.join(CK,"struct.npz")); A06=np.load(os.path.join(CK,"a06.npz"))
B03=np.load(os.path.join(CK,"b03.npz")); F01=np.load(os.path.join(CK,"f01.npz")); A05=np.load(os.path.join(CK,"a05.npz"))
def hgm(flat,G):
    a=flat.reshape(G["nrow"],G["ncol"]).astype(np.float64)
    gy,gx=np.gradient(a,G["cs"],G["cs"])
    return np.sqrt(gx**2+gy**2).reshape(-1).astype(np.float32)
cols={}
for g in GEOM:
    G=GEOM[g]; c={}
    if g=="grid_competition_1km":
        m,sd,n=mean_sd("A01_vrtp80",g); c["A01_vrtp_mean_nT"]=m; c["A01_vrtp_n_native_px"]=n
        m2,sd2,n2=mean_sd("A02_1vd80",g); c["A02_vrtp1vd_mean"]=m2; c["A02_vrtp1vd_sd"]=sd2; c["A02_n_native_px"]=n2
        me,_,ne=mean_sd("E02_eth",g); c["E02_eth_mean_ppm"]=me; c["E02_n_native_px"]=ne
    else:
        m,sd,n=mean_sd("A01_vrtpcr",g); c["A01_vrtp_mean_nT"]=m; c["A01_vrtp_n_native_px"]=n
        mg,_,ng=mean_sd("A03_cba",g); c["A03_cba_mean_um_s2"]=mg; c["A03_n_native_px"]=ng
        c["D01_cba_hgm_um_s2_per_m"]=hgm(np.nan_to_num(mg,nan=np.nanmean(mg)),G)
        c["D01_cba_hgm_um_s2_per_m"][~np.isfinite(mg)]=np.nan
        c["A06_dist_to_hayward_trace_m"]=A06[f"{g}|A06_dist_to_hayward_trace_m"]
        c["A06_in_drawing_window"]=A06[f"{g}|A06_in_drawing_window"]
        for k in ["F01_cover_thickness_incell_m","F01_cover_thickness_10km_m","F01_n_basement_obs_incell","F01_n_drillhole_obs_incell","F01_n_basement_obs_10km"]:
            c[k]=F01[f"{g}|{k}"]
    if g=="grid_craton_5km": c["A05_firstorder_intersection_count_10km"]=A05["cnt"]
    c["A04_max_structural_rank"]=ST[f"{g}|A04_max_structural_rank"]
    c["D02_dist_to_ge2nd_order_m"]=ST[f"{g}|D02_dist_to_ge2nd_order_m"]
    for k in ["B03_hiltaba_grv_exposed_frac","B03_hiltaba_grv_interpreted_frac","B03_solid_geology_window"]:
        c[k]=B03[f"{g}|{k}"]
    cols[g]=c
for g,c in cols.items():
    G=GEOM[g]
    gd=pd.read_parquet(os.path.join(GR,g.replace("grid_","grid_")+".parquet"))
    f=(gd.row.values*G["ncol"]+gd.col.values).astype(np.int64)
    out=gd[["cell_id","grid","cell_size_m","col","row","x_centroid_9473","y_centroid_9473",
            "in_competition_area","in_craton","in_corridor_band","onshore_GSHHG"]].copy()
    for k,v in c.items(): out[k]=v[f]
    # mask the Hayward distance outside the drawing window (already NaN) and zero-count means
    out.to_parquet(os.path.join(CK,f"stack_{g}.parquet"),index=False)
    print("==",g,out.shape)
    for k in c:
        v=out[k].values
        if v.dtype.kind=="f": nv=int(np.isfinite(v).sum())
        else: nv=len(v)
        print(f"   {k:42s} valid {nv:7d} ({100*nv/len(v):6.2f}%)")
