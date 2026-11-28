import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
from scipy.stats import spearmanr, rankdata
M21=os.path.join(S2,"21_ML_OCCURRENCE_MODELLING_v1")
OUT=os.path.join(M21,"21_BASELINE"); os.makedirs(OUT,exist_ok=True)
GRIDN={"grid_competition_1km":"competition_1km","grid_corridor_2p5km":"corridor_2p5km","grid_craton_5km":"craton_5km"}
PR=os.path.join(M21,"20_PREDICTORS")
PROXY={"A01":("K1","A01_vrtp_mean_nT","twosided"),"A02":("K1","A02_vrtp1vd_sd","hi"),
       "A03":("K1","A03_cba_mean_um_s2","hi"),"A04":("K1","A04_max_structural_rank","ord3"),
       "A05":("K1","A05_firstorder_intersection_count_10km","cnt4"),"A06":("K1","A06_dist_to_hayward_trace_m","lo"),
       "B03":("K2",None,"b03"),"D01":("K4","D01_cba_hgm_um_s2_per_m","hi"),
       "D02":("K4","D02_dist_to_ge2nd_order_m","lo"),"F01":("K6","F01_cover_thickness_10km_m","hi")}
COMPW={"K1":0.25,"K2":0.20,"K3":0.20,"K4":0.20,"K5":0.10,"K6":0.05}
PROXW={"A01":0.15,"A02":0.20,"A03":0.30,"A04":0.20,"A05":0.05,"A06":0.10,"B03":1.0,"D01":0.50,"D02":0.50,"F01":1.0}
VARIANTS={
 "W0_primary":        (COMPW,PROXW,"twosided"),
 "W1_equal":          ({"K1":.25,"K2":.25,"K3":0.,"K4":.25,"K5":0.,"K6":.25},
                       {k:1.0 for k in PROXW},"twosided"),
 "W2_potential_field":({"K1":.40,"K2":.15,"K3":.20,"K4":.15,"K5":.05,"K6":.05},
                       {"A01":.50,"A02":.10,"A03":.20,"A04":.10,"A05":.05,"A06":.05,"B03":1.,"D01":.5,"D02":.5,"F01":1.},"hi"),
 "W3_structure_led":  ({"K1":.20,"K2":.20,"K3":.20,"K4":.35,"K5":.00,"K6":.05},
                       {"A01":.10,"A02":.15,"A03":.25,"A04":.35,"A05":.05,"A06":.10,"B03":1.,"D01":.5,"D02":.5,"F01":1.},"twosided"),
 "W4_source_led":     ({"K1":.20,"K2":.35,"K3":.20,"K4":.20,"K5":.00,"K6":.05},PROXW,"twosided"),
}
def pct(v,m):
    out=np.full(v.shape,np.nan); k=m&np.isfinite(v)
    if k.sum()>1: out[k]=(rankdata(v[k],method="average")-1)/(k.sum()-1)
    elif k.sum()==1: out[k]=0.5
    return out
def score(fid,d,m,a01mode):
    comp,col,mode=PROXY[fid]
    if mode=="b03":
        e=d.B03_hiltaba_grv_exposed_frac.values.astype(float); i=d.B03_hiltaba_grv_interpreted_frac.values.astype(float)
        w=d.B03_solid_geology_window.values.astype(int)
        s=np.maximum(e,i); s=np.where((w==1)|(e>0),s,np.nan)   # outside the solid window with no exposure: UNKNOWN
        return np.clip(s,0,1)
    if col not in d.columns: return None
    v=d[col].values.astype(float)
    if mode=="ord3": s=np.where(np.isfinite(v),v/3.0,np.nan)
    elif mode=="cnt4": s=np.where(np.isfinite(v),np.minimum(v,4.0)/4.0,np.nan)
    elif mode=="lo": s=1.0-pct(v,m)
    elif mode=="hi": s=pct(v,m)
    elif mode=="twosided":
        p=pct(v,m); s=2.0*np.abs(p-0.5) if a01mode=="twosided" else p
    s=np.where(m,s,np.nan)
    return np.clip(s,0,1)
RES={}
for g in GEOM:
    d=pd.read_parquet(os.path.join(PR,f"predictor_stack_{GRIDN[g]}.parquet"))
    m=d.onshore_GSHHG.values.astype(bool)            # baseline domain: onshore cells only
    base={}
    for mode in ["twosided","hi"]:
        base[mode]={fid:score(fid,d,m,mode) for fid in PROXY}
    res={"cell_id":d.cell_id.values}
    for vn,(cw,pw,a01) in VARIANTS.items():
        S=base[a01]; Cs={}; Cm={}
        for K in ["K1","K2","K4","K6"]:
            ids=[f for f in PROXY if PROXY[f][0]==K and S[f] is not None and pw.get(f,0)>0]
            if not ids: Cs[K]=np.full(len(d),np.nan); Cm[K]=np.zeros(len(d),bool); continue
            wloc={f:pw[f] for f in ids}
            if K=="K1" and vn=="W0_primary":
                # MAGNETIC CAP (geological rule, stated in BASELINE_CONSTRUCTION.md):
                # the magnetic group G1+G2 may never exceed 0.35 of the architecture component's
                # weight on ANY grid, because magnetic amplitude and texture respond to only one of
                # the two ore-mineralogy facies in the inclusive target definition. The cap binds at
                # 1 km, where no density proxy is admissible.
                mg=[f for f in ids if f in ("A01","A02")]; ng=[f for f in ids if f not in ("A01","A02")]
                tot=sum(wloc.values()); msh=sum(wloc[f] for f in mg)/tot if tot>0 else 0.0
                if mg and ng and msh>0.35:
                    km=0.35/msh; kn=(1.0-0.35)/(1.0-msh)
                    for f in mg: wloc[f]*=km
                    for f in ng: wloc[f]*=kn
            num=np.zeros(len(d)); den=np.zeros(len(d))
            for f in ids:
                s=S[f]; ok=np.isfinite(s); w=wloc[f]
                num[ok]+=w*s[ok]; den[ok]+=w
            Cs[K]=np.where(den>0,num/np.maximum(den,1e-12),np.nan); Cm[K]=den>0
            if vn=="W0_primary": RES.setdefault("_w1_"+g,{})[K]={f:round(wloc[f]/sum(wloc.values()),4) for f in ids}
        num=np.zeros(len(d)); den=np.zeros(len(d)); cnt=np.zeros(len(d),np.int8); wsum=np.zeros(len(d))
        for K in ["K1","K2","K4","K6"]:
            w=cw[K]
            if w<=0: continue
            ok=Cm[K]&m
            num[ok]+=w*Cs[K][ok]; den[ok]+=w; cnt[ok]+=1; wsum[ok]+=w
        F=np.where((den>0)&m,num/np.maximum(den,1e-12),np.nan).astype(np.float32)
        res[f"F_{vn}"]=F
        if vn=="W0_primary":
            res["support_component_count"]=cnt
            res["support_weight_informed"]=wsum.astype(np.float32)
            res["support_weight_total_intended"]=np.float32(sum(cw.values()))
            for K in ["K1","K2","K4","K6"]: res[f"C_{K}"]=Cs[K].astype(np.float32)
            for f in PROXY:
                if base[a01][f] is not None: res[f"s_{f}"]=base[a01][f].astype(np.float32)
    RES[g]=(d,pd.DataFrame(res))
    F=res["F_W0_primary"]
    print("==",GRIDN[g],"| onshore domain cells",int(m.sum()),"| F valid",int(np.isfinite(F).sum()),
          f"({100*np.isfinite(F).mean():.2f}% of grid)")
    print("   support_component_count:",dict(zip(*np.unique(res["support_component_count"][m],return_counts=True))))
    print("   informed weight fraction: min %.2f med %.2f max %.2f (intended total 1.00; supported-component ceiling %.2f)"%(
        np.nanmin(res["support_weight_informed"][m]),np.nanmedian(res["support_weight_informed"][m]),
        np.nanmax(res["support_weight_informed"][m]),sum(COMPW[k] for k in ["K1","K2","K4","K6"])))
    print("   F_W0 quantiles:",np.round(np.nanpercentile(F,[0,10,50,90,100]),4))
import pickle
WAPP={k[4:]:v for k,v in RES.items() if isinstance(k,str) and k.startswith("_w1_")}
json.dump(WAPP,open(os.path.join(CK,"applied_within_component_weights.json"),"w"),indent=1)
print(json.dumps(WAPP,indent=1))
pickle.dump({g:RES[g][1] for g in GEOM},open(os.path.join(CK,"baseline.pkl"),"wb"))
print("checkpointed")
