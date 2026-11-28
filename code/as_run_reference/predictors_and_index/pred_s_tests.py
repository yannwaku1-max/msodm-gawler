import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
from scipy.stats import spearmanr, rankdata
import pickle
M21=os.path.join(S2,"21_ML_OCCURRENCE_MODELLING_v1"); OUT=os.path.join(M21,"21_BASELINE")
GRIDN={"grid_competition_1km":"competition_1km","grid_corridor_2p5km":"corridor_2p5km","grid_craton_5km":"craton_5km"}
PR=os.path.join(M21,"20_PREDICTORS"); B=pickle.load(open(os.path.join(CK,"baseline.pkl"),"rb"))
def pctl(v):
    out=np.full(v.shape,np.nan); k=np.isfinite(v)
    out[k]=(rankdata(v[k],method="average")-1)/max(k.sum()-1,1); return out
sens=[]; hema=[]
for g in GEOM:
    gn=GRIDN[g]; d=pd.read_parquet(os.path.join(PR,f"predictor_stack_{gn}.parquet")); r=B[g]
    m=d.onshore_GSHHG.values.astype(bool)
    F0=r.F_W0_primary.values; p0=pctl(F0); ok=np.isfinite(F0)
    # ---------- W5: eTh admitted as a weak K5 trap proxy (competition grid only) ----------
    if gn=="competition_1km":
        e=d.E02_eth_mean_ppm.values.astype(float); pe=np.full(e.shape,np.nan); k=m&np.isfinite(e)
        pe[k]=(rankdata(e[k],method="average")-1)/(k.sum()-1)
        CW={"K1":.25,"K2":.20,"K4":.20,"K5":.10,"K6":.05}
        C={"K1":r.C_K1.values,"K2":r.C_K2.values,"K4":r.C_K4.values,"K6":r.C_K6.values,"K5":pe}
        num=np.zeros(len(d)); den=np.zeros(len(d))
        for K,w in CW.items():
            v=C[K]; o=np.isfinite(v)&m
            num[o]+=w*v[o]; den[o]+=w
        r["F_W5_eth_trap"]=np.where(den>0,num/np.maximum(den,1e-12),np.nan).astype(np.float32)
    for c in [c for c in r.columns if c.startswith("F_")]:
        if c=="F_W0_primary": continue
        v=r[c].values; k=ok&np.isfinite(v)
        rho=spearmanr(F0[k],v[k]).statistic
        pv=pctl(v); top0=p0>=0.9; topv=pv>=0.9
        sens.append(dict(grid=gn,weight_set=c.replace("F_",""),n_cells=int(k.sum()),
            spearman_rho_vs_primary=round(float(rho),4),
            top_decile_overlap_fraction=round(float((top0&topv).sum()/max(top0.sum(),1)),4),
            mean_abs_percentile_shift=round(float(np.nanmean(np.abs(p0[k]-pv[k]))),4),
            p95_abs_percentile_shift=round(float(np.nanpercentile(np.abs(p0[k]-pv[k]),95)),4)))
    # ---------- hematite-blindness test ----------
    a1=d.A01_vrtp_mean_nT.values.astype(float)
    q1=np.nanpercentile(a1[m],25); quiet=m&np.isfinite(a1)&(a1<=q1)
    crit=f"A01 VRTP amplitude <= domain 25th percentile ({q1:.1f} nT)"
    if gn=="competition_1km":
        a2=d.A02_vrtp1vd_sd.values.astype(float); q2=np.nanpercentile(a2[m],25)
        quiet&=np.isfinite(a2)&(a2<=q2); crit+=f" AND A02 1VD within-cell SD <= 25th percentile ({q2:.4f})"
    nq=int(quiet.sum()); topq=int((quiet&(p0>=0.9)).sum())
    hema.append(dict(grid=gn,test="empirical_magnetically_quiet_cells",criterion=crit,n_quiet_cells=nq,
        n_quiet_in_top_decile=topq,share_of_quiet_in_top_decile=round(topq/max(nq,1),4),
        expected_share_if_unrelated=0.10,
        max_index_percentile_reached_by_a_quiet_cell=round(float(np.nanmax(p0[quiet])),4),
        median_index_percentile_of_quiet_cells=round(float(np.nanmedian(p0[quiet])),4)))
    # synthetic cells
    CW={"K1":.25,"K2":.20,"K4":.20,"K6":.05}
    WAPP=json.load(open(os.path.join(CK,"applied_within_component_weights.json")))[g]
    have=set(c[2:] for c in r.columns if c.startswith("s_"))
    def synth(sc):
        Cs={}
        for K,ids in [("K1",["A01","A02","A03","A04","A05","A06"]),("K2",["B03"]),("K4",["D01","D02"]),("K6",["F01"])]:
            ids=[i for i in ids if i in have and i in sc]
            if not ids: continue
            if K in ("K2","K6"): Cs[K]=sc[ids[0]]
            else:
                ids=[i for i in ids if i in WAPP[K]]
                w=np.array([WAPP[K][i] for i in ids]); Cs[K]=float(np.dot(w,[sc[i] for i in ids])/w.sum())
        num=sum(CW[K]*v for K,v in Cs.items()); den=sum(CW[K] for K in Cs)
        return num/den
    qsc={"A01":0.00,"A02":0.05,"A03":0.90,"A04":1.00,"A05":1.00,"A06":0.90,"B03":0.80,"D01":0.90,"D02":0.90,"F01":0.50}
    lsc={"A01":0.98,"A02":0.95,"A03":0.10,"A04":0.00,"A05":0.00,"A06":0.10,"B03":0.00,"D01":0.10,"D02":0.10,"F01":0.50}
    for nm,sc,desc in [("synthetic_magnetically_featureless_but_otherwise_favourable",qsc,
            "A01 at the domain median (two-sided score 0.00) and A02 texture at the 5th percentile, i.e. a magnetically featureless cell; every non-magnetic proxy favourable"),
          ("synthetic_magnetically_loud_but_otherwise_unfavourable",lsc,
            "A01 at the 99th percentile and A02 texture at the 95th percentile; every non-magnetic proxy unfavourable")]:
        f=synth(sc); pp=float((np.nanmean(F0[ok]<f)))
        hema.append(dict(grid=gn,test=nm,criterion=desc,n_quiet_cells="",n_quiet_in_top_decile="",
            share_of_quiet_in_top_decile="",expected_share_if_unrelated="",
            max_index_percentile_reached_by_a_quiet_cell=round(pp,4),
            median_index_percentile_of_quiet_cells=round(float(f),4)))
    # diagnostic: where the magnetically-quiet shortfall comes from
    for K in ["K1","K2","K4","K6"]:
        if f"C_{K}" not in r.columns: continue
        v=r[f"C_{K}"].values.astype(float)
        hema.append(dict(grid=gn,test=f"quiet_cell_component_diagnostic_{K}",
            criterion="mean component score, magnetically quiet cells vs whole onshore domain",
            n_quiet_cells=nq,n_quiet_in_top_decile="",share_of_quiet_in_top_decile="",
            expected_share_if_unrelated="",
            max_index_percentile_reached_by_a_quiet_cell=round(float(np.nanmean(v[quiet])),4),
            median_index_percentile_of_quiet_cells=round(float(np.nanmean(v[m])),4)))
    # ---------- percentiles parquet ----------
    pc=d[["cell_id","in_competition_area","in_craton","in_corridor_band","onshore_GSHHG"]].copy()
    pc["F_baseline_ordinal_index"]=F0
    pc["percentile_within_grid_onshore"]=p0
    sub=d.in_competition_area.values&m
    pcomp=np.full(len(d),np.nan); v=F0.copy(); v[~sub]=np.nan; pcomp=pctl(v)
    pc["percentile_within_competition_area"]=pcomp
    for c in ["support_component_count","support_weight_informed"]: pc[c]=r[c].values
    pc["support_weight_total_intended"]=1.0
    pc["support_weight_ceiling_supported_components"]=0.70
    for c in [c for c in r.columns if c.startswith("C_") or c.startswith("s_")]: pc[c]=r[c].values
    pc.to_parquet(os.path.join(OUT,f"baseline_percentiles_{gn}.parquet"),index=False)
    print("wrote baseline_percentiles_%s.parquet"%gn,pc.shape)
pd.DataFrame(sens).to_csv(os.path.join(OUT,"BASELINE_SENSITIVITY_TO_WEIGHTS.csv"),index=False)
pd.DataFrame(hema).to_csv(os.path.join(OUT,"BASELINE_HEMATITE_BLINDNESS_TEST.csv"),index=False)
pickle.dump(B,open(os.path.join(CK,"baseline.pkl"),"wb"))
print(); print(pd.DataFrame(sens).to_string())
print(); print(pd.DataFrame(hema)[["grid","test","n_quiet_cells","n_quiet_in_top_decile","share_of_quiet_in_top_decile","max_index_percentile_reached_by_a_quiet_cell","median_index_percentile_of_quiet_cells"]].to_string())
