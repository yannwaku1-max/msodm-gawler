import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
from scipy.stats import spearmanr
for g in ["grid_corridor_2p5km","grid_craton_5km"]:
    G=GEOM[g]; p=os.path.join(CK,f"stack_{g}.parquet"); d=pd.read_parquet(p)
    a=np.full(G["nrow"]*G["ncol"],np.nan,dtype=np.float64)
    f=(d.row.values*G["ncol"]+d.col.values).astype(np.int64)
    a[f]=d.A03_cba_mean_um_s2.values
    A=a.reshape(G["nrow"],G["ncol"])
    gy,gx=np.gradient(A,G["cs"],G["cs"])          # NaN propagates into neighbours: honest edge handling
    h=np.sqrt(gx**2+gy**2).reshape(-1)
    d["D01_cba_hgm_um_s2_per_m"]=h[f].astype(np.float32)
    d.to_parquet(p,index=False)
    v=d.D01_cba_hgm_um_s2_per_m.values
    print(g,"D01 valid",int(np.isfinite(v).sum()),f"({100*np.isfinite(v).mean():.2f}%)",
          "| A03 valid",int(np.isfinite(d.A03_cba_mean_um_s2.values).sum()))
# measured redundancy per grid
print()
for g in GEOM:
    d=pd.read_parquet(os.path.join(CK,f"stack_{g}.parquet"))
    cands=[c for c in d.columns if c.split("_")[0] in ("A01","A02","A03","A04","A05","A06","B03","D01","D02","E02","F01")
           and not c.endswith(("n_native_px","_window","in_drawing_window","obs_incell","obs_10km"))]
    sub=d[cands]
    m=np.isfinite(sub.astype(float)).all(axis=1)
    print("==",g,"| common complete cells",int(m.sum()),"of",len(d))
    if m.sum()<200: 
        # pairwise instead
        print("   (pairwise, complete-case per pair)")
        for i in range(len(cands)):
            for j in range(i+1,len(cands)):
                a=sub[cands[i]].astype(float).values; b=sub[cands[j]].astype(float).values
                k=np.isfinite(a)&np.isfinite(b)
                if k.sum()<200: continue
                r=spearmanr(a[k],b[k]).statistic
                if abs(r)>=0.60: print(f"   {cands[i]:38s} {cands[j]:38s} rho={r:+.3f} n={int(k.sum())}")
        continue
    R=spearmanr(sub[m].astype(float).values).statistic
    for i in range(len(cands)):
        for j in range(i+1,len(cands)):
            if abs(R[i,j])>=0.60: print(f"   {cands[i]:38s} {cands[j]:38s} rho={R[i,j]:+.3f}")
    np.save(os.path.join(CK,f"rho_{g}.npy"),R); json.dump(cands,open(os.path.join(CK,f"rhocols_{g}.json"),"w"))
