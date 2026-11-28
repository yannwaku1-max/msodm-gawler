import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
from scipy.stats import spearmanr
M21=os.path.join(S2,"21_ML_OCCURRENCE_MODELLING_v1")
OUT=os.path.join(M21,"20_PREDICTORS"); os.makedirs(OUT,exist_ok=True)
G17=os.path.join(S2,"17_GEOPHYSICS_ACQUISITION_v1")
GRIDN={"grid_competition_1km":"competition_1km","grid_corridor_2p5km":"corridor_2p5km","grid_craton_5km":"craton_5km"}
# ---- source/citation table -------------------------------------------------
SRC={
 "A01":{"comp":(f"{G17}/wpa_vrtp_80m.nc",81,81,"GA eCat 131505 (WPA VRTP 80 m), supplied with the competition"),
        "coarse":(f"{G17}/craton_context/gawler_context_vrtp_stride10.nc",807,807,"GA eCat 131505, Gawler craton context stride-10 decimation")},
 "A02":{"comp":(f"{G17}/wpa_vrtp_1vd_80m.nc",81,81,"GA eCat 131505 (WPA VRTP 1VD 80 m)")},
 "A03":{"coarse":(f"{G17}/20_PROCESSED_GRIDS/GRV_CBA_CRATON_400M_9473_ONSHORE.tif",400,2500,"Geoscience Australia B4 national gravity compilation; onshore-masked craton product, Module 17 GRV05")},
 "E02":{"comp":(f"{G17}/20_PROCESSED_GRIDS/RAD_COMMON_100M_9473_th_conc.tif",100,200,"AWAGS / GCAS radiometric compilation, Module 17 RAD02 (eTh)")},
}
STRUCT=(f"{M4}/05_STRUCTURE/module4_structural_hierarchy_EPSG9473.gpkg","SADM ShearDisplacementStructureView, GDP00034, 1:2M and 1:100k compilations; Module 4 WP5 ordering rule")
HAY=(f"{M4}/13_HAYWARD_WORKSHOP_REVIEW/HAYWARD_STRUCTURE_SEGMENTS.gpkg","Hayward & Skirrow workshop figures, independent image registration (Module 4 Section 15); NO mineral occurrence used as control")
SUITE=(f"{M4}/04_MAGMATIC/module4_magmatic_suites_EPSG9473.gpkg","GSSA 1:100,000 / 1:2,000,000 compilations and GDP00034 solid geology; Module 4 WP3 suite assignment")
COVER=(f"{M4}/07_COVER_BIAS/module4_cover_observation_EPSG9473.gpkg","GSSA depth-to-basement drillhole compilation and seismic-interpreted basement points; Module 4 WP7")
rows=[]; stacks={}
reg=pd.read_csv(os.path.join(M21,"04_GEOLOGICAL_FEATURES","GEOLOGICAL_FEATURE_REGISTER.csv"))
RD=dict(zip(reg.feature_id,reg.admissibility_decision)); RN=dict(zip(reg.feature_id,reg.feature_name))
RP=dict(zip(reg.feature_id,reg.process_group))
def R(fid,col,g,src,cit,nat,eff,stat,nodata,redgrp,base,ml,excl=""):
    d=stacks.get(g)
    if col and d is not None and col in d.columns:
        v=d[col].values
        nv=int(np.isfinite(v.astype(float)).sum()) if v.dtype.kind in "fc" else int(len(v))
        pct=round(100*nv/len(v),4)
    else: nv=0; pct=0.0
    rows.append(dict(feature_id=fid,feature_name=(col or RN.get(fid,"")),process_group=RP.get(fid,""),
        source_file=src,source_citation=cit,native_resolution_m=nat,effective_support_m=eff,
        aggregation_statistic=stat,grid=GRIDN[g],valid_cells=nv,valid_pct=pct,nodata_treatment=nodata,
        admissibility_decision=RD.get(fid,""),redundancy_group=redgrp,included_in_baseline=base,
        included_in_ml_candidate_set=ml,exclusion_reason=excl))
for g in GEOM: stacks[g]=pd.read_parquet(os.path.join(CK,f"stack_{g}.parquet"))
NOD_KEEP="NoData preserved as NaN; no infill, no interpolation, no zero substitution"
NOD_MASK="NoData preserved as NaN; onshore-masked source used, marine cells not reintroduced"
for g in GEOM:
    comp = (g=="grid_competition_1km")
    s = SRC["A01"]["comp"] if comp else SRC["A01"]["coarse"]
    R("A01","A01_vrtp_mean_nT",g,s[0],s[3],s[1],s[2],"within-cell arithmetic mean of native pixels",NOD_KEEP,"G1 magnetic amplitude","YES","YES")
    R("A01","A01_vrtp_n_native_px",g,s[0],s[3],s[1],s[2],"count of native pixels contributing to the cell mean","n/a (support count)","G1 magnetic amplitude","NO","YES","support diagnostic, not a predictor")
    if comp:
        s=SRC["A02"]["comp"]
        R("A02","A02_vrtp1vd_mean",g,s[0],s[3],s[1],s[2],"within-cell arithmetic mean of native pixels",NOD_KEEP,"G2 magnetic texture","NO","YES","the register admits A02 as a TEXTURE statistic only; the cell mean of a first vertical derivative is near-zero by construction and carries no texture information")
        R("A02","A02_vrtp1vd_sd",g,s[0],s[3],s[1],s[2],"within-cell standard deviation of native pixels (texture statistic required by the register)",NOD_KEEP,"G2 magnetic texture","YES","YES")
        R("A02","A02_n_native_px",g,s[0],s[3],s[1],s[2],"count of native pixels contributing to the cell statistics","n/a (support count)","G2 magnetic texture","NO","YES","support diagnostic, not a predictor")
    else:
        R("A02","",g,SRC["A02"]["comp"][0],SRC["A02"]["comp"][3],81,81,"not computed","n/a","G2 magnetic texture","NO","NO",
          "register output_resolution is '1 km competition' only; and the 80 m WPA extract does not cover this domain, while the 807 m craton copy cannot support a within-cell texture statistic at this cell size")
    if comp:
        R("A03","",g,SRC["A03"]["coarse"][0],SRC["A03"]["coarse"][3],400,2500,"not computed","n/a","G3 gravity","NO","NO",
          "register: ADMISSIBLE at 2.5 km or coarser only, NEVER finer than 2.5 km. Effective support 2500 m exceeds the 1000 m cell, so a 1 km value would claim resolution the field does not carry")
        R("D01","",g,SRC["A03"]["coarse"][0],SRC["A03"]["coarse"][3],400,2500,"not computed","n/a","G3 gravity","NO","NO",
          "derived from A03; same 2.5 km effective-support exclusion")
    else:
        s=SRC["A03"]["coarse"]
        R("A03","A03_cba_mean_um_s2",g,s[0],s[3],s[1],s[2],"within-cell arithmetic mean of native 400 m pixels; effective support of the field is 2.5 km",NOD_MASK,"G3 gravity","YES","YES")
        R("A03","A03_n_native_px",g,s[0],s[3],s[1],s[2],"count of native pixels contributing to the cell mean","n/a (support count)","G3 gravity","NO","YES","support diagnostic, not a predictor")
        cs=GEOM[g]["cs"]
        R("D01","D01_cba_hgm_um_s2_per_m",g,s[0]+" (gradient computed on the aggregated target grid)",s[3],400,2*cs,
          f"horizontal gradient magnitude by central differences on the {cs} m aggregated A03 field; NaN propagates to cells adjacent to NoData",
          NOD_MASK+"; gradient not computed across a NoData edge","G3 gravity","YES","YES")
    R("A04","A04_max_structural_rank",g,STRUCT[0],STRUCT[1],20,GEOM[g]["cs"],
      "highest structural order whose trace intersects the cell (3=first, 2=second, 1=third, 0=none); all_touched rasterisation; 61 aligned strand bundles and 23 bookkeeping rows excluded, not imputed",
      "0 = no resolvable ranked trace in the cell (an observation, not NoData)","S1 Module 4 structure register","YES","YES")
    if g=="grid_craton_5km":
        R("A05","A05_firstorder_intersection_count_10km",g,STRUCT[0],STRUCT[1],20,20000,
          "count of deduplicated first-order crossing nodes within 10 km of the cell centre; pairs with axial azimuth difference <20 deg rejected as coincident/sub-parallel linework; nodes deduplicated at 2.5 km",
          "0 = no crossing node within 10 km (an observation, not NoData)","S1 Module 4 structure register","YES","YES")
    else:
        R("A05","",g,STRUCT[0],STRUCT[1],20,20000,"not computed","n/a","S1 Module 4 structure register","NO","NO",
          "register: ADMISSIBLE ONLY at 5 km or coarser, and only with the two-dimensionality stated on the output")
    if comp:
        R("A06","",g,HAY[0],HAY[1],1000,2500,"not computed","n/a","H1 Hayward workshop trace","NO","NO",
          "register: ADMISSIBLE at 2.5 km or coarser ONLY; per-trace positional uncertainty is 0.97-1.56 km, which exceeds the 1 km cell")
    else:
        R("A06","A06_dist_to_hayward_trace_m",g,HAY[0],HAY[1],1000,2500,
          "Euclidean distance from the cell centre to the nearest of the 53 independently georeferenced workshop traces; NaN outside the figure drawing extent",
          "NaN outside the drawing extent: the traces cover the drawing window only and are NOT extrapolated","H1 Hayward workshop trace","YES","YES")
        R("A06","A06_in_drawing_window",g,HAY[0],HAY[1],1000,2500,"flag: cell centre inside the convex drawing extent of the workshop figure",
          "0 = outside the drawing window, where A06 is unknown","H1 Hayward workshop trace","NO","YES","support mask for A06, not a predictor")
    R("A08","",g,os.path.join(S2,"08_LITHO_ARCHITECTURE"),"AuSREM; AusMoho 2012",50000,50000,"not computed","n/a","-","NO","NO",
      "register: INADMISSIBLE at competition and corridor scale; at craton scale admissible only as a CONTEXT layer and never as a per-cell predictor, so it is not populated in any predictor stack")
    R("B03","B03_hiltaba_grv_exposed_frac",g,SUITE[0],SUITE[1],100,GEOM[g]["cs"],
      "areal fraction of the cell covered by Hiltaba Suite or Gawler Range Volcanics polygons with evidence='mapped' (outcrop-constrained), by 5x5 sub-cell rasterisation",
      "0 = mapped absent at surface (surface geology is compiled craton-wide, so this is an observation)","B1 Hiltaba/GRV extent","YES","YES")
    R("B03","B03_hiltaba_grv_interpreted_frac",g,SUITE[0],SUITE[1],100,GEOM[g]["cs"],
      "areal fraction of the cell covered by Hiltaba/GRV polygons with evidence in {interpreted, inferred} (sub-cover interpretation), by 5x5 sub-cell rasterisation; kept SEPARATE from the exposed fraction and never averaged with it",
      "meaningful only inside the solid-geology interpretation window; outside it the value is unknown, not zero","B1 Hiltaba/GRV extent","YES","YES")
    R("B03","B03_solid_geology_window",g,COVER[0],"GDP00034 interpreted basement evidence basis (Module 4 WP7)",100,GEOM[g]["cs"],
      "flag: cell centre inside the union of the 496 GDP00034 interpreted-basement polygons",
      "0 = no basement interpretation held: the sub-cover Hiltaba/GRV variable is unknown there","B1 Hiltaba/GRV extent","NO","YES","support mask for B03, not a predictor")
    R("D02","D02_dist_to_ge2nd_order_m",g,STRUCT[0],STRUCT[1],20,GEOM[g]["cs"],
      "Euclidean distance from the cell centre to the nearest first- or second-order resolvable trace (ranked subset only; computing it on all 3522 entities would encode mapping effort)",
      "complete; no NoData","S1 Module 4 structure register","YES","YES")
    if comp:
        s=SRC["E02"]["comp"]
        R("E02","E02_eth_mean_ppm",g,s[0],s[3],s[1],s[2],"within-cell arithmetic mean of native 100 m pixels",
          NOD_KEEP+"; valid only inside the flown radiometric footprint","G4 radiometric","NO","YES",
          "admissible in the register as a surface lithological variable, so it is retained in the ML candidate set; EXCLUDED from the expert baseline because (i) its measured rho = -0.322 against distance to the nearest known IOCG positive exceeds the method's 0.30 screen and a transparent index must not carry a term correlated with where deposits are already known, and (ii) the register states it is a lithological discriminator and NOT an alteration proxy, so it proxies no mineral-system process")
        R("E02","E02_n_native_px",g,s[0],s[3],s[1],s[2],"count of native pixels contributing to the cell mean","n/a (support count)","G4 radiometric","NO","YES","support diagnostic, not a predictor")
    else:
        R("E02","",g,SRC["E02"]["comp"][0],SRC["E02"]["comp"][3],100,200,"not computed","n/a","G4 radiometric","NO","NO",
          "register output_resolution is '1 km competition, surface features only'")
    if comp:
        R("F01","",g,COVER[0],COVER[1],100,20000,"not computed","n/a","F1 cover thickness (preservation)","NO","NO",
          "register output_resolution is '5 km craton / 2.5 km competition'; F01 is not populated at 1 km")
    else:
        R("F01","F01_cover_thickness_10km_m",g,COVER[0],COVER[1],100,20000,
          "arithmetic mean of COVR_THICK over all basement observations (3,170 drillhole intersections + 47,715 seismic-interpreted points) within 10 km of the cell centre",
          "NaN where no basement observation lies within 10 km: an explicit 'no basement observation' class, NOT imputed","F1 cover thickness (preservation)","YES","YES")
        R("F01","F01_cover_thickness_incell_m",g,COVER[0],COVER[1],100,GEOM[g]["cs"],
          "arithmetic mean of COVR_THICK over basement observations falling inside the cell",
          "NaN where no observation falls inside the cell; NOT imputed","F1 cover thickness (preservation)","NO","YES",
          "retained as the higher-support-fidelity version; measured rho = +0.85 against the 10 km version, so only one of the two may enter a model")
        for c,desc in [("F01_n_basement_obs_incell","count of basement observations inside the cell"),
                       ("F01_n_drillhole_obs_incell","count of DIRECT drillhole basement intersections inside the cell"),
                       ("F01_n_basement_obs_10km","count of basement observations within 10 km of the cell centre")]:
            R("F01",c,g,COVER[0],COVER[1],100,20000,desc,"0 = no observation (an observation about support, not NoData)","F1 cover thickness (preservation)","NO","YES","support diagnostic, not a predictor")
    for fid in ["A07","B01","B02","B04","C01","C02","C03","E01","E03","E04","E05","F02"]:
        b=reg[reg.feature_id==fid].iloc[0]
        R(fid,"",g,"-","-","","","not computed","n/a","-","NO","NO","INADMISSIBLE in GEOLOGICAL_FEATURE_REGISTER.csv: "+str(b.admissibility_basis))
man=pd.DataFrame(rows)
man.to_csv(os.path.join(OUT,"PREDICTOR_STACK_MANIFEST.csv"),index=False)
for g in GEOM:
    stacks[g].to_parquet(os.path.join(OUT,f"predictor_stack_{GRIDN[g]}.parquet"),index=False)
    print("wrote predictor_stack_%s.parquet"%GRIDN[g],stacks[g].shape)
print("manifest rows",len(man))
print(man.groupby(["grid","included_in_baseline"]).size().to_string())
print("\nbaseline-included columns per grid:")
for g in GRIDN.values():
    print(" ",g,"->",list(man[(man.grid==g)&(man.included_in_baseline=="YES")].feature_name))
