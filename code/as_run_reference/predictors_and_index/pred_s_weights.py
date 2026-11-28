import sys; sys.path.insert(0,"/sessions/rcw-01xgjmbad1yqvnd3jsmm8brv/sc21")
from vecsteps import *
M21=os.path.join(S2,"21_ML_OCCURRENCE_MODELLING_v1"); OUT=os.path.join(M21,"21_BASELINE")
PR=os.path.join(M21,"20_PREDICTORS")
WAPP=json.load(open(os.path.join(CK,"applied_within_component_weights.json")))
COMPW={"K1":0.25,"K2":0.20,"K3":0.20,"K4":0.20,"K5":0.10,"K6":0.05}
NAME={"K1":"A architecture (crustal architecture and plumbing framework)",
 "K2":"B source and fertility (magmatic source and heat engine)",
 "K3":"C magmatic evolution and oxidation (redox state of the ore fluid source)",
 "K4":"D pathway (fluid transport)",
 "K5":"E hydrothermal and trap (alteration footprint and depositional trap)",
 "K6":"F preservation (burial since mineralisation)"}
MS={"K1":"architecture","K2":"source","K3":"deposition (redox driver)","K4":"transport","K5":"trap / deposition","K6":"preservation"}
BASIS={
"K1":"The held IOCG target definition is architecture-framed: Hiltaba-age systems sit within or against magnetite-bearing basement and on province-scale corridors (GEOLOGICAL_FEATURE_REGISTER A01, A06). The architecture layers are also the most complete held data (A01 valid over 100.00% of the competition grid; A03 valid over the whole onshore craton). Weight is held to 0.25 and not higher because EVERY held architectural proxy is a potential field, and the register records potential fields as formally non-unique.",
"K2":"The target definition is Hiltaba-age and the type deposit is hosted in the Roxby Downs Granite, so a magmatic source and heat engine is a necessary condition of the model (register B03, expected relationship 'direct'). Weight is held to 0.20 and not higher because 780 of 795 mapped units carry no numeric age, and under cover the presence of Hiltaba/GRV is an interpretation, not an observation.",
"K3":"UNSUPPORTED. Weight is nevertheless declared at 0.20 - comparable to source - because the project's own oxidation work package treats magmatic oxidation state as a first-order control on Cu-Au transport in IOCG systems. Declaring the weight and then leaving the component unscored is what makes the missing information visible instead of silently absorbing it into the other components.",
"K4":"Fluid focusing on ranked structures and on density-contrast boundaries is the transport term of the system. The structure ranking is produced by a rule that contains no occurrence term (register A04 admissibility basis), and the independently georeferenced corridor traces measurably occupy elevated gravity horizontal-gradient magnitude (Module 4, p = 5.3e-09). Weight is set equal to source at 0.20 because neither can be ranked above the other on held evidence.",
"K5":"UNSUPPORTED. Weight declared at 0.10, lower than the others, because in the held registers the recorded iron-oxide alteration is part of the TARGET DEFINITION (register E04), not a predictor of it, so even in principle this component could only ever carry a small INDEPENDENT predictive weight in this project. 0.10 records the loss without overstating it.",
"K6":"Preservation discriminates only weakly inside a single province that shares one post-Hiltaba burial history; the held basement-observation network reaches within 10 km of only a fifth of the competition area; and the register records the preservation variable as totally collinear with the detection variable (OB01), so only one may be carried and it must carry little weight. Hence 0.05."}
# CORRECTED 2026-10-12 (closing corrections, section 1): the K3/K5 rules previously claimed the unknown
# weight is NOT redistributed. The aggregation RENORMALISES over the informed components, which redistributes
# it in proportion to the declared weights. The code is unchanged; the text now matches the code.
# See 21_BASELINE/P1_AGGREGATION_AND_BOUNDS.md and W-30.
UPROP={
"K1":"n/a - supported","K2":"n/a - supported","K4":"n/a - supported","K6":"per-cell: NaN wherever no basement observation lies within 10 km of the cell centre. The component is dropped from that cell's weighted mean and its 0.05 of weight is recorded as uninformed in baseline_support / support_weight_informed. It is NOT set to zero and NOT set to a neutral value.",
"K3":"GLOBAL unknown. The component is never scored on any grid. Its 0.20 of intended weight is never informed anywhere, so support_weight_informed can never exceed 0.70 in any cell. It is NOT set to zero and NOT set to 0.5; nothing is imputed. CORRECTED 2026-10-12 (closing corrections, section 1; W-30): this field previously also claimed the weight is 'NOT redistributed to the supported components as if the information existed'. THAT WAS WRONG AGAINST THE CODE. The index is a weighted mean RENORMALISED over the components informed in each cell, which is arithmetically identical to redistributing the unknown weight across the informed components IN PROPORTION TO THEIR DECLARED WEIGHTS. The redistribution is declared, is published per cell as support_weight_informed and P4_uninformed_weight_<grid>.tif, and is bounded by p1_lower_bound_<grid>.tif and p1_upper_bound_<grid>.tif. The code is unchanged and the retained surface is unchanged; only the description was wrong. See 21_BASELINE/P1_AGGREGATION_AND_BOUNDS.md.",
"K5":"GLOBAL unknown. Same propagation as K3, for 0.10 of intended weight."}
PROXIDS={"K1":["A01","A02","A03","A04","A05","A06"],"K2":["B03"],"K3":[],"K4":["D01","D02"],"K5":[],"K6":["F01"]}
GRIDN={"grid_competition_1km":"competition_1km","grid_corridor_2p5km":"corridor_2p5km","grid_craton_5km":"craton_5km"}
rows=[]
for g,gn in GRIDN.items():
    for K,w in COMPW.items():
        got=WAPP.get(g,{}).get(K,{})
        rows.append(dict(grid=gn,component=K,component_name=NAME[K],mineral_system_role=MS[K],
            proxy_feature_ids=";".join(PROXIDS[K]) if PROXIDS[K] else "NONE HELD",
            proxy_feature_ids_used_on_this_grid=";".join(got.keys()) if got else "NONE",
            within_component_weights_applied=json.dumps(got) if got else "",
            weight=w,weight_basis=BASIS[K],
            support_status=("supported" if got else ("unsupported - no admissible proxy in the held data" if K in("K3","K5") else "not available at this grid resolution")),
            unknown_propagation_rule=UPROP[K]))
pd.DataFrame(rows).to_csv(os.path.join(OUT,"BASELINE_COMPONENT_WEIGHTS.csv"),index=False)
print("wrote BASELINE_COMPONENT_WEIGHTS.csv",len(rows),"rows")
# ---- observation-bias separation verification --------------------------------
ob=pd.read_csv(os.path.join(M21,"05_BIAS_FEATURES","OBSERVATION_BIAS_FEATURE_REGISTER.csv"))
obids=set(ob.feature_id.astype(str)); print("OB feature ids:",sorted(obids))
man=pd.read_csv(os.path.join(PR,"PREDICTOR_STACK_MANIFEST.csv"))
used=set(man[man.included_in_baseline=="YES"].feature_id.astype(str))
print("feature_ids contributing to the baseline:",sorted(used))
print("intersection with the observation-bias register:",sorted(used&obids),"(must be empty)")
assert not (used&obids)
cols=set()
for gn in GRIDN.values():
    cols|=set(pd.read_parquet(os.path.join(OUT,f"baseline_percentiles_{gn}.parquet")).columns)
bad=[c for c in cols if c.upper().startswith("OB") or "bias" in c.lower() or "drill_density" in c.lower()]
print("baseline output columns matching an observation-bias name pattern:",bad,"(must be empty)")
assert not bad
srcs=sorted(set(man[man.included_in_baseline=="YES"].source_file))
print("\ndistinct source files behind the baseline:")
for s_ in srcs: print("  ",s_.replace(os.path.expanduser("~")+"/mnt/NGEA competiton/",""))
