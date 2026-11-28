import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); from repo_paths import *
import numpy as np, pandas as pd
pd.set_option('display.width',300)
S=pd.read_parquet(S_EFF)
p=pd.read_parquet(P_IM)
sc=pd.read_csv(os.path.join(RESULTS,'detection','det_scenarios.csv'),comment='#',low_memory=False)
print('=== ITEM 4. QUALIFIED DETECTION CAPABILITY ===')
print('  S_eff rows %d | cells %d | scenarios %s'%(len(S),S.cell_id.nunique(),sorted(S.scenario_id.unique())))
LAB=sc.set_index('scenario_id').label.to_dict()
Q=[0,5,10,25,50,75,90,95,100]
rows=[]
for s,g in S.groupby('scenario_id'):
    d=dict(scenario_id=s,n_cells=len(g),
      **{('S_eff_p%02d'%q):float(np.percentile(g.S_eff,q)) for q in Q},
      S_eff_mean=float(g.S_eff.mean()),
      lower_unknown_as_not_applied_median=float(g.S_eff_lower_if_unknown_counted_as_not_applied.median()),
      lower_unknown_as_not_applied_mean=float(g.S_eff_lower_if_unknown_counted_as_not_applied.mean()),
      upper_unknown_as_applied_median=float(g.S_eff_upper_if_unknown_counted_as_applied.median()),
      upper_unknown_as_applied_mean=float(g.S_eff_upper_if_unknown_counted_as_applied.mean()),
      upper_unresolved_p_set_to_1_median=float(g.S_eff_upper_unbounded_if_p_unresolved_set_to_1.median()),
      upper_unresolved_p_set_to_1_mean=float(g.S_eff_upper_unbounded_if_p_unresolved_set_to_1.mean()),
      mean_groups_applied=float(g.n_groups_applied.mean()),mean_groups_unknown=float(g.n_groups_unknown.mean()),
      mean_groups_not_applied=float(g.n_groups_not_applied.mean()),
      cells_with_any_unresolved_group=int(g.unresolved_groups.notna().sum()))
    rows.append(d)
D=pd.DataFrame(rows).sort_values('scenario_id')
D.to_csv(V3+'/TABLES/DETECTION_SCENARIO_DISTRIBUTIONS.csv',index=False)
print('\n=== SCENARIO-SPECIFIC S_eff DISTRIBUTIONS (supported methods only) ===')
print(D[['scenario_id','S_eff_p00','S_eff_p10','S_eff_p50','S_eff_p90','S_eff_p100','S_eff_mean']].to_string(index=False,float_format=lambda v:'%.5f'%v))
print('\n=== SUPPORTED-METHOD DETECTION BOUNDS ===')
print('  lower  = every group whose APPLICATION is unknown counted as NOT applied')
print('  S_eff  = the reported value: only groups with a held application AND a held specification')
print('  upperA = groups whose application is unknown counted as applied')
print('  upperB = additionally, every group whose p is UNRESOLVED credited at p = 1  (an absolute ceiling, not an estimate)')
B=D[['scenario_id','lower_unknown_as_not_applied_median','S_eff_p50','upper_unknown_as_applied_median','upper_unresolved_p_set_to_1_median',
     'lower_unknown_as_not_applied_mean','S_eff_mean','upper_unknown_as_applied_mean','upper_unresolved_p_set_to_1_mean']]
print(B.to_string(index=False,float_format=lambda v:'%.5f'%v))
print('\n=== UNRESOLVED METHODS: WHAT IS NOT CREDITED ===')
u=p[p.p_im.isna()]
print('  method-scenario rows with p UNRESOLVED: %d | distinct methods %s'%(len(u),sorted(u.method_id.unique())))
ur=u.groupby('method_id').unresolved_reason.agg(lambda v: v.dropna().iloc[0] if v.notna().any() else '(none recorded)')
for k,v in ur.items(): print('    %-8s %s'%(k,str(v)[:150]))
print('\n  These methods are carried as UNKNOWN. They are NOT credited with zero capability, and the fact that')
print('  they are absent from S_eff is a statement about the records held, not about the ground.')
# ---------- the qualified SC05 statement
g5=S[S.scenario_id=='SC05']
print('\n=== THE SC05 STATEMENT, CORRECTED (W-401) ===')
print('''  WITHDRAWN v2 wording:
    "SC05 - a small, deep, magnetically invisible body - is effectively undetectable everywhere by the
     historical search... a Punt Hill-sized target at 846 m would not have been found by anything that
     has been done, anywhere in the area."
  That asserts an outcome about the ground. The computation does not support an outcome; it supports a
  bounded capability statement about the methods whose specification and application are held.''')
print('\n  QUALIFIED REPLACEMENT:')
print('    Under the declared scenario SC05 (hematite-dominant body, 100 m plan radius, top at 846 m, density')
print('    contrast 732 kg/m3, susceptibility 0.00029 SI, induced magnetisation only) and the declared')
print('    detection criterion (k = 3 against declared noise levels), the probability that the SUPPORTED and')
print('    MODELLED historical methods would have returned a target-compatible response is:')
print('        median %.6f   mean %.6f   maximum %.6f   over %d craton_5km cells'%(
  g5.S_eff.median(),g5.S_eff.mean(),g5.S_eff.max(),len(g5)))
print('    bounded below by %.6f (median) when groups of unknown application are counted as not applied,'%g5.S_eff_lower_if_unknown_counted_as_not_applied.median())
print('    and above by %.6f (median) when they are counted as applied, and by %.6f (median) when every'%(
  g5.S_eff_upper_if_unknown_counted_as_applied.median(),g5.S_eff_upper_unbounded_if_p_unresolved_set_to_1.median()))
print('    UNRESOLVED method is additionally credited at p = 1.')
print('    The upper bound is a CEILING arising from unresolved records, not an estimate of capability.')
print('    No statement is made about whether such a body is present, and none about methods whose')
print('    acquisition specification is not held - AEM, MT, and the four surveys without per-cell geometry.')
print('    Nothing here licenses the inference that ground is unexplored or that a body is there.')
# ---------- per-scenario one-line qualified statements
QS=[]
for s in sorted(S.scenario_id.unique()):
    g=S[S.scenario_id==s]
    QS.append(dict(scenario_id=s,label=LAB.get(s,''),
      S_eff_median=round(float(g.S_eff.median()),6),S_eff_mean=round(float(g.S_eff.mean()),6),
      lower_median=round(float(g.S_eff_lower_if_unknown_counted_as_not_applied.median()),6),
      upperA_median=round(float(g.S_eff_upper_if_unknown_counted_as_applied.median()),6),
      upperB_ceiling_median=round(float(g.S_eff_upper_unbounded_if_p_unresolved_set_to_1.median()),6),
      qualified_statement=('Under scenario %s and the declared detection criterion, the probability that the supported and modelled '
        'historical methods would have returned a target-compatible response has median %.6f (bounds %.6f to %.6f; ceiling %.6f with '
        'unresolved methods credited at 1). Capability only; no statement about presence, and unresolved methods are unknown, not zero.')
        %(s,g.S_eff.median(),g.S_eff_lower_if_unknown_counted_as_not_applied.median(),
          g.S_eff_upper_if_unknown_counted_as_applied.median(),g.S_eff_upper_unbounded_if_p_unresolved_set_to_1.median())))
pd.DataFrame(QS).to_csv(V3+'/TABLES/DETECTION_QUALIFIED_STATEMENTS.csv',index=False)
print('\n  written: TABLES/DETECTION_SCENARIO_DISTRIBUTIONS.csv, TABLES/DETECTION_QUALIFIED_STATEMENTS.csv')

print('\n=== WHAT THE CEILING ACTUALLY SHOWS ===')
print('  upperB is 1.000000 in every cell of every scenario. That is not a coincidence and not a defect:')
print('  S_eff = 1 - prod(1 - p_g), so crediting ANY single unresolved group at p = 1 saturates it.')
print('  THE FINDING IS THEREFORE: the records held cannot bound historical detection capability FROM ABOVE')
print('  at all. Every scenario is consistent with complete capability once the unresolved methods are')
print('  allowed their most favourable value. The reported S_eff is a LOWER bound built from the subset of')
print('  methods with a held specification and a held application; it is not an estimate of total capability.')
print('  No intermediate value is assigned to an unresolved method: assigning one would be inventing the')
print('  number the record does not hold, which this module refuses.')
ug=S.groupby('scenario_id').agg(cells_with_unresolved=('unresolved_groups',lambda v:int(v.notna().sum())),
  n_cells=('cell_id','size'))
ug['pct']=(100*ug.cells_with_unresolved/ug.n_cells).round(2)
print('\n  cells carrying at least one unresolved group, by scenario:'); print(ug.to_string())
top=S.unresolved_groups.dropna().value_counts().head(6)
print('\n  the unresolved-group sets that occur:'); 
for k,v in top.items(): print('    %-48s %d cell-scenario rows'%(str(k)[:48],v))
miss=p[(p.p_im.isna())&(p.unresolved_reason.isna())]
print('\n  rows with p unresolved and NO reason recorded: %d (methods %s)'%(len(miss),sorted(miss.method_id.unique()) if len(miss) else '-'))
if len(miss):
    print('    -> recorded as a GAP in the detection register: these rows carry an unresolved p without the')
    print('       stated reason that every other unresolved row carries. Flagged, not filled.')
pd.DataFrame(dict(scenario_id=ug.index,cells_with_unresolved=ug.cells_with_unresolved.values,
  n_cells=ug.n_cells.values,pct=ug.pct.values)).to_csv(V3+'/TABLES/DETECTION_UNRESOLVED_COVERAGE.csv',index=False)
