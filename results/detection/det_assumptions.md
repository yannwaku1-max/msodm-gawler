# Declared assumptions, false positives and shared dependence

**MSODM detection half, NGEA 2027 Gawler Craton entry, team Bana Kongo 2 (University of Kinshasa).**
MSODM is after Mpaka et al., *in preparation* — **not a peer-reviewed method.**
Grid `craton_5km`, 26,841 cells, EPSG:9473. Companion files: `det_scenarios.csv`, `det_p_im.csv`, `det_S_eff.csv`, `det_D_ia.csv`, `det_legacy_reconciliation.md`.

> **THE ONE RULE THESE OUTPUTS ARE BUILT TO ENFORCE.**
> This module was previously declared **not buildable**, because no held source states the physical parameters a detection calculation requires. It is built here by **supplying those parameters as DECLARED SCENARIOS**. Every such value is labelled `DECLARED ASSUMPTION` in the `basis_for_each_value` / `basis` column of the file that carries it. **No declared assumption is a measurement, and none of these numbers may be reported as one.**
>
> Separately and just as firmly: the project holds **`r_im`** (that a method was applied) and does **NOT** hold **`y_im`** (what the method found). Everything below is a statement about **capability**, not about outcome. **No posterior occurrence probability is computed in any of these files, and `F` is nowhere substituted for `psi`.**

---

## 1. The declared detection criterion

Applied identically to historical methods (`p_im`) and to candidate future actions (`D_ia`):

```
peak anomaly A        from an analytic volume-equivalent sphere
    gravity           dg   = G * drho * V / z^2                         [mGal]
    magnetics (TMI)   dT   = (mu0/4pi) * M * V * (3 sin^2 I - 1) / z^3  [nT],  M = kappa * B_E / mu0
anomaly half-width    W    = 0.766 z  (gravity, analytic)   |   0.500 z  (magnetics, DECLARED)
detection             A >= k * sigma   AND   W >= 0.5 * L
softened              p = logit_margin(A, k*sigma) * logit_margin(W, 0.5*L)
                      logit_margin(v,t) = 1 / (1 + exp(-log10(v/t)/s))      -> p = 0.5 exactly at the criterion
```

`z` = depth to body centre **plus the survey observation height**; `V` = volume of a vertical cylinder of the scenario's plan radius and vertical extent, re-expressed as a volume-equivalent sphere; `L` = line or station spacing.

| Criterion parameter | Value | Basis |
|---|---|---|
| **k** | **3** | **DECLARED ASSUMPTION.** Doc A Fig. 4b used an *"analytic two-sigma rule"*; k = 3 is declared here as the more conservative choice. Sensitivity-tested at k = 2 and k = 5 |
| **s** (logistic slope) | **0.25 decades** | **DECLARED ASSUMPTION.** No held source states a detection-function shape |
| magnetic HWHM factor | 0.500 z | **DECLARED ASSUMPTION** (the gravity factor 0.766 z is analytic, not declared) |
| **B_E, I** | **58,000 nT, 62°** | **DECLARED ASSUMPTION.** No held record states an inducing field for the Gawler Craton |
| **remanence** | **induced only, Q = 0** | **DECLARED ASSUMPTION.** U06/U07 unresolved for every scenario: `sarig_dh_petrophys_exp.csv` carries no NRM, no remanence and no Koenigsberger property, and Hayward & Skirrow 2010 p.140 names remanence as a control at Carrapateena **but gives no value** |
| **sigma, airborne magnetics** | **2.0 nT** | **DECLARED ASSUMPTION.** **No held record states a noise level for any survey in this project.** 2 nT is declared as a working regional-airborne detection floor against crystalline-basement geological background, not as instrument noise (a modern caesium-vapour system is 0.05–0.1 nT) |
| **sigma, regional gravity (GP04)** | **0.3 mGal** | **DECLARED ASSUMPTION**, as above, for a merged ground-and-marine complete Bouguer compilation low-pass filtered at 2.5 km |
| **sigma, ground gravity (ACT01)** | **0.1 mGal** | **DECLARED ASSUMPTION** |
| **drill-hole depth distribution** | **lognormal, mu = ln 36, sigma = 1.0069** | **DECLARED PARAMETRIC FORM, FITTED TO TWO HELD QUANTILES** (DR01 population median 36 m, p75 71 m). The per-hole depth distribution *inside* a cell is not held — only the per-cell maximum and collar count are |
| **vertical holes, uniformly placed** | — | **DECLARED ASSUMPTION.** No held record carries hole azimuth or dip |
| **an intersection is recognised as target-compatible with probability 1** | — | **DECLARED ASSUMPTION, AND THE MOST OPTIMISTIC ONE IN THE SET.** It cannot be checked: `y_im` is not held |

**Gravity spatial sampling on this grid.** The sampling term for GP04 uses the **held 2,500 m effective resolution** in place of station spacing, because **station density is unknown on the craton grid**: the 114,918-point `GRAVITY_STATIONS` layer is delivered **clipped to competition-boundary feature 0**, and its `STATION_ID` has only 65,590 distinct values across 114,918 rows, so even inside the competition area every density figure is an upper bound on distinct stations.

---

## 2. Sensitivity — every declared assumption, varied by a stated factor

`S_eff` pooled over all 26,841 craton cells × the 7 detection scenarios (SC08 is a discrimination scenario and is excluded). **Baseline: mean S_eff = 0.34804, median = 0.22645.**

| # | Declared assumption varied | Factor | mean S_eff | Δ mean | median S_eff | Δ median |
|---|---|---|---|---|---|---|
| 1 | **Gravity sampling length** 2,500 m (held effective resolution) | → 1,250 m | 0.46368 | **+0.1156** | 0.43540 | **+0.2090** |
| 2 | **Gravity sampling length** | → 5,000 m | 0.26674 | **−0.0813** | 0.08668 | **−0.1398** |
| 3 | **Body plan radius** (U02, declared) | × 2 | 0.45113 | **+0.1031** | 0.42307 | **+0.1966** |
| 4 | **Body plan radius** (U02, declared) | × 0.5 | 0.25416 | **−0.0939** | 0.06114 | **−0.1653** |
| 5 | **Vertical extent** (U03, declared) | × 2 | 0.42450 | +0.0765 | 0.32460 | +0.0982 |
| 6 | **Vertical extent** (U03, declared) | × 0.5 | 0.28538 | −0.0627 | 0.14902 | −0.0774 |
| 7 | **Gravity noise sigma** 0.3 mGal | → 0.9 (× 3) | 0.29156 | −0.0565 | 0.08932 | −0.1371 |
| 8 | **Gravity noise sigma** | → 0.1 (× 0.33) | 0.39852 | +0.0505 | 0.32707 | +0.1006 |
| 9 | **Detection multiple k** = 3 | → 5 | 0.31019 | −0.0378 | 0.16386 | −0.0626 |
| 10 | **Detection multiple k** = 3 | → 2 (the manuscript's two-sigma rule) | 0.37536 | +0.0273 | 0.26184 | +0.0354 |
| 11 | **Magnetic noise sigma** 2 nT | → 8 (× 4) | 0.31294 | −0.0351 | 0.22645 | 0.0000 |
| 12 | **Magnetic noise sigma** | → 0.5 (× 0.25) | 0.37087 | +0.0228 | 0.22645 | 0.0000 |
| 13 | **Depth to top** (cover-thickness-as-depth, declared) | × 2 | 0.32647 | −0.0216 | 0.16120 | −0.0653 |
| 14 | **Depth to top** | × 0.5 | 0.35370 | +0.0057 | 0.25526 | +0.0288 |
| 15 | **Logistic slope s** 0.25 | → 0.10 (sharper) | 0.32601 | −0.0220 | 0.10926 | −0.1172 |
| 16 | **Logistic slope s** | → 0.50 (softer) | 0.35718 | +0.0091 | 0.25105 | +0.0246 |
| 17 | **Remanence**: TMI amplitude (induced-only, Q = 0) | × 2 | 0.35722 | +0.0092 | 0.22645 | 0.0000 |
| 18 | **Remanence**: TMI amplitude | × 0.5 | 0.33489 | −0.0131 | 0.22645 | 0.0000 |
| 19 | **GC01 surface-geochemistry zero** relaxed | p 0 → 0.30 where applied | 0.35605 | +0.0080 | 0.22645 | 0.0000 |
| 20 | **Drill depth lognormal sigma** 1.0069 | → 1.40 | 0.34830 | +0.0003 | 0.22645 | 0.0000 |
| 21 | **Drill depth lognormal sigma** | → 0.70 | 0.34776 | −0.0003 | 0.22645 | 0.0000 |
| 22 | **SC07 density** +1,680 (core SG) → +1,230 (held downhole-log alternative, DS03 does not merge the two) | — | 0.34802 | −0.0000 | 0.22645 | 0.0000 |

### 2.1 The three assumptions that matter most, and why

1. **The gravity spatial-sampling length (rows 1–2; ±0.14 to ±0.21 on the median).** This is the single largest lever, and it is only half declared: the **2,500 m is HELD** (GA low-pass filtered B4 at 2.5 km before delivery), but **using it as a stand-in for station spacing is DECLARED**, forced by the station layer being clipped away from this grid. Across all seven scenarios **gravity is resolution-limited, not amplitude-limited**: the scenario bodies produce ample mGal, and what suppresses `p_GP04` is that their anomaly half-widths are smaller than half the 2.5 km information length. This reproduces, from first principles and on different ground, the manuscript's own Woomera finding that *"the limiting factor was anomaly amplitude relative to geological background variation rather than station spacing"* — **with the opposite sign**, and that disagreement should be stated rather than smoothed over.
2. **The body plan radius, U02 (rows 3–4; ±0.10 mean, ±0.20 median).** `strike_m` and `width_m` are `unresolved` in **nine of the ten** held scenarios; the only held pair is DS02's 2,000 × 400 m. Radius enters gravity and magnetics through `V` (as radius²) and enters drilling through plan area (also radius²), so it is the parameter with the widest reach into the result. **It is a declared design choice, and for SC05 it is literally the U01 "minimum addressable body" specification, which the project reclassified on 2026-10-12 as a target-design choice that no measurement will ever supply.**
3. **The gravity noise level (rows 7–8; ±0.05 mean, ±0.10 to ±0.14 median).** **No held record states a noise figure for any survey in this project.** 0.3 mGal is declared outright. It matters because gravity is the only dependency group applied on **100% of the craton grid**, so its `p` sets the floor of `S_eff` everywhere — the modal craton cell's entire `S_eff` is its gravity term.

Three that **do not** matter, worth recording because each was expected to:
- **Remanence (rows 17–18).** Doubling or halving the TMI amplitude moves the median not at all and the mean by ≤ 0.013 — because magnetics contributes to `S_eff` only on the **44.2%** of craton cells where GCAS (GP01) is applied, and where it is applied it is usually either far above or far below threshold. **This is not a licence to ignore U06**: at the cell level, and for the near-threshold hematite scenarios SC04 and SC06, remanence remains decisive.
- **The drill-hole depth distribution (rows 20–21).** Drilling contributes essentially nothing to `S_eff` on this grid: a hole samples ~1e-2 m² of a 2.5e7 m² cell, one part in 2.5e9 of its area.
- **The SC07 density choice (row 22).** +1,680 vs +1,230 changes nothing, because SC07's gravity term is resolution-limited, not amplitude-limited.

### 2.2 Results these assumptions produce

`S_eff` by scenario, craton 5 km grid (point estimate = lower bound; see §4):

| Scenario | label (short) | min | median | mean | max |
|---|---|---|---|---|---|
| SC01 | shallow magnetite, 50 m | 0.1015 | 0.1015 | 0.3751 | 0.9997 |
| SC02 | deep magnetite, 1,000 m | 0.2762 | 0.2762 | 0.5838 | 0.9722 |
| SC03 | shallow hematite, 100 m (Prominent Hill) | 0.1283 | 0.1283 | 0.4147 | 0.9998 |
| SC04 | deep hematite, 883 m (Vulcan) | 0.1386 | 0.1386 | 0.1423 | 0.1677 |
| SC05 | **small near-limit hematite, 846 m (Punt Hill)** | **0.000356** | **0.000356** | **0.000369** | **0.004904** |
| SC06 | mid-depth hematite, 477 m (Carrapateena) | 0.2265 | 0.2265 | 0.2389 | 0.4171 |
| SC07 | giant hematite, 350 m (Olympic Dam) | 0.4774 | 0.4774 | 0.6812 | 0.9999 |

**The median equals the minimum in every scenario.** On the modal craton cell the only dependency group that contributes anything at all is **gravity**. Everything else applied there is either zero by physics (radiometrics, mapping, seismic picks, major-oxide geochemistry) or unresolved (pre-GCAS magnetics, AEM, MT).

**SC05 is the headline.** A 100 m-radius, 150 m-thick hematite body at 846 m with +732 kg/m³ and susceptibility 2.9e-4 SI has **`S_eff` ≈ 0.0004 on 26,841 of 26,841 craton cells**. The entire historical search of the Gawler Craton, as this project holds it, **could not have seen that body anywhere.** Non-detection of SC05 carries essentially no information.

---

## 3. The false-positive rate `alpha_im`

Doc A Eq. (3): `Pr(y_im = 1 | z_i = 0) = alpha_im`. Doc A's Methods state it was to be estimated *"from target-compatible responses outside the influence of known mineralisation"* and examined by sensitivity analysis.

### What the project **can** say

1. **`alpha_im` is not zero, and the project holds the proof.** Scenario **DS09 / SC08** is a **barren** iron-oxide body (Wirrda Well) whose held petrophysics are **indistinguishable from the mineralised scenarios**: density contrast **+1,280 kg/m³** against SC06 +1,498, SC07 +1,680 and SC04 +1,717; and susceptibility **p50 3.2e-3, p95 0.224, max 10.807** — *the single highest susceptibility maximum in the entire held site set, measured at a deposit whose magnetite zone the held source describes as **barren***.
2. **The project can therefore bound `alpha` from below by physics.** Running the identical forward model on SC08 gives the probability that each method returns a target-compatible response **over a body that is known to be barren**:

   | method | p over the **barren** SC08 body = a lower bound on `alpha` |
   |---|---|
   | GP01 airborne magnetics (GCAS) | **0.549** |
   | GP04 regional gravity | **0.206** |
   | GP05, GP08, GC01, GC02, MP01, MP02 | 0 (these methods cannot respond to a body at depth at all) |
   | GP02, GP03, GP06, GP07 | unresolved |

   Read plainly: **on the ground where GCAS magnetics is applied, better than one chance in two that a barren Wirrda-Well-type body produces a magnetic response this criterion would call target-compatible.** For gravity, one chance in five.
3. **Why a geophysical `alpha` cannot be driven much below that.** The project's **P5 criterion** — a demonstrated relationship between the iron-oxide body and the Cu–Au stage — is *"unresolved by construction"* in DS09. A potential-field method responds to density and magnetisation. **Cu, Au and U have no density or magnetic expression at these grades.** No amount of survey quality separates a mineralised iron-oxide body from a barren one using gravity or magnetics alone.

### What the project **cannot** say, and what is assumed here

4. **No `alpha_im` is estimated, anywhere, for any method.** Doc A's recipe requires a compilation of target-compatible responses away from known mineralisation. That requires `y_im`, **which the project does not hold for any method**. The equation register records `alpha_im` as *"NOT YET COMPUTABLE"* and states the compilation *"does not exist"*.
5. **What is assumed here, explicitly:** **`alpha_im` is left unestimated and is not used.** `S_eff` as computed in `det_S_eff.csv` is a function of `p_im` alone, and is therefore the **Doc A Eq. (9) / Doc B B-02 regime** — *"when false positives are negligible"*. **The SC08 numbers above show that regime does not hold for magnetics**, so Eq. (9) is the wrong simplification on GCAS-covered ground, and the general Eq. (8) posterior — which needs `alpha_im` — is the correct form there and cannot be formed. **This is a stated limitation of these outputs, not a gap to be papered over with a declared `alpha`.** A declared noise level only sets a threshold against an independently computed anomaly; a declared `alpha` would manufacture the discrimination the data cannot supply.
6. **Nothing here may be run forward into a posterior.** No `psi`, no `psi_post`, no `O_ia`, no `Delta_i` is computed in any of these files, and `F` is nowhere substituted for `psi`.

---

## 4. Shared-survey dependence, and the inflation avoided

Doc A Eq. (4) assumes conditional independence among methods and flags the problem itself: *"dependence arises where surveys respond to the same physical property or where one result determines the placement of the next test."* The project's `METHOD_DEPENDENCY_GROUPS.csv` resolves this into twelve groups and issues the governing instruction (DG00):

> "**Any later calculation of S_eff = 1 − prod(1 − p_im) MUST iterate over dependency groups, not over method ids**, or it will treat one magnetic survey as eight tests, one gravity grid as four, and one radiometric pass as five — inflating the apparent historical search of the modal competition cell **from 4 to 14**."

### 4.1 Which methods are not independent

| group used here | method ids collapsed | why they are one test |
|---|---|---|
| **G_MAG** (DG01+DG02+DG03+DG04) | GP01, GP02, GP03 (and MAG01–MAG08) | VRTP is a pole reduction of the **same** TMI field and the 1VD is its derivative; the craton grids are a stride-10 subsample of the same 80 m field (**measured** rho: MAG01–MAG04 **0.9810**, MAG02–MAG05 **0.9797**). Whether the GCAS lines are already inside the compilation **is not established from held records**, so GP01 is not counted as independent of GP02/GP03 either |
| **G_GRAV** (DG05) | GP04 (GRV01, GRV02, GRV04, GRV05) | one compiled B4 grid, four files, one 2.5 km low-pass filter inherited by all |
| **G_RAD** (DG06) | GP05 (RAD01–RAD05) | K, eTh and eU are three windows of **one** energy spectrum from **one** detector on **one** pass; dose is derived from them (measured rho eTh–dose **0.9167**) |
| **G_DRILL** (DG07) | DR01, DR02 | DR02 is a **qualifier on DR01's holes**, not a second test of the ground |
| **G_GCHEM** (DG08) | GC01, GC02 | two filters on **one** compilation; 97.18% of GC02 is drill-derived, so it is largely DG07's material re-analysed |
| **G_MAP** (DG09) | MP01, MP02 | the 1:2,000,000 compilation is a generalisation of the same primary mapping |
| **G_SEIS** (DG10) | GP08 | one interpreted-pick layer |
| **G_AEM** (DG11) | GP06 | footprint only, **no payload** |
| **G_MT** (DG12) | GP07 | 33 site coordinates, **no impedance tensor** |

`det_S_eff.csv` iterates over these nine groups. A group's representative detectability is that of its **best-specified applied member** (`G_MAG` → GP01 if GCAS is applied, otherwise unresolved; `G_DRILL` → the larger of DR01, DR02).

### 4.2 The inflation factor, measured on this grid

On the **craton 5 km** grid (the competition 1 km figures quoted by the project are 4 → 14 on the modal cell):

| | methods applied | dependency groups with a recorded application |
|---|---|---|
| modal craton cell (10,464 cells, 38.99%) | **3** | **3** |
| maximum anywhere | **11** | **6–7** |
| 7 methods applied | 5,425 cells | collapse to 4 groups |
| 9/10/11 methods applied | 628 / 332 / 75 cells | collapse to 5–7 groups |

The inflation in `S_eff` itself, if the same `p` values are iterated over **method ids** (crediting GP02 and GP03 as two further magnetic tests at the GP01 value, and DR01 and DR02 as two drilling tests) rather than over groups:

| scenario | `S_eff` mean, **groups** (correct) | `S_eff` mean, **method ids** (wrong) | mean inflation | **max inflation on a single cell** |
|---|---|---|---|---|
| SC01 | 0.3751 | 0.8248 | **+0.4497** | **+0.8074** |
| SC02 | 0.5838 | 0.9810 | **+0.3972** | **+0.7227** |
| SC03 | 0.4147 | 0.8607 | **+0.4460** | **+0.8092** |
| SC04 | 0.1423 | 0.1534 | +0.0112 | +0.0228 |
| SC05 | 0.00037 | 0.00038 | +0.00002 | +0.00128 |
| SC06 | 0.2389 | 0.2753 | +0.0364 | +0.0598 |
| SC07 | 0.6812 | 0.9622 | **+0.2810** | **+0.5146** |

**On the magnetically responsive scenarios the error is of order +0.45 in mean `S_eff` and up to +0.81 on a single cell.** Because `S_eff` enters the posterior as `(1 − S_eff)`, a cell whose true residual opportunity is 0.63 would be reported at 0.18 — **a 3.5-fold understatement of remaining opportunity, produced by nothing but counting one magnetic survey three times.** This is the error the dependency-group treatment avoids, and it is why these files iterate over groups.

### 4.3 What the group treatment does **not** fix

- **`G_GCHEM` is not independent of `G_DRILL`** for the 97.18% drill-derived share of GC02. Both are carried here at p = 0, so the residual dependence has no numerical effect on these outputs — but it would if a geochemical `p` were ever made non-zero.
- **Sequential dependence is not modelled at all.** Doc A names it — *"one result determines the placement of the next test"* — and it is exactly how exploration drilling is sited. Modelling it requires Eq. (6), the preferential-sampling propensity, whose covariate matrix `q_i` **has not been assembled for the NGEA area**. Treating historical drillholes as **uniformly randomly placed within a cell**, as §1 declares, is therefore **conservative for `p_DR01` at a random cell and optimistic at a cell that was drilled because something was already there.**

---

## 5. Unknown propagated as unknown — the bounds in `det_S_eff.csv`

A method that was never applied is **missing information, not a non-detection**; a method whose specification is not held yields **no number at all**. `det_S_eff.csv` carries both bounds explicitly.

| column | meaning |
|---|---|
| `S_eff` | point estimate: **only** groups that are applied **and** whose `p` is resolved |
| `n_groups_applied` | count of those groups (craton: 2 in 86,919 cell-scenarios, 3 in 18,711, 4 in 49,651, 5 in 25,914, 6 in 6,615, 7 in 77) |
| `n_groups_unknown` | groups whose **application** is unknown, **or** which are applied but whose `p` is **unresolved** (craton: 2 in 1,015, 3 in 84,686, 4 in 22,932, **5 in 79,254**) |
| `S_eff_lower_if_unknown_counted_as_not_applied` | = `S_eff` |
| `S_eff_upper_if_unknown_counted_as_applied` | unknown-application groups credited at their resolved `p` |
| `S_eff_upper_unbounded_if_p_unresolved_set_to_1` | the honest ceiling where `p` itself is unresolved |
| `S_eff_upper_if_premGCAS_magnetics_credited_at_the_GCAS_value` | the one informative bound (below) |
| `unresolved_groups`, `unknown_application_groups_credited_in_upper` | which groups, by name, per row |

Three findings about the bounds, each worth stating plainly:

1. **`S_eff_upper_if_unknown_counted_as_applied` is identical to the lower bound on every one of the 187,887 rows.** This is not a bug. Every group whose *application* is unknown but whose `p` is *resolved* (radiometrics, mapping, seismic picks) has **p = 0**, so crediting it changes nothing. The unknown that matters is not unknown application — it is **unknown capability**.
2. **`S_eff_upper_unbounded_if_p_unresolved_set_to_1` is 1.0 on every row**, because `G_AEM` and `G_MT` are unresolved on **100%** of the craton grid. That column is degenerate by construction and is retained precisely because it is: **there is no finite upper bound on historical search anywhere on this craton while AEM and MT have no held payload.**
3. **The informative bound is the magnetics one.** On the **14,974 craton cells (55.79%) where GCAS is not applied but the pre-GCAS compilation is**, magnetics is applied and its capability is unresolved (OB06: no per-cell line spacing or vintage exists anywhere in the project). Crediting it at the GCAS value widens `S_eff` by a **median of +0.612 (SC01), +0.696 (SC02), +0.638 (SC03) and +0.458 (SC07)** — and by **+0.008 (SC04), +0.028 (SC06) and +0.00001 (SC05)**.

**That is the single most consequential unresolved item in this module.** On more than half the craton, for a magnetite-bearing target, `S_eff` is somewhere between 0.10 and 0.71 and the project cannot say where, **for want of a line-spacing attribute.** The record that would close it is the GCAS per-block located line data (GAP01) or the seamless merged GCAS grids (GAP02 / GDP00117 / MESAC871), neither of which is held.

---

## 6. Methods returned `unresolved`, with no number substituted

| method | why |
|---|---|
| **GP02** pre-GCAS 80 m WPA extract | line spacing, flight height and vintage **not recorded per cell anywhere in the project** (bias feature OB06). The 80 m figure is a delivered grid cell, not an acquisition parameter |
| **GP03** craton-context stride-10 subsample | same, **and** the holding is disqualified at the target's scale: measured ACF < 0.5 at exactly one 833 m cell is the signature of **aliasing**; the register disqualifies it below ~1.7 km. It is a **data holding, not a survey** |
| **GP06** AEM | **no payload, channel or decay curve is held** (INV14/INV15 `present_in_module = NO`), **and** scenario conductivity is `unresolved` in every scenario (U09) |
| **GP07** MT | **no impedance tensor, EDI or inversion model is held** — 33 site coordinates of 958 catalogued (INV01–INV13 all `NO`); a site coordinate is not a sounding. Plus U09 |

Candidate future actions **ACT02 (AEM)** and **ACT03 (MT)** return `unresolved` for the same reason on the scenario side: **a conductivity contrast is not a threshold, it is the quantity that decides the answer.** Declaring a noise level is legitimate because the anomaly is computed independently of it; declaring a conductivity would be inventing the result.

The remaining zeros in `det_p_im.csv` are **not** unresolved and **not** assumptions, with one exception:

- **GP05 radiometrics = 0** — held depth of investigation **0.3–0.5 m**; it *"cannot see through cover at all"*. Shallowest scenario top: 50 m.
- **MP01, MP02 = 0** — held depth of investigation **0 m**, map plane only.
- **GC02 = 0** — the held seven-oxide major suite contains **no Cu, Au, U, Ag or IOCG pathfinder**; it cannot return a target-compatible response whatever it analyses.
- **GP08 = 0** — zero **by construction of the held layer**: an interpreted basement pick *"constrains the depth to basement and does not sample the basement"*. This is a statement about the derived layer, **not** a forward model of seismic reflection, for which no acquisition geometry is held.
- **GC01 = 0 — THIS ONE IS A DECLARED ASSUMPTION AND THE MOST CONTESTABLE ZERO IN THE SET.** Held depth of investigation is 0 m, but assuming **no geochemical dispersion** reaches surface media from a body under ≥100 m of cover is a choice, and hydromorphic and calcrete dispersion over concealed IOCG systems is a documented vector. It is declared because **no held dataset supplies a cover-dispersion model**. Relaxing it to p = 0.30 where GC01 is applied moves mean `S_eff` by only **+0.008** (row 19), because GC01 is applied on just 1,224 of 26,841 craton cells (4.56%).
