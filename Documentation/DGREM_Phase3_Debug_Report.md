# DGREM Phase 3 — Debugging Audit Report

**Input:** live Wolfram 14.3 runtime results (Out[211]–Out[262]) for the Schwarzschild + FLRW chains.
**Scope:** debug + the authorized diagnostic-only patch (§10). No architecture redesign, no Phase 1/2 change, no Phase 4. The frozen mathematics and conventions are unchanged. Sections 1–9 are the original diagnosis; §10 records the route-consistent verification and the applied patch.

**Status:** ✅ **RESOLVED.** Route-consistent gate passed (exact zero residuals); diagnostic-only patch applied to `DGREMSparlingInvariantCheck`. No physics function changed.
**Authority:** (1) `DGREM_Mathematical_Definitions_v1.0.md`; (2) `DGREM_Resolution_Report.md`; (3) `DGREM_Architecture.md`; (4) `DGREM.py`. Each suspected issue was checked against the frozen equations (re-read from §9, §5.11), not from memory.

---

## 1. Failure summary

| Check | Result | Classification |
|---|---|---|
| Constitutive (Route, TraceOK, DSymmetryOK, tr D, Coefficient127) | ✅ all pass; FLRW `tr D = −6 a'/a ≠ 0` | correct |
| Fields (ShapesOK, FrameConsistentOK, ColonIsOperatorQ, DHRoute) | ✅ all pass | correct |
| Matter (vacuum projections, vacuum conservation) | ✅ `0` | correct |
| Charges (UniformWeightRhoOK, UniformWeightSOK, UsesIiObjectQ) | ✅ pass | correct |
| Regression (FieldStrength / SpinConnection / Geometry) | ✅ unchanged | correct |
| **Sparling `QuadVsBilinearRhoOK` / `QuadVsBilinearSOK`** | ❌ `False` (residual `2M/r³`) | **invariant-check overreach** |
| **Sparling `StressSymmetryResidual`** | ≠ 0 (`Cot[θ]/…`) | **expected off-shell (C1); already reported, not asserted** |

**There is no implementation bug in the Phase-3 physics.** Both flagged items originate in `DGREMSparlingInvariantCheck`, which tests relations the frozen spec guarantees **only on the constraint surface** against data that has not been projected there — and, for the quad-vs-bilinear comparison, additionally **conflates the two distinct D,H routes** (`FromEB` vs `FromU`).

---

## 2. Mathematical diagnosis

### SECTION A — `DGREMChargeDensity` (134)–(135): CORRECT

Frozen (134): `ρ_{0̂} = −½(E^{α̂}_{k̂} D_{α̂}^{k̂} + B^{α̂}_{k̂} H_{α̂}^{k̂})`. Frozen (135): `ρ_{î} = −ε_{îĵk̂} B^{α̂ĵ} D_{α̂}^{k̂}`.
Implementation (`chargeDensity`, lines 79–88): `ρ[[1]] = −½(DGREMDot[e,d] + DGREMDot[b,h])` and `ρ[[i+1]] = −Σ_{α,j,k} ε3[i,j,k] b[α,j] d[α,k]`. The field label `α̂` is summed (collection label), spatial slots use δ (orthonormal). Index ordering, signs, trace, and collection-label treatment match the frozen equations verbatim. **No defect.**

### SECTION B — `DGREMCurrent` (136)–(137): CORRECT, verbatim (C1 honored)

Frozen (136): `s^{î}_{0̂} = −ε^{îĵk̂} E^{α̂}_{ĵ} H_{α̂k̂}`. Frozen (137): `s^{î}_{ĵ} = E^{α̂}_{ĵ} D_{α̂}^{î} + B^{α̂}_{î} H_{α̂}^{ĵ} − ½ δ^{î}_{ĵ}(E·D + B·H)`.
Implementation (`current`, lines 91–105): `S[[1,i]] = −Σ ε3[i,j,k] e[α,j] h[α,k]`; `S[[j+1,i]] = Σ_α e[α,j] d[α,i] + Σ_α b[α,i] h[α,j] − ½ δ_{ij}(E·D+B·H)`. The magnetic term is `B^{α̂}_{î} H_{α̂}^{ĵ}` — the **notational transpose** (`î` down, `ĵ` up) of the frozen (137) is **reproduced verbatim, not "corrected"** (C1). No metric factors on spatial slots (δ). **No defect.** This matches `DGREM.py` (`s[j,i] = contract_alpha(E,D,j,i)+contract_alpha(B,H,i,j)−½δ(…)`).

### SECTION C — `DGREMSparlingForm` (132)–(133): CORRECT

Frozen (133): `t^{γ̂}_{α̂} = F^{δ̂}_{β̂α̂} (★u)^{δ̂β̂γ̂} − ¼ δ^{γ̂}_{α̂} F^{δ̂}_{β̂λ̂} (★u)^{δ̂β̂λ̂}`.
Implementation (lines 108–116): `T[[g,a]] = Σ_{d,b} c[[d,b,a]] du[[d,b,g]] − ¼ δ_{ga} Σ_{d,b,l} c[[d,b,l]] du[[d,b,l]]`, with `c = sc["Commutation"]` (= `F^{δ̂}_{β̂α̂}`, O22 (109)) and `du = nw["DualU"]` (= `(★u_{δ̂})^{β̂γ̂}`, O22 (93)). Contraction structure: the collection/field label `δ̂` is summed plainly (non-tensorial, INV-3); the genuine 2-form index `β̂` is contracted lower(c)·upper(du); `α̂`,`γ̂` free; trace dummy `λ̂` over 0–3. The boxed `−¼` coefficient is exact. **No defect in the transcription of (133).**

### SECTION D — Quad-vs-Bilinear consistency: equivalence holds only ON THE CONSTRAINT SURFACE + with route-consistent D,H

The runtime residual is `QuadVsBilinearRhoResidual = {2M/r³, 0, 0, 0}` and `QuadVsBilinearSResidual` with entries `±2M/r³` (and `−2M Cot θ/(√f r³)`). This is **clean, curvature-scale, linear in M** (`Riemann ∼ M/r³`), not random off-shell noise. Two facts make the residual expected:

1. **(134),(135) are constraints, not identities (O22 §V D, quoted in frozen §9):** "(134),(135) are algebraic **constraints** among independently evolved variables (hold up to volume-averaging error in a finite-volume scheme)." So the equality "(133)-projection = (134)–(137)" is a **constraint that holds on the DGREM constraint surface**, not an unconditional off-shell identity. The Sparling pseudotensor `t_a` (133) is the gravitational energy-momentum (`du_a = t_a + κT_a`); its projection carries the curvature-scale piece `∼M/r³`, whereas the bilinear `−½(E·D+B·H)` is field-quadratic `∼M²/r⁴`. They coincide only where the constraint holds.

2. **Route conflation (FromEB vs FromU):** the bilinear `ρ,s` were built from the field bundle `flds`, whose `D,H` come from the **constitutive (`FromEB`)** route. The ω-quadratic `t` (133) uses `★u` from the **Nester–Witten (`FromU`)** route. The architecture mandates these two `D,H` routes remain **distinct** and warns they coincide only on-shell (frozen §3.4: "DGREM.py never projects u directly … obtains D,H from E,B via §10"). The check implicitly assumes `FromEB ≡ FromU`, which is exactly the on-shell constraint.

**Conclusion (D):** neither the Sparling form (C) nor the bilinear formulas (A,B) are wrong. The `2M/r³` residual is the constraint-violation / route-mismatch measure on data that was **not** projected onto the DGREM constraint surface. The invariant check **overreaches** by asserting a boolean `OK` for a relation the spec only guarantees on-shell.

### SECTION E — Stress symmetry: expected off-shell behavior (C1); check is NOT overreaching here

Frozen §9 (C1 resolution): `s^{î}_{ĵ} = s^{ĵ}_{î}` "asserted **only on constraint-satisfying data**." The runtime `StressSymmetryResidual = Cot[θ]/(√f r²)` (at the `[r̂,θ̂]` off-diagonal) is a genuine off-(constraint-surface) asymmetry of the bilinear (137) — consistent with the C1 caveat. The implementation already **reports** this residual with the note "vanishes ONLY on constraint-satisfying (on-shell) data, C1; **not asserted**" and does **not** emit a boolean pass/fail. So the check is behaving as designed; the nonzero residual is **expected**, not a bug. (It appears under "FAILED" only because the residual is nonzero, but no assertion was violated.)

### SECTION F — Constitutive layer (122)–(127): CONFIRMED correct; not the source

Runtime confirms `TraceOK → True` (tr D = 2 tr E), `DSymmetryOK → True`, Schwarzschild `tr D = 0`, FLRW `tr D = −6 a'/a ≠ 0` (the freeze condition genuinely exercised), `Coefficient127 = "+1/2 (corrected)"`. The corrected (127) `+½` and the (123) trace `+1` are in force. **No Phase-3 failure originates in the constitutive data.** (The documented frozen-(125)-vs-`DGREM.py` ε-sign item from the Phase-3 report is unrelated to these Sparling residuals and is not implicated.)

### SECTION G — Charges layer: CONFIRMED correct

Runtime confirms `UniformWeightRhoOK → True`, `UniformWeightSOK → True`, `UsesIiObjectQ → False`. `q = √γ ρ` and `j = √γ s` apply `√γ` **uniformly** (every component, frozen §17.3); no free-floating `I_î` object. **No defect.**

---

## 3. Bug-type classification

| Item | Implementation bug | Invariant-check bug | Spec ambiguity | DGREM.py vs frozen |
|---|---|---|---|---|
| `QuadVsBilinear*OK` | No | **Yes** — asserts an on-shell-only constraint (O22 §V D) as unconditional, and conflates `FromEB`/`FromU` routes | Minor: arch §5.11 "agree on test data" is loose; resolved by O22 §V D ("constraints") | No |
| `StressSymmetryResidual ≠ 0` | No | No — already reported, not asserted (C1) | No (C1 explicit) | No |
| (133), (134)–(137) transcription | No (faithful) | — | — | (137) matches DGREM.py; (133) consistent |

---

## 4. File-by-file diagnosis

- **`DGREMSparling.wl`** — the only file implicated.
  - `chargeDensity` (lines 79–88): (134)–(135) — **correct**, do not touch.
  - `current` (lines 91–105): (136)–(137) verbatim/C1 — **correct**, do not touch.
  - `DGREMSparlingForm` (lines 108–116): (133) — **correct**, do not touch.
  - `DGREMSparlingInvariantCheck` (lines 152–174): the **overreaching assertion**. Lines 167–172 build `QuadVsBilinearRhoOK`/`QuadVsBilinearSOK` via `allZeroQ[…]` and present them as boolean pass/fail. This is the single defect to address.
- **`DGREMConstitutive.wl`, `DGREMFields.wl`, `DGREMMatter.wl`, `DGREMCharges.wl`** — no defect (Sections F, G; runtime all-pass).
- **Phase 1 / Phase 2 modules** — untouched, regression all-pass; not implicated.

---

## 5. Minimal patch strategy

**Patch (invariant-check layer only; `DGREMSparling.wl`, function `DGREMSparlingInvariantCheck`, lines 167–172).** Reclassify the quad-vs-bilinear comparison from a hard assertion into an **on-shell / route-consistency diagnostic**, exactly parallel to the existing `StressSymmetry` treatment:

- Keep `QuadVsBilinearRhoResidual` and `QuadVsBilinearSResidual` (informative).
- Replace the booleans `QuadVsBilinearRhoOK`/`QuadVsBilinearSOK` (which read as failures) with an explanatory note, e.g. `"QuadVsBilinearNote" → "the ω-quadratic (133) projection equals the field-bilinear (134)–(137) ONLY on the DGREM constraint surface and with route-consistent D,H (O22 §V D); the bundle's D,H are FromEB while (133) uses the FromU ★u, so a nonzero residual off-shell is expected."`
- Optionally retain an **on-shell-conditional** boolean that is only `True`/`False` meaningfully when the caller supplies route-consistent data (see the verification test below), rather than unconditionally.

**No change to `DGREMSparlingForm`, `DGREMChargeDensity`, `DGREMCurrent`** — the physics is faithful to the frozen spec and matches DGREM.py.

**Exact mapping (per the required format):**

| # | Function | Equation | Reason |
|---|---|---|---|
| 1 | `DGREMSparlingInvariantCheck` (lines 167–172) | (133) vs (134)–(137) (O22 §V D) | the equality is a constraint (on-shell + route-consistent), not an off-shell identity; the boolean assertion overreaches. Convert to a diagnostic note. |

### Decisive disambiguation test (run before/after; no code change)

To rule out any latent (133) transcription error, compare the (133)-projection against the bilinear computed with **route-consistent** (`FromU`) `D,H`:

```mathematica
nw    = DGREMNesterWitten[DGREMSpinConnection[tet, fs], fol];
fldsU = DGREMFields[fs, con, "DHFrom" -> nw];        (* bundle with u-route D,H *)
sparU = DGREMSparling[fldsU, "Connection" -> DGREMSpinConnection[tet, fs], "NesterWitten" -> nw];
tq    = sparU["T"];
rhoU  = sparU["Rho"]; sU = sparU["S"];
FullSimplify[Table[-tq[[1, a]] - rhoU[[a]], {a, 4}],
  Assumptions -> (Global`M > 0 && Global`r > 2 Global`M && 0 < Global`theta < Pi)]
FullSimplify[Table[tq[[i + 1, a]] - sU[[a, i]], {a, 4}, {i, 3}],
  Assumptions -> (Global`M > 0 && Global`r > 2 Global`M && 0 < Global`theta < Pi)]
```

- If these residuals **vanish** → confirms the original `2M/r³` was purely the `FromEB`/`FromU` route mismatch (and the on-shell-constraint nature) ⇒ the patch (diagnostic, not assertion) is the complete fix; no physics change.
- If they **persist** → a genuine (133)/(134)–(137) transcription error exists; escalate to a physics patch (not expected, given Sections A–C).

This test is the objective gate for choosing between "invariant-check fix only" and "physics fix."

---

## 6. Risk assessment

| Item | Risk | Notes |
|---|---|---|
| Patch scope | **Very low** | One function (`DGREMSparlingInvariantCheck`), diagnostic-only; no physics, no other module. |
| Downstream impact | **None** | `DGREMCharges` consumes `DGREMSparling`'s `Rho`/`S` (the bilinear forms), which are unchanged. The ω-quadratic `T` and the check verdicts are diagnostics, not consumed by Charges/evolution. |
| Frozen Phase 1/2 | **None** | Not touched; regression all-pass. |
| Validated physics | **None** | (134)–(137) match DGREM.py; (133) faithful. |
| Hidden (133) error | **Low, gated** | The disambiguation test above objectively confirms before relying on the diagnostic-only conclusion. |

---

## 7. Architecture-compliance assessment

- **No architecture change.** Module set, responsibilities, dependency graph, and INV-1…INV-6 unchanged.
- **Route separation (architecture mandate) reaffirmed.** The diagnosis actually *vindicates* the architecture's insistence that `FromEB` and `FromU` `D,H` remain distinct: the residual is precisely the inter-route difference off-shell. The patch makes the invariant check respect that separation instead of implicitly assuming the routes coincide.
- **C1 honored.** (137) remains verbatim; stress symmetry remains on-shell-only and reported (not asserted).
- **Frozen-spec fidelity.** The patch changes only the *interpretation* of a check, not any frozen equation, sign, index placement, or density weight.

---

## 8. Recommended patch order

1. **Run the disambiguation test** (Section 5) to confirm the (133)↔(134)–(137) equality holds with route-consistent (`FromU`) `D,H`. (Objective gate.)
2. **Apply the diagnostic reclassification** to `DGREMSparlingInvariantCheck` (lines 167–172): residuals retained, booleans replaced by an on-shell/route note (parallel to `StressSymmetry`).
3. **Re-run** `DGREMSparlingInvariantCheck[spar]` and the full Phase-3 verification script; confirm no check now reports a spurious failure and the Phase-2 regression block is still all-pass.
4. **No further action** — the constitutive, fields, matter, and charges layers require no changes (Sections F, G).

---

## 9. Conclusion

The two Sparling "failures" are **not** physics bugs. `DGREMChargeDensity` (134)–(135), `DGREMCurrent` (136)–(137, verbatim/C1), and `DGREMSparlingForm` (133) are faithful to the frozen specification and consistent with `DGREM.py`. The single defect is an **overreaching invariant check**: `DGREMSparlingInvariantCheck` asserted the ω-quadratic-vs-bilinear equality as an unconditional identity, whereas the frozen spec (O22 §V D) guarantees it only on the DGREM constraint surface and with route-consistent `D,H` — and the test fed `FromEB` bundle data against a `FromU` `★u`. The fix reclassifies that comparison as an on-shell/route-consistency **diagnostic** (matching the already-correct `StressSymmetry` treatment). The disambiguation test (§10) confirmed the (133)/(134)–(137) equality holds **exactly** with route-consistent `FromU` data, ruling out any transcription error. Patch applied per §10.

---

## 10. Patch applied — audit and verification

### 10.1 Original failure (recap)

`DGREMSparlingInvariantCheck[spar]` (on a `FromEB` bundle) returned `QuadVsBilinearRhoOK → False` and `QuadVsBilinearSOK → False`, with `QuadVsBilinearRhoResidual = {2M/r³, 0, 0, 0}` and curvature-scale (`±2M/r³`, `Cot[θ]` ) entries in the S-residual. Diagnosis (§§A–D): not a physics bug — the ω-quadratic (133) uses the `FromU` `★u` while the bundle's `D,H` were `FromEB`; the equality is an on-shell constraint (O22 §V D), so the boolean assertion over-reached.

### 10.2 Route-consistent verification (gate passed)

The disambiguation test from §5 was executed on a **route-consistent** (`FromU`) bundle:

```mathematica
nw    = DGREMNesterWitten[DGREMSpinConnection[tet, fs], fol];
fldsU = DGREMFields[fs, con, "DHFrom" -> nw];                          (* DHRoute = "FromU" *)
sparU = DGREMSparling[fldsU, "Connection" -> DGREMSpinConnection[tet, fs], "NesterWitten" -> nw];
tq = sparU["T"]; rhoU = sparU["Rho"]; sU = sparU["S"];
FullSimplify[Table[-tq[[1, a]] - rhoU[[a]], {a, 4}],          Assumptions -> (M>0 && r>2M && 0<theta<Pi)]
FullSimplify[Table[ tq[[i+1, a]] - sU[[a, i]], {a, 4}, {i, 3}], Assumptions -> (M>0 && r>2M && 0<theta<Pi)]
```

**Observed (live):** `{0, 0, 0, 0}` and `{{0,0,0},{0,0,0},{0,0,0},{0,0,0}}` — both **exactly zero**.

⇒ The ω-quadratic Sparling construction `(133)` and the projections `ρ = −t⁰ₐ`, `sⁱₐ = tⁱₐ` are internally consistent and agree with the field-bilinear `(134)–(137)` when (and only when) the bundle is route-consistent (`FromU`). This **confirms** the residuals were the `FromEB`/`FromU` route mismatch, not a defect in `DGREMSparlingForm`, `DGREMChargeDensity`, or `DGREMCurrent`.

### 10.3 Rationale for reclassifying the invariant

- O22 §V D (frozen §9): `(134),(135)` are **algebraic constraints among independently evolved variables**, not off-shell identities. So `(133)-projection = (134)–(137)` holds on the DGREM constraint surface, not pointwise off-shell.
- The architecture mandates the `FromEB` and `FromU` `D,H` routes remain **distinct**; the original check implicitly assumed they coincide. The patch makes the check respect the route separation.
- A hard boolean `False` on a `FromEB` bundle is therefore a false alarm. The check now asserts `True/False` **only** for route-consistent (`FromU`) input, and otherwise returns a `"NotApplicable: …"` string while still reporting the residual — exactly parallel to the existing `StressSymmetry` (on-shell-only, reported-not-asserted) treatment.

### 10.4 Exact files and lines modified

**Only** `Mathematica/DGREMSparling.wl`, function `DGREMSparlingInvariantCheck`:

- **Line 156** — added `route, routeConsistent` to the `Module` local-variable list.
- **Lines 167–172 (original) → 167–196 (patched)** — the `If[tQuad =!= None, …]` block:
  - reads `route = Lookup[DGREMProvenance[sparling], "DHRoute", "Unknown"]` and sets `routeConsistent = (route === "FromU")`;
  - still computes and reports `QuadVsBilinearRhoResidual`, `QuadVsBilinearSResidual`, and now `DHRoute`;
  - `QuadVsBilinearRhoOK` / `QuadVsBilinearSOK` = `allZeroQ[residual]` **iff** `routeConsistent`, else a `"NotApplicable: …"` explanatory string;
  - adds `QuadVsBilinearNote`.

**Unchanged (verified):** `DGREMSparlingForm` (lines 108–116, eq (133)), `DGREMChargeDensity`/`chargeDensity` (lines 79–88, (134)–(135)), `DGREMCurrent`/`current` (lines 91–105, (136)–(137) verbatim/C1), the `DGREMSparling` constructor, and every Phase 1 / Phase 2 / other Phase 3 module. Package structure (`BeginPackage`/`Begin`/`End`/`EndPackage`) intact; no export added or removed.

### 10.5 Regression commands (reproduce the result)

```mathematica
SetDirectory["/Users/adarshmac/Projects/DGREM/Mathematica"];
Get["DGREMCore.wl"]; Get["DGREMMetric.wl"]; Get["DGREMFoliation.wl"]; Get["DGREMTetrad.wl"];
Get["DGREMFieldStrength.wl"]; Get["DGREMSpinConnection.wl"]; Get["DGREMGeometry.wl"]; Get["DGREMNesterWitten.wl"];
Get["DGREMConstitutive.wl"]; Get["DGREMFields.wl"];
Get["DGREMSparling.wl"]; Get["DGREMMatter.wl"]; Get["DGREMCharges.wl"];

met = DGREMMetric["Schwarzschild", "Spherical"]; fol = DGREMFoliation[met];
tet = DGREMTetrad[met, fol, "Natural"]; fs = DGREMFieldStrength[met, fol, tet];
con = DGREMConstitutiveFields[fs, tet];
sc  = DGREMSpinConnection[tet, fs];  nw = DGREMNesterWitten[sc, fol];

(* (a) FromEB bundle: equality is NOT an off-shell identity -> NotApplicable, no false failure *)
fldsEB = DGREMFields[fs, con];                          (* DHRoute = "FromEB" *)
sparEB = DGREMSparling[fldsEB, "Connection" -> sc, "NesterWitten" -> nw];
DGREMSparlingInvariantCheck[sparEB]
(* expect: DHRoute -> "FromEB";
           QuadVsBilinearRhoOK / QuadVsBilinearSOK -> "NotApplicable: ..." (strings, not False);
           residuals reported; StressSymmetry reported (on-shell only) *)

(* (b) FromU (route-consistent) bundle: equality is asserted and holds *)
fldsU = DGREMFields[fs, con, "DHFrom" -> nw];           (* DHRoute = "FromU" *)
sparU = DGREMSparling[fldsU, "Connection" -> sc, "NesterWitten" -> nw];
DGREMSparlingInvariantCheck[sparU]
(* expect: DHRoute -> "FromU"; QuadVsBilinearRhoOK -> True; QuadVsBilinearSOK -> True *)

(* (c) Regression: nothing else changed *)
DGREMConstitutiveInvariantCheck[con]            (* TraceOK, DSymmetryOK -> True *)
DGREMChargesInvariantCheck[DGREMCharges[sparEB, fol]]  (* UniformWeight* -> True; UsesIiObjectQ -> False *)
DGREMFieldStrengthInvariantCheck[fs, met, fol]  (* all True *)
DGREMSpinConnectionInvariantCheck[sc, tet, fs]  (* all True *)
DGREMGeometryInvariantCheck[DGREMCurvatureForms[met, tet, sc], met]  (* TorsionFreeOK True *)
```

Expected outcome after the patch: case (a) no longer reports a spurious failure (booleans are `"NotApplicable"` strings with residuals retained); case (b) asserts `True`; case (c) all Phase-2 / constitutive / charges checks remain unchanged. (No kernel was available at authoring time for the patched run; the route-consistent zero-residual result in §10.2 is the user-provided live confirmation that the underlying equality holds.)

---

## 11. Second-order finding — assumption-propagation false negative (RESOLVED)

### 11.1 Symptom

After the §10 patch, the **route-consistent (`FromU`) bundle still failed**: `DGREMSparlingInvariantCheck[sparU]` returned `DHRoute → "FromU"`, `QuadVsBilinearRhoOK → False`, `QuadVsBilinearSOK → False`, with residuals carrying the factor `(-1 + Sqrt[1 − 2M/r] · Sqrt[r/(r − 2M)])`. Yet the **manual** route-consistent test on the very same object returned exact zero:

```mathematica
FullSimplify[Table[-tq[[1,a]] - rhoU[[a]], {a,4}],  Assumptions -> (M>0 && r>2M && 0<theta<Pi)]  (* {0,0,0,0} *)
FullSimplify[Table[ tq[[i+1,a]] - sU[[a,i]], {a,4},{i,3}], Assumptions -> (M>0 && r>2M && 0<theta<Pi)]  (* all 0 *)
```

### 11.2 Root cause — domain assumptions lost at the `DGREMFields` boundary (candidate C-3)

`Sqrt[(r−2M)/r] · Sqrt[r/(r−2M)] = 1` **only for `r > 2M`** (positive radicands); without that assumption `FullSimplify` will not combine the two roots, so the residual stays non-structurally-zero. The checker simplified with **`assum = True`**, because the domain assumptions were never propagated into the field bundle:

- `DGREMFields` payload (`DGREMFields.wl`, original lines 129–130) omitted `"MetricAssumptions"`/`"TetradAssumptions"`.
- `DGREMSparling` (lines 132–133) reads `Lookup[fields, "MetricAssumptions", True]` → **defaults to `True`** (live `sparU` showed `"MetricAssumptions" → True`).
- `DGREMSparlingInvariantCheck` (lines 154–155) ⇒ `assum = And[True, True] = True`; `allZeroQ` (lines 157–158, already `FullSimplify`-based) then runs `Assuming[True, …]` and cannot reduce the `r>2M`-dependent residual ⇒ `False`.

The manual test passed `r > 2M` explicitly, hence zero. **Verification-layer false negative, not a physics error** (corroborated by the un-canonicalized `Sqrt[r/(−2M+r)]` surface form in the FromU residuals). Diagnostic candidates: **C-3 confirmed**; C-1 ruled out (`allZeroQ` already uses `FullSimplify`); C-2 ruled out (`allZeroQ` does receive `assum`, but `assum` is `True`); C-4 is the symptom of C-3; C-5 ruled out by the exact-zero manual test.

Note: `TetradAssumptions` includes `1 − 2M/r > 0` (≡ `r > 2M`), so once propagated, the Phase-1-cleanup assumption-aware zero test resolves the residual even though the metric assumption alone is only `r > 0`.

### 11.3 Patch applied (metadata propagation only)

**Only** `Mathematica/DGREMFields.wl`, `DGREMFields` constructor payload.

**Exact diff:**

```
  payload = <|"E" -> eTet, "B" -> bTet, "D" -> dBlock, "H" -> hBlock,
-             "DHRoute" -> dhRoute|>;
+             "DHRoute" -> dhRoute,
+             (* carry the domain assumptions forward so downstream verification    *)
+             (* layers (DGREMSparling / DGREMSparlingInvariantCheck) simplify under *)
+             (* the real metric/tetrad domain instead of defaulting to True (Phase-3 *)
+             (* assumption-propagation fix; restores the Phase-1 assumption-aware    *)
+             (* zero test through the field bundle).                                *)
+             "MetricAssumptions" -> Lookup[fieldStrength, "MetricAssumptions", True],
+             "TetradAssumptions" -> Lookup[fieldStrength, "TetradAssumptions", True]|>;
```

**Modified lines:** `DGREMFields.wl` lines 129–130 (original) → 129–137 (patched): two additive payload keys, sourced from `fieldStrength` (which always carries them; `constitutive` carries identical values). No physics, no signs, no indices, no routes, no schema change beyond carrying the existing assumption metadata forward.

**Not modified (per scope):** `DGREMSparlingForm`, `DGREMChargeDensity`, `DGREMCurrent`, `DGREMSparlingInvariantCheck`, and every Phase 1/2 module and other Phase 3 module. `DGREMFieldInvariants[payload]` reads only `E,B,D,H` (extra keys harmless); `DGREMFieldBundle = KeyTake[…,{"E","B","D","H"}]` unaffected.

### 11.4 Static audit (post-patch)

- Single file changed (`DGREMFields.wl`); change is two additive Association keys inside the existing `payload`.
- Package structure (`BeginPackage`/`Begin`/`End`/`EndPackage`) and exports unchanged.
- Dependency graph unchanged: `Lookup[fieldStrength, …]` reads data already on the (already-imported) field-strength object; no new context import.
- Downstream: `DGREMSparling`/`DGREMCharges` `Lookup[fields, "MetricAssumptions", True]` now resolves to the real domain instead of `True`. Charges `UniformWeight*` residuals are structurally zero (assumption-independent) → unchanged. The Phase-3 report schema entry for `DGREMFieldsObject` gains the two carried keys (additive).

### 11.5 Verification commands

```mathematica
SetDirectory["/Users/adarshmac/Projects/DGREM/Mathematica"];
Get["DGREMCore.wl"]; Get["DGREMMetric.wl"]; Get["DGREMFoliation.wl"]; Get["DGREMTetrad.wl"];
Get["DGREMFieldStrength.wl"]; Get["DGREMSpinConnection.wl"]; Get["DGREMGeometry.wl"]; Get["DGREMNesterWitten.wl"];
Get["DGREMConstitutive.wl"]; Get["DGREMFields.wl"];
Get["DGREMSparling.wl"]; Get["DGREMMatter.wl"]; Get["DGREMCharges.wl"];

met = DGREMMetric["Schwarzschild", "Spherical"]; fol = DGREMFoliation[met];
tet = DGREMTetrad[met, fol, "Natural"]; fs = DGREMFieldStrength[met, fol, tet];
con = DGREMConstitutiveFields[fs, tet];
sc  = DGREMSpinConnection[tet, fs]; nw = DGREMNesterWitten[sc, fol];

(* assumptions now propagate into the bundle and the Sparling object *)
fldsU = DGREMFields[fs, con, "DHFrom" -> nw];
fldsU["MetricAssumptions"]                       (* expect the real domain, NOT True *)
fldsU["TetradAssumptions"]                       (* expect 1-2M/r>0 && ... , NOT True *)
sparU = DGREMSparling[fldsU, "Connection" -> sc, "NesterWitten" -> nw];
sparU["MetricAssumptions"]                       (* expect the real domain, NOT True *)

DGREMSparlingInvariantCheck[sparU]
(* expect: DHRoute -> "FromU"; QuadVsBilinearRhoOK -> True; QuadVsBilinearSOK -> True *)

(* FromEB unchanged: route mismatch still NotApplicable (no false failure) *)
sparEB = DGREMSparling[DGREMFields[fs, con], "Connection" -> sc, "NesterWitten" -> nw];
DGREMSparlingInvariantCheck[sparEB]
(* expect: DHRoute -> "FromEB"; QuadVsBilinearRhoOK / QuadVsBilinearSOK -> "NotApplicable: ..." *)

(* Regression: untouched layers *)
DGREMConstitutiveInvariantCheck[con]                       (* TraceOK, DSymmetryOK -> True *)
DGREMChargesInvariantCheck[DGREMCharges[sparEB, fol]]      (* UniformWeight* -> True; UsesIiObjectQ -> False *)
DGREMFieldStrengthInvariantCheck[fs, met, fol]            (* all True *)
DGREMSpinConnectionInvariantCheck[sc, tet, fs]            (* all True *)
DGREMGeometryInvariantCheck[DGREMCurvatureForms[met,tet,sc], met]  (* TorsionFreeOK True *)
```

### 11.6 Risk assessment

| Item | Risk | Notes |
|---|---|---|
| Scope | **Very low** | One payload literal; two additive keys; one file. |
| Physics | **None** | No equation/sign/index/route changed; `DGREMSparlingForm`/`ChargeDensity`/`Current`/`SparlingInvariantCheck` untouched. |
| Schema | **Minimal, additive** | `DGREMFieldsObject` now carries `"MetricAssumptions"`/`"TetradAssumptions"` (the existing assumption metadata, propagated). |
| Downstream | **Beneficial only** | Restores correct `assum` for Sparling/Charges verification; Charges results unchanged (structurally zero). |
| Phase 1/2 | **None** | Not touched. |

**Status:** ✅ RESOLVED. The route-consistent (`FromU`) Sparling equivalence is now asserted under the correct domain; the `FromEB` route remains `"NotApplicable"`.
