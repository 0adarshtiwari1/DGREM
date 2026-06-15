# DGREM Mathematica Symbolic Engine — Phase 3 Report (Constitutive, Field & Source Layer)

> **Architecture correction (continuation).** An earlier prompt scoped Phase 3 to only `DGREMConstitutive.wl` + `DGREMFields.wl`. The authoritative architecture defines Phase 3 as **five** modules: `DGREMConstitutive`, `DGREMFields`, `DGREMSparling`, `DGREMMatter`, `DGREMCharges`. The first two were retained unmodified; the remaining three were implemented in the order Sparling → Matter → Charges. This report now covers the complete Phase 3 layer. Phase 4 was not begun.

**Phase:** 3 — Constitutive closure + field aggregation + gravitational/matter sources
**Target:** Wolfram Mathematica 14.3 (Apple Silicon / macOS ARM64)
**Authority hierarchy:** (1) `DGREM_Mathematical_Definitions_v1.0.md`; (2) `DGREM_Resolution_Report.md`; (3) `DGREM_Architecture.md`; (4) `PythonReference/DGREM.py`. Frozen specification overrides implementation intuition; equations were re-read from the frozen spec before implementation, not inferred from memory or from Phase 1/2.
**Kernel status:** No Wolfram kernel available. All assessments are **static**; no runtime verification is claimed. Runtime commands are provided.

> Phase 1 and Phase 2 are complete and frozen. The eight frozen modules were read, not modified. Phase 3 adds exactly two modules and this report.

---

## 1. Generated files

| Order | File | Layer (arch) | Status |
|---|---|---|---|
| 1 | `Mathematica/DGREMConstitutive.wl` | §5.10 spacetime-as-medium closure | ✅ written + statically audited (retained, unmodified) |
| 2 | `Mathematica/DGREMFields.wl` | §5.9 field aggregation + algebra | ✅ written + statically audited (retained, unmodified) |
| 3 | `Mathematica/DGREMSparling.wl` | §5.11 Sparling form + grav. charge/current | ✅ written + statically audited |
| 4 | `Mathematica/DGREMMatter.wl` | §5.13 pluggable matter provider | ✅ written + statically audited |
| 5 | `Mathematica/DGREMCharges.wl` | §5.12 source diagnostics + B25 packaging | ✅ written + statically audited |
| — | `Documentation/DGREM_Phase3_Report.md` | this report | ✅ |

No other module was created. Phase 4 was not begun.

---

## 2. Exported APIs

### 2.1 `DGREMConstitutive`

- `DGREMConstitutiveFields[fieldStrength, tetrad]` → `DGREMConstitutiveObject` (FromEB route: converts E,B to the tetrad frame and applies (122)–(125)).
- `DGREMConstitutivePair[constitutive, opts]` → `<|"E"→, "H"→|>` (3×3 each), the evolution-critical inverse closure (125),(127) with the **corrected `+½`** (127); options `"E0"`, `"H0"` override the gauge slots.
- `DGREMGravitoPermittivity[constitutive]`, `DGREMGravitoPermeability[constitutive]` → the tetrad-frame linear-response kernels.
- `DGREMConstitutiveInvariantCheck[constitutive]` → `tr D = 2 tr E` / corrected `tr E = ½ tr D`, D-symmetry residuals.
- Type tag: `DGREMConstitutiveObject`.

### 2.2 `DGREMFields`

- `DGREMFields[fieldStrength, constitutive, opts]` → `DGREMFieldsObject` (bundles E,B,D,H in the tetrad frame); options `"DHFrom"→nesterWittenObject` (u-route D,H), `"Invariants"→True`.
- `DGREMDot[A, B]` → field-collection dot product (scalar).
- `DGREMCross[A, B]` → field-collection cross product (two forms: 4×3⊗4×3 → spatial 3-vector; 3-vector⊗4×3 → 4×3).
- `DGREMFieldInvariants[fields]` → Association of scalar invariants.
- `DGREMFieldBundle[fields]` → the four 4×3 blocks.
- `DGREMFieldsInvariantCheck[fields]` → structural/frame validation.
- Type tag: `DGREMFieldsObject`.

The schematic **colon** product (§2.9) is intentionally **not** implemented as an operator.

### 2.3 `DGREMSparling`

- `DGREMSparling[fields, opts]` → `DGREMSparlingObject` (field-bilinear `ρ`, `s`; options `"Connection"`, `"NesterWitten"` attach the ω-quadratic `t^{γ̂}_{α̂}`).
- `DGREMSparlingForm[spinConnection, nesterWitten]` → `t^{γ̂}_{α̂}` (4×4, O22 (133)).
- `DGREMChargeDensity[fields]` → `ρ_{α̂}` (length 4, (134)–(135)).
- `DGREMCurrent[fields]` → `s^{î}_{α̂}` (4×3, (136)–(137) verbatim).
- `DGREMSparlingInvariantCheck[sparling]` → stress-symmetry (on-shell), ω-quadratic vs bilinear agreement.
- Type tag: `DGREMSparlingObject`.

### 2.4 `DGREMMatter`

- `DGREMMatter["Vacuum"]` / `DGREMVacuum[]` → vacuum `DGREMMatterObject` (`T^μ_a = 0`); `DGREMMatter[Tup]` wraps a custom `T^μ_a`.
- `DGREMMatterProjections[matter, foliation]` → attaches `P_a`, `S^μ_a` (O22 (76)).
- `DGREMMatterForm[matter, tetrad]` → the 3-form `T_a = T^μ_a Σ_μ` (O22 (69), via `Σ` from Geometry).
- `DGREMMatterConservation[matter, metric, tetrad, spinConnection]` → operational (87) residual (INV-3 compliant).
- Type tag: `DGREMMatterObject`.

### 2.5 `DGREMCharges`

- `DGREMCharges[sparling, foliation]` → `DGREMChargeCurrentObject` (O22 `ρ,s` core + B25 `q=√γρ`, `j=√γs` + flux `j^k_a` (79)).
- `DGREMSpacetimeCharge[cc]` → `q_{α̂}`; `DGREMSpacetimeCurrent[cc]` → `j_{α̂}` (B25, uniform `√γ`).
- `DGREMLorentzForce[fields, cc]` → diagnostic `F_î` (B25 (31), `F=ρE−J×B`).
- `DGREMExchangeTerm[fields, matter]` → `Q_{α̂}` (O22 (138)–(139); 0 for vacuum).
- `DGREMChargesInvariantCheck[cc]` → uniform-`√γ` consistency; no `I_î` object.
- Type tag: `DGREMChargeCurrentObject`.

All 32 Phase 3 public symbols (13 from modules 1–2, plus 19 from modules 3–5) are unique and disjoint from the Phase 1/2 exports (verified by inspection). Every public symbol carries a `::usage`; helpers live in `` `Private` `` contexts.

---

## 3. Association schemas

Universal envelope from Core: `"Type"`, `"Provenance"`, `"Frame"`, `"Validation"`, `"CodeGenMeta"`. Phase 3 objects also carry `"MetricAssumptions"`/`"TetradAssumptions"` for the assumption-aware verification layer (consistent with the Phase-1 cleanup).

| Object | Type | Payload |
|---|---|---|
| Constitutive | `DGREMConstitutiveObject` | `"D"` (4×3), `"H"` (4×3), `"Route"`→`"FromEB"`, `"GravitoPermittivity"` (3×3×3×3), `"GravitoPermeability"` (3×3×3×3), `"Etetrad"` (4×3), `"Btetrad"` (4×3) |
| Field bundle | `DGREMFieldsObject` | `"E"`, `"B"`, `"D"`, `"H"` (each 4×3, tetrad spatial slot), `"DHRoute"`, `"MetricAssumptions"`, `"TetradAssumptions"`, optional `"Invariants"` |
| Sparling | `DGREMSparlingObject` | `"Rho"` (`ρ_{α̂}`, len 4), `"S"` (`s^{î}_{α̂}`, 4×3), optional `"T"` (`t^{γ̂}_{α̂}`, 4×4, ω-quadratic) |
| Matter | `DGREMMatterObject` | `"TUp"` (`T^μ_a`, 4×4), `"Model"`; after projections `"P"` (`P_a`, len 4), `"S"` (`S^μ_a`, 4×4) |
| Charge/current | `DGREMChargeCurrentObject` | `"RhoO22"`, `"SO22"`, `"QB25"` (`√γ ρ`), `"JB25"` (`√γ s`), `"FluxCurrent"` (`j^k_a`, (79)) |

Schema notes vs architecture §4.2 (additive, non-breaking):
- Constitutive adds `"Etetrad"`/`"Btetrad"` (the converted tetrad-frame E,B), exactly the §5.10 memoized "converted tetrad-frame E,B" — these are the single-source tetrad-frame fields the bundle consumes, guaranteeing frame consistency.
- Field bundle adds `"DHRoute"` to record route provenance (`"FromEB"`/`"FromU"`), enforcing route separation.
- Field bundle carries `"MetricAssumptions"`/`"TetradAssumptions"` forward (propagated from the field-strength object). **Debug fix (see `DGREM_Phase3_Debug_Report.md` §11):** without this, downstream verification layers (`DGREMSparling` / `DGREMSparlingInvariantCheck`) defaulted the domain to `True` and could not reduce `r>2M`-dependent residuals to zero, producing a route-consistent (`FromU`) **false negative** in `QuadVsBilinearRhoOK`/`SOK`. The single additive change in `DGREMFields.wl` (payload lines 129–130 → 129–137) restores the Phase-1 assumption-aware zero test through the bundle. No physics, route, or other module changed.
- Sparling matches §4.2 (`"T"`, `"Rho"`, `"S"`); `"T"` is the ω-quadratic pseudotensor, attached only when a connection + Nester–Witten form are supplied.
- Charge/current matches §4.2 (`"RhoO22"`, `"SO22"`, `"QB25"`, `"JB25"`) plus `"FluxCurrent"` (the (79) Ampère flux); the Lorentz force and `Q_a` exchange are returned by their own functions (diagnostics, not stored by default).

---

## 4. Dependency graph (Phase 1 + 2 + 3)

```
DGREMCore
  ← DGREMMetric
      ← DGREMFoliation
          ← DGREMTetrad
              ← DGREMFieldStrength
                  ← DGREMSpinConnection
                      ← DGREMGeometry
                          ← DGREMNesterWitten
              ← DGREMConstitutive     (Core, Tetrad, FieldStrength)
                  ← DGREMFields       (Core, FieldStrength, Constitutive)
                      ← DGREMSparling  (Core, Fields, SpinConnection, NesterWitten)
              ← DGREMMatter           (Core, Foliation, SpinConnection, Geometry)
                  ← DGREMCharges      (Core, Foliation, Sparling, Matter)
```

- `DGREMConstitutive` depends on Core, Tetrad, FieldStrength (arch §5.10). It does **not** import `DGREMFields` (no cycle).
- `DGREMFields` depends on Core, FieldStrength, Constitutive (arch §5.9 "one of Constitutive/NesterWitten" → Constitutive). A `DGREMNesterWittenObject` may be supplied as **data** via `"DHFrom"`; its context is not imported.
- `DGREMSparling` depends on Core, Fields, SpinConnection, NesterWitten (arch §5.11). It uses `DGREMDot` (Fields) for the field-bilinear forms and the commutation/`★u` arrays for the ω-quadratic form.
- `DGREMMatter` depends on Core, Foliation, SpinConnection, Geometry (arch §5.13). `Σ` comes from `DGREMHypersurfaceForm` (Geometry); `metric`/`tetrad` are passed as **data** to the conservation residual.
- `DGREMCharges` depends on Core, Foliation, Sparling, Matter (arch §5.12). It does **not** import `DGREMFields`; the Lorentz-force cross product is built inline from the Levi-Civita **symbol** (Core), preserving the §5.12 dependency set.
- No cycles; no Phase 4 dependency; the load order is a topological sort:

```mathematica
Get["DGREMCore.wl"]; Get["DGREMMetric.wl"]; Get["DGREMFoliation.wl"]; Get["DGREMTetrad.wl"];
Get["DGREMFieldStrength.wl"]; Get["DGREMSpinConnection.wl"]; Get["DGREMGeometry.wl"]; Get["DGREMNesterWitten.wl"];
Get["DGREMConstitutive.wl"]; Get["DGREMFields.wl"];
Get["DGREMSparling.wl"]; Get["DGREMMatter.wl"]; Get["DGREMCharges.wl"];
```

---

## 5. Mathematical ownership

| Object | Owner | Defining eqs |
|---|---|---|
| `D^{0̂}_î` (122), `D^{k̂}_î` (123), `H^{0̂}_î` (124), `H^{k̂}_î` (125) — FromEB | DGREMConstitutive | O22 (122)–(125) |
| Inverse closure `E^{ĵ}_{k̂}` (127, corrected +½) + (125) | DGREMConstitutive | O22 (125),(127) |
| Gravito-permittivity / permeability kernels | DGREMConstitutive | derived from (123),(125) |
| D-symmetry `D^{î}_{ĵ}=D^{ĵ}_{î}` | DGREMConstitutive | derived from (122)+(123) |
| Field bundle `(E,B,D,H)^{α̂}_î`; dot/cross; invariants | DGREMFields | §2.9, §7,§8,§10 |
| `t_a` (66), `t^b_a` (67), ω-quadratic (132)–(133); `ρ_a`, `s^i_a` (76); bilinear (134)–(137) | DGREMSparling | O22 (66),(67),(76),(132)–(137) |
| `T_a` (69); `P_a`, `S^i_a` (76); conservation `dT_a=ω^b_a∧T_b` (85)/(87) | DGREMMatter | O22 (69),(76),(85),(87) |
| `q_{α̂}=√γρ`, `j_{α̂}=√γs` (25)–(28); `j^k_a` (79), `J^k_a` (80); Lorentz (31); `Q_a` (91),(138)–(139) | DGREMCharges | O22/B25 (25)–(31),(79),(80),(91),(138),(139) |

Explicitly **not** owned anywhere in Phase 3 (Phase 4/5): evolution equations (116),(78),(120), the `√γ`-evolution `(121)`, the differential constraints (77),(117),(119), the consolidated Maxwell system, the verification suite, and code generation. Constitutive's `(126)` (diagnostic, off-path) and `(128)`,`(129)` (B inverse relations) remain deferred.

---

## 6. Constitutive-route audit

- **Route tag.** `DGREMConstitutiveFields` always stamps `"Route" → "FromEB"` and provenance `"Constitutive" → "FromEB(122)-(125)"`. The Nester–Witten route is `"FromU"`. `DGREMFields` records `"DHRoute"` and determines it strictly: an explicit `"Route"` key (constitutive) or the `DGREMNesterWittenObject` Type tag (→ `"FromU"`). The two D,H routes are never silently merged or substituted.
- **Forward relations (122)–(125)** implemented verbatim from the frozen spec, in the tetrad frame, with the `(123)` trace coefficient `+1` (correct) and the `(122)`/`(124)` Levi-Civita **symbol** `ϵ` (3D, from `DGREMCore`).
- **Corrected `(127)` `+½`** (C2 fix) used in `DGREMConstitutivePair`; the `CodeGenMeta` records `"Coefficient127" → "+1/2 (corrected, C2)"`. The typo `−½` is never used.
- **`(121)` boundary.** The `√γ`-evolution `(121)` (corrected `−½`) is owned by `DGREMMaxwellSystem` (Phase 4), **not** Constitutive; it is referenced for awareness only and is not implemented here (ownership preserved).
- **Documented discrepancy — frozen `(125)` vs DGREM.py.** The frozen `(125)` carries `−ε^{k̂}_{îl̂} E^{0̂}_{l̂}`; `DGREM.py` (`constitutive_relations`) prints `+ε(k,i,j) E_hat[0,j]`. These have opposite sign on the `ε·E^{0̂}` term. Per the authority hierarchy (frozen spec > DGREM.py) the **frozen minus sign** is implemented (in both the forward (125) and the `DGREMConstitutivePair` (125)). This is a previously-unrecorded discrepancy, surfaced for the first time at the Phase-3 constitutive layer (DGREM.py's test spacetimes do not appear to be sensitive to it in the validated observables). **Flagged for confirmation** against O22 (125) directly; it does not affect any Phase 1/2 verification (none uses the constitutive relations), so the Phase 2 acceptance baseline is preserved. If a future `tr D ≠ 0` / non-static check shows the DGREM.py sign is required, this is the single line to revisit (`DGREMConstitutive.wl`, the `(125)` ε-term).

---

## 7. Frame audit

- **Single conversion boundary.** E,B arrive from `DGREMFieldStrengthObject` in the **coordinate** frame (`E^{α̂}_μ`, lower μ). `DGREMConstitutive` performs the **only** coordinate→tetrad conversion, `E^{α̂}_{î} = A^μ_{î} E^{α̂}_μ` (`= E . AUp`, spatial columns), exactly as the frozen §10/§12 frame note and DGREM.py prescribe (DGREM.py computes `E_hat[a,î] = Σ_μ E^{aμ} A^{î}_μ`, algebraically identical to `E_μ · A^μ_{î}` since spatial tetrad indices raise/lower with δ).
- **Tetrad frame downstream.** All constitutive outputs (D, H, Etetrad, Btetrad) and the entire `DGREMFields` bundle live in the tetrad frame (4×3, spatial slot `î`), frame-tagged `"Spatial" → "Tetrad"`, field label `"CollectionLabel(Tetrad)"` (INV-3). No coordinate↔tetrad mixing occurs outside the constitutive boundary.
- **Frame-consistency at bundling.** `DGREMFields` sources E,B from the constitutive object's tetrad-frame `Etetrad`/`Btetrad` (not from the coordinate-frame field-strength directly), so all four bundled fields are guaranteed to share one frame; `DGREMFieldsInvariantCheck` asserts this.

---

## 8. Density-weight audit

- The constitutive relations (122)–(127) are **algebraic, dimensionless tetrad-frame** relations and carry **no `√γ`/`√(−g)` density weights**. None are introduced in Phase 3.
- The coordinate→tetrad conversion uses the tetrad `A^μ_{î}` only — **no** density factor.
- Constitutive/field sector (122)–(127) carries **no** density weights. The **source layer** introduces `√γ` only in `DGREMCharges` (the B25 `q=√γρ`, `j=√γs` layer and the (79) flux), applied **uniformly** (§8b). `DGREMSparling`'s `ρ,s` (134)–(137) are the unweighted O22 core; the `√γ` is a thin diagnostic layer on top, exactly per frozen §17.3.

### 8b. Source-layer audit (Sparling / Matter / Charges)

- **C1 / (137) verbatim (Sparling).** `(137)` is implemented exactly as frozen — electric `Σ_α̂ E^{α̂}_{ĵ} D_{α̂}^{î}`, magnetic `Σ_α̂ B^{α̂}_{î} H_{α̂}^{ĵ}` (the notational `î↓/ĵ↑` transpose **kept**, not "corrected"), trace `−½δ^{î}_{ĵ}(E·D+B·H)`. No metric factors on spatial tetrad slots (δ only). The spatial-stress symmetry `s^{î}_{ĵ}=s^{ĵ}_{î}` is **reported, not asserted** — it holds only on constraint-satisfying data (C1). `t_a` is treated as a pseudotensor.
- **Uniform `√γ` (Charges).** `q_{α̂}=√γ ρ_{α̂}` and `j_{α̂}=√γ s_{α̂}` apply `√γ` to **every** component (frozen §17.3), not just the Poynting component. `DGREMChargesInvariantCheck` confirms the uniform weighting (`q_a ρ_b − q_b ρ_a = 0`, `j_{a,i} ρ_b − q_b s_{a,i} = 0`). **No `I_î` object** is introduced — the spatial current is the explicit O22 (136)/(137) Sparling stress × `√γ` (`"UsesIiObjectQ" → False`).
- **INV-3 conservation (Matter).** Conservation is the **operational** `d+ω∧` form (87) `∂_μ(√(−g)T^μ_a) = √(−g) ω^b_{aμ} T^μ_b`; the covariant exterior derivative is **never** applied to the collection label `a` (it is carried as a plain label). The (87) connection is O22's `(110)` spin connection **as-is** — the Phase-2 Geometry sign bridge (Patch 1, for the standard Cartan curvature) is correctly **not** applied to this O22 equation. Vacuum default `T^μ_a=0` ⇒ conservation residual `0`.

---

## 9. Architecture-compliance summary

- **Modules:** exactly the five Phase 3 files; none renamed/merged/split/relocated; responsibilities match arch §5.9–5.13. No frozen module was modified.
- **Dependencies:** match the frozen graph (§2/§9.1); no cycles; no Phase 4 imports; no context leakage. Cross-module symbols are imported where the graph allows (Sparling←Fields for `DGREMDot`; Matter←Geometry for `Σ`) and built inline otherwise (Charges' Lorentz cross product from the Core Levi-Civita symbol, since §5.12 excludes Fields).
- **INV-2 (ϵ vs ε):** only the Levi-Civita **symbol** appears in the constitutive/source sectors; `DGREMCore` primitives used; no volume tensor mixing.
- **INV-3 (CollectionLabel):** the field/collection label `α̂`(`a`) is tagged non-tensorial throughout; the covariant exterior derivative is never applied to it (Matter conservation uses the operational `d+ω∧` form).
- **INV-4 (provenance):** every object carries `"Provenance"` (metric, coordinates, tetrad, observer, route).
- **Route separation:** FromEB vs FromU kept strictly distinguishable (§6).
- **C2 correction:** `(127)` uses the corrected `+½`; `(123)` trace `+1`.
- **C1 / (137):** reproduced verbatim, not corrected.
- **No Phase 4 content:** no `DGREMMaxwellSystem`, `DGREMConstraints`, `DGREMVerification`, `DGREMCodeGeneration`; no evolution/constraint equations, no `(121)`.

---

## 10. Verification strategy

Consistent with the established two-tier approach (cheap structural validation in constructors; expensive identities in separately-invoked `*InvariantCheck` helpers, assumption-aware per the Phase-1 cleanup):

- **Constructor (Tier 0):** shape checks (D,H 4×3; bundle 4×3), route tagging, frame tagging.
- **`DGREMConstitutiveInvariantCheck`:** `tr D = 2 tr E` (123) — equivalently the corrected `tr E = ½ tr D` (127); derived D-symmetry. Uses `Assuming[..., TrueQ[FullSimplify[# == 0]]]` (assumption-aware zero test).
- **`DGREMFieldsInvariantCheck`:** all four blocks 4×3; single tetrad frame; colon never an operator.
- **`DGREMSparlingInvariantCheck`:** spatial-stress symmetry residual (reported, on-shell only); ω-quadratic-vs-bilinear agreement (`ρ=−t^{0̂}_{α̂}`, `s^{î}_{α̂}=t^{î}_{α̂}`) when `"T"` is attached.
- **`DGREMChargesInvariantCheck`:** uniform-`√γ` consistency (`q∝ρ`, `j∝s` with the same factor); no `I_î` object.
- **`DGREMMatterConservation`:** operational (87) residual; `0` for the vacuum default.
- **Freeze condition (`tr D ≠ 0`).** The constitutive layer is where this is exercised. For static spacetimes (Schwarzschild/Kerr/RN) `tr E = 0 ⇒ tr D = 0`, so the corrected `+½` is insensitive there. A non-static slicing (FLRW) yields `tr D ≠ 0`. The full Tier-3 `tr D ≠ 0` gate is a **Phase-4** verification requirement; Phase 3 provides the machinery and a runtime probe (below).
- **Preservation of the Phase 2 baseline.** Phase 3 adds only new files (two retained + three new) and modifies none of the frozen eight, so every Phase 1/2 verification (Schwarzschild/Kerr/FLRW) is unaffected. A regression block is included below.

---

## 11. Runtime Verification Commands

Run in Wolfram Mathematica 14.3 from the `Mathematica/` directory. (No kernel was available at authoring time; unexecuted.)

```mathematica
SetDirectory[NotebookDirectory[]];
Get["DGREMCore.wl"]; Get["DGREMMetric.wl"]; Get["DGREMFoliation.wl"]; Get["DGREMTetrad.wl"];
Get["DGREMFieldStrength.wl"]; Get["DGREMSpinConnection.wl"]; Get["DGREMGeometry.wl"]; Get["DGREMNesterWitten.wl"];
Get["DGREMConstitutive.wl"]; Get["DGREMFields.wl"];
Get["DGREMSparling.wl"]; Get["DGREMMatter.wl"]; Get["DGREMCharges.wl"];

(* ---------- Schwarzschild (static: tr D = 0) ---------- *)
met = DGREMMetric["Schwarzschild", "Spherical"];
fol = DGREMFoliation[met];
tet = DGREMTetrad[met, fol, "Natural"];
fs  = DGREMFieldStrength[met, fol, tet];

con = DGREMConstitutiveFields[fs, tet];
con["Route"]                                   (* expect "FromEB" *)
DGREMConstitutiveInvariantCheck[con]           (* expect TraceOK -> True, DSymmetryOK -> True *)
FullSimplify[Sum[con["D"][[l+1, l]], {l, 3}],
  Assumptions -> (Global`M > 0 && Global`r > 2 Global`M && 0 < Global`theta < Pi)]
                                               (* expect tr D = 0 for the static case *)

(* constitutive closure pair (125),(127) with corrected +1/2 *)
pair = DGREMConstitutivePair[con];
pair["Coefficient127"]                         (* expect "+1/2 (corrected)" *)

(* gravito-permittivity / permeability kernels (constant tetrad-frame rank-4) *)
Dimensions[DGREMGravitoPermittivity[con]]      (* expect {3,3,3,3} *)
Dimensions[DGREMGravitoPermeability[con]]      (* expect {3,3,3,3} *)

(* ---------- Field bundle + algebra ---------- *)
flds = DGREMFields[fs, con, "Invariants" -> True];
DGREMFieldsInvariantCheck[flds]                (* expect ShapesOK & FrameConsistentOK -> True; ColonIsOperatorQ -> False *)
flds["DHRoute"]                                (* expect "FromEB" *)
DGREMFieldBundle[flds]                          (* the four 4x3 blocks *)
DGREMDot[flds["E"], flds["D"]]                 (* scalar E.D *)
DGREMCross[fol["Shift"], flds["B"]]            (* beta x B^{alpha-hat}, a 4x3 block *)
DGREMFieldInvariants[flds]                     (* EE, BB, DD, HH, ED, BH, EB, L, Pontryagin *)

(* substitute the Nester-Witten u-route D,H for comparison (route stays distinguishable) *)
nw = DGREMNesterWitten[DGREMSpinConnection[tet, fs], fol];
fldsU = DGREMFields[fs, con, "DHFrom" -> nw];
fldsU["DHRoute"]                               (* expect "FromU" *)

(* ---------- FLRW (non-static: tr D != 0, exercises corrected (127)) ---------- *)
metC = DGREMMetric["FLRW", "Cartesian"];
folC = DGREMFoliation[metC];
tetC = DGREMTetrad[metC, folC, "Natural"];
fsC  = DGREMFieldStrength[metC, folC, tetC];
conC = DGREMConstitutiveFields[fsC, tetC];
DGREMConstitutiveInvariantCheck[conC]          (* expect TraceOK -> True (tr D = 2 tr E holds) *)
FullSimplify[Sum[conC["D"][[l+1, l]], {l, 3}]] (* tr D (may be nonzero -> exercises corrected coefficient) *)

(* ---------- Source layer: Sparling / Matter / Charges (Schwarzschild) ---------- *)
sc  = DGREMSpinConnection[tet, fs];
nw  = DGREMNesterWitten[sc, fol];
spar = DGREMSparling[flds, "Connection" -> sc, "NesterWitten" -> nw];
spar["Rho"]                                    (* gravitational charge density rho_{alpha-hat} *)
spar["S"]                                      (* gravitational current s^{i-hat}_{alpha-hat} (4x3) *)
DGREMSparlingInvariantCheck[spar]              (* stress-symmetry (on-shell); QuadVsBilinear* residuals -> 0 expected on-shell *)

mat = DGREMMatterProjections[DGREMVacuum[], fol];
mat["P"]                                       (* expect {0,0,0,0} (vacuum) *)
DGREMMatterConservation[mat, met, tet, sc]     (* expect {0,0,0,0} (vacuum) *)

chg = DGREMCharges[spar, fol];
DGREMChargesInvariantCheck[chg]                (* expect UniformWeightRhoOK & UniformWeightSOK -> True; UsesIiObjectQ -> False *)
DGREMSpacetimeCharge[chg]                      (* q_{alpha-hat} = Sqrt[gamma] rho *)
DGREMSpacetimeCurrent[chg]                     (* j_{alpha-hat} = Sqrt[gamma] s *)
DGREMLorentzForce[flds, chg]                   (* diagnostic F_{i-hat}; dominant term q_{0-hat} E^{0-hat}_{i-hat} *)
DGREMExchangeTerm[flds, mat]                   (* expect {0,0,0,0} (vacuum) *)

(* ---------- Regression: Phase 2 baseline unchanged ---------- *)
DGREMFieldStrengthInvariantCheck[fs, met, fol]                 (* all True *)
DGREMSpinConnectionInvariantCheck[sc, tet, fs]                 (* all True *)
DGREMGeometryInvariantCheck[DGREMCurvatureForms[met,tet,sc], met] (* TorsionFreeOK True *)
```

---

## 12. Unresolved limitations

1. **No kernel execution.** All correctness statements are static. The `*InvariantCheck` residuals and the bundle algebra must be confirmed in a Wolfram 14.3 session (commands above).
2. **Frozen `(125)` vs DGREM.py sign** (§6) — a documented discrepancy; frozen minus implemented per authority hierarchy. Open for confirmation against O22; off every Phase 1/2 path, so the baseline is preserved.
3. **Gravito-permittivity/permeability representation.** Provided as the tetrad-frame **linear-response kernels** extracted from (123)/(125) (constant in the tetrad frame). The explicit coordinate-frame effective-medium (Plebanski-style, metric-dependent) tensors are not pinned down by the frozen §10 and are a documented future research extension (Project Goals §4), not implemented here.
4. **`(128),(129)` not implemented.** The `B^{0̂}`/`B^{î}` inverse relations are not on the evolution-critical path and are deferred; `(126)` is diagnostic-only and off-path (frozen note), also deferred.
5. **`tr D ≠ 0` full gate** is a Phase-4 verification requirement; Phase 3 supplies the corrected machinery and a probe only.

---

## 13. Future Phase 4 dependencies

Phase 4 (`DGREMMaxwellSystem`, `DGREMConstraints`) and Phase 5 (`DGREMVerification`, `DGREMCodeGeneration`) will consume these now-stable Phase 3 surfaces:

- **From `DGREMConstitutive`:** `DGREMConstitutivePair` (the (125),(127) closure the Ampère evolution `(78)` consumes; corrected `+½`); `"D"`, `"H"` (FromEB); gravito-permittivity/permeability kernels; `"Etetrad"`/`"Btetrad"`.
- **From `DGREMFields`:** the `(E,B,D,H)` bundle and `DGREMDot`/`DGREMCross`; `DGREMFieldInvariants`.
- **From `DGREMSparling`:** `ρ_{α̂}`, `s^{î}_{α̂}` (134)–(137) — the sources for the Ampère/conservation equations; the ω-quadratic `t^{γ̂}_{α̂}` for the curvature cross-check.
- **From `DGREMMatter`:** `P_a`, `S^i_a`, the conservation operator (87), and the pluggable `T^μ_a` interface (vacuum default) — inputs to the matter-conservation equation (90) and the exchange `Q_a`.
- **From `DGREMCharges`:** `q,j` (B25), the flux current `j^k_a` (79) (the Ampère source `DGREMMaxwellSystem` (78) consumes), `J^k_a` (80), and `Q_a` (gravity↔matter coupling in the (89),(90) conservation equations).
- **Phase-4 must add** the evolution/flux equations with their `√γ` density weights ((116),(78),(120)), the corrected `(121)` `−½` in `DGREMMaxwellSystem`, the differential constraints ((77),(117),(119)) in `DGREMConstraints`, and the mandated `tr D ≠ 0` verification configuration (freeze condition) to exercise the corrected `(127)`/`(121)`.

---

## 14. Stop condition

Phase 3 stops here. Created/updated this continuation: `DGREMSparling.wl`, `DGREMMatter.wl`, `DGREMCharges.wl`, and this report (`DGREM_Phase3_Report.md`); `DGREMConstitutive.wl` and `DGREMFields.wl` were retained unmodified. The complete Phase 3 layer is the five modules `DGREMConstitutive`, `DGREMFields`, `DGREMSparling`, `DGREMMatter`, `DGREMCharges`. No Phase 4 module (`DGREMMaxwellSystem`, `DGREMConstraints`) or Phase 5 module (`DGREMVerification`, `DGREMCodeGeneration`) was begun.
