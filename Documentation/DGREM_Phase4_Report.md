# DGREM Mathematica Symbolic Engine — Phase 4 Report (Evolution & Constraint Layer)

**Phase:** 4 — consolidated evolution system + constraint sector
**Target:** Wolfram Mathematica 14.3.
**Authority hierarchy:** (1) `DGREM_Mathematical_Definitions_v1.0.md`; (2) `DGREM_Resolution_Report.md`; (3) `DGREM_Architecture.md`; (4) Phase reports; (5) `DGREM.py`.
**Kernel status:** No Wolfram kernel. All assessments are **static**; runtime commands are provided, not executed.

> **Implementation philosophy (corrected).** Phase 4 is an **assembly/exposure** layer, exactly like Phases 2–3 consumed earlier layers. It does **not** rederive or reconstruct any lower-level quantity. Every term in every Phase-4 equation is traced (§2) to an existing, frozen Phase 1–3 object and consumed via that object's key. No `E/B/D/H`, Sparling, charge, constitutive, tetrad-projection, or **frame-conversion** quantity is recreated. No `toCoordUpper`/`toCoordLower` (or equivalent) helper is introduced.

> The thirteen Phase 1–3 modules are frozen and were read, not modified. Phase 4 adds exactly `DGREMMaxwellSystem.wl`, `DGREMConstraints.wl`, and this report. Phase 5 not begun.

---

## STEP 1 — Ownership audit (pre-implementation)

### 1.1 `DGREMMaxwellSystem` owns (arch §5.14) — assembly only

Equation **assembly**, state-vector **packaging**, flux **packaging**, source **packaging**, gauge **packaging**, evolution metadata. Equations: **(116), (120), (78), (89), (90), (121)**; fluxes **(79), (80)**; source-free total **(92)**; minimal evolved set §12.6.

**Not owned** (consumed from earlier phases): `E/B` (DGREMFieldStrength/DGREMFields), `D/H` + constitutive closure (DGREMConstitutive), Sparling `ρ,s` (DGREMSparling), charge/flux `j^k,q,j` (DGREMCharges), matter `P,S` (DGREMMatter), tetrad/`A^{î}_i` (DGREMTetrad), coords/`√(−g)` (DGREMMetric), Levi-Civita symbol (DGREMCore).

### 1.2 `DGREMConstraints` owns (arch §5.15) — assembly only

Constraint **assembly**, residual **packaging**, constraint **diagnostics**. Equations: **(77), (119), (117a–c), (83), (82)**.

**Not owned** (consumed): magnetic/electric/vector-potential construction, geometry — all from Phases 1–3.

### 1.3 `(117c)` symbol determination (required by the task)

`(117c)`: `√γ B^{âk} = ϵ^{ijk} ∂_i A^{â}_j`. **Traced to the frozen spec:** §5 ("Tetrad / frame field `A^{α̂}{}_μ`") states *"the spatial sub-block `A^{î}{}_i` (3×3) is the DGREM 'vector-potential three-field'"* and *"Spatial `A^{î}{}_i` = vector potential"*; §12 lists `A^{k̂}{}_i` as the evolved tetrad state variable. **Conclusion:** `A^{â}_j` in `(117c)` **is the tetrad spatial block** — `DGREMTetradObject["SpatialBlock"]` (indexed `[tetrad row â, coordinate col j]`) — **not** an independent vector-potential object. Phase 4 therefore **consumes** `tetrad["SpatialBlock"]`; it does not construct a vector potential. (Recorded per the task's "trace, do not assume" requirement.)

---

## STEP 2 — Variable provenance table (pre-implementation)

Every variable appearing in `(77),(78),(83),(89),(90),(116),(117),(119),(120),(121)`, traced to its owning module, object, key, frame, and density weight. Phase 4 **reads these keys**; it builds nothing in this table.

| Symbol | Owning module | Object (type) | Key | Frame / index | Density |
|---|---|---|---|---|---|
| `A^{î}_i` (vector potential / evolved tetrad) | DGREMTetrad | `DGREMTetradObject` | `"SpatialBlock"` | [tetrad row î, **coord** col i], 3×3 | 1 |
| `E^{α̂}_î` | DGREMFieldStrength → DGREMFields | `DGREMFieldsObject` | `"E"` | tetrad 4×3 | 1 |
| `B^{α̂}_î` | DGREMFieldStrength → DGREMFields | `DGREMFieldsObject` | `"B"` | tetrad 4×3 | 1 |
| `E^{α̂}_μ`, `B^{α̂}_μ` (coordinate, if needed) | DGREMFieldStrength | `DGREMFieldStrengthObject` | `"E"`, `"B"` | **coord** 4×4 | 1 |
| `D^{α̂}_î` | DGREMConstitutive → DGREMFields | `DGREMFieldsObject` / `DGREMConstitutiveObject` | `"D"` | tetrad 4×3 | 1 |
| `H^{α̂}_î` | DGREMConstitutive → DGREMFields | `DGREMFieldsObject` / `DGREMConstitutiveObject` | `"H"` | tetrad 4×3 | 1 |
| `D^{k̂}_{k̂}` (tr D, in (121)) | (trace of) DGREMFields | `DGREMFieldsObject` | `"D"` (diagonal) | tetrad | 1 |
| `ρ_{α̂}` | DGREMSparling → DGREMCharges | `DGREMChargeCurrentObject` | `"RhoO22"` | tetrad, len 4 | 1 (unweighted O22 core) |
| `s^{î}_{α̂}` | DGREMSparling → DGREMCharges | `DGREMChargeCurrentObject` | `"SO22"` | tetrad 4×3 | 1 |
| `j^k_{α̂}` (eq (79)) | DGREMCharges | `DGREMChargeCurrentObject` | `"FluxCurrent"` | 4×3, `= α s^k − β^k ρ` (built Phase 3) | 1 |
| `q_{α̂}, j_{α̂}` (B25 (25)–(28)) | DGREMCharges | `DGREMChargeCurrentObject` | `"QB25"`, `"JB25"` | `√γ`-weighted | √γ |
| `Q_{α̂}` (exchange (138)-(139)) | DGREMCharges | (function) `DGREMExchangeTerm[fields,matter]` | — | len 4; vacuum 0 | 1 |
| `P_{α̂}` | DGREMMatter | `DGREMMatterObject` | `"P"` (after `DGREMMatterProjections`) | len 4; vacuum 0 | 1 |
| `S^i_{α̂}` | DGREMMatter | `DGREMMatterObject` | `"S"` | 4×4 coord; vacuum 0 | 1 |
| `α` (lapse) | DGREMFoliation | `DGREMFoliationObject` | `"Lapse"` | scalar | — |
| `β^i` (shift) | DGREMFoliation | `DGREMFoliationObject` | `"Shift"` | coord, len 3 | — |
| `√γ` | DGREMFoliation | `DGREMFoliationObject` | `"SqrtGamma"` | scalar | density |
| `√(−g)` (in (83)) | DGREMMetric | `DGREMMetricObject` | `"SqrtDetG"` | scalar | density |
| `H^{0̂}_î` (rotation gauge) | DGREMNesterWitten | `DGREMNesterWittenObject` | `"H0Free"` | tetrad, len 3; gauge | 1 |
| `ϵ` (Levi-Civita **symbol**) | DGREMCore | (function) `DGREMLeviCivitaSymbol[3]` | — | numeric ±1,0 | — |
| `x^μ` (coords, for `∂_μ`) | DGREMMetric | `DGREMMetricObject` | `"Coords"` | symbols | — |
| `J^k_{α̂}` (eq (80), matter flux) | DGREMCharges (§5.12) | — | **not materialized** in Phase-3 object | — | — |

**Provenance notes.**
- `j^k` (79) is consumed from `"FluxCurrent"` — **not** recomputed. `Q_{α̂}` is consumed from the Phase-3 `DGREMExchangeTerm` function — **not** recomputed.
- `J^k` (80, matter flux) is owned by `DGREMCharges` (arch §5.12) but was **not materialized as a key** in the frozen Phase-3 `DGREMChargeCurrentObject` (which exposes only `"FluxCurrent"` = `j^k`). For the verified **vacuum** baseline `P=S=0 ⇒ J^k=0`; Phase 4 uses `0` and does **not** recreate the `α S^k − β^k P` flux. This Phase-3 gap is recorded in §Limitations as the only quantity not consumable from an existing key.
- `A^{î}_i` is the tetrad spatial block (§1.3), consumed from `"SpatialBlock"`.

---

## STEP 3 — Dependency / frame / density audits (pre-implementation)

### 3.1 Context dependencies (frozen graph §9.1, unchanged)

- `DGREMMaxwellSystem` ← `DGREMCore, DGREMFoliation, DGREMFields, DGREMConstitutive, DGREMCharges, DGREMMatter`.
- `DGREMConstraints` ← `DGREMCore, DGREMFoliation, DGREMFields, DGREMConstitutive, DGREMCharges`.
- Siblings (no mutual import). No Phase 5 import. The **tetrad** (`"SpatialBlock"`) and **metric** (`"Coords"`, `"SqrtDetG"`) are foundational Phase-1 objects **consumed as data** (read keys) — exactly as `DGREMFieldStrength` consumed the metric and `DGREMMatterConservation` consumed metric+tetrad; no `DGREMMetric`/`DGREMTetrad` context is imported, so the frozen context-dependency graph is preserved.

### 3.2 Frame audit (no new conversion utilities)

- The four fields are consumed from the **tetrad-frame** `DGREMFieldsObject` (`E,B,D,H`, 4×3) — the single "all four fields" object. `A^{î}_i` is consumed from `tetrad["SpatialBlock"]` ([tetrad row, **coord** col]). `β^{î} = A^{î}_i β^i` is the **contraction** `SpatialBlock . Shift` (a use of existing objects + a dot product, **not** a frame-conversion helper).
- **No `toCoordUpper`/`toCoordLower` (or equivalent) is defined.** Where index work is unavoidable it uses the existing `DGREMCore` machinery (`DGREMLeviCivitaSymbol`). The equations are assembled in the field bundle's (tetrad spatial) frame, documented per-term in §2; the coordinate-frame numerical realization (the diagonal-tetrad relationship `A^{î}_i`) is a Phase-5 code-generation concern, not a Phase-4 reconstruction.
- The frozen "evolved/flux variables carry coordinate spatial slots" note (§12) describes the **numerical-export** representation; the symbolic assembly consumes the objects in their native frame (the architecture's "consume existing objects" principle). The `(117c)` curl and the constraint divergences use the coordinate `∂_i` (coords from the metric object, data) acting on the consumed quantities.

### 3.3 Density-weight audit

`√γ` (from `"SqrtGamma"`) appears explicitly on: (116) magnetic term, (120), (78), (89), (90), (121), (77), (119), (117b), (117c); `√(−g)` (from `"SqrtDetG"`) on (83). The Levi-Civita **symbol** (INV-2) carries these weights explicitly; the volume tensor is not used. `(121)` uses the **corrected −½**; the consumed `(127)` closure uses `+½`. `q,j` (B25) are already `√γ`-weighted in `"QB25"/"JB25"` and are not re-weighted.

---

## STEP 4 — Implementation (filled after the audit)

### 4.1 Generated files

| Order | File | Status |
|---|---|---|
| 1 | `Mathematica/DGREMMaxwellSystem.wl` | ✅ written + statically audited |
| 2 | `Mathematica/DGREMConstraints.wl` | ✅ written + statically audited |
| — | `Documentation/DGREM_Phase4_Report.md` | ✅ |

### 4.2 Exported APIs

**`DGREMMaxwellSystem`:** `DGREMEvolutionSystem[fields, constitutive, charges, foliation, matter, opts]` (option `"Tetrad"` required for `A^{î}_i`; `"GaugeH0"`); `DGREMStateVector`, `DGREMFluxes`, `DGREMGaugeInputs`, `DGREMMinimalEvolvedSet`; `DGREMEvolutionInvariantCheck[system, metric]`; type `DGREMEvolutionSystemObject`.

**`DGREMConstraints`:** `DGREMConstraints[fields, constitutive, foliation, charges, opts]` (options `"Metric"`, `"Tetrad"` required; `"MatterP"`); `DGREMGaussElectric`, `DGREMGaussMagnetic`, `DGREMCartanConstraints`; `DGREMConstraintPropagation[constraints, system, metric]`; `DGREMConstraintsInvariantCheck`; type `DGREMConstraintObject`.

All 14 Phase-4 symbols are unique and disjoint from the 13 frozen modules. Helpers are `` `Private` ``.

### 4.3 Association schemas

| Object | Type | Payload |
|---|---|---|
| Evolution system | `DGREMEvolutionSystemObject` | `"StateVector"` (`A,D,Rho,P`), `"Auxiliary"` (`SqrtGamma,E,B,H,s,S,Q,trD`), `"Gauge"` (`Lapse,Shift,H0`), `"Fluxes"` (`Faraday(120),Ampere(78),j(79),J(80)`), `"Sources"` (`j,J,Q`), `"Equations"` (per-eq `Flux`/`Source`/`DensityVar`/`Form`) |
| Constraint set | `DGREMConstraintObject` | `"GaussElectric"` (77), `"GaussMagnetic"` (119), `"Cartan"` (`117a,117b,117c`), `"PropagationNote"`, `"EinsteinMapNote"` |

### 4.4 Equation → object mapping (assembly trace)

Every term consumed from an existing key (no reconstruction):

- **(116)** `∂_t A^{î}_i − ∂_i β^{î} = −α E^{î}_i − √γ ϵ_{ilk}β^l B^{îk}` — `A`←`tetrad["SpatialBlock"]`, `β^{î}=SpatialBlock·Shift`, `E,B`←`fields["E"],["B"]`, `α,β,√γ`←foliation, `ϵ`←Core.
- **(120)** flux `√γ(α ϵ^{ijk}E^{α̂}_j − β^iB^{α̂k}+β^kB^{α̂i})` — `E,B`←`fields`, weights←foliation, `ϵ`←Core.
- **(78)** flux `√γ(α ϵ^{kij}H^{α̂}_j + β^iD^{α̂k}−β^kD^{α̂i})`, source `−√γ(j^k+κJ^k)` — `H,D`←`fields`, **`j^k`←`charges["FluxCurrent"]` (consumed)**, `J^k`=0 (vacuum), `κ=8π`.
- **(89)** `∂_t(√γρ)+∂_i(√γ j^i)=−κ√γ Q` — `ρ`←`charges["RhoO22"]`, **`j^i`←`charges["FluxCurrent"]`**, **`Q`←`DGREMExchangeTerm`**.
- **(90)** `∂_t(√γP)+∂_i(√γJ^i)=√γ Q` — `P`←`matter["P"]`, `J`=0 (vacuum), `Q`←`DGREMExchangeTerm`.
- **(121)** `∂_t√γ−∂_i(√γβ^i)=−½α√γ D^{k̂}_{k̂}` — `√γ,β,α`←foliation, `tr D` = trace of `fields["D"]`. **Corrected −½.**
- **(77)** `∂_i(√γ D^{α̂i})−√γ(ρ+κP)` — `D`←`fields["D"]`, `ρ`←`charges["RhoO22"]`, `P`←option.
- **(119)** `∂_i(√γ B^{α̂i})` — `B`←`fields["B"]`.
- **(117a)** `E^{0̂}_i−∂_i ln α` — `E^{0̂}`←`fields["E"][[1]]`, `α`←foliation.
- **(117b)** `√γ B^{0̂i}` — `B`←`fields["B"][[1]]`.
- **(117c)** `√γ B^{âk}−ϵ^{ijk}∂_i A^{â}_j` — `B`←`fields["B"]`, **`A^{â}_j`←`tetrad["SpatialBlock"]` (the vector potential, §1.3)**, `ϵ`←Core.
- **(83)** `∂_t(√(−g)C_a)+∂_i(√(−g)F^i_a)` — `C_a`←constraints `"GaussElectric"`, `F^i_a` reconstructed from the system's stored (78) `DensityVar/Flux/Source`, `√(−g)`←`metric["SqrtDetG"]`.

### 4.5 Architecture-compliance audit

- **Assembly-only:** no `E/B/D/H`, Sparling, charge, constitutive, matter, tetrad-projection, or frame-conversion quantity is reconstructed; every term is read from an existing key (§2). `j^k` and `Q` are **consumed** (`FluxCurrent`, `DGREMExchangeTerm`), not recomputed — the specific defect of the prior build, now removed.
- **No new conversion utilities:** `toCoordUpper`/`toCoordLower` are **absent** (verified by source search). `β^{î}=SpatialBlock·Shift` is a contraction of existing objects; index work uses `DGREMCore` only.
- **Ownership/dependencies:** match arch §5.14/§5.15 and the frozen graph; siblings (no mutual import); `(83)` couples them via the system **as data**; metric/tetrad consumed as data; no Phase 5 import; no cycles; no duplicate exports.
- **Conventions:** Levi-Civita **symbol** only (INV-2), `√γ` weights explicit; field label = non-tensorial CollectionLabel (INV-3), only coordinate `∂_μ` acts; GEM never enters the state vector (INV-5); `(121)` corrected `−½`; `(117c)` `A^{â}_j` correctly the tetrad spatial block (§1.3).
- **Frame:** fields consumed in their native tetrad-bundle frame; documented per-term (§2, §3.2); the coordinate-frame numerical realization is a Phase-5 concern.

### 4.6 Runtime verification commands (unexecuted; no kernel)

```mathematica
SetDirectory["/Users/adarshmac/Projects/DGREM/Mathematica"];
Get /@ {"DGREMCore.wl","DGREMMetric.wl","DGREMFoliation.wl","DGREMTetrad.wl",
        "DGREMFieldStrength.wl","DGREMSpinConnection.wl","DGREMGeometry.wl","DGREMNesterWitten.wl",
        "DGREMConstitutive.wl","DGREMFields.wl","DGREMSparling.wl","DGREMMatter.wl","DGREMCharges.wl",
        "DGREMMaxwellSystem.wl","DGREMConstraints.wl"};

met = DGREMMetric["Schwarzschild","Spherical"]; fol = DGREMFoliation[met];
tet = DGREMTetrad[met, fol, "Natural"]; fs = DGREMFieldStrength[met, fol, tet];
con = DGREMConstitutiveFields[fs, tet]; sc = DGREMSpinConnection[tet, fs];
nw  = DGREMNesterWitten[sc, fol]; flds = DGREMFields[fs, con];
spar = DGREMSparling[flds,"Connection"->sc,"NesterWitten"->nw];
chg  = DGREMCharges[spar, fol]; mat = DGREMMatterProjections[DGREMVacuum[], fol];

(* ----- Evolution system (assembly) ----- *)
sys = DGREMEvolutionSystem[flds, con, chg, fol, mat, "Tetrad"->tet];
DGREMStateVector[sys]                          (* A (=tet SpatialBlock), D, Rho, P *)
DGREMFluxes[sys]                                (* Faraday(120), Ampere(78), j(79)=charges FluxCurrent, J(80)=0 *)
DGREMGaugeInputs[sys]; DGREMMinimalEvolvedSet[sys]
DGREMEvolutionInvariantCheck[sys, met]
(* expect (116)OK,(121)OK,(90)OK -> True identically; (120)OK,(78)OK,(89)OK -> True on-shell *)

(* ----- Constraints (assembly) ----- *)
cons = DGREMConstraints[flds, con, fol, chg, "Metric"->met, "Tetrad"->tet];
DGREMConstraintsInvariantCheck[cons]
(* expect Cartan117aOK, Cartan117bOK -> True; GaussElectricOK, GaussMagneticOK, Cartan117cOK -> True on-shell *)

(* ----- Constraint propagation (83) identity ----- *)
FullSimplify[DGREMConstraintPropagation[cons, sys, met],
  Assumptions -> (Global`M>0 && Global`r>2 Global`M && 0<Global`theta<Pi)]   (* expect {0,0,0,0} *)

(* ----- tr D != 0 freeze condition (FLRW) ----- *)
metC=DGREMMetric["FLRW","Cartesian"]; folC=DGREMFoliation[metC]; tetC=DGREMTetrad[metC,folC,"Natural"];
fsC=DGREMFieldStrength[metC,folC,tetC]; conC=DGREMConstitutiveFields[fsC,tetC];
scC=DGREMSpinConnection[tetC,fsC]; nwC=DGREMNesterWitten[scC,folC]; fldsC=DGREMFields[fsC,conC];
sparC=DGREMSparling[fldsC,"Connection"->scC,"NesterWitten"->nwC]; chgC=DGREMCharges[sparC,folC];
matC=DGREMMatterProjections[DGREMVacuum[],folC];
sysC=DGREMEvolutionSystem[fldsC,conC,chgC,folC,matC,"Tetrad"->tetC];
sysC["Equations"]["(121)"]["Source"]            (* -1/2 alpha sqrt(gamma) tr D, exercised with tr D != 0 *)

(* ----- Regression: nothing frozen changed ----- *)
DGREMFieldStrengthInvariantCheck[fs, met, fol]
DGREMConstitutiveInvariantCheck[con]
```

### 4.7 Unresolved limitations

1. **No kernel execution.** Static only. On-shell vanishing of `(120),(78),(89),(77),(119),(117c)` and the `(83)` identity require kernel confirmation (§4.6). The assembly/packaging (state vector, fluxes, sources, equation templates, constraint residuals) is robust regardless.
2. **`J^k` (eq (80))** is the one quantity with no existing key in the frozen Phase-3 `DGREMChargeCurrentObject` (which exposes only `j^k`=`"FluxCurrent"`). Owned by `DGREMCharges` (§5.12) but unmaterialized. Phase 4 uses the **vacuum value 0** (correct for the baseline) and does **not** recreate the `αS^k−β^kP` flux. A future Phase-3 compatibility fix (adding `J^k` to `DGREMChargeCurrentObject`) would let Phase 4 consume it; recorded, not patched (frozen modules untouched).
3. **Frame:** the field bundle is consumed in its tetrad frame; the coordinate `∂_i` acts on those components. For the diagonal natural tetrads of the test spacetimes this is consistent; a non-diagonal tetrad's coordinate-frame realization is a Phase-5 code-generation concern (no conversion utility is introduced in Phase 4 by directive).
4. **Metric/tetrad as data inputs** (coords, `√(−g)`, `A^{î}_i`) — consumed via keys/options, not context imports; frozen graph preserved.
5. **`(82)`** recorded as a documented diagnostic (interpretive map), not a computed residual.

### 4.8 Phase 5 prerequisites

- **`DGREMVerification`** consumes `DGREMEvolutionInvariantCheck`, `DGREMConstraintsInvariantCheck`, `DGREMConstraintPropagation`, and the object residuals to run the Tier-2/Tier-3 suite (five spacetimes; `tr D ≠ 0` gate; source-free total `(92)`).
- **`DGREMCodeGeneration`** consumes the `DGREMEvolutionSystemObject` flux-balance form (`Fluxes`, `Sources`, `StateVector`, `CodeGenMeta` roles/weights) and `DGREMMinimalEvolvedSet`; refuses GEM `DoNotEvolve` objects (INV-5). It is also where the coordinate-frame numerical realization (the tetrad `A^{î}_i` relationship) is applied for export.

## STEP 5 — Stop condition

Phase 4 stops here. Created: `DGREMMaxwellSystem.wl`, `DGREMConstraints.wl`, `DGREM_Phase4_Report.md`. No Phase 5 module (`DGREMVerification`, `DGREMCodeGeneration`, `DGREMVisualization`, `DGREMNumerics`) was created.
