# DGREM Phase 4 — Remediation Design Review

**Type:** Remediation **design review** only. No code, no patches, no pseudocode, no file modification, no Phase 5.
**Accepted prior findings (not re-audited):** `DGREM_Phase4_Forensic_Audit.md` and `DGREM_Phase4_Frame_Proof.md`. Verdict carried in: the confirmed root cause is a **frame mismatch** — Phase 4 consumes tetrad-frame `E,B,D,H,s,j` and feeds them into equations O22 writes with coordinate spatial slots, with no `A^{î}{}_μ` conversion.
**Change envelope:** only `DGREMMaxwellSystem.wl` and `DGREMConstraints.wl` may be considered for modification. Phases 1–3 (13 modules) are frozen.
**Authority order:** Definitions v1.0 → Resolution Report → O22/B25 → Architecture → implementation.

---

## 1. Executive Summary

The confirmed failures of (77),(78),(83),(89),(117a),(117c),(119),(120) (and the trivially-passing (116) for the general non-static case) all reduce to one missing operation: the **tetrad→coordinate conversion of the field/current spatial slot**, which the frozen specification (§10/§12 frame notes), the Resolution Report (§12 row), and O22 (state vector + "laboratory frame → tetrad frame" passage) all require, and which DGREM.py performs.

The mathematically required remediation is unambiguous and small: **before assembling the flux/source/constraint expressions, convert the consumed tetrad-frame fields `E,B,D,H` and currents `s,j` to the coordinate spatial frame using the tetrad legs `A^{î}{}_i` / `A^i{}_{î}` that the tetrad object already exposes as data** (`"SpatialBlock"`, `"AUp"`). This is the same data-consumption category as the existing, accepted `β^{î} = A^{î}{}_i β^i` contraction in (116), and the exact inverse of the forward conversion `E^{α̂}{}_{î} = E^{α̂}{}_μ A^μ{}_{î}` already performed (and accepted) inside the frozen `DGREMConstitutive`. **No field is reconstructed; only an index slot is transformed through the sanctioned tetrad mechanism (INV-1).**

The remediation is confined to the two permitted files; **no Phase 1–3 change, no ownership migration, and no new module is required** (§ Minimality). After remediation, all twelve equations are predicted to satisfy their on-shell/identity baselines on Schwarzschild (§ Runtime Expectations).

**One architectural decision must be surfaced** (§4): the architecture designates the constitutive boundary (frozen) as the *single* conversion locus and names "mixing/converting slots away from the constitutive boundary" as a Phase-4 failure mode. Because the frozen boundary implemented only the forward leg and the freeze forbids extending it, the mandated return conversion can — within the change envelope — only be placed at Phase 4's consumption point. This is a boundary-attribution choice for the freeze owner, not a mathematical uncertainty.

**Final recommendation: IMPLEMENT REMEDIATION** (Strategy 1, §4), with the boundary-attribution documented and a kernel re-run as the acceptance gate.

---

## 2. Confirmed Root Cause (carried, not re-derived)

Per the accepted audit and frame proof:

- The frozen pipeline ends in the **tetrad** frame. `DGREMConstitutive` performs the **only** conversion — forward, coordinate→tetrad: `E^{α̂}{}_{î} = E^{α̂}{}_μ · A^μ{}_{î}` (Phase 3 Report §7; source line 82 `toTetradFrame[x,aUp]:=x.aUp`). `DGREMFields` stores `E,B,D,H` with frame tag `"Spatial" -> "Tetrad"`; `DGREMCharges` stores `s` (`SO22`) and `j` (`FluxCurrent`) likewise tetrad-frame. The **return leg** (tetrad→coordinate) needed by the §12 evolved/flux variables was never materialized in any module.
- O22 writes (77),(78),(83),(89),(90),(116),(117),(119),(120) with **unhatted (coordinate)** spatial slots; the constitutive relations (122)–(127) with **hatted (tetrad)** slots. Phase 4 placed tetrad-frame fields into the coordinate-slot equations and contracted them against coordinate `β^i`, `∂_i`, `√γ` with no conversion (`tet["AUp"]`/`tet["ADown"]` referenced nowhere in the two Phase-4 files).
- Kernel evidence: failures occur exactly on equations carrying a field spatial slot with a non-identity tetrad (Schwarzschild); passes occur exactly where the relevant field vanishes or is a frame-invariant scalar.

---

## 3. Mathematical Remediation

### 3.1 The conversion operators (already available as data)

The tetrad object (`DGREMTetradObject`, frozen, already a required input to both Phase-4 constructors) exposes:

- `A^{î}{}_i` = `tet["SpatialBlock"]` (= `ADown[[2;;4,2;;4]]`), indexed `[tetrad row î, coordinate col i]` — the leg that maps a **lower** tetrad spatial slot to a **lower coordinate** slot.
- `A^i{}_{î}` = spatial block of `tet["AUp"]` (= `Inverse[ADown]`) — the leg that maps an **upper** tetrad spatial slot to an **upper coordinate** slot.

In the orthonormal frame, raising/lowering hatted spatial indices with `δ` is numerically vacuous (Definitions §1.1); the only non-trivial transformation between hatted and unhatted spatial slots is precisely this tetrad-leg contraction.

### 3.2 Per-equation remediation (Design Tasks 1–5)

For each confirmed failure: (1) quantities involved; (2) Phase 1–3 origin; (3) stored frame; (4) frame the equation requires; (5) remediation. "Convert lower" = contract the tetrad lower slot with `A^{î}{}_i`; "convert upper" = contract the tetrad upper slot with `A^i{}_{î}`.

| Eq | (1) Quantities | (2) Origin (Phase 1–3) | (3) Stored frame | (4) Required frame | (5) Remediation |
|---|---|---|---|---|---|
| **(77)** Gauss-electric | `D^{α̂i}`, `ρ_{α̂}`, `√γ`, `P` | `Fields["D"]`, `Charges["RhoO22"]`, `Foliation["SqrtGamma"]` | `D` tetrad; `ρ` scalar; `√γ` scalar | `D` coordinate (upper) | convert `D` upper slot via `A^i{}_{î}` before `∂_i(√γ D^{α̂i})`; `ρ,√γ,P` unchanged |
| **(78)** Ampère | `D^{α̂k}`, `H^{α̂}{}_j`, `j^k_{α̂}`, `J^k`, `α,β^i,√γ`, `ϵ` | `Fields["D"],["H"]`, `Charges["FluxCurrent"]`, `Foliation`, `Core` | `D,H,j` tetrad; rest scalar/coordinate | `D,H,j` coordinate | convert `D,j` upper, `H` lower; assemble `flux78`/`src78` from converted quantities; `J=0` (vacuum) |
| **(83)** propagation | `C_a` (=(77)), `F^i_a` (=(78)), `√(−g)` | `Constraints["GaussElectric"]`, system (78) data, `Metric["SqrtDetG"]` | inherits (77),(78) | inherits coordinate | none new: closes automatically once (77),(78) are converted (consumes corrected data) |
| **(89)** grav. conservation | `ρ_{α̂}`, `j^i_{α̂}`, `Q`, `√γ` | `Charges["RhoO22"],["FluxCurrent"]`, `ExchangeTerm`, `Foliation` | `j` tetrad; `ρ,Q` scalar | `j` coordinate (upper) | convert `j` upper slot; `ρ,Q,√γ` unchanged |
| **(90)** matter conservation | `P`, `J^i`, `Q`, `√γ` | `Matter["P"]`, vacuum `J=0`, `ExchangeTerm` | vacuum 0 | n/a (vacuum) | none (vacuum-trivial; non-vacuum would convert `J` upper — out of scope) |
| **(116)** first Cartan | `A^{î}{}_i`, `β^{î}`, `E^{î}{}_i`, `B^{îk}`, `α,β^l,√γ`, `ϵ` | `Tetrad["SpatialBlock"]`, `Fields["E"],["B"]`, `Foliation`, `Core` | `A` coord-col (OK); `β^{î}` OK; `E,B` tetrad | `E,B` coordinate | convert `E` lower, `B` upper in the RHS source; LHS (`∂_t A`, `∂_i β^{î}`) unchanged |
| **(117a)** scalar potential | `E^{0̂}{}_i`, `α` | `Fields["E"][[1]]`, `Foliation["Lapse"]` | `E` tetrad | `E` coordinate (lower) | convert `E^{0̂}` lower slot via `A^{î}{}_i` before comparing to `∂_i ln α` |
| **(117b)** | `B^{0̂i}`, `√γ` | `Fields["B"][[1]]`, `Foliation` | `B` tetrad | `B` coordinate (upper) | convert `B^{0̂}` upper slot (residual stays 0 since `B^{0̂}=0`; conversion makes it frame-correct in general) |
| **(117c)** curl | `B^{âk}`, `A^{â}{}_j`, `ϵ`, `√γ` | `Fields["B"]`, `Tetrad["SpatialBlock"]`, `Core` | `B` tetrad (slot k); `A` coord-col (OK) | LHS `B` coordinate (upper) | convert LHS `B^{âk}` upper slot via `A^k{}_{k̂}`; RHS curl already coordinate (A's column is coordinate) |
| **(119)** Gauss-magnetism | `B^{α̂i}`, `√γ` | `Fields["B"]`, `Foliation` | `B` tetrad | `B` coordinate (upper) | convert `B` upper slot before `∂_i(√γ B^{α̂i})` |
| **(120)** Faraday | `B^{α̂k}`, `E^{α̂}{}_j`, `α,β^i,β^k,√γ`, `ϵ` | `Fields["B"],["E"]`, `Foliation`, `Core` | `E,B` tetrad | `E,B` coordinate | convert `E` lower, `B` upper; assemble `flux120` from converted quantities |
| **(121)** √γ evolution | `√γ`, `β^i`, `α`, `tr D = D^{k̂}{}_{k̂}` | `Foliation`, trace of `Fields["D"]` | `√γ,β,α` scalar/coord; `tr D` tetrad **trace (scalar)** | scalar | **none** — `tr D` is a doubly-hatted trace (frame-invariant scalar); `−½` coefficient already correct |

**Note on the field label `α̂`/`î`:** the field label is a non-tensorial `CollectionLabel` (Definitions §8.4), not a spatial slot; it is carried unchanged in both frames. **Only the spatial slot is converted.**

### 3.3 Exact conceptual fix

Insert, at the point where each Phase-4 module consumes the tetrad-frame fields/currents, a slot-frame transformation that contracts the consumed tetrad spatial index with the appropriate tetrad leg (`A^{î}{}_i` for lower slots, `A^i{}_{î}` for upper slots) taken from the tetrad object already supplied as data. All subsequent flux/source/constraint assembly — which already uses coordinate `∂_i`, `β^i`, `√γ`, `ϵ` — then operates on a frame-consistent (all-coordinate) set of quantities. Scalars (`α,√γ,√(−g),ρ_{α̂},tr D`) and the already-coordinate quantities (`β^i`, the lower index of `A^{î}{}_i`) are untouched.

---

## 4. Architecture Remediation

### 4.1 The boundary-attribution question (the one real architectural decision)

- **Architecture §5.10** assigns "the single coordinate↔tetrad slot converter (frozen §12 frame note)" to `DGREMConstitutive`, and states conversion "happens **only** at this boundary."
- **Architecture §5.14** names, as a Phase-4 (`DGREMMaxwellSystem`) failure mode: "mixing coordinate/tetrad spatial slots **away from the constitutive boundary**."
- **INV-1** states the *mechanism*: "Coordinate↔tetrad conversion happens **only** through the tetrad `A^{α̂}{}_μ`/inverse `A^μ{}_{α̂}`."

The forward leg was implemented at the frozen boundary; the **return** leg (mandated by §12 for the evolved/flux variables) was never implemented anywhere. Two remediation strategies follow:

**Strategy 1 — Phase-4-local return conversion (within the freeze; RECOMMENDED).**
Perform the tetrad→coordinate return conversion inside `DGREMMaxwellSystem`/`DGREMConstraints`, consuming the tetrad legs as data. This respects INV-1's *mechanism* (conversion goes through the tetrad `A^{î}{}_μ`) and the freeze (no Phase 1–3 edit). It does **not** "mix" slots — it *removes* the mixing by making every term coordinate-frame before assembly. Its only tension with the architecture is *locus*: the conversion occurs at Phase 4's consumption point rather than at the constitutive boundary, because the frozen boundary cannot be extended. This is resolved by **documenting Phase 4's consumption boundary as the return-conversion locus** (the architecture's "single boundary" rule is preserved in spirit — one forward locus in Constitutive, one return locus in Phase 4, both via the tetrad legs).

**Strategy 2 — extend the constitutive boundary (architecturally pure; PRECLUDED).**
Materialize the return conversion (and expose coordinate-frame evolved/flux variables) at `DGREMConstitutive`/`DGREMFields`. This is the architecturally cleanest placement but **requires modifying frozen modules** — outside the change envelope. Recorded as the alternative the freeze owner would choose only with a freeze waiver.

### 4.2 Ownership-preserving strategy (Strategy 1)

- **No reconstruction.** The fix transforms an index slot of an already-consumed object; it does not recompute `E,B,D,H,ρ,s,j,Q,A,ω,F,u`. This is identical in kind to the existing accepted `β^{î}=A^{î}{}_i·β^i` contraction and to Constitutive's own `E·A^μ{}_{î}`.
- **Sanctioned mechanism.** Conversion goes through the tetrad `A^{î}{}_μ`/`A^μ{}_{î}` (INV-1), consumed as data from the tetrad object that is already a required option (`"Tetrad"->tet`).
- **No ownership migration.** Equation ownership is unchanged: `DGREMMaxwellSystem` still owns (116),(120),(78),(89),(90),(121); `DGREMConstraints` still owns (77),(119),(117a–c),(83),(82). The tetrad legs remain owned by `DGREMTetrad` (Phase 1) and are merely read.

### 4.3 Data-flow after remediation

Frozen Phase 1–3 objects (unchanged) → Phase 4 consumes `Fields["E","B","D","H"]`, `Charges["FluxCurrent","SO22"]`, `Foliation["Lapse","Shift","SqrtGamma"]`, `Tetrad["SpatialBlock","AUp"]`, `Metric["Coords","SqrtDetG"]`, `Core` `ϵ` → **Phase 4 converts the tetrad spatial slots of `E,B,D,H,s,j` to coordinate via the tetrad legs** → flux/source/constraint assembly (coordinate `∂_i`, `β^i`, `√γ`) → `DGREMEvolutionSystemObject` / `DGREMConstraintObject` → invariant checks pass. The frozen objects' contents and APIs are read-only throughout.

### 4.4 Frame-flow after remediation

`E,B,D,H` enter Phase 4 in the **tetrad** frame (correct, per the frozen constitutive boundary) → converted **once** to the **coordinate** frame at Phase 4's consumption boundary via `A^{î}{}_i`/`A^i{}_{î}` → all equation terms (fields, `β^i`, `∂_i`, `√γ`) are now in the **coordinate** frame → equations are frame-consistent. Scalars (`α,√γ,√(−g),ρ,tr D`) and the field label (`CollectionLabel`) are frame-invariant and pass through unchanged.

---

## 5. File Impact Analysis

### 5.1 `DGREMMaxwellSystem.wl`

- **Modification required:** **YES.**
- **Why:** it assembles (116),(120),(78),(89) using tetrad-frame `E,B,D,H,j` without the mandated tetrad→coordinate conversion.
- **Sections affected:** the field-consumption block (the lines binding `eF,bF,dF,hF,jCur` from the consumed objects) and the flux/source assembly (`flux120`, `flux78`, `src116`, `src78`). The verification helper `DGREMEvolutionInvariantCheck` needs no structural change — it already applies coordinate `∂_i` and will report success once the assembled quantities are coordinate-frame.
- **Equations affected:** (116) [RHS source], (120), (78), (89). **Not** (121) (frame-invariant trace) or (90) (vacuum).
- **Quantities affected:** `E, B, D, H, j` (and `s` via `j`). Untouched: `A^{î}{}_i` (LHS, coord-col already), `β^{î}`, `β^i`, `α`, `√γ`, `tr D`, `ρ`, `ϵ`, `Q`, `P`.

### 5.2 `DGREMConstraints.wl`

- **Modification required:** **YES.**
- **Why:** it assembles (77),(119),(117a),(117c) using tetrad-frame `D,B,E` without conversion; (83) inherits (77)/(78).
- **Sections affected:** the field-consumption block (`dF,bF,eF`) and the constraint builders `gaussE` (77), `gaussM` (119), `c117a` (117a), `c117c` (117c). `DGREMConstraintPropagation` (83) needs no structural change — it consumes the (now-corrected) (77)/(78) data. `c117b` (117b) is `B^{0̂}=0` and passes regardless; converting it keeps it frame-correct for the general case.
- **Equations affected:** (77), (119), (117a), (117c), (83 inherited). **Not** (117b) materially.
- **Quantities affected:** `D, B, E`. Untouched: `A^{â}{}_j` (coord-col already), `ρ`, `α`, `√γ`, `√(−g)`, `ϵ`, `P`.

### 5.3 Any other file?

- **No module** outside these two requires modification (proof in §7).
- **Documentation only:** `DGREM_Phase4_Report.md` §3.2 / Limitation #3 (the false "diagonal tetrads are consistent" claim) should be corrected to reflect the conversion, and the boundary-attribution (§4.1) recorded. These are report edits, not module changes, and are outside the executable change set.

---

## 6. Equation Impact Analysis (consolidated)

| Eq | Quantities needing conversion | Origin object/key | Stored → required frame | Remediation location |
|---|---|---|---|---|
| (77) | `D^{α̂i}` | `Fields["D"]` | tetrad → coordinate (upper) | DGREMConstraints `gaussE` |
| (78) | `D^{α̂k}`,`H^{α̂}{}_j`,`j^k` | `Fields["D"],["H"]`,`Charges["FluxCurrent"]` | tetrad → coordinate (D,j upper; H lower) | DGREMMaxwellSystem `flux78`/`src78` |
| (83) | (none new) | via (77),(78) | inherits | closes automatically |
| (89) | `j^i` | `Charges["FluxCurrent"]` | tetrad → coordinate (upper) | DGREMMaxwellSystem (89) flux |
| (90) | (none; vacuum) | `Matter["P"]`,`J=0` | n/a | none |
| (116) | `E^{î}{}_i`,`B^{îk}` | `Fields["E"],["B"]` | tetrad → coordinate (E lower; B upper) | DGREMMaxwellSystem `src116` |
| (117a) | `E^{0̂}{}_i` | `Fields["E"][[1]]` | tetrad → coordinate (lower) | DGREMConstraints `c117a` |
| (117b) | `B^{0̂i}` (=0) | `Fields["B"][[1]]` | tetrad → coordinate (upper) | DGREMConstraints `c117b` (cosmetic; stays 0) |
| (117c) | `B^{âk}` (LHS) | `Fields["B"]` | tetrad → coordinate (upper) | DGREMConstraints `c117c` |
| (119) | `B^{α̂i}` | `Fields["B"]` | tetrad → coordinate (upper) | DGREMConstraints `gaussM` |
| (120) | `E^{α̂}{}_j`,`B^{α̂k}` | `Fields["E"],["B"]` | tetrad → coordinate (E lower; B upper) | DGREMMaxwellSystem `flux120` |
| (121) | (none) | trace of `Fields["D"]` | scalar | none |

---

## 7. Minimality Analysis

**No Phase 1 change required.** The conversion legs `A^{î}{}_i` (`SpatialBlock`) and `A^i{}_{î}` (`AUp` spatial block) already exist on `DGREMTetradObject` and are already passed into both Phase-4 constructors as the `"Tetrad"` option. `DGREMMetric` already exposes `"Coords"`/`"SqrtDetG"`. Nothing is missing from Phase 1.

**No Phase 2 change required.** `DGREMSpinConnection`, `DGREMGeometry`, `DGREMNesterWitten` play no role in the spatial-slot frame conversion; they are not in any affected data-flow path.

**No Phase 3 change required.** `DGREMFieldStrength`, `DGREMConstitutive`, `DGREMFields`, `DGREMSparling`, `DGREMMatter`, `DGREMCharges` correctly produce **tetrad-frame** fields and currents and **tag** them `"Spatial" -> "Tetrad"` (Phase 3 Report §7). Their tetrad-frame output is the correct input to the conversion; the conversion legs come from Phase 1 (tetrad), not Phase 3. The frozen forward conversion (`E·AUp`) is untouched and still correct.

**No ownership migration required.** Equation ownership (§4.2) is unchanged; the tetrad legs remain owned by `DGREMTetrad` and are read as data — exactly as the existing `β^{î}=A·β` already reads them.

**No new module required.** The conversion is a contraction internal to the two Phase-4 modules, of the same category as operations they already perform; it introduces no new owned object, no new exported symbol class, and no cycle.

**If additional files must change — proof of necessity.** The *only* way to avoid touching Phase 4 at all would be to expose coordinate-frame evolved/flux variables upstream — i.e. modify the frozen `DGREMConstitutive`/`DGREMFields` (Strategy 2). That is precluded by the freeze. Conversely, no file *other than* the two Phase-4 modules needs to change under Strategy 1, because every input required (tetrad legs, coordinates, tetrad-frame fields, foliation, charges) is already produced by the frozen layer and already reaches Phase 4. Therefore the change set `{DGREMMaxwellSystem.wl, DGREMConstraints.wl}` is both **sufficient** and **minimal**.

---

## 8. Runtime Expectations

Prediction basis: the frame proof established that each failing residual is a pure tetrad-leg artifact (factors `√(1−2M/r) ↔ √(r/(r−2M)) = A^{r̂}{}_r ↔ A^r{}_{r̂}`, and `r`, `r sinθ`). Supplying the omitted legs via the conversion cancels exactly these factors. Predictions are symbolic; **a kernel re-run is the acceptance gate** (no kernel was available to this review).

| Eq | Current | Expected after remediation | Reason |
|---|---|---|---|
| (77) | FAIL | **PASS (on-shell)** | `D` converted to coordinate; `∂_i(√γ D^{α̂i})` matches `√γ ρ` |
| (78) | FAIL | **PASS (on-shell)** | `D,H,j` converted; Ampère flux balance closes |
| (83) | FAIL | **PASS (identity)** | inherits corrected (77),(78); propagation closes to `{0,0,0,0}` |
| (89) | FAIL | **PASS (on-shell)** | `j^i` converted; `∂_t(√γρ)+∂_i(√γ j^i)` closes |
| (90) | PASS | **PASS** | vacuum-trivial; unaffected |
| (116) | PASS (trivial) | **PASS** | static vacuum still 0; conversion makes RHS correct for general spacetimes |
| (117a) | FAIL | **PASS (identity)** | converted `E^{0̂}{}_i` equals `∂_i ln α` |
| (117b) | PASS | **PASS** | `B^{0̂}=0` invariant; conversion keeps it 0 |
| (117c) | FAIL | **PASS (identity)** | LHS `B` converted to coordinate upper slot equals coordinate curl of `A` |
| (119) | FAIL | **PASS (identity)** | `B` converted; `∂_i(√γ B^{α̂i})=0` |
| (120) | FAIL | **PASS (on-shell)** | `E,B` converted; Faraday flux balance closes |
| (121) | PASS | **PASS** | frame-invariant trace; `−½` already correct |

Net prediction: **12/12 at their expected baselines** (identities exact; on-shell residuals zero on Schwarzschild vacuum). The mandated `tr D ≠ 0` freeze-condition case (FLRW or a constructed slicing) should additionally be exercised on-shell, which the current kernel run did not do.

---

## 9. Risk Assessment

| Risk | Severity | Assessment |
|---|---|---|
| Wrong conversion variance per slot (upper vs lower leg) | Medium | Mitigated by the per-equation slot table (§3.2); each slot's variance is fixed by O22's index placement; lower→`A^{î}{}_i`, upper→`A^i{}_{î}` |
| Prediction unverified by kernel | Medium | Symbolic prediction is strong (residuals are pure tetrad-leg factors), but a kernel re-run on Schwarzschild **and** a `tr D ≠ 0` case is required as the acceptance gate before the fix is accepted |
| Architectural-letter (conversion locus) | Medium | Strategy 1 converts at Phase 4, not the constitutive boundary; resolved by documenting Phase 4's consumption boundary as the return-conversion locus (§4.1); the freeze precludes the purer Strategy 2 |
| Non-diagonal tetrad (Kerr) | Low | The conversion uses the full `ADown`/`AUp` spatial blocks (general matrices), not a diagonal assumption; handles non-diagonal tetrads |
| Frozen-module regression | None | Phases 1–3 are read-only; their invariant checks (`FieldStrength`, `Constitutive`) already pass and are unaffected |
| Field-label mishandling | Low | The `CollectionLabel` `α̂` is explicitly not a spatial slot and is not converted (§3.2 note) |
| `√γ`/`√(−g)` double-weighting | Low | Weights are scalars applied as before; conversion touches only spatial slots, not weights |
| Scope creep into Phase 5 | Low | Remediation is confined to frame conversion in two files; no code-generation/numerics concern is entrained |

---

## Final Recommendation

**IMPLEMENT REMEDIATION.**

The root cause is confirmed, the required operation (tetrad→coordinate conversion of the field/current spatial slots via the already-available tetrad legs) is mathematically unambiguous, and the change is provably minimal and confined to the two permitted files (`DGREMMaxwellSystem.wl`, `DGREMConstraints.wl`) with no Phase 1–3 edit, no ownership migration, and no new module. The single open architectural item — whether the return conversion is documented as a sanctioned Phase-4 consumption-boundary operation (Strategy 1, within the freeze) or escalated for a freeze waiver to extend the constitutive boundary (Strategy 2) — is a boundary-attribution decision for the freeze owner, not a mathematical uncertainty, and does not block the remediation. Acceptance must be gated on a kernel re-run confirming the twelve predicted statuses on Schwarzschild and on a `tr D ≠ 0` configuration.

---

*End of remediation design review. No code, no patch, no file modification, no Phase 5.*
