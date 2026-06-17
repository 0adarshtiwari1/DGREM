# DGREM Phase 4 — Post-Remediation Forensic Audit

**Type:** Forensic audit only. No code modified, no patch written, no fix implemented, no Phase 5.
**Mandate:** determine what the remediation changed, which failures were fixed, which remain, and whether the remaining failures are incomplete remediation, incorrect remediation, wrong root-cause, implementation errors, verification artifacts, or paper/spec mismatches.
**Runtime-first rule applied:** the supplied kernel outputs are primary evidence and take precedence over source/architecture appearance.
**Authority order:** Definitions v1.0 → Resolution Report → papers → Architecture → runtime evidence → implementation → prior audit reports.

---

## 1. Executive Summary

The remediation (tetrad→coordinate spatial-slot conversion at the Phase-4 consumption boundary) was applied and **statically** verified, then **run on the kernel**. The kernel proves the remediation is **partial**: it fixed exactly the equations whose only defect was the spatial-slot frame, and **left other failures standing** because those failures have **additional, independent root causes** that the frame fix neither caused nor addressed.

**Improvement (Schwarzschild, true vacuum solution):**

| Check | Pre-remediation | Post-remediation |
|---|---|---|
| (117a) Cartan scalar potential | FAIL | **PASS** ✅ (fixed) |
| (119) Gauss-magnetism | FAIL | **PASS** ✅ (fixed) |
| (117b) | PASS | PASS |
| (116),(121),(90) | PASS | PASS |
| (120) Faraday | FAIL | **FAIL** (still) |
| (78) Ampère | FAIL | **FAIL** (still) |
| (89) grav. conservation | FAIL | **FAIL** (still) |
| (77) Gauss-electric | FAIL | **FAIL** (still) |
| (117c) Cartan curl | FAIL | **FAIL** (still) |
| (83) propagation | FAIL | **FAIL** (still) |

The remediation strictly improved the baseline (fixed 117a, 119; broke nothing). The frame-mismatch diagnosis of the prior forensic audit was therefore **real but incomplete**.

**The remaining Schwarzschild failures have at least two proven, independent, non-frame root causes:**

1. **Density-weight defect (PROVEN) — `(120)`, `(78)`.** The flux's curl term `√γ (α ϵ^{ijk} E^{α̂}_j)` uses the Levi-Civita **symbol** `ϵ` multiplied by `√γ` (an **extra `√γ`**). I reproduced the exact kernel residual analytically: for field label `0̂`, `∂_i[√γ α ϵ^{ijk} ∂_j ln α] = M r cosθ/(2M−r)` — identical to the kernel's `(120)Residual[0̂,3]`. With the volume **tensor** `ε^{ijk}=ϵ^{ijk}/√γ` (i.e. no net `√γ` on the curl term) the residual would be `ϵ^{ijk}∂_i∂_j α = 0`. This is the `ϵ`-symbol-vs-`ε`-tensor confusion the spec itself flags as "the most error-prone area."

2. **Sign defect (PROVEN) — `(117c)` (and, via constitutive `(122)`, into `(77)`).** I computed `ϵ^{ijk}∂_i A^{â}_j` for the Schwarzschild spatial block and obtained curl `[â=2,k=3]=+1`, `[â=3,k=1]=+r cosθ`, `[â=3,k=2]=−sinθ`. The kernel `(117c)` residual is exactly `−2×` these values, i.e. `√γ B^{âk}_coord = −(curl of A)`. The frozen magnetic field has the **opposite sign** to the `(117c)`/B25-(8) convention. `(119)` (a divergence) passes because it is insensitive to this overall sign.

**One reported failure set is a verification artifact (PROVEN).** The FLRW `(78)`, `(89)`, and `GaussElectric` nonzero residuals are **not** implementation bugs: FLRW with a general `a(t)` and `DGREMVacuum` (`T=0`) is **not** a solution of `G=8πT=0`. I computed the FLRW Einstein tensor: `G_tt = 3(a'/a)²`, `G_xx = −(2a a''+a'²)` — nonzero for general `a(t)`. The kernel FLRW residuals (`−3a'²−2aa''`, etc.) are exactly this gravitational (Friedmann) content. The freeze-condition test was mis-specified (a non-vacuum metric checked against `T=0`); the FLRW evolution residuals cannot validate on-shell vanishing.

**Verdict: ROOT CAUSE INCOMPLETE** (partial remediation confirmed). The frame mismatch was a genuine contributor (its correction fixed 117a/119), but it was one of **≥3** distinct issues; a density-weight defect and a sign defect remain in the Schwarzschild sector, and the FLRW "failures" are a test-harness artifact. At least one remaining defect (the `(117c)` sign) appears to originate in the **frozen** field-strength/constitutive `B` construction, which — if confirmed — places it outside the Phase-4-only remediation envelope.

---

## 2. Documents Read

### 2.1 Authoritative documents

| Filename | Location | Purpose | Equations used | Sections influenced |
|---|---|---|---|---|
| `DGREM_Mathematical_Definitions_v1.0.md` | `Documentation/` | Authority #1 — frozen equation forms, `ϵ`/`ε` convention (§4, §17.3), frame notes (§10/§12) | (77),(78),(83),(89),(90),(116),(117a–c),(119),(120),(121),(122)–(127) | 3,5,8,10,11 |
| `DGREM_Resolution_Report.md` | `Documentation/` | Authority #2 — §12 frame row; `ϵ`/`ε`; (121)/(127) coeff | frame & weight rows | 3,8,11 |
| `2022 PRD Olivares et al.pdf` (O22) | uploads | Authority #3 — primary derivation; (120) flux `√γ(αϵ^{ijk}E_j…)` verbatim (p.12) | (77)–(83),(116)–(121),(122)–(137) | 8,10,11 |
| `2025 PRL Boyeneni et al.pdf` (B25) | uploads | Authority #3 — `B_μ=ϵ_{μνκ}∂^ν A^κ` (8); Schwarzschild fields | (8)–(20),(29)–(31) | 8,11 |
| `DGREM_Architecture.md` | `Documentation/` | Authority #4 — INV-1, §5.10 conversion boundary, §5.14/§5.15 | INV-1; Frame envelope | 5,6,7 |
| `DGREM_Phase1…3 Reports + Debug` | `Documentation/` | Frozen acceptance baselines; Phase-3 §7 frame audit | — | 6,7,11 |
| `DGREM_Phase4_Report.md` | `Documentation/` | Pre-remediation Phase-4 self-assessment | provenance | 3,5 |
| `DGREM_Phase4_Forensic_Audit.md` | `Documentation/` | Prior diagnosis (frame mismatch) under re-test | all 12 | 3,9,11 |
| `DGREM_Phase4_Frame_Proof.md` | `Documentation/` | Variable-by-variable frame proof | all 12 | 5,6 |
| `DGREM_Phase4_Remediation_Design.md` / `…_Report.md` | `Documentation/` | What the remediation intended/claimed | all 12 | 3 |
| `ClaudeInstructions.txt` | `Documentation/` | Build/ownership discipline | — | 6 |

### 2.2 Live kernel evidence (primary)

| Output | Content | Sections |
|---|---|---|
| `Out[10]/Out[13]` (Schwarzschild evolution) | (116)T,(120)F,(78)F,(89)F,(90)T,(121)T | 4,8,9,11 |
| `Out[12]/Out[15]` (Schwarzschild constraints) | GaussElectric F, GaussMagnetic T, 117a T, 117b T, 117c F | 4,8,9,11 |
| `Out[13]/Out[16]` (propagation 83) | `{0,≠0,≠0,0}` | 8,9,11 |
| `Out[21]/Out[22]` (FLRW) | (120)T,(78)F,(89)F,GaussElectric F,117c T … | 10 |
| `Out[23]/Out[24]/Out[25]` (regression) | FieldStrength + Constitutive checks all True | 6,7 |

### 2.3 Source files under audit

| File | Exported symbols | Owned equations | Consumed (key → owner) |
|---|---|---|---|
| `DGREMMaxwellSystem.wl` | `DGREMEvolutionSystemObject, DGREMEvolutionSystem, DGREMStateVector, DGREMFluxes, DGREMGaugeInputs, DGREMMinimalEvolvedSet, DGREMEvolutionInvariantCheck` (7) | (116),(120),(78),(89),(90),(121); fluxes (79),(80) | E,B,D,H←`Fields`; ρ,s,j←`Charges`; P,S←`Matter`; Q←`DGREMExchangeTerm`; α,β,√γ←`Foliation`; A^{î}_i,A^μ_{î}←`Tetrad` (`SpatialBlock`,`AUp`); coords←`Metric`; ϵ←`Core` |
| `DGREMConstraints.wl` | `DGREMConstraintObject, DGREMConstraints, DGREMGaussElectric, DGREMGaussMagnetic, DGREMCartanConstraints, DGREMConstraintPropagation, DGREMConstraintsInvariantCheck` (7) | (77),(119),(117a–c),(83),(82) | D,B,E←`Fields`; ρ←`Charges`; α,√γ←`Foliation`; A^{â}_j,A^μ_{î}←`Tetrad`; coords,√(−g)←`Metric`; ϵ←`Core` |

Frozen modules (read as reference only; not modified): `DGREMCore, DGREMMetric, DGREMFoliation, DGREMTetrad, DGREMFieldStrength, DGREMSpinConnection, DGREMGeometry, DGREMNesterWitten, DGREMConstitutive, DGREMFields, DGREMSparling, DGREMMatter, DGREMCharges`.

---

## 3. Remediation Verification (Phase A)

What the remediation actually changed (both files), traced quantity-by-quantity:

| Quantity | Before | After | Effect |
|---|---|---|---|
| `aUpSpatial` | — | `tet["AUp"][[2;;4,2;;4]]` = `A^i{}_{î}` | New data binding (tetrad leg, consumed as data) |
| `ec` (E) | `eF` (tetrad) | `eF . aBlock` = coordinate-lower `E^{α̂}{}_i` | Lower-slot conversion |
| `hc` (H) | `hF` (tetrad) | `hF . aBlock` = coordinate-lower `H^{α̂}{}_i` | Lower-slot conversion |
| `bc` (B) | `bF` (tetrad) | `bF . Transpose[aUpSpatial]` = coordinate-upper `B^{α̂ i}` | Upper-slot conversion |
| `dc` (D) | `dF` (tetrad) | `dF . Transpose[aUpSpatial]` = coordinate-upper `D^{α̂ i}` | Upper-slot conversion |
| `jc` (j) | `jCur` (tetrad) | `jCur . Transpose[aUpSpatial]` = coordinate-upper `j^k_{α̂}` | Upper-slot conversion |
| `trD` | trace of `dF` | unchanged | Frame-invariant scalar (correct) |
| `betaHat` | `aBlock . beta` | unchanged | Tetrad scalar potential (correct) |
| Equation `DensityVar`/`Flux`/`Source` | tetrad fields | converted fields | (116)src,(120),(78),(89) now coordinate |
| Constraints `gaussE/gaussM/c117a/c117b/c117c` | tetrad fields | converted fields | (77),(119),(117a–c) now coordinate |

**Conversion-leg correctness (independently demonstrated).**
- Lower leg (`E,H` via `A^{î}_i`): **proven correct** by `(117a)` now passing (`E^{0̂}_i = ∂_i ln α` holds after conversion) and by the symbolic round-trip `A^{î}_i A^i_{ĵ}=δ^{î}_{ĵ}`.
- Upper leg (`B,D,j` via `A^i_{î}`): **proven correct** by `(119)` now passing (`∂_i(√γ B^{α̂i})=0`) and by `AUpSpatial · SpatialBlock = I₃` (confirmed for diagonal Schwarzschild and non-diagonal Kerr).

**Per-conversion audit (equation requiring it / paper / spec / architecture justification):**
- `E` (lower): required by (116),(117a),(120); O22 (114)/(116)/(117a); Defs §12.1/§12.2; Arch INV-1. Conversion correct (117a passes).
- `B` (upper): required by (116),(117b/c),(119),(120); O22 (117)/(119)/(120), B25 (8); Defs §12; Arch INV-1. Conversion mechanically correct (119 passes); **but a residual sign defect in the source `B` remains (see §8/§11)**.
- `D` (upper): required by (77),(78),(83); O22 (77)/(78); Defs §12. Conversion mechanically correct; residual failures in (77),(78) remain (§8).
- `H` (lower): required by (78); O22 (78); Defs §12.1. Conversion applied; (78) still fails (§8).
- `j` (upper): required by (78),(89); O22 (79); Defs §12.4. Conversion applied; (89) still fails (§8).

**Conclusion of Phase A:** the conversions are implemented as designed and the legs are correct (demonstrated, not assumed). The remediation is therefore **not incorrect**; it is **incomplete** — it does not, and by construction cannot, address the non-frame defects identified below.

---

## 4. Runtime Improvement Summary (Phase B)

**Why the now-passing equations pass:**
- `(117a)` `E^{0̂}_i = ∂_i ln α`: the lower-slot conversion makes `ec[0̂]` the true coordinate `E^{0̂}_i`, which equals `∂_i ln α`. (Proven earlier by exact decomposition.)
- `(119)` `∂_i(√γ B^{α̂i})=0`: the upper-slot conversion makes `bc` the true coordinate `B^{α̂i}`; its weighted divergence vanishes (closed-form Bianchi). The overall **sign** of `B` is irrelevant to a divergence, so the `(117c)` sign defect does not affect `(119)`.
- `(117b)` `√γ B^{0̂i}=0`: `B^{0̂}=0` identically; frame-invariant.
- `(116)`: static vacuum — both sides vanish (`E^{î}_i=0`, `β=0`); conversion does not disturb the zero.
- `(121)`,`(90)`: scalar trace / vacuum; frame-invariant.

**Why the still-failing equations fail (traced, not speculated):**
- `(120)`,`(78)`: density-weight defect in the `√γ·ϵ_symbol` curl term (§8.1).
- `(117c)`: sign defect, frozen `B = −(1/√γ)curl(A)` (§8.4).
- `(77)`: `D^{0̂}=−ϵ_{îĵk̂}B^{ĵk̂}` inherits the `B` sign; Gauss-electric mismatches `√γ ρ` (§8.3).
- `(89)`: gravitational current divergence `∂_i(√γ α s^i)≠0` (§8.5).
- `(83)`: inherits `(77)` and `(78)` (§8.6).

---

## 5. Architecture Traceability Audit

- **No new exports / modules / dependencies.** Both files expose 7 symbols each (unchanged); import lists unchanged (`MaxwellSystem ← Core,Foliation,Fields,Constitutive,Charges,Matter`; `Constraints ← Core,Foliation,Fields,Constitutive,Charges`); only 15 `.wl` files exist.
- **Conversion via the sanctioned mechanism (INV-1).** The tetrad legs `SpatialBlock`/`AUp` are consumed **as data** (the tetrad is already a required option), not via a context import or a new converter abstraction. Same category as the pre-existing `betaHat = aBlock·beta`.
- **Architectural note carried forward.** The return conversion sits at Phase 4's consumption boundary, not the frozen constitutive boundary (which only implemented the forward leg). The runtime now exposes a consequence of the freeze: at least one residual defect (the `(117c)` `B` sign) lives in the **frozen** `B`-construction sector, so a Phase-4-only envelope cannot fully resolve it.

---

## 6. Ownership Audit (Phase C)

For every symbol in (77),(78),(83),(89),(90),(116),(117a–c),(119),(120),(121): A=consumed? B=reconstructed? C=recomputed? D=converted? E=helper-created? F=duplicated?

| Symbol | Owner / key | A | B | C | D (frame) | E | F | Ownership |
|---|---|---|---|---|---|---|---|---|
| `A^{î}_i` | Tetrad `SpatialBlock` | ✓ | ✗ | ✗ | data | ✗ | ✗ | OK |
| `A^i_{î}` | Tetrad `AUp` | ✓ | ✗ | ✗ | data | ✗ | ✗ | OK (read as data) |
| `E^{α̂}_i` | Fields `E` | ✓ | ✗ | ✗ | **lower-convert** | ✗ | ✗ | OK |
| `B^{α̂i}` | Fields `B` | ✓ | ✗ | ✗ | **upper-convert** | ✗ | ✗ | OK (sign defect is in the *source* field, §8.4) |
| `D^{α̂i}` | Fields `D` | ✓ | ✗ | ✗ | **upper-convert** | ✗ | ✗ | OK |
| `H^{α̂}_j` | Fields `H` | ✓ | ✗ | ✗ | **lower-convert** | ✗ | ✗ | OK |
| `j^k_{α̂}` | Charges `FluxCurrent` | ✓ | ✗ | ✗ | **upper-convert** | ✗ | ✗ | OK (see note) |
| `ρ_{α̂}` | Charges `RhoO22` | ✓ | ✗ | ✗ | scalar | ✗ | ✗ | OK |
| `α,β^i,√γ` | Foliation | ✓ | ✗ | ✗ | coord/scalar | ✗ | ✗ | OK |
| `√(−g)`,coords | Metric | ✓ | ✗ | ✗ | scalar | ✗ | ✗ | OK |
| `tr D` | trace of Fields `D` | ✓ | ✗ | ✗ | scalar | ✗ | ✗ | OK |
| `ϵ` | Core symbol | ✓ | ✗ | ✗ | numeric | ✗ | ✗ | **see §8.1: symbol used where tensor `ε` is required** |
| `Q,P,S,J` | ExchangeTerm/Matter | ✓ | ✗ | ✗ | vacuum 0 | ✗ | ✗ | OK |

**Ownership failures:** none in the consumption sense — no quantity is reconstructed or recomputed; the conversion is an index transform via the owning tetrad's legs. **One latent cross-module inconsistency** (not an ownership-graph failure): the frozen `B` (owned by `DGREMFieldStrength`/`DGREMConstitutive`) carries a sign opposite to the `(117c)` curl convention owned by `DGREMConstraints` (§8.4).

**Note on `j`:** `FluxCurrent = α s^{k̂} − β^k ρ` is itself frame-mixed in the frozen `DGREMCharges` (tetrad `s` minus coordinate `β^k ρ`). For the **static** Schwarzschild test `β=0`, so this mixing is dormant and the upper-conversion of `j` reduces to `α s^i` (correct). For non-static spacetimes the `β` term would be double-converted — a latent issue, not exercised here.

---

## 7. Dependency Audit

Import lists, export lists, module count, and frozen-module hashes are all unchanged (verified from disk and against git `HEAD`/`32079f5`: all 13 frozen modules byte-identical; regression checks `Out[23]/[24]/[25]` all `True`). The remediation introduced no cycle, no Phase-5 import, and no new context dependency (tetrad/metric consumed as data). **Dependency integrity intact.**

---

## 8. Equation-by-Equation Audit (Phase E) with proofs

### 8.1 (120) Faraday — DENSITY-WEIGHT DEFECT (PROVEN)
Paper O22 (120): `∂_t(√γ B^{α̂k}) + ∂_i[√γ(α ϵ^{ijk}E^{α̂}_j − β^iB^{α̂k}+β^kB^{α̂i})]=0`. Implementation `flux120 = sg(alpha Σ eps3[i,j,k] ec[a,j] − …)` (symbol `ϵ` × `√γ`). Runtime residual `[0̂,3]=(M r cosθ)/(2M−r)`.
**Proof.** Static, `B^{0̂}=0`, `E^{0̂}_j=∂_j ln α` (coordinate, from the now-passing 117a). I computed `∂_i[√γ α ϵ^{ijk} ∂_j ln α]` symbolically with `√γ=r²sinθ/α`, `α=√(1−2M/r)`: result `= M r cosθ/(2M−r)` for `k=3`, `0` otherwise — **identical to the kernel residual**. Earliest divergence: the curl term carries `√γ × ϵ_symbol`; expanding, `∂_i[√γ α ϵE_j] = ϵ^{ijk}(∂_i√γ)(∂_jα) + √γϵ^{ijk}∂_i∂_jα`; the first term is the spurious nonzero. With the volume **tensor** `ε^{ijk}=ϵ^{ijk}/√γ` (so `√γ·ε=ϵ_symbol`, no net `√γ`), the term would be `ϵ^{ijk}∂_i(αE_j)=ϵ^{ijk}∂_i∂_jα=0`. **Root cause: extra `√γ` on the `ϵ`-curl term (symbol-vs-tensor confusion).** Not frame (E is correctly converted). Source line: `DGREMMaxwellSystem.wl` `flux120` (the `sg·alpha·Σ eps3·ec` term).

### 8.2 (78) Ampère — DENSITY-WEIGHT DEFECT (same construct) + others
O22 (78): `∂_t(√γ D^{α̂k}) − ∂_i[√γ(α ϵ^{kij}H^{α̂}_j + β^iD^{α̂k}−β^kD^{α̂i})] = −√γ(j^k+κJ^k)`. The `α ϵ^{kij}H^{α̂}_j` curl term is implemented identically to (120)'s curl (`sg·alpha·Σ eps3·hc`), so it carries the **same extra-`√γ` density-weight defect**. The multi-component Schwarzschild residual (`Out[10]/(78)`) is consistent with this plus the `D`/`j` sector. **Root cause cluster: density-weight (proven for the `H`-curl term by code identity with (120)); plus sign propagation via `D`.** Not frame.

### 8.3 (77) Gauss-electric — SIGN/CONSTITUTIVE (indicated)
O22 (77): `∂_i(√γ D^{α̂i}) = √γ(ρ_{α̂}+κP_{α̂})`. Residual (Schwarzschild) `{2(r−M)sinθ/√(r(r−2M)),0,0,0}` (only `0̂`). `D^{0̂}_î = −ϵ_{îĵk̂}B^{ĵk̂}` (constitutive (122)) — so `D^{0̂}` inherits the frozen `B` sign defect (§8.4). The divergence of the (sign-flipped) `√γ D^{0̂i}` then cannot match `√γ ρ_{0̂}`. **Root cause: sign (inherited from `B` via (122)); possibly compounded by weight.** Not frame (`(119)`, the analogous `B` divergence, passes).

### 8.4 (117c) Cartan curl — SIGN DEFECT (PROVEN)
O22/B25 (117c)/(8): `√γ B^{âk} = ϵ^{ijk}∂_i A^{â}_j`. I computed the RHS for `A=diag(1/α,r,r sinθ)`: `curl[2,3]=1`, `curl[3,1]=r cosθ`, `curl[3,2]=−sinθ`. Kernel residual `{{0,0,0},{0,0,−2},{−2r cosθ,2 sinθ,0}}` = **exactly `−2×curl`**, i.e. `√γ B^{âk}_coord = −curl(A)`. **Earliest divergence: the frozen magnetic field `B` has the opposite sign to the `(117c)`/B25-(8) curl convention.** This is in the **frozen** `B`-construction (`DGREMFieldStrength`/`DGREMConstitutive` via the Hodge dual sign), exposed once the frame error was removed. Not frame; not introduced by the remediation (the conversion legs are positive and `(119)` passes).

### 8.5 (89) grav. energy-momentum — CURRENT NON-CONSERVATION (indicated)
O22 (89), static vacuum ⇒ `∂_i(√γ j^i_{α̂})=0` required. Residual `{0, 2M(3M−2r)sinθ/√(r⁵(−2M+r)), −2M cosθ/r², 0}` (`θ̂`,`φ̂` labels). `j^i=α s^i`; the converted current's weighted divergence does not vanish. **Root cause: the Sparling current `s` (frozen) is not divergence-consistent in this representation — a sign/weight issue in the `s`/`j` sector, or the same `√γ`/`ε` class.** Not closed in this audit (would require reproducing the frozen Sparling pipeline); flagged for investigation (§13).

### 8.6 (83) propagation — INHERITED
`(83) = ∂_t(√(−g)C_a)+∂_i(√(−g)F^i_a)`, with `C_a`=(77) and `F^i_a`=(78). Both inputs carry the defects of §8.2–§8.3, so `(83)` cannot close. Kernel `{0,≠0,≠0,0}`. **Root cause: inherited from (77),(78).** No independent defect.

---

## 9. Failure Clustering (Phase D)

- **Cluster 1 — density-weight (extra `√γ` on `ϵ`-symbol curl terms):** `(120)` [proven], `(78)` [`H`-curl term, same code construct].
- **Cluster 2 — sign (frozen `B = −(1/√γ)curl A`):** `(117c)` [proven]; propagates into `(77)` via constitutive `(122)` `D^{0̂}=−ϵB`, and into the `B`-flux terms of `(120)`/`(78)`.
- **Cluster 3 — gravitational-current consistency:** `(89)` [`∂(√γ α s)≠0`]; possibly a distinct `s`-sector sign/weight issue.
- **Inherited:** `(83)` ← `(77)`,`(78)`.
- **Verification artifact:** FLRW `(78)`,`(89)`,`GaussElectric` (§10).

**Classification: MULTIPLE root causes** (≥2 proven independent: density-weight and sign; plus a possible third in the current sector). **Not** a single root cause; **not** all verification artifacts (the Schwarzschild failures are genuine).

---

## 10. False Positives vs Genuine Errors (Phase F)

| Failure | Class | Proof |
|---|---|---|
| Schwarzschild `(120)` | **REAL** | residual reproduced exactly analytically (§8.1); manifestly nonzero for `M>0,r>2M` |
| Schwarzschild `(78)` | **REAL** | Schwarzschild is a true vacuum solution; nonzero residual; density-weight construct identical to (120) |
| Schwarzschild `(77)`,`(89)`,`(117c)`,`(83)` | **REAL** | nonzero on a true vacuum solution; `(117c)` exact `−2×curl` proven |
| FLRW `(78)`,`(89)`,`GaussElectric` | **VERIFICATION ARTIFACT** | FLRW with `T=0` is not a solution; computed `G_tt=3(a'/a)²`, `G_xx=−(2aa''+a'²)`; kernel residuals (`−3a'²−2aa''`, `3aa'²`) are exactly this Einstein/Friedmann content. The test checks a non-vacuum metric against `T=0`. |

**Not** assumption/FullSimplify/branch/domain artifacts: the Schwarzschild residuals are exact closed forms reproduced independently; the passing checks under the same assumption machinery confirm genuine zeros are detected.

---

## 11. Root Cause Analysis (Phase G)

For each confirmed (Schwarzschild) failure, traced to earliest source:

| Eq | 1 Verif | 2 Assum | 3 Frame | 4 Density-weight | 5 Sign | 6 Wrong eq | 7 Ownership | 8 Source term | 9 Arch | Earliest source |
|---|---|---|---|---|---|---|---|---|---|---|
| (120) | — | — | (fixed) | **YES** | — | — | — | — | — | `flux120` `√γ·ϵ_symbol·αE` (extra `√γ`) |
| (78) | — | — | (fixed) | **YES** | (via D) | — | — | — | — | `flux78` `√γ·ϵ_symbol·αH` (extra `√γ`) |
| (77) | — | — | (fixed) | maybe | **YES** | — | — | — | — | frozen `B` sign → `D^{0̂}` via (122) |
| (117c) | — | — | (fixed) | — | **YES** | — | — | — | — | frozen `B` construction (Hodge sign) vs (117c) |
| (89) | — | — | (fixed) | maybe | maybe | — | — | possibly | — | Sparling current `s` (frozen) consistency |
| (83) | — | — | — | inherited | inherited | — | — | — | — | (77)+(78) |

**Common earliest sources:** (a) the `ϵ`-symbol-with-extra-`√γ` density-weight in the curl flux terms of (120)/(78) — located in **Phase 4** (`DGREMMaxwellSystem`), but transcribed from the spec's `√γ(αϵ^{ijk}…)` notation (an `ϵ`/`ε` reading the spec itself flags as error-prone); (b) the magnetic-field **sign** relative to the curl convention — located in the **frozen** `DGREMFieldStrength`/`DGREMConstitutive` `B` construction. The frame mismatch (prior diagnosis) was real and is now corrected, but was **not** the sole cause.

---

## 12. Risk Assessment

| Risk | Severity | Note |
|---|---|---|
| Density-weight defect in (120)/(78) curl terms | **High** | Breaks Faraday/Ampère on every non-unit-`√γ` spacetime; in Phase-4 scope but transcribed from spec notation — needs `ϵ`-symbol-vs-`ε`-tensor adjudication against O22 before any change |
| Sign defect in frozen `B` vs (117c) | **High** | Appears to live in a **frozen** module; Phase-4-only remediation may be insufficient; requires freeze-owner decision |
| (89) current non-conservation | Medium | Root cause not closed; may be a third independent defect |
| FLRW mis-specified as on-shell test | Medium | The freeze-condition `tr D≠0` test cannot validate evolution on-shell (FLRW+`T=0` is off-shell); a genuine vacuum `tr D≠0` slicing is needed |
| Latent `j` `β`-term double-conversion | Low | Dormant for static `β=0`; would surface for non-static spacetimes |
| Frozen modules | None | Byte-unchanged; regression checks pass |

---

## 13. Recommended Next Investigation

(Investigation directions only — **no fix is proposed or authorized here.**)

1. **Adjudicate the `ϵ`-symbol vs `ε`-tensor question for (120)/(78)** against O22's appendix (A20–A24) and DGREM.py: determine whether the curl flux term should carry `√γ × ε_tensor` (net no `√γ`) rather than `√γ × ϵ_symbol`. This is the proven cause of (120) and (the `H`-term of) (78).
2. **Locate the magnetic-field sign** in `DGREMFieldStrength`/`DGREMConstitutive` (Hodge-dual / `n^ν`-contraction sign) and compare to B25 (8) `B_μ=ϵ_{μνκ}∂^ν A^κ`. Determine whether the discrepancy is in the frozen `B` or in the `(117c)` transcription. This is the proven cause of (117c) and the indicated cause of (77).
3. **Close (89):** reproduce the frozen Sparling current `s` and test `∂_i(√γ α s^i)=0` for Schwarzschild independently, to classify it as sign, weight, or a genuine current-consistency issue.
4. **Replace the FLRW freeze test** with a genuine `tr D≠0` **vacuum** configuration (e.g. a non-static slicing of a vacuum spacetime), since FLRW+`T=0` is off-shell and cannot validate (78)/(89)/(77).
5. **Scope check:** confirm whether the sign defect (item 2) is inside a frozen module; if so, the Phase-4-only remediation envelope is provably insufficient and the freeze owner must decide.

---

## 14. Final Verdict

# ROOT CAUSE INCOMPLETE

The prior forensic audit's frame-mismatch diagnosis was **real** — correcting it fixed `(117a)` and `(119)` and improved every other residual — but it was **not the complete root cause**. The kernel proves the remediation is **partial**: the still-failing Schwarzschild equations `(120)`, `(78)`, `(77)`, `(117c)`, `(89)`, `(83)` carry **additional, independent defects** that the frame conversion neither caused nor could address:

- a **density-weight defect** (extra `√γ` on the `ϵ`-symbol curl terms of `(120)`/`(78)`) — **proven** by exact reproduction of the `(120)` residual;
- a **sign defect** (frozen `B = −(1/√γ)curl A`) — **proven** by the exact `−2×curl` structure of the `(117c)` residual — which propagates into `(77)` via constitutive `(122)`;
- a likely **third** issue in the gravitational-current sector `(89)`;

and the FLRW `(78)`/`(89)`/`GaussElectric` "failures" are a **verification artifact** (a non-vacuum metric tested against `T=0`), **proven** via the FLRW Einstein tensor.

The remediation itself is **correct but incomplete** (its conversion legs are demonstrably right; it broke nothing). At least one remaining defect (the magnetic-field sign) appears to reside in a **frozen** module, which — pending the §13 scope check — would render the Phase-4-only remediation envelope insufficient to reach full on-shell vanishing.

*No code was modified, no patch written, no fix implemented. The audit report is the deliverable. Phase 5 not begun.*
