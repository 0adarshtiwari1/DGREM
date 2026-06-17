# DGREM Phase 4 — Forensic Audit

**Type:** Forensic audit (no implementation, no patches, no refactoring).
**Scope:** `DGREMMaxwellSystem.wl`, `DGREMConstraints.wl`, and `DGREM_Phase4_Report.md`, judged against the frozen authority stack and the live Mathematica kernel evidence.
**Auditor stance:** determine whether Phase 4 is correct — not to prove it correct, not to prove it wrong. Runtime kernel output is treated as the highest mathematical authority.
**Authority hierarchy (never reversed):** (1) `DGREM_Mathematical_Definitions_v1.0.md`; (2) `DGREM_Resolution_Report.md`; (3) original papers O22, B25; (4) `DGREM_Architecture.md`; (5) existing implementation.

---

## 1. Executive Summary

Phase 4 is an **assembly/exposure layer** over the frozen Phase 1–3 objects. As an assembly, its packaging is largely faithful: the state-vector layout, flux/source templates, equation `Form` strings, the corrected `−1/2` coefficient in (121), the consumption of `j^k` from `charges["FluxCurrent"]` (rather than recomputing it), and the absence of any `toCoordUpper`/`toCoordLower` helper all match the architecture's intent. No field (`E,B,D,H,ρ,s,j,Q,P,S,A,ω,F,u`) is reconstructed; every term is read from an existing key. On those axes Phase 4 passes.

**However, the implementation is mathematically incorrect, and the kernel proves it.** On the designated primary unit-test spacetime (Schwarzschild, vacuum, natural tetrad), the kernel returns **nonzero on-shell residuals** for every evolution/constraint equation whose terms carry a spatial field slot:

| Check | Kernel flag |
|---|---|
| (120) Faraday | **False** |
| (78) Ampère | **False** |
| (89) grav. energy-momentum | **False** |
| (77) Gauss-electric | **False** |
| (119) Gauss-magnetic | **False** |
| (117a) Cartan scalar potential | **False** |
| (117c) Cartan curl | **False** |
| (83) constraint propagation | **False** ({0, ≠0, ≠0, 0}) |
| (116), (121), (90), (117b) | True (frame-insensitive — see §10) |

**Single root cause (PROVEN).** Phase 4 consumes the four fields `E,B,D,H` (and the current `s,j`) from the frozen `DGREMFieldsObject`/`DGREMChargeCurrentObject`, which carry them in the **tetrad spatial frame** (frame tag `"Spatial" -> "Tetrad"`), and feeds them **directly** into the O22 evolution/constraint equations (116),(120),(78),(89),(77),(119),(117a),(117c) — equations that the frozen specification (§12), the Resolution Report, the Architecture (INV-1), and the primary paper O22 all require to be written with **coordinate** spatial slots, with the single tetrad↔coordinate conversion performed via the tetrad `A^{î}{}_μ`. Phase 4 performs **no such conversion anywhere** (it never touches `tetrad["AUp"]`), and silently contracts tetrad-slot fields against the coordinate-frame shift `β^i`, coordinate derivatives `∂_i`, and `√γ`. This is a **frame mismatch**.

The mismatch is invisible only when the tetrad is the identity. The Schwarzschild natural tetrad is diagonal but **not** the identity (`A^{î}{}_i = diag(1/√(1−2M/r), r, r sinθ)`), so the conversion factors are non-trivial and the equations fail. The residuals' algebraic signature — reciprocal pairs `√(1−2M/r) ↔ √(r/(r−2M))` and factors `r`, `r sinθ` — is exactly the fingerprint of the omitted tetrad legs `A^{r̂}{}_r, A^r{}_{r̂}, A^{θ̂}{}_θ, A^{φ̂}{}_φ`.

**Disposition of every runtime failure: PROVEN BUG (frame mismatch / missing constitutive-boundary conversion).** None is a verification artifact. The verification scripts faithfully evaluate the assembled equations; they correctly report that the tetrad-frame-assembled equations do not hold.

**The Phase 4 report's own justification is false.** §3.2 / Limitation #3 claim that "for the diagonal natural tetrads of the test spacetimes this is consistent." Diagonal ≠ identity; the kernel disproves the claim directly.

**Final verdict: FAIL — BOTH** (architecture-compliance violation and mathematical error, from one defect). See §13.

---

## 2. Documents Read

### 2.1 Authoritative documents

| Filename | Location | Purpose in audit | Equations used | Audit sections influenced |
|---|---|---|---|---|
| `DGREM_Mathematical_Definitions_v1.0.md` | `Documentation/` | Authority #1 — frozen equation forms, frame rules | (77),(78),(83),(89),(90),(116),(117a–c),(119),(120),(121),(122)–(139); §10 & §12 frame notes | A, B, C, D, E, F |
| `DGREM_Resolution_Report.md` | `Documentation/` | Authority #2 — how each finding was frozen; the coordinate-vs-tetrad-slot row | §12 frame row; (116)/(117c) √γ rows; (121)/(127) coeff | C, D, E |
| `2022 PRD Olivares et al.pdf` (O22) | uploads (chat) | Authority #3 — primary derivation; state vector & frame of slots | state vector $\vec U$ (p.12); (116)–(121),(77)–(83); "laboratory→tetrad frame" passage | D, E |
| `2025 PRL Boyeneni et al.pdf` (B25) | uploads (chat) | Authority #3 — analytic Schwarzschild fields & tetrad | (8)–(20),(29)–(31); diagonal tetrad; `E^{0̂}{}_R=M/R²` | D, E |
| `DGREM_Architecture.md` | `Documentation/` | Authority #4 — ownership graph, INV-1, conversion boundary | INV-1; §4.1 Frame key; §5.9/§5.10/§5.14/§5.15 | A, B, C |
| `DGREM_Phase4_Report.md` | `Documentation/` | Subject of audit — provenance claims, deferral of conversion | provenance table; §3.2; §4.4; Limitation #3 | A, B, C, E |
| `ClaudeInstructions.txt` | `Documentation/` | Build directives / ownership discipline (consulted) | — | A, C |
| `DGREM_Phase1/2/3 Reports + Debug` | `Documentation/` | Frozen-status context for consumed objects | — | B, C |

### 2.2 Live kernel evidence

| Filename | Location | Purpose | Audit sections |
|---|---|---|---|
| `KernalTest of phase 4.txt` | uploads (chat) / `Prompts/` | Authoritative runtime output (Out[35]–Out[50]) | E, F, §8–§10 |

### 2.3 Authority hierarchy applied

When the implementation (authority #5) or the Phase 4 report's interpretation conflicts with #1–#4, #1–#4 govern. The kernel residuals (empirical evidence) are used to adjudicate whether a static disagreement is a real failure; per the task's critical rule, a nonzero kernel residual may disprove correctness.

---

## 3. Architecture Traceability Audit (Part A)

### 3.1 Provenance table for every quantity in the audited equations

Frame legend: **T** = tetrad spatial slot (hatted `î`); **C** = coordinate spatial slot (`i`); **scalar** = no spatial slot; **mixed** = [tetrad row, coord col].

| Quantity | Eq(s) | Owning module | Owning object | Key | Frame (as stored) | Frame **required** by eq | Density |
|---|---|---|---|---|---|---|---|
| `A^{î}{}_i` | 116,117c | DGREMTetrad | `DGREMTetradObject` | `"SpatialBlock"` | **mixed** [T row, C col] | C col (✓ for the `∂_i A` curl side) | 1 |
| `E^{α̂}{}_i` | 116,117a,120 | DGREMFields | `DGREMFieldsObject` | `"E"` | **T** | **C** | 1 |
| `B^{α̂}{}_i` | 116,117b,117c,119,120 | DGREMFields | `DGREMFieldsObject` | `"B"` | **T** | **C** | 1 |
| `D^{α̂}{}_i` | 77,78,83 | DGREMFields | `DGREMFieldsObject` | `"D"` | **T** | **C** | 1 |
| `H^{α̂}{}_i` | 78 | DGREMFields | `DGREMFieldsObject` | `"H"` | **T** | **C** | 1 |
| `tr D = D^{k̂}{}_{k̂}` | 121 | DGREMFields (trace) | `DGREMFieldsObject` | `"D"` diag | scalar (frame-invariant) | scalar | 1 |
| `ρ_{α̂}` | 77,89 | DGREMCharges | `DGREMChargeCurrentObject` | `"RhoO22"` | scalar/field-label | scalar | 1 |
| `s^{î}{}_{α̂}` | (79)→j | DGREMCharges | `DGREMChargeCurrentObject` | `"SO22"` | **T** | **C** | 1 |
| `j^k{}_{α̂}` (79) | 78,89 | DGREMCharges | `DGREMChargeCurrentObject` | `"FluxCurrent"` | **T** (`α s^k − β^k ρ`) | **C** | 1 |
| `Q_{α̂}` (138)-(139) | 89,90 | DGREMCharges | `DGREMExchangeTerm[…]` | function | len-4; vacuum 0 | — | 1 |
| `P_{α̂}` | 77,90 | DGREMMatter | `DGREMMatterObject` | `"P"` | len-4; vacuum 0 | — | 1 |
| `α` | 116,117a,120,78,121 | DGREMFoliation | `DGREMFoliationObject` | `"Lapse"` | scalar | scalar | — |
| `β^i` | 116,120,78,121,(79) | DGREMFoliation | `DGREMFoliationObject` | `"Shift"` | **C** | **C** | — |
| `√γ` | all | DGREMFoliation | `DGREMFoliationObject` | `"SqrtGamma"` | scalar density | scalar density | density |
| `√(−g)` | 83 | DGREMMetric | `DGREMMetricObject` | `"SqrtDetG"` | scalar density | scalar density | density |
| `ϵ` (symbol) | 116,120,78,117c | DGREMCore | `DGREMLeviCivitaSymbol[3]` | function | numeric ±1,0 | numeric | — |
| `x^μ` (for `∂_μ`) | all | DGREMMetric | `DGREMMetricObject` | `"Coords"` | C symbols | C | — |
| `J^k{}_{α̂}` (80) | 78,90 | DGREMCharges (§5.12) | — | **not materialized** | — (Phase 4 uses 0) | — | — |

### 3.2 Per-quantity disposition (A–F questionnaire)

For each consumed quantity: **A** consumed from a Phase 1–3 object? **B** reconstructed? **C** recomputed? **D** frame-transformed? **E** helper introduced? **F** Phase 4 derives something owned elsewhere?

- `E,B,D,H`: A=yes; B=no; C=no; **D=NO (this is the defect)**; E=no; F=no. Consumed in tetrad frame, never transformed to the coordinate frame the equations demand.
- `s,j` (`FluxCurrent`): A=yes; B=no; C=no; **D=NO**; E=no; F=no. Same defect; `j^k` already (correctly) consumed, not recomputed.
- `A^{î}{}_i`: A=yes; B=no; C=no; D=n/a (stored mixed; the `∂_i A^{â}{}_j` curl side is correctly coordinate-column); E=no; F=no.
- `β^{î} = A·β`: A=yes (contraction of two existing objects); B=no; C=no; D=this is the only legitimate index contraction performed; E=no (a `Dot`, not a converter); F=no.
- `tr D`: trace of consumed `D`; scalar; frame-invariant; correct.
- `ρ,Q,P,α,β,√γ,√(−g),ϵ,coords`: all A=yes, clean consumption.

### 3.3 Architecture violations (Part A)

| VIOLATION ID | Quantity | Module | Reason | Owning module that should bridge it |
|---|---|---|---|---|
| **A-V1** | `E^{α̂}{}_i` | DGREMMaxwellSystem, DGREMConstraints | Tetrad-frame field consumed into a coordinate-slot equation; no `A^{î}{}_μ` transform | Conversion boundary (the tetrad `A^{î}{}_μ`, frozen §12 / Arch INV-1) |
| **A-V2** | `B^{α̂}{}_i` | DGREMMaxwellSystem, DGREMConstraints | Same; appears in (116),(117c),(119),(120) | as above |
| **A-V3** | `D^{α̂}{}_i` | DGREMMaxwellSystem, DGREMConstraints | Same; appears in (77),(78),(83) | as above |
| **A-V4** | `H^{α̂}{}_i` | DGREMMaxwellSystem | Same; appears in (78) | as above |
| **A-V5** | `s,j^k` | DGREMMaxwellSystem | Tetrad-frame current divergenced with coordinate `∂_i` in (78),(89) | as above |

All five are facets of one defect: the **missing tetrad→coordinate conversion** at the evolution-assembly boundary. They are recorded separately only because they enter distinct equations.

---

## 4. Equation Ownership Traceability (Part B)

Dependency chains `Equation → Variable → Owning Equation → Owning Module → Object → Key`. All chains **complete** (ownership is fully demonstrable from source); the defect is not a missing chain but a **frame attribute mismatch** at the consumption end of each chain.

- **(116)** → `A^{î}{}_i` → (98)–(106) → DGREMTetrad → `DGREMTetradObject` → `"SpatialBlock"` ✓; → `E^{î}{}_i` → (114) → DGREMFieldStrength→DGREMFields → `"E"` ✓ [frame T, needs C]; → `B^{îk}` → (8)/(114) → DGREMFields → `"B"` ✓ [T/C]; → `β^i,α,√γ` → DGREMFoliation ✓; → `ϵ` → DGREMCore ✓.
- **(120)** → `B^{α̂k}` `"B"`, `E^{α̂}{}_j` `"E"` (T, need C); `α,β,√γ` foliation; `ϵ` Core. ✓ chains; frame mismatch on B,E.
- **(78)** → `D^{α̂k}` `"D"`, `H^{α̂}{}_j` `"H"` (T, need C); `j^k` `"FluxCurrent"` (T, need C); `J^k`=0; `α,β,√γ`; `ϵ`. ✓ chains; frame mismatch on D,H,j.
- **(89)** → `ρ_{α̂}` `"RhoO22"` (scalar ✓); `j^i` `"FluxCurrent"` (T, need C); `Q` `DGREMExchangeTerm` (vacuum 0). ✓ chains; frame mismatch on j.
- **(90)** → `P_{α̂}` `"P"` (0), `J^i`=0, `Q`=0. ✓; vacuum-trivial.
- **(121)** → `√γ,β` foliation; `tr D` trace of `"D"` (scalar ✓). ✓; frame-invariant.
- **(77)** → `D^{α̂i}` `"D"` (T, need C); `ρ` `"RhoO22"`; `P` option; `√γ`. ✓ chains; frame mismatch on D.
- **(119)** → `B^{α̂i}` `"B"` (T, need C); `√γ`. ✓; frame mismatch on B.
- **(117a)** → `E^{0̂}{}_i` = `"E"[[1]]` (T, need C); `α`. ✓; frame mismatch on E.
- **(117b)** → `B^{0̂i}` = `"B"[[1]]`; `√γ`. ✓; B^{0̂}=0 ⇒ frame-insensitive.
- **(117c)** → `B^{âk}` `"B"` (T slot k); `A^{â}{}_j` `"SpatialBlock"` (C col j); `ϵ`. ✓ chains; **the two sides live in different frames** (B in T, curl-of-A in C).

**Ownership-failure record:** none in the strict sense (no chain is broken; nothing is inferred). One **frame-attribute failure** per chain above, demonstrated from the stored `"Frame"` envelopes, not inferred.

---

## 5. Ownership Violations

**No reconstruction/duplicate-ownership violations.** Source inspection confirms Phase 4 never rebuilds `E,B,D,H,ρ,s,j,q,J,Q,A,ω,F,u`. `j^k` is consumed from `"FluxCurrent"`; `Q` from `DGREMExchangeTerm`; `tr D` is a trace of the consumed `D`; `β^{î}=A·β` is a contraction. The assembly-only claim of the Phase 4 report is **TRUE on the reconstruction axis**.

**One frame-ownership violation (OV-1).** The tetrad↔coordinate conversion is an owned operation — Architecture INV-1: *"Coordinate↔tetrad conversion happens only through the tetrad `A^{α̂}{}_μ`/inverse `A^μ{}_{α̂}`, at one declared boundary (the constitutive boundary, §10)."* The frozen constitutive boundary (`DGREMConstitutive.toTetradFrame[x, aUp] := x . aUp`) performs **only** the forward (coordinate→tetrad) leg, leaving all four fields in the tetrad frame. The **return** leg (tetrad→coordinate) required to place the evolved/flux variables in coordinate slots (§12) is performed by **no module**. Phase 4 neither consumes it nor flags the unmet dependency; it proceeds with tetrad-frame data. This is an ownership/dependency gap that Phase 4 silently absorbs rather than failing on (cf. Arch line 148: "incompatible frame returns `Failure[...]`, never a silently coerced result"; Arch line 390 failure mode: "silently bundling fields in mismatched frames").

---

## 6. Dependency Audit (Part C)

| Check | Result | Evidence |
|---|---|---|
| Context graph matches Arch §5.14/§5.15 | **PASS** | `BeginPackage` import lists match exactly; metric/tetrad consumed as data via keys/options, not imported |
| Siblings, no mutual import | **PASS** | Neither module imports the other; (83) couples them via the system passed as data |
| No circular dependency | **PASS** | No back-edge to any Phase 5 module; no cycle |
| No new frame-conversion helper inserted | **PASS (literally) / problematic** | `toCoordUpper`/`toCoordLower` absent (grep confirms). But the *required* conversion is therefore simply **absent**, not relocated |
| No reimplementation of Phase 1–3 math | **PASS** | §5 above |
| No duplicate equation ownership | **PASS** | (116)/(120)/(78)/(89)/(90)/(121) owned by MaxwellSystem; (77)/(119)/(117)/(83)/(82) by Constraints; disjoint |
| No reconstruction of `E,B,D,H,ρ,s,j,q,J,Q,A,ω,F,u` | **PASS** | §5 |
| **Frame-tag consistency across the assembly** | **FAIL** | tetrad-slot `E,B,D,H,s,j` contracted with coordinate `β^i`, `∂_i`, `√γ`; the `"Frame"` tags the consumed objects carry (`"Spatial"->"Tetrad"`) are never checked; equation terms have inconsistent slot frames |

Net: the dependency *graph* is clean; the dependency *semantics* (frame) are violated.

---

## 7. Equation-by-Equation Paper Compliance (Part D)

For each equation: Paper form (O22/B25) vs Frozen Definition (v1.0) vs Implementation (`.wl`). "Match?" judges the **algebraic template**; the **frame** column flags the slot-frame defect separately, since the template can be right while the frame is wrong.

| Eq | Paper form (O22/B25) | Definition (v1.0 §12) | Implementation | Template match? | Frame correct? |
|---|---|---|---|---|---|
| (116) | `∂_t A^{î}{}_i − ∂_i β^{î} = −αE^{î}{}_i − √γ ϵ_{ilk}β^l B^{îk}` (O22 116) | identical | `src116 = −α eF[[ih+1,i]] − sg Σ ϵ[i,l,k] β^l bF[[ih+1,k]]` (lines 116–118) | **Yes** | **No** — `eF,bF` tetrad slot, eq needs coord |
| (120) | `∂_t(√γ B^{α̂k}) + ∂_i[√γ(αϵ^{ijk}E^{α̂}{}_j − β^iB^{α̂k}+β^kB^{α̂i})]=0` (O22 120) | identical | `flux120` (lines 108–110), `DensityVar=sg bF`, `FluxSign=+1`, `Source=0` (line 141–143) | **Yes** | **No** |
| (78) | `∂_t(√γ D^{α̂k}) − ∂_i[√γ(αϵ^{kij}H^{α̂}{}_j+β^iD^{α̂k}−β^kD^{α̂i})] = −√γ(j^k+κJ^k)` (O22 78) | identical | `flux78` (lines 112–114), `src78=−sg(jCur+κ·0)` (line 120), `FluxSign=−1` (line 145) | **Yes** | **No** |
| (89) | `∂_t(√γρ_{α̂}) + ∂_i(√γ j^i_{α̂}) = −κ√γ Q_{α̂}` (O22 89) | identical | line 147–149: `DensityVar=sg rho`, `Flux=sg jCur`, `Source=−κ sg qExch` | **Yes** | **No** (on `j^i`) |
| (90) | `∂_t(√γP) + ∂_i(√γ J^i) = √γ Q` (O22 90) | identical | line 150–152: vacuum `P=0,J=0,Q=0` | **Yes** | n/a (trivial) |
| (121) | `∂_t√γ − ∂_i(√γβ^i) = −½ α√γ D^{k̂}{}_{k̂}` (O22 C5, **corrected −½**) | identical, `【v1.0 −½】` | line 153–155: `Source=−(1/2)α sg trD`, `FluxSign=−1` | **Yes — incl. corrected −½** | n/a (scalar) |
| (77) | `∂_i(√γ D^{α̂i}) − √γ(ρ_{α̂}+κP_{α̂}) = 0` (O22 77) | identical | line 90–91: `Σ ∂_i(sg dF[[a,i]]) − sg(rho+κ pVec)` | **Yes** | **No** (on `D`) |
| (119) | `∂_i(√γ B^{α̂i}) = 0` (O22 119) | identical | line 93: `Σ ∂_i(sg bF[[a,i]])` | **Yes** | **No** (on `B`) |
| (117a) | `E^{0̂}{}_i = ∂_i ln α` (O22 117) | identical | line 95: `eF[[1,i]] − ∂_i Log[α]` | **Yes** | **No** (on `E^{0̂}`) |
| (117b) | `√γ B^{0̂i} = 0` (O22 117) | identical | line 97: `sg bF[[1,i]]` | **Yes** | n/a (B^{0̂}=0) |
| (117c) | `√γ B^{âk} = ϵ^{ijk} ∂_i A^{â}{}_j` (O22 117, **√γ + symbol**, field label `â`) | identical, `【v1.0 √γ】` | line 99–101: `sg bF[[ah+1,k]] − Σ ϵ[i,j,k] ∂_i aBlock[[ah,j]]` | **Yes — incl. √γ & label split** | **No** — LHS `B` tetrad slot `k`, RHS curl in coord |

**Demonstrated equivalence vs assumed:** the algebraic templates were checked term-by-term against O22's printed forms and the v1.0 corrections (the `√γ` on (116)/(117c), the symbol-vs-tensor `ϵ` choice, the corrected `−1/2` in (121), the field-label/coordinate de-clash in (117c)). **All templates are correct.** The defect is uniformly the **frame of the field slots**, not the template. This is the cleanest possible diagnosis: the symbolic engine wrote the right equations and fed them the wrong-frame data.

---

## 8. Runtime Failure Analysis (Part E)

Root-cause classification options per the task: (1) verification bug, (2) assumption bug, (3) frame mismatch, (4) density-weight mismatch, (5) sign mismatch, (6) wrong equation, (7) wrong ownership, (8) wrong source term, (9) architecture violation. The kernel is the final authority; trace to the earliest source.

### 8.1 (120) Faraday — `(120)OK -> False`
Residual `{{0,0,−M √(r/(−2M+r)) cosθ}, 0, 0, 0}` (Out[38]).
- Not (1): the check correctly implements `∂_t(√γB)+∂_i(flux)`; verified against O22 (120) (lines 190–192).
- Not (4)/(5)/(6)/(8): template matches O22 verbatim (§7), `√γ` present, signs/source correct.
- **(3) frame mismatch / (9) architecture.** `√(r/(−2M+r)) = 1/√(1−2M/r) = A^r{}_{r̂}`; the lone surviving factor is exactly the tetrad leg that the missing tetrad→coordinate transform on `E^{α̂}{}_j`/`B^{α̂k}` would have supplied/removed. Earliest source: tetrad-frame `B,E` consumed without `A^{î}{}_μ` (lines 91, 108–110). **PROVEN BUG.**

### 8.2 (78) Ampère — `(78)OK -> False`
Residual is a rational expression in `M, r, θ` mixing `√(1−2M/r)`, `√(r/(−2M+r))`, `√(r(−2M+r))`, `(−2M+r)^{3/2}` (Out[38]). The simultaneous presence of `√(1−2M/r)` and its reciprocal `√(r/(−2M+r))` in a single residual is the definitive signature of one factor carrying `A^{r̂}{}_r` and another carrying `A^r{}_{r̂}` — i.e. an un-cancelled tetrad-leg ratio. Same earliest source: tetrad-frame `H,D,j` in `flux78`/`src78` (lines 91, 99, 112–120). **(3) frame mismatch. PROVEN BUG.**

### 8.3 (89) grav. energy-momentum — `(89)OK -> False`
Residual `{0, −M(2√(1−2M/r)+r)sinθ / √(r³(−2M+r)), M(−4M²−r²+M(√(1−2M/r)+4r))cosθ / (r(−2M+r)²), 0}` (Out[38]). The `0` in the `0̂` slot and nonzero in spatial field-label slots is consistent with the defect entering through the spatial current `j^i_{α̂}` (tetrad slot, divergenced with coordinate `∂_i`). `ρ_{α̂}` is a frame-invariant scalar, so the density term is clean; the failure is isolated to `∂_i(√γ j^i)`. **(3) frame mismatch (via `j^i` = `α s^i − β^i ρ`, `s` tetrad-frame). PROVEN BUG.**

### 8.4 (77) Gauss-electric — `GaussElectricOK -> False`
Residual `{(1+2√(1−2M/r)−r)sinθ / √(1−2M/r), 0, 0, 0}` (Out[40]). Only the `0̂` field-label slot survives, carrying a single `1/√(1−2M/r)=A^r{}_{r̂}` factor — the missing radial tetrad leg on `D^{0̂ r}`. `∂_i(√γ D^{α̂ i})` divergences a tetrad-slot `D` with coordinate `∂_i`. **(3) frame mismatch. PROVEN BUG.**

### 8.5 (119) Gauss-magnetic — `GaussMagneticOK -> False`
Residual `{0,0,0, √r(−r+√(r³(−2M+r))+M(3−2√(r(−2M+r))))cosθ / (−2M+r)^{3/2}}` (Out[40]). Nonzero only in the `φ̂` field-label slot; mixes `√(r³(−2M+r))` and `(−2M+r)^{3/2}` — again un-cancelled tetrad legs on `B^{α̂ i}`. **(3) frame mismatch. PROVEN BUG.**

### 8.6 (117a) Cartan scalar potential — `Cartan117aOK -> False`
Residual `{M(r/(2M−r)+√(−(r/(2M−r))))/r², 0, 0}` (Out[40]). Decompose the radial entry: `M·(r/(2M−r))/r² = −M/(r(r−2M)) = −∂_r ln α`, and `M·√(r/(r−2M))/r² = E_{stored}`. So residual `= E_{stored} − ∂_r ln α` with `E_{stored} = M/(r^{3/2}(r−2M)^{1/2})`. Now `∂_r ln α = M/(r(r−2M))` is the **coordinate** field `E^{0̂}{}_r`, while `E_{stored} = A^r{}_{r̂} · E^{0̂}{}_r = √(1−2M/r)·M/(r(r−2M))` is exactly the **tetrad** component `E^{0̂}{}_{r̂}`. The implementation compares the tetrad component against the coordinate gradient — a textbook frame mismatch, here proven by explicit decomposition. **(3) frame mismatch. PROVEN BUG.** (This equation was expected to hold *identically*; its failure is therefore especially diagnostic.)

### 8.7 (117c) Cartan curl — `Cartan117cOK -> False`
Residual `{{0,0,0},{0,0,−1−r sinθ},{−r(1+√(r/(−2M+r)))cosθ,(1+r)sinθ,0}}` (Out[40]). Here the LHS `√γ B^{âk}` carries a **tetrad** slot `k` while the RHS `ϵ^{ijk}∂_i A^{â}{}_j` is built from the **coordinate-column** `SpatialBlock` and coordinate `∂_i` — the two sides are in different frames by construction (the curl side is coordinate, the `B` side is tetrad). The mixed `1`, `r`, `√(r/(−2M+r))` factors confirm un-cancelled `A`-legs. **(3) frame mismatch. PROVEN BUG.**

### 8.8 (83) constraint propagation — `{0, ≠0, ≠0, 0}`
Out[41] returns `{0, [rational in M,r,θ with cos2θ], [rational with cosθ sinθ], 0}` instead of `{0,0,0,0}`. `(83)` is built from `C_a` (=(77)) and the `(78)` operator `F^i_a`, both consumed as data from the already-frame-broken constraint/evolution objects. The identity `∂_t(√(−g)C_a)+∂_i(√(−g)F^i_a)=0` holds only when (77) and (78) are the correct (coordinate-frame) operators; since both inherit the frame defect, their propagation does not close. **(3) frame mismatch, downstream of §8.4 and §8.2. PROVEN BUG (inherited).**

### 8.9 Earliest common source
All eight failures trace to a single earliest source: **`fields["E"|"B"|"D"|"H"]` and `charges["FluxCurrent"]` are tetrad-frame** (`DGREMFields.wl` line 148 `"Spatial" -> "Tetrad"`; `DGREMConstitutive.wl` line 82 `toTetradFrame`; `DGREMCharges.wl` line 85 `"Spatial" -> "Tetrad"`), and Phase 4 consumes them with **no** `A^{î}{}_μ` transform (`DGREMMaxwellSystem.wl`, `DGREMConstraints.wl` use `tet["SpatialBlock"]` and `foliation["Shift"]` only; `tet["AUp"]`/`tet["ADown"]` never referenced). Spec basis: Definitions §12 frame note; Resolution Report row "§12 — coordinate vs tetrad spatial slot"; Architecture INV-1; O22 state vector (coordinate slots) and the "laboratory frame → tetrad frame" passage.

---

## 9. Live Kernel Audit — Runtime Traceability Table

| Runtime Output ID | Equation | Residual (kernel) | Expected | Actual | Source module / lines | Root cause | Disposition | Evidence |
|---|---|---|---|---|---|---|---|---|
| Out[38] `(120)OK` | (120) | `{{0,0,−M√(r/(−2M+r))cosθ},0,0,0}` | 0 (on-shell) | ≠0 | MaxwellSystem 91,108–110,141 | Frame mismatch (B,E tetrad) | **PROVEN BUG** | §8.1; reciprocal `√` legs |
| Out[38] `(78)OK` | (78) | rational, mixes `√(1−2M/r)`,`√(r/(−2M+r))` | 0 | ≠0 | MaxwellSystem 91,99,112–120 | Frame mismatch (H,D,j) | **PROVEN BUG** | §8.2 |
| Out[38] `(89)OK` | (89) | `{0,≠0,≠0,0}` | 0 | ≠0 | MaxwellSystem 99,147–149 | Frame mismatch (j^i) | **PROVEN BUG** | §8.3 |
| Out[38] `(116)OK` | (116) | `{{0,0,0},…}` | 0 | 0 | MaxwellSystem 116–118 | (frame-insensitive: E^{î}{}_i=0, β=0) | PASS — non-exercising | §10 |
| Out[38] `(90)OK` | (90) | `{0,0,0,0}` | 0 | 0 | MaxwellSystem 150–152 | vacuum-trivial | PASS — non-exercising | §10 |
| Out[38] `(121)OK` | (121) | `0` | 0 | 0 | MaxwellSystem 153–155 | scalar/frame-invariant | PASS (coeff −½ correct) | §10 |
| Out[40] `GaussElectricOK` | (77) | `{(1+2√(1−2M/r)−r)sinθ/√(1−2M/r),0,0,0}` | 0 | ≠0 | Constraints 90–91 | Frame mismatch (D) | **PROVEN BUG** | §8.4 |
| Out[40] `GaussMagneticOK` | (119) | `{0,0,0,≠0}` | 0 | ≠0 | Constraints 93 | Frame mismatch (B) | **PROVEN BUG** | §8.5 |
| Out[40] `Cartan117aOK` | (117a) | `{M(r/(2M−r)+√(−(r/(2M−r))))/r²,0,0}` | 0 (identically) | ≠0 | Constraints 95 | Frame mismatch (E^{0̂}) — proven by decomposition | **PROVEN BUG** | §8.6 |
| Out[40] `Cartan117bOK` | (117b) | `{0,0,0}` | 0 | 0 | Constraints 97 | B^{0̂}=0, frame-insensitive | PASS — non-exercising | §10 |
| Out[40] `Cartan117cOK` | (117c) | `{{0,0,0},{0,0,−1−r sinθ},{…}}` | 0 | ≠0 | Constraints 99–101 | Frame mismatch (B vs curl-of-A) | **PROVEN BUG** | §8.7 |
| Out[41] `(83)` | (83) | `{0,≠0,≠0,0}` | `{0,0,0,0}` | ≠0 | Constraints 132–145 | Frame mismatch (inherited from 77,78) | **PROVEN BUG** | §8.8 |
| Out[48] FLRW (121) Source | (121) | `3a[t]²a'[t]` | `−½α√γ trD` exercised, trD≠0 | as expected | MaxwellSystem 153–155 | (freeze-condition probe; source only) | PASS (partial — see §11) | tr D≠0 produced |
| Out[49] FieldStrength regression | — | all-zero | 0 | 0 | frozen DGREMFieldStrength | n/a | PASS (frozen intact) | regression |
| Out[50] Constitutive regression | — | Trace/DSymmetry 0 | 0 | 0 | frozen DGREMConstitutive | n/a | PASS (frozen intact) | regression |

---

## 10. False Positives vs Genuine Errors (Part F)

For each failure: REAL MATHEMATICAL FAILURE or VERIFICATION ARTIFACT, with proof.

- **FullSimplify / branch artifact?** No. The residuals are manifestly nonzero rational/algebraic expressions under the stated domain (`M>0, r>2M, 0<θ<π`). The same assumption-aware `allZeroQ` pattern returns `True` for genuine zeros elsewhere (e.g. the tetrad invariant check reduces `√(1/(−2M+r))√(−2M+r)−1→0`; the (116),(121),(90),(117b) residuals reduce to exact 0). A square-root-branch artifact would have collapsed under the same machinery. **Not artifacts.**
- **Assumption-propagation artifact?** No. The system carries `MetricAssumptions`/`TetradAssumptions` forward (verified in `DGREMFields.wl` lines 136–137 and used in both check helpers); the failing residuals are nonzero *with* the assumptions applied.
- **Verification-script bug?** No. Both `DGREMEvolutionInvariantCheck` and `DGREMConstraintsInvariantCheck` were read line-by-line (MaxwellSystem 177–208; Constraints 148–161) and faithfully encode the O22 flux-balance and constraint forms. They are honest reporters of the assembled equations.
- **Are the *passes* false positives (correctness masking)?** Partly. (116) passes only because, in static vacuum, both sides vanish (`E^{î}{}_i=0`, `β=0`, `∂_t A=0`) — it does **not** exercise the frame factors. (90),(117b) pass by vacuum/zero-field triviality. (121) passes because its only non-trivial term is the **scalar, frame-invariant** trace `tr D`. So the four passing checks are **non-exercising**, not evidence of frame correctness. The FLRW `(121)` source probe (Out[48]) exercises `tr D ≠ 0` but only at the source level (a scalar), so it too is frame-insensitive.

**Verdict for Part F:** every kernel `False` is a **REAL MATHEMATICAL FAILURE** (frame mismatch); no verification artifacts; the kernel `True` results are real but **frame-non-exercising** and therefore cannot certify the defective sector.

---

## 11. Required Corrections

*(Documented per the task: identify, prove, document. No fix is implemented or designed here.)*

1. **C-1 (root, blocking).** The tetrad-frame fields `E,B,D,H` and current `s,j` are consumed into coordinate-slot equations (116),(120),(78),(89),(77),(119),(117a),(117c) without the tetrad↔coordinate transform mandated by Definitions §12, Resolution Report (§12 row), Architecture INV-1, and O22. Proven by source frame tags + kernel residuals (§8–§9). *Documented only.*
2. **C-2 (report defect).** `DGREM_Phase4_Report.md` §3.2 / Limitation #3 asserts the consumption is "consistent for the diagonal natural tetrads of the test spacetimes." This is **false**: Schwarzschild's diagonal tetrad is non-identity, and the kernel disproves the claim. The report's static "✅ statically audited" status for both modules is contradicted by runtime evidence.
3. **C-3 (freeze-condition gap).** The mandated `tr D ≠ 0` on-shell verification (Definitions §16/§18; Resolution Report freeze condition) is only **partially** met: the FLRW probe exercises the (121) *source*, but no FLRW on-shell evolution/constraint check was run, and the FLRW Cartesian tetrad (`a(t)·I`) is itself non-identity, so it would also exhibit C-1 if checked. The corrected `−½`/`+½` coefficients are not validated against a passing on-shell case.
4. **C-4 (recorded, non-blocking for vacuum).** `J^k` (eq 80) is not materialized in the frozen `DGREMChargeCurrentObject`; Phase 4 substitutes vacuum `0`. Correct for the audited baseline; becomes relevant only for non-vacuum and is already disclosed.

---

## 12. Risk Assessment

| Risk | Severity | Notes |
|---|---|---|
| Evolution/constraint equations numerically wrong for any non-identity tetrad | **Critical** | Affects every physically interesting spacetime (Schwarzschild, Kerr, RN, FLRW); only Cartesian-Minkowski-like cases would pass |
| Defect masked by static-vacuum "passes" | High | (116),(121),(90),(117b) green could be mis-read as partial success; they are non-exercising |
| Report asserts static correctness contradicted by kernel | High | Downstream Phase 5 (code generation / verification) would inherit and amplify the frame error |
| Frozen Phase 1–3 modules | Low | Regression checks (Out[49],[50]) confirm frozen objects intact; the defect is entirely in Phase 4's consumption, not in the frozen layer |
| Assembly/packaging scaffold | Low | State vector, flux/source templates, `−½` coefficient, `j^k`/`Q` consumption, sibling graph — all correct and reusable once the frame boundary is resolved |
| `J^k` vacuum stub | Low | Disclosed; correct for vacuum |

---

## 13. Final Verdict

**FAIL — BOTH.**

A single defect — the **omission of the tetrad→coordinate spatial-slot conversion** (via `A^{î}{}_μ`) at the evolution/constraint assembly boundary — manifests simultaneously as:

- an **architecture-compliance violation** (INV-1 / Definitions §12 / Resolution Report: conversion must occur at the declared boundary; the consumed objects' `"Spatial"->"Tetrad"` frame tags are ignored; tetrad-slot fields are silently contracted against coordinate `β^i`, `∂_i`, `√γ` — the "silently bundling fields in mismatched frames" failure mode), and
- a **mathematical error** (the kernel returns nonzero on-shell residuals for (120),(78),(89),(77),(119),(117a),(117c) and a non-closing (83) on the specification's designated primary unit test, vacuum Schwarzschild).

The runtime evidence is decisive and was treated as the final authority: static inspection of the equation templates suggested correctness (every template matches O22 and the v1.0 corrections), but the kernel residuals are nonzero and have been traced — by explicit decomposition for (117a) and by tetrad-leg signature for the rest — to the frame mismatch, not to any FullSimplify, assumption, sign, density-weight, source-term, or verification-script artifact. The discrepancy between "templates look right" and "kernel says nonzero" is fully explained by the missing frame conversion and is not ignored.

The assembly scaffolding is otherwise sound; the failure is specific, proven, and reproducible. Per the audit's mandate, the defect is **identified, proven, and documented — not repaired.**

---

*End of forensic audit. No code was generated, no module modified, no fix implemented.*
