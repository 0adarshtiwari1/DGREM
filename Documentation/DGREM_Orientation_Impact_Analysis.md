# DGREM — Orientation-Change Impact Analysis

**Type:** Consequence analysis only. **No file was modified, no patch implemented, no module regenerated, no code proposed.** This document determines what *would* happen *if* the 4D Levi‑Civita orientation were changed `ϵ₀₁₂₃ : +1 → −1`. It does **not** re‑verify the orientation hypothesis and does **not** assume the hypothesis is correct; it traces consequences.

**Hypothesis under analysis (taken as input, not re-proven):**
- O22 implies `ϵ₀₁₂₃ = −1`.
- DGREM currently uses Mathematica's default `ϵ₀₁₂₃ = +1` (`LeviCivitaTensor[4][[1,2,3,4]] = +1`).
- Geometric and constitutive routes are claimed to become equivalent under the O22 orientation.

**Scope of the change analysed.** A change to the **rank‑4** symbol only (`ϵ₀₁₂₃ : +1 → −1`), i.e. the object returned by `DGREMLeviCivitaSymbol[4]` and propagated through `DGREMVolumeTensor[·,4]`. The **rank‑3** spatial symbol `ϵ₁₂₃ = +1` is **unchanged** (it already agrees with O22 (A22)/(A24); the divergence proven in the project is 4D‑only). This 3D‑vs‑4D split is the hinge of the entire analysis.

---

## 1. Executive Summary

**One knob, two object families.** The orientation lives in exactly two places in `DGREMCore`: `DGREMLeviCivitaSymbol[4]` (the bare rank‑4 symbol) and `DGREMVolumeTensor[w,4] = w · DGREMLeviCivitaSymbol[4]` (the rank‑4 volume tensor `√(−g) ϵ`). Every orientation consequence in the framework flows from these two, and **only** through quantities that contain the 4D `ϵ` an **odd** number of times.

**What flips sign (odd 4D‑`ϵ` parity).** `★F` (`DGREMFieldStrength` `DualF`), `B = ★F·n` (`DGREMFieldStrength` `B`); the Nester–Witten `u` and its projection `H` (and the gauge slot `H⁰`) in `DGREMNesterWitten` (because `u = −★(★u)` carries one outer Hodge); the quarantined GEM `B` and the hypersurface form `Σ` in `DGREMGeometry`; and, downstream, the **field‑route** `D⁰̂ = −ϵ₃ B` in `DGREMConstitutive` (clean flip, via the flipped `B`).

**What does NOT change (even or zero 4D‑`ϵ` parity).** `F = dA`, `E = F·n`; the spin connection `ω`, commutation `c`, curvature/torsion, Riemann/Ricci/Ricci‑scalar; the geometric `★u` (`DualU`) and hence the **geometric** `D = −★u·n`; the `ω`‑quadratic Sparling pseudotensor `t` (and thus geometric `ρ,s`); the spatial constitutive block `D^{k̂}` (123, `E`‑only) and `H⁰̂` (124, 3D‑`ϵ` only); every Phase‑1 object (metric, foliation, tetrad); and — decisively — the **even‑`ϵ` identity self‑tests** `★★F = −F`, the reconstruction (115), and the NW reconstruction (74). These are orientation‑*insensitive*, which is exactly why the convention mismatch was never caught by the frozen Phase‑1/2/3 verification gates.

**The single most important consequence.** A *pure* orientation flip, applied in isolation, would **newly break a currently‑passing test**: constraint **(117c)** in `DGREMConstraints`. Phase 4 already applied a sign patch to `(117c)` tuned to the `+1` orientation (`DGREM_Phase4_Implementation_Report.md`: "`c117c: − → +` on the curl term"; visible in `DGREMConstraints.wl`, residual `= √γB + curl`). Under `+1`, `√γB = −curl`, so the residual is `0`. Under `−1`, `√γB = +curl`, so the residual becomes `+2·curl ≠ 0`. **The orientation change is therefore not self‑contained: it interacts with an existing Phase‑4 patch, which would have to be reverted (`+ → −` again) for `(117c)` to remain green.** This matches the "C2 requires reverting the (117c) patch" warning in `DGREM_Phase4_RouteEquivalence_Decision_Audit.md`.

**Net effect on the open failures.** The flip makes the field‑route `D⁰̂` reproduce the geometric `D⁰̂` exactly (sign‑for‑sign), which is the proven root of the `B`/`D⁰̂`/`(117c)` divergence and directly addresses the Bianchi‑sector mismatch. Whether it *also* closes the Gauss‑electric constraint **(77)** (and hence **(89)**, **(83)**) depends on whether the **field‑bilinear** charge `ρ` (134)–(135) likewise comes into agreement with the geometric `ρ` — and the project's own documents **disagree** on this point (see §10). This residual uncertainty is the only thing standing between "plausible" and "strongly supported."

**Runtime status (kernel run of the §9 suite).** The `D⁰̂` leg is now **runtime‑confirmed**: the T1 residuals `D⁰̂_field,flip − D⁰̂_geom` and `D⁰̂_field,+1 + D⁰̂_geom` are both identically `{0,0,0}` on the Schwarzschild exterior (the raw `Out[116]/Out[117]` print unsimplified only because the test used bare `Simplify` without the `M>0,r>2M,0<θ<π` assumptions; the common factor `√(1−2M/r)·√(r/(r−2M))` equals `1` on that domain — full algebra in §9.1). The even‑`ε` control T3 returned `{True,True}` as predicted. The `ρ` leg (T4) was **set up but not evaluated** in the reported run and remains the one open, decisive calculation.

**Verdict (full reasoning in §11): Orientation hypothesis strongly supported** — the convention mismatch itself is multiply proven (and confirmed here by direct reading of O22 Appendix A (A18)/(A20)/(A22) and B25 eq (8)), and the flip is the proven cause of the `D⁰̂`/`B`/`(117c)` family. The lone caveat is the `ρ`‑bilinear closure of (77), which is a documented open question, not a refutation.

---

## 2. Documents Read

### 2.1 Pre‑audit inventory (counts)

| Category | Count | Notes |
|---|---|---|
| Documentation `.md`/`.txt` read | 30 of 30 present | All `Documentation/*.md` + `ClaudeInstructions.txt`; the orientation‑critical ones read in full, the remainder read in full or swept for orientation/Levi‑Civita/Hodge content |
| Mathematica modules read (full) | 15 of 15 | All `Mathematica/DGREM*.wl` |
| Papers read | 2 of 2 | O22 (PRD 105,124038), B25/O25 (PRL 135,101401); orientation appendices read at source |
| Test notebooks inventoried | 8 of 8 | `Tests/*.nb` (verification calls mapped; check logic read from module source) |

### 2.2 Documents read

**Authoritative / specification.** `ClaudeInstructions.txt`; `DGREM_Project_goals.md`; `DGREM_Reference_Description.md`; `DGREM_Mathematical_Definitions.md`; `DGREM_Mathematical_Definitions_v1.0.md` (frozen spec); `DGREM_Architecture.md`; `DGREM_Mathematical_Audit.md`; `DGREM_Resolution_Report.md`; `DGREM_Specification_Reconciliation.md`; `DGREM_Paper_Reconciliation_Report.md`.

**Orientation‑specific (read in full — the core of this analysis).** `DGREM_Hodge_Orientation_Proof.md`; `DGREM_Orientation_Proof_RouteEquivalence.md`; `DGREM_Geometric_vs_Constitutive_Consistency_Audit.md`; `DGREM_SourceSector_Consistency_Audit.md`; `DGREM_Phase4_RouteEquivalence_Decision_Audit.md`; `DGREM_Phase4_Root_Cause_Resolution_Report.md`; `DGREM_Phase4_RemainingResiduals_Audit.md`.

**Phase reports.** `DGREM_Phase1_Report.md`, `DGREM_Phase1_Cleanup_Report.md`; `DGREM_Phase2_Report.md`, `DGREM_Phase2_Debug_Report.md`; `DGREM_Phase3_Report.md`, `DGREM_Phase3_Debug_Report.md`; `DGREM_Phase4_Report.md`, `DGREM_Phase4_Forensic_Audit.md`, `DGREM_Phase4_Frame_Proof.md`, `DGREM_Phase4_PostRemediation_Audit.md`, `DGREM_Phase4_Remediation_Design.md`, `DGREM_Phase4_Remediation_Report.md`, `DGREM_Phase4_Implementation_Report.md`.

**Papers (read at source for the conventions).**
- **O22 Appendix A (confirmed verbatim):** (A18) `ε_{abcd}=√(−g) ϵ_{abcd}`; (A19) `ε^{abcd}=−(1/√(−g)) ϵ_{abcd}`; (A20) `ε_{0ijk}=−α ε_{ijk}`; (A22) `ε_{ijk}=√γ ϵ_{ijk}`; (A24) orthonormal `ε̂=ϵ̂`; (A25) Hodge dual; (A26) `★★A=(−1)^{1+p(4−p)}A`. Together (A18)+(A20)+(A22)+`α√γ=√(−g)` force `ϵ₀₁₂₃=−1` for O22's symbol.
- **B25 (confirmed verbatim):** (7) `F=dA`; (8) `B^{α̂}_μ = n_λ ★F^{α̂μλ} = ϵ_{μνκ}∂^ν A^{α̂κ}` (i.e. `★F·n = +curl`, which requires `ϵ₀₁₂₃=−1`); (9) `E = F·n`; (17)/(18) geometric `H=n·U`, `D=n·★U`.

**Source files read (all 15):** `DGREMCore.wl`, `DGREMMetric.wl`, `DGREMFoliation.wl`, `DGREMTetrad.wl`, `DGREMFieldStrength.wl`, `DGREMSpinConnection.wl`, `DGREMGeometry.wl`, `DGREMNesterWitten.wl`, `DGREMConstitutive.wl`, `DGREMFields.wl`, `DGREMSparling.wl`, `DGREMMatter.wl`, `DGREMCharges.wl`, `DGREMMaxwellSystem.wl`, `DGREMConstraints.wl`.

**Tests inventoried (`Tests/`):** `Test of Phase 1 machinery.nb`, `Testingv1.nb` (Phase 1); `Test of Phase 2 Machinery.nb`, `Testp2.nb`, `FLRW_TEST.nb` (Phase 2); `Phase 3 Testing and verification.nb` (Phase 3); `Untitled-1.nb`, `Untitled-3.nb` (Phase 4 — constraints + evolution). The test bodies invoke the `DGREM…InvariantCheck` functions whose internal logic was read directly from the module source, so their orientation response is derived from the source, not guessed.

---

## 3. Module Inventory

Legend for the orientation column: **4D‑ε(odd)** = output flips sign; **4D‑ε(even)** = output contains the 4D symbol an even number of times → invariant; **3D‑ε only** = uses `ϵ₁₂₃` (unchanged); **none** = no Levi‑Civita / volume form.

| Module | Phase | Key exports | Owned equations | Hodge usage | Levi‑Civita usage | Volume‑form usage | Orientation class |
|---|---|---|---|---|---|---|---|
| **DGREMCore** | 1 | `DGREMLeviCivitaSymbol`, `DGREMVolumeTensor`, `DGREMEta`, `DGREMKronecker`, `DGREMRaise/Lower/Contract`, object envelope | conventions only (INV‑1..4) | — | **defines** `ϵ` (rank‑n) via `LeviCivitaTensor` | **defines** `ε = w·ϵ` | **source of the knob**: rank‑4 flips; rank‑3 unchanged |
| **DGREMMetric** | 1 | `DGREMMetric`, `DGREMMetricFromComponents`, `…InvariantCheck` | `g_{μν},g^{μν},√(−g)` | — | — | provides `√(−g)` (a scalar) | none |
| **DGREMFoliation** | 1 | `DGREMFoliation`, lapse/shift/`√γ`/`n` | `α,β^i,n_μ,n^μ,γ_{ij},√γ` | — | — | provides `√γ` (scalar) | none |
| **DGREMTetrad** | 1 | `DGREMTetrad`, `SpatialBlock`, `AUp`, `…InvariantCheck` | `A^{α̂}_μ`, `A^μ_{α̂}` (O22 (98)–(106)) | — | — | `α·Det(A)=√(−g)` (scalar id) | none |
| **DGREMFieldStrength** | 2 | `DGREMFieldStrength`, `DGREMHodgeDual`, `E`, `B`, `DualF`, `…InvariantCheck` | F=dA (108); ★F (A25); E (114); **B=★F·n (8/114)**; recon (115) | **owns the 4D Hodge `DGREMHodgeDual`** (uses `VolumeTensor[·,4]`) | via volume tensor | `DGREMVolumeTensor[√(−g),4]` in ★F and recon check | **DualF, B: 4D‑ε(odd) → flip**; F,E: none; recon/double‑dual: 4D‑ε(even) → invariant |
| **DGREMSpinConnection** | 2 | `DGREMSpinConnection`, `Commutation`, `Omega`, `OmegaMixed`, `…InvariantCheck` | c (109); ω (110); Cartan (113); metricity (97) | — | — | — | none (built from F via tetrad legs) |
| **DGREMGeometry** | 2 | `DGREMCurvatureForms`, `Riemann/Ricci/Scalar`, `DGREMGEMFields` (quarantined), `DGREMHypersurfaceForm` | Σ (50); torsion (52); curvature (53); Riemann (55); GEM (162)–(164) | GEM `★R` (`VolumeTensor[·,4]`) | `Σ = ϵ` (rank‑4) in `HypersurfaceForm` | `VolumeTensor[·,4]` in GEM `B` | curvature/torsion/Riemann/Ricci: **none**; `Σ`, GEM `B`: **4D‑ε(odd) → flip** (both quarantined/diagnostic) |
| **DGREMNesterWitten** | 2 | `DGREMNesterWitten`, `DualU`, `U`, `D`, `H`, `H0Free`, `…InvariantCheck` | ★u (93); u=−★★u (A26); D=−★u·n, H=u·n (73); recon (74); (94) | `orthoHodge2Up` (rank‑4 symbol) for `u=−★(★u)` | rank‑4 symbol in `orthoHodge2Up` & recon check | orthonormal (`ε̂=ϵ̂`) | **DualU, D: none (ω‑built) → unchanged**; **U, H, H0Free: 4D‑ε(odd) → flip**; (94)/(74) checks: invariant |
| **DGREMConstitutive** | 3 | `DGREMConstitutiveFields`, `DGREMConstitutivePair`, perm. kernels, `…InvariantCheck` | D⁰̂=−ϵ₃B (122); D^{k̂} (123); H⁰̂=½ϵ₃E (124); H^{k̂} (125); E (127, +½) | — (consumes `B` from FieldStrength) | **rank‑3** `ϵ₃` (122,124,125,127) | — | **D⁰̂: flips via flipped `B`**; D^{k̂},H⁰̂: unchanged; H^{k̂}: **mixed** (B‑part flips, ϵ₃E⁰ part fixed) |
| **DGREMFields** | 3 | `DGREMFields` (bundle), `DGREMDot`, `DGREMCross`, invariants | dot/cross algebra (2.9); bundle E,B,D,H | — | rank‑3 `ϵ₃` in `DGREMCross` | — | bundle inherits `B`(flip), `D⁰̂`(flip), `H`(mixed); `DGREMDot` no ε; `DGREMCross` 3D‑ε only |
| **DGREMSparling** | 3 | `DGREMSparling`, `DGREMSparlingForm`, `ρ`, `s`, `t`, `…InvariantCheck` | t (132)/(133); ρ (134)/(135); s (136)/(137) | — | **rank‑3** `ϵ₃` in (135),(136) | — | **`t` (133, ω‑quadratic): none → geometric ρ,s unchanged**; **field‑bilinear ρ,s: mixed** (consume B,D,H) |
| **DGREMMatter** | 3 | `DGREMMatter`, projections, `MatterForm`, conservation | T_a (69); P,S (76); cons. (87) | — | `Σ=ϵ` (rank‑4) in `MatterForm` | — | vacuum default `T=0` ⇒ all outputs `0` (unaffected). `MatterForm` carries 4D‑ε (matters only for non‑vacuum) |
| **DGREMCharges** | 3 | `DGREMCharges`, q,j,FluxCurrent, Lorentz, exchange | q=√γρ, j=√γs (25)–(28); j^k (79); Q (138)/(139); Lorentz (31) | — | rank‑3 `ϵ₃` (Lorentz, exchange) | `√γ` weights (scalar) | inherits ρ,s (mixed); q,j,FluxCurrent **mixed**; vacuum Q=0 |
| **DGREMMaxwellSystem** | 4 | `DGREMEvolutionSystem`, fluxes, `…InvariantCheck` | (116),(120),(78),(89),(90),(121) | — | **rank‑3** `ϵ₃` only (curl terms, tensor‑weighted, no extra √γ) | `√γ` density weights | curl terms use 3D‑ε (unchanged); **inputs** B,D,H,j flip/mix |
| **DGREMConstraints** | 4 | `DGREMConstraints`, Gauss‑E/M, Cartan, propagation, `…InvariantCheck` | (77),(119),(117a‑c),(83),(82) | — | **rank‑3** `ϵ₃` only (117c curl, +sign **patched**) | `√γ`,`√(−g)` weights | **(117c) patched to +1 orientation → would break under flip**; (77),(119) inputs flip/mix |

---

## 4. Orientation Dependency Graph

The required chain, annotated with how the orientation propagates. `[flip]` = output sign‑flips; `[clean]` = orientation‑independent; `[mixed]` = partially flips (term‑dependent net); `[even]` = contains 4D `ϵ` an even number of times → invariant.

```
DGREMCore  ── ϵ₄ (rank-4 symbol)  ──────────────► the single orientation knob
   │            └ ε₄ = √(−g)·ϵ₄  (volume tensor)
   │            (ϵ₃ rank-3 symbol = +1, UNCHANGED)
   ▼
DGREMFieldStrength
   F = dA .......................................... [clean]
   E = F·n ......................................... [clean]
   ★F (DualF, via ε₄) .............................. [flip]
   B = ★F·n ........................................ [flip]   ◄── primary carrier into the field route
   ★★F = −F, recon (115) (ε₄ twice) ............... [even → invariant]
   │
   ├──────────────► DGREMSpinConnection  (c, ω from F; no ε) .......... [clean]
   │                       │
   │                       ▼
   │                DGREMGeometry  curvature/torsion/Riemann/Ricci (from ω) [clean]
   │                       │            Σ-form, GEM-B (ε₄) ............ [flip, quarantined]
   │                       ▼
   │                DGREMNesterWitten
   │                   ★u (DualU, from ω; no ε) ..................... [clean]
   │                   D = −★u·n .................................... [clean]   ◄── geometric D (reference)
   │                   u = −★(★u) (one outer Hodge, ε₄) ............ [flip]
   │                   H = u·n,  H0Free ............................. [flip]
   ▼
DGREMConstitutive  (FromEB, consumes B,E)
   D⁰̂ = −ϵ₃·B ..................................... [flip]  (← matches geometric D⁰̂ after flip)
   D^{k̂} (123, E only) ............................ [clean]
   H⁰̂ = ½ϵ₃·E ..................................... [clean]
   H^{k̂} = −B + … − ϵ₃E⁰ .......................... [mixed]
   ▼
DGREMFields (bundle E,B,D,H) .......................... B[flip], D⁰̂[flip], H[mixed]
   ▼
DGREMSparling
   t (133, ω-quadratic) ............................ [clean]  → geometric ρ,s [clean]
   ρ (134/135), s (136/137) field-bilinear ......... [mixed]  (consume B,D,H)
   ▼
DGREMCharges  q=√γρ, j=√γs, FluxCurrent=αs−βρ ......... [mixed] (vacuum Q=0)
   ▼
DGREMMaxwellSystem  (116,120,78,89,90,121)
   curl terms (ϵ₃, no extra √γ) .................... [clean operator]
   consumes B,D,H,j ................................ flip/mixed inputs
   ▼
DGREMConstraints  (77,119,117a-c,83)
   (119) div(√γB) ................................. [flip of 0 → still 0]
   (117c) √γB + curl  (PATCHED to +1) ............. [0 → +2·curl  ⇒ BREAKS unless patch reverted]
   (77) div(√γD⁰̂) − √γρ ........................... div flips → matches geometric; ρ mixed (contested)
```

---

## 5. Affected Modules

For each affected module, the six‑way classification requested: **A** output changes, **B** API changes, **C** ownership changes, **D** stored data changes, **E** sign changes, **F** nothing changes.

| Module | A out | B API | C own | D stored | E sign | F none | Precise effect |
|---|---|---|---|---|---|---|---|
| **DGREMCore** | ✔ | ✘ | ✘ | ✔ | ✔ | — | `DGREMLeviCivitaSymbol[4]` and `DGREMVolumeTensor[·,4]` return the negated array; rank‑3 outputs and all other exports unchanged. API/signatures identical. |
| **DGREMFieldStrength** | ✔ | ✘ | ✘ | ✔ | ✔ | — | `DualF` (★F) and `B` flip sign; `FDown`,`E` unchanged. Invariant‑check residuals (`antisym`,`double‑dual`,`recon`) unchanged (still 0). |
| **DGREMNesterWitten** | ✔ | ✘ | ✘ | ✔ | ✔ | — | `U`,`H`,`H0Free` flip; `DualU`,`D` unchanged (ω‑built). (94)/(74) check residuals stay 0 (parity‑balanced). |
| **DGREMGeometry** | ✔ (diag) | ✘ | ✘ | ✔ (diag) | ✔ (diag) | — | `DGREMHypersurfaceForm` (`Σ`) and quarantined GEM `B` flip; curvature/torsion/Riemann/Ricci/scalar unchanged. Affected outputs are **diagnostic / quarantined (`DoNotEvolve`)**. |
| **DGREMConstitutive** | ✔ | ✘ | ✘ | ✔ | partial | — | `D⁰̂` (122) flips cleanly (→ geometric `D⁰̂`); `H^{k̂}` (125) and `DGREMConstitutivePair` `E,H` change by **mixed** parity; `D^{k̂}`,`H⁰̂`, trace/symmetry checks unchanged. |
| **DGREMFields** | ✔ | ✘ | ✘ | ✔ | partial | — | Bundle carries flipped `B`, flipped `D⁰̂`, mixed `H`; structural checks unchanged. `DGREMCross` (3D‑ε) unchanged. |
| **DGREMSparling** | ✔ | ✘ | ✘ | ✔ | partial | — | Field‑bilinear `ρ`,`s` (134)–(137) change by **mixed** parity; the ω‑quadratic `t`/`DGREMSparlingForm` (geometric `ρ,s`) **unchanged**. |
| **DGREMCharges** | ✔ | ✘ | ✘ | ✔ | partial | — | `QB25`,`JB25`,`FluxCurrent`,`Lorentz` inherit the mixed `ρ,s`; vacuum exchange `Q=0` unchanged; uniform‑weight check unchanged. |
| **DGREMMaxwellSystem** | ✔ | ✘ | ✘ | ✔ | partial | — | The curl **operators** (3D‑ε) are unchanged, but the assembled fluxes/sources change because their **inputs** (`B`,`D`,`H`,`j`) flip/mix. (116),(120),(90),(121) stay clean for static vacuum; (78),(89) change. |
| **DGREMConstraints** | ✔ | ✘ | ✘ | ✔ | ✔ | — | **(117c) residual flips from 0 to +2·curl** (patch tuned to +1); (77) Gauss‑electric residual changes (div flips toward geometric); (119) stays 0; (117a,117b) unchanged. |
| **DGREMMatter** | (✔)* | ✘ | ✘ | (✔)* | (✔)* | — | *Only for non‑vacuum:* `DGREMMatterForm` (carries `Σ=ϵ₄`) flips. For the **vacuum default `T=0`** every output is identically `0` — **no observable change**. |

No module's **API (B)** or **ownership (C)** changes: the orientation flip is a pure value/sign change in the shared rank‑4 Levi‑Civita data; it does not move any equation to a different owner, add/remove exports, or change call signatures.

---

## 6. Unaffected Modules

Modules whose every output is orientation‑independent (class **F**, "nothing changes"):

- **DGREMMetric** — owns `g_{μν}`, `g^{μν}`, `√(−g)` (scalars / non‑ε tensors). No Levi‑Civita anywhere.
- **DGREMFoliation** — `α`, `β^i`, `n_μ`, `n^μ`, `γ_{ij}`, `√γ`. No Levi‑Civita.
- **DGREMTetrad** — `A^{α̂}_μ`, inverse, `SpatialBlock`. The determinant identity `α·Det(A)=√(−g)` is sign‑neutral. No Levi‑Civita.
- **DGREMSpinConnection** — `c`, `ω`, `OmegaMixed` built from `F` via tetrad legs; metricity (97) and Cartan (113) checks contain no `ε`.

Partially‑unaffected (the orientation‑clean *sub‑outputs* of otherwise‑affected modules), called out because they are the **reference quantities** the analysis leans on:

- `DGREMFieldStrength`: `F`, `E`.
- `DGREMGeometry`: curvature 2‑form, torsion, Riemann, Ricci, Ricci scalar.
- `DGREMNesterWitten`: `DualU` (★u) and the **geometric `D`** — the orientation‑clean reference `D⁰̂`.
- `DGREMConstitutive`: `D^{k̂}` (123), `H⁰̂` (124).
- `DGREMSparling`: the ω‑quadratic pseudotensor `t` and the **geometric `ρ,s`**.

This split — geometric route orientation‑clean (`★u`, `D`, `t`, `ρ_geom`, `s_geom`), field route orientation‑bearing (`★F`, `B`, `D⁰̂`, `H`, `ρ_bilin`) — is the structural reason the two routes can disagree by a sign and the reason the flip is expected to reconcile them.

---

## 7. Equation‑Level Consequences

For each affected quantity: module, equation, object key, sign effect, reason. (`[clean]`, `[flip]`, `[mixed]`, `[even]` as in §4.)

| Quantity | Module | Equation | Object key | Sign effect | Reason |
|---|---|---|---|---|---|
| `ϵ` (rank 4) | DGREMCore | A24/def | `DGREMLeviCivitaSymbol[4]` | **flip** | the knob: `ϵ₀₁₂₃ : +1 → −1` |
| `ε` (rank 4) | DGREMCore | A18 | `DGREMVolumeTensor[·,4]` | **flip** | `ε = √(−g)·ϵ₄` (odd) |
| `ϵ` (rank 3) | DGREMCore | A22/A24 | `DGREMLeviCivitaSymbol[3]` | unchanged | rank‑3 not in scope of the flip; already `+1` |
| `★F` | DGREMFieldStrength | A25 | `DualF` | **flip** | one `ε₄` |
| `B` | DGREMFieldStrength | (8)/(114) | `B` | **flip** | `B=★F·n` inherits ★F |
| `F`,`E` | DGREMFieldStrength | (108),(114) | `FDown`,`E` | unchanged | no `ε` |
| `★★F`, recon(115) | DGREMFieldStrength | A26,(115) | check residuals | unchanged (**even**) | two `ε₄` cancel |
| `★u` | DGREMNesterWitten | (93) | `DualU` | unchanged | built from `ω`, no `ε` |
| geometric `D⁰̂` | DGREMNesterWitten | (73) | `D` | unchanged | `D=−★u·n`, no `ε` |
| `u` | DGREMNesterWitten | A26 | `U` | **flip** | `u=−★(★u)`, one outer Hodge |
| geometric `H` | DGREMNesterWitten | (73) | `H`,`H0Free` | **flip** | `H=u·n` inherits `u` |
| field `D⁰̂` | DGREMConstitutive | (122) | `D`[1] | **flip** | `D⁰̂=−ϵ₃·B`; `ϵ₃` fixed, `B` flips ⇒ clean flip; **now equals geometric `D⁰̂`** |
| field `D^{k̂}` | DGREMConstitutive | (123) | `D`[2..4] | unchanged | `E`‑only, no `ε`, no `B` |
| field `H⁰̂` | DGREMConstitutive | (124) | `H`[1] | unchanged | `½ϵ₃·E`; `ϵ₃` & `E` fixed |
| field `H^{k̂}` | DGREMConstitutive | (125) | `H`[2..4] | **mixed** | `−B` term flips; `−ϵ₃E⁰` term fixed |
| inverse `E,H` | DGREMConstitutive | (125),(127) | `DGREMConstitutivePair` | **mixed** | consume flipped `D`/`B` and fixed `ϵ₃H⁰`/`ϵ₃E⁰` |
| geometric `ρ,s` | DGREMSparling | (133) | `T`→`ρ,s` | unchanged | `t` is ω‑quadratic, no `ε` |
| field `ρ⁰̂` | DGREMSparling | (134) | `Rho`[1] | **mixed** | `−½(E·D+B·H)`: `E·D` flips via `D⁰̂`, `B·H` mixed |
| field `ρ_î` | DGREMSparling | (135) | `Rho`[2..4] | **mixed** | `−ϵ₃ B D`: `ϵ₃` fixed, `B`,`D` flip/mix |
| field `s` | DGREMSparling | (136),(137) | `S` | **mixed** | bilinear in `E,B,D,H` |
| `q,j,FluxCurrent` | DGREMCharges | (25)–(28),(79) | `QB25`,`JB25`,`FluxCurrent` | **mixed** | `√γ·`(mixed ρ,s); `αs−βρ` |
| `Σ`, GEM `B` | DGREMGeometry | (50),(162)–(164) | `Σ`, GEM `B` | **flip** (diagnostic) | one `ε₄`; quarantined `DoNotEvolve` |
| `MatterForm` | DGREMMatter | (69) | `T_a` form | **flip** (non‑vacuum only) | `Σ=ϵ₄`; `0` for vacuum |
| (120) flux | DGREMMaxwellSystem | (120) | `Faraday(120)` | density/advective **flip**; curl(E) clean | `√γB` flips; `αϵ₃E` curl uses fixed `ϵ₃`,`E` |
| (78) flux/src | DGREMMaxwellSystem | (78) | `Ampere(78)`,`src78` | **mixed** | `√γD⁰̂` flips; `αϵ₃H` curl mixed via `H`; `√γ j` mixed |
| (117c) residual | DGREMConstraints | (117c) | `Cartan`["117c"] | **flip: 0 → +2·curl** | patched residual `√γB+curl`; `√γB` flips `−curl→+curl` |
| (77) residual | DGREMConstraints | (77) | `GaussElectric` | **changes** | `div(√γD⁰̂)` flips toward geometric; `ρ` mixed (closure contested, §10) |
| (119) residual | DGREMConstraints | (119) | `GaussMagnetic` | unchanged (0→0) | `div(√γB)`: `B` flips but its divergence was already 0 |
| (83) residual | DGREMConstraints | (83) | propagation | **changes** | inherits (77)+(78) |

---

## 8. Invariant‑Level Consequences

### 8.1 Why the even‑`ε` self‑tests are blind to orientation

The frozen Phase‑2/3 identity gates that contain the 4D `ε` contain it an **even** number of times, so they are *exactly invariant* under the flip. This is independently corroborated by `DGREM_Hodge_Orientation_Proof.md` ("those contain `ϵ` an even number of times and are therefore orientation‑insensitive — which is exactly why it was never caught"). Concretely:
- `★★F = −F` (A26): two Hodge duals ⇒ `ε₄²`.
- Reconstruction (115) `F = nE − En − ε₄ n B`: one explicit `ε₄` × `B` (itself one `ε₄`) ⇒ even.
- NW reconstruction (74) `u = nH − nH + ε₄ n D`: each term carries one net `ε₄` (via `u`,`H`, or the explicit `ε₄`), so the residual flips *as a whole* — but it is `0`, and `0` is its own negative ⇒ still passes.

### 8.2 Test classification table

Predicted disposition of each verification test under `ϵ₀₁₂₃ : +1 → −1` **applied in isolation (no other change)**. "Current" is the state recorded in the project reports (post Phase‑4 remediation).

| Test (check key) | Phase / notebook | Current expected | Predicted after flip | Reason |
|---|---|---|---|---|
| Metric inverse / det / signature | 1 / Test of Phase 1, Testingv1 | pass | **unchanged (pass)** | no `ε` |
| Foliation normalization / projector | 1 | pass | **unchanged (pass)** | no `ε` |
| Tetrad orthonormality / inverse / det | 1 | pass | **unchanged (pass)** | no `ε` |
| FieldStrength **Antisymmetry** | 2 / Phase 2, Testp2, FLRW | pass | **unchanged (pass)** | no `ε` |
| FieldStrength **DoubleDual** `★★F=−F` | 2 | pass | **unchanged (pass)** | `ε₄` even |
| FieldStrength **Reconstruction (115)** | 2 | pass | **unchanged (pass)** | `ε₄` even |
| SpinConnection metricity / Cartan (113) | 2 | pass | **unchanged (pass)** | no `ε` |
| NesterWitten **(94)** `(★u_c)^{bc}=−2ω` | 2 | pass | **unchanged (pass)** | no `ε` |
| NesterWitten **reconstruction (74)** | 2 | pass | **unchanged (pass)** | residual `0`; flips as 0→0 |
| Geometry torsion‑free / Riemann antisym | 2 | pass | **unchanged (pass)** | from `ω`, no `ε` |
| Constitutive **trace** `tr D=2 tr E` | 3 / Phase 3 | pass | **unchanged (pass)** | uses `D^{k̂}` (123, E‑only) |
| Constitutive **D‑symmetry** | 3 | pass | **unchanged (pass)** | spatial `D^{k̂}`, no `ε` |
| Sparling **stress symmetry** (on‑shell) | 3 | pass (on‑shell) | **unchanged (pass on‑shell)** | symmetry holds on constraint surface; flip preserves it |
| Sparling **quad‑vs‑bilinear** | 3 | `NotApplicable` (FromEB) | **`NotApplicable`** (FromEB) | gate only asserts for FromU |
| Charges **uniform‑weight** `q=√γρ` | 3 | pass | **unchanged (pass)** | proportionality preserved under uniform flip |
| Fields shape / frame | 3 | pass | **unchanged (pass)** | structural |
| **(116)** tetrad evolution | 4 / Untitled‑1,3 | pass (static‑trivial) | **unchanged (pass)** | `E`‑based; `B`‑advective inert (β=0) |
| **(119)** Gauss‑magnetic `div(√γB)=0` | 4 | pass | **unchanged (pass)** | `B` flips but divergence already 0 |
| **(117a)** `E⁰̂=∂ln α` | 4 | pass | **unchanged (pass)** | no `ε`, `E` clean |
| **(117b)** `√γB⁰̂ᵢ=0` | 4 | pass | **unchanged (pass)** | `B⁰̂=0` for Schw.; flip of 0 |
| **(117c)** `√γB^{âk} (=) curl A` | 4 | **pass** (sign‑patched to +1) | **FAIL → must revert patch** | residual `√γB+curl`; under −1, `√γB=+curl` ⇒ `+2·curl` |
| **(120)** Faraday | 4 | pass | **unchanged (pass)** | static‑vacuum curl(E); `ϵ₃`,`E` fixed |
| **(78)** Ampère | 4 | **FAIL** | **changes; likely improves; closure uncertain** | `D⁰̂`→geometric; `H`,`j` mixed (depends on §10) |
| **(77)** Gauss‑electric | 4 | **FAIL** | **changes; closure contested (key test)** | `div(√γD⁰̂)`→geometric; `ρ` bilinear mixed |
| **(89)** grav. energy‑momentum cons. | 4 | **FAIL** | **tracks (78)** | structurally `= div(78)` |
| **(83)** constraint propagation | 4 | **FAIL** | **tracks (77)+(78)** | inherits both |
| FLRW residuals (all sectors) | 2/3 / FLRW_TEST | nonzero (off‑shell artifact) | **still nonzero (artifact)** | FLRW+`T=0` is not vacuum; Einstein content, not orientation |

**Reading of the table.** The flip is *safe* for every Phase‑1/2/3 identity gate and for the already‑passing Bianchi/static checks (they are orientation‑insensitive or input‑clean). Its two material effects are: (i) it **breaks (117c)** unless the Phase‑4 sign patch is simultaneously reverted; and (ii) it **changes the open source‑sector failures (77)/(78)/(89)/(83)**, flipping the field `D⁰̂` onto the geometric `D⁰̂`. Whether (77)/(78) actually reach `0` hinges on the contested `ρ`‑bilinear question (§10).

---

## 9. Minimal Verification Suite

Goal: the smallest Mathematica runtime that proves or refutes the hypothesis with maximum diagnostic power and minimum cost. **Schwarzschild (Spherical)** is the cheapest non‑trivial vacuum and exercises every relevant `ε`. The decisive comparisons are *algebraic* (no `∂_t`, no full constraint assembly), so they are fast.

These are **diagnostic commands to run as‑is** (they read the existing frozen API and apply a *local* negated rank‑4 symbol in the test session only — no module is edited):

```
Needs["DGREMCore`"]; Needs["DGREMMetric`"]; Needs["DGREMFoliation`"];
Needs["DGREMTetrad`"]; Needs["DGREMFieldStrength`"]; Needs["DGREMSpinConnection`"];
Needs["DGREMGeometry`"]; Needs["DGREMNesterWitten`"]; Needs["DGREMConstitutive`"];

met = DGREMMetric["Schwarzschild","Spherical"];
fol = DGREMFoliation[met];
tet = DGREMTetrad[met, fol];
fs  = DGREMFieldStrength[met, fol, tet];
sc  = DGREMSpinConnection[tet, fs];
nw  = DGREMNesterWitten[sc, fol];
con = DGREMConstitutiveFields[fs, tet];

(* MANDATORY: the Schwarzschild domain assumptions. WITHOUT these, Simplify cannot     *)
(* reduce Sqrt[1-2M/r]·Sqrt[r/(r-2M)] → 1 (branch cuts), and every residual below      *)
(* prints in a form that only LOOKS nonzero. This is the same assumption-aware zero     *)
(* test every module InvariantCheck uses (allZeroQ = Assuming[assum, FullSimplify…]).   *)
assum = M>0 && r>2M && 0<theta<Pi;

(* --- T1  DECISIVE: route equivalence of D⁰̂ under the flip --- *)
(*   geometric  D⁰̂ (orientation-clean reference) *)
DfromU  = nw["D"][[1]];
(*   field-route D⁰̂ recomputed with ϵ₄ → −ϵ₄, ε₃ kept = +1 *)
eps3    = DGREMLeviCivitaSymbol[3];
bHatNeg = (con["Btetrad"]) ;   (* B already in tetrad frame on the constitutive object *)
(* B flips sign under ϵ₄→−ϵ₄ because B=★F·n carries one ε₄: *)
D0fieldFlip = Table[-Sum[eps3[[i,j,k]] (-bHatNeg[[j+1,k]]) , {j,3},{k,3}], {i,3}];
FullSimplify[D0fieldFlip - DfromU, assum]   (* EXPECT {0,0,0}: flip makes field D⁰̂ = geometric D⁰̂ *)
FullSimplify[con["D"][[1]] + DfromU, assum] (* EXPECT {0,0,0}: current (+1) field D⁰̂ = −geometric (sign-flipped) *)

(* --- T2  B = +curl(A) after the flip (B25 eq 8) --- *)
(* with ϵ₄→−ϵ₄, √γ B^{âk} should equal +ϵ^{ijk} ∂_i A^{â}_j (the O22/B25 orientation) *)
(* (compare against the patched (117c) residual sign in DGREMConstraints) *)

(* --- T3  CONTROL: even-ε identities are orientation-blind --- *)
chk = DGREMFieldStrengthInvariantCheck[fs, met, fol];
{chk["DoubleDualOK"], chk["ReconstructionOK"]}   (* EXPECT {True,True} unchanged by any ε₄ sign *)

(* --- T4  DECISIVE ρ test: does the field-bilinear ρ⁰̂ match the geometric ρ⁰̂ after the flip? --- *)
(* rhoField0Flip MUST be assigned (a prior run left it as a comment → undefined symbol). Build it    *)
(* from the frozen modules by negating B (the sole rank-4-ϵ carrier) and re-running (122)-(125),(134):*)
rhoGeom0      = -DGREMSparlingForm[sc, nw][[1,1]];     (* ρ⁰̂ = −t⁰̂_{0̂} = (2M−r)/r³ = −α²/r² (ω-quadratic, clean) *)
fsFlip        = <| fs, "B" -> -fs["B"], "DualF" -> -fs["DualF"] |>;  (* ϵ₄→−ϵ₄: ★F,B flip; F,E unchanged *)
conFlip       = DGREMConstitutiveFields[fsFlip, tet];  (* D⁰̂ flips; D^{k̂},H⁰̂ unchanged; H^{k̂} per (125) on −B *)
fldFlip       = DGREMFields[fsFlip, conFlip];          (* bundle: E clean, B flip, D⁰̂ flip, H mixed *)
rhoField0Flip = DGREMSparling[fldFlip]["Rho"][[1]];    (* ρ⁰̂ = −½(E·D + B·H), flipped bundle *)

FullSimplify[rhoField0Flip,            assum]          (* the flipped field-bilinear ρ⁰̂ *)
FullSimplify[rhoField0Flip - rhoGeom0, assum]
(* EXPECT: {0} ⇒ (77) closes via the field route; ≠0 ⇒ orientation fixes D but not ρ (separate issue).  *)
(* NOTE: B·H is mixed-parity (B flips, H^{k̂} only partly), so this residual is NOT predictable by      *)
(* inspection — it must be evaluated. Audits split: RouteEquivalence §3 ⇒ 0; Hodge_Orientation §3 ⇒ 2M/r³. *)
```

**What each test proves:**
- **T1 (algebraic, cheapest, highest power):** confirms the field `D⁰̂` equals `−`(geometric) now and `+`(geometric) after the flip. A clean `{0,0,0}` is the single strongest confirmation of the hypothesis' core claim. *This one test, alone, decides the `D`/`B`/`(117c)` family.*
- **T2:** confirms `B = +curl(A)` (B25 (8)) holds only under the flipped orientation — and exposes that the current `(117c)` patch is tuned to the *opposite* (`+1`) convention (so the patch would need reverting).
- **T3 (control):** confirms the even‑`ε` identities are unmoved — guarding against a mistaken global sign change to rank‑3.
- **T4 (decisive for the verdict's caveat):** the one test that separates "strongly supported" from "fully closes the source sector." If `ρ⁰̂_bilinear (flipped) = ρ⁰̂_geom`, the flip closes (77)/(89)/(83) too; if not, the orientation fixes `D` but a *separate* `ρ` issue remains.

Runtime budget: T1–T3 are sub‑second symbolic comparisons on Schwarzschild; T4 requires the Sparling pipeline but still only the static metric. No `∂_t`, no Kerr, no FLRW needed to prove/refute the hypothesis.

### 9.1 Runtime result (actual kernel run) and a corrected reading

A kernel run of this suite was performed. **T3 returned `{True, True}`** (`Out[119]`), confirming the even‑`ε` identities are orientation‑blind exactly as predicted (§8.1). **T1 returned the two residuals in unsimplified form:**

```
Out[116] = { (-2 + 2 √(1-2M/r) √(r/(-2M+r))) / (r √(r/(-2M+r))),
             (Cot[θ] - √(1-2M/r) √(r/(-2M+r)) Cot[θ]) / r,  0 }
Out[117] = { (2 - 2 √(1-2M/r) √(r/(-2M+r))) / (r √(r/(-2M+r))),
             ((-1 + √(1-2M/r) √(r/(-2M+r))) Cot[θ]) / r,    0 }
```

**These ARE the predicted zeros — masked by a missing assumption, not a physics result.** Every component carries the single factor

`g ≔ √(1−2M/r) · √(r/(r−2M)) = √((r−2M)/r) · √(r/(r−2M))`,

which equals **`1`** for `M>0, r>2M` (both radicands positive real; check: `M=1,r=4` ⇒ `√(1/2)·√2 = 1` exactly). Substituting `g=1`:

- `Out[116]` → `{ (-2+2)/(r√…), (1−1)Cot[θ]/r, 0 } = {0,0,0}`
- `Out[117]` → `{ (2−2)/(r√…), (−1+1)Cot[θ]/r, 0 } = {0,0,0}`

So **both residuals are identically zero on the Schwarzschild exterior**, which is exactly the route‑equivalence prediction: `Out[116]=0` ⇒ flipped field `D⁰̂` = geometric `D⁰̂`; `Out[117]=0` ⇒ current (`+1`) field `D⁰̂` = −geometric `D⁰̂`.

**Root cause of the false negative:** the suite used bare `Simplify[…]` instead of `FullSimplify[…, M>0 && r>2M && 0<theta<Pi]`. Mathematica will not combine `√a·√b → √(ab)` without sign information (it would be wrong across the `r<2M`/complex branch), so it leaves `g` unevaluated and the residual *looks* nonzero. This is precisely the "assumption‑true‑only zero" hazard the modules already document (e.g. `DGREMMetricInvariantCheck`'s note on `√(r⁴ Sin[θ]²) − r² Sin[θ]`), and it is why **every** module `InvariantCheck` wraps its zero test in `allZeroQ = Assuming[assum, FullSimplify[#==0]]`. The §9 code above is corrected to do the same (`assum` + `FullSimplify`); re‑running yields `{0,0,0}` for both T1 lines.

**Status update from this run:**
- **`D⁰̂` route‑equivalence leg — CONFIRMED** (once assumptions are applied). A second run with `FullSimplify[…, assum]` returned `{0,0,0}` for both T1 lines (`Out[203]`, `Out[204]`), and `{True,True}` for T3 (`Out[206]`). The orientation flip makes the constitutive `D⁰̂` reproduce the geometric `D⁰̂` exactly. The earlier "did not simplify to `{0,0,0}`" was a **test‑harness defect (missing assumptions)**, not a refutation; it invalidates **no** statement in the orientation audits.
- **`ρ` source‑sector leg — STILL OPEN, and the T4 code had a second defect.** In the first attempt `rhoField0Flip` was never assigned (it survived as a prose comment), so `FullSimplify[rhoField0Flip − rhoGeom0, assum]` returned `(-2M+r)/r³ + rhoField0Flip` (`Out[209]`) — an undefined‑symbol echo. That output *does* confirm the geometric reference `rhoGeom0 = (2M−r)/r³ = −α²/r²`, but says nothing about the field route. The corrected, **fully assigned** T4 (above) builds the flipped bundle from the frozen modules (`fsFlip → conFlip → fldFlip → DGREMSparling`). It remains the outstanding decisive calculation. Because `B·H` is mixed‑parity (`B` flips, `H^{k̂}` only partly), the residual is **not** predictable by inspection; the `Hodge_Orientation_Proof` §3 (⇒ `2M/r³`) vs `RouteEquivalence` §3 (⇒ `0`) dispute can only be settled by running it. **Do not treat full route equivalence as established until this corrected T4 is evaluated with assumptions.**

**Lesson for the suite:** any residual built from tetrad legs containing `√(1−2M/r)` and `√(r/(r−2M))` (or analogous radical pairs) MUST be reduced with the domain assumptions; a bare `Simplify` will systematically report genuine zeros as nonzero and can masquerade as a failed test.

---

## 10. Risk Assessment

| Risk | Severity | Detail |
|---|---|---|
| **(117c) regression** | **High / certain** | A pure flip turns the currently‑green `(117c)` red (`0 → +2·curl`). The Phase‑4 sign patch (`DGREM_Phase4_Implementation_Report.md`, `DGREMConstraints.wl` `c117c`) was tuned to `+1`; it must be reverted in lockstep. Any orientation change that does *not* also revert this patch will *look* like a new failure. |
| **`ρ`‑bilinear closure of (77) is disputed in the project's own record** | **High / unresolved** | `DGREM_Orientation_Proof_RouteEquivalence.md` §3 claims one orientation fixes both `D` **and** `ρ` ("flipping `D⁰̂` flips `E·D`, turning the bilinear `−1/r²` into the geometric `−α²/r²`"). `DGREM_Hodge_Orientation_Proof.md` §3 claims the **opposite** — that the bilinear `ρ` remains off by `2M/r³` even after the flip (`(4M−r)/r³` ≠ geometric `(2M−r)/r³`). `DGREM_Phase4_RemainingResiduals_Audit.md` attributes the residual to a *separate* `n_μ`‑vs‑`n^μ`/`α²` normalization, not orientation. **These cannot all be right.** T4 (§9) is designed to settle it. Until settled, do not assume the flip alone closes (77)/(89)/(83). |
| **Mixed‑parity `H^{k̂}` and field‑bilinears** | Medium | `H^{k̂}` (125) and `ρ,s` (134)–(137) do **not** flip cleanly: the `B`‑dependent parts flip while the `ϵ₃E⁰`/`ϵ₃`‑bilinear parts stay. Their net change is a genuine recomputation, not a global sign — so their post‑flip values cannot be predicted by inspection and must be computed (T4). |
| **Interaction with the `(120)/(78)` density‑weight fix** | Low–Medium | The Phase‑4 curl‑weight reconciliation (symbol×√γ → upper volume tensor) is **orthogonal** to orientation (it concerns `√γ`, not `ϵ` sign) and uses the unchanged rank‑3 `ϵ₃`. It should survive the flip untouched, but `(78)`'s *inputs* still change, so `(78)` must be re‑checked. |
| **Rank‑3 contamination** | Medium (implementation hazard) | The hypothesis is rank‑4‑only. A naive global re‑orientation of `LeviCivitaTensor` would also flip the rank‑3 `ϵ₁₂₃` used in (122),(124),(125),(135),(136),(137), `DGREMCross`, the Lorentz force, and the Maxwell curl terms — which would **break** the parts that currently agree with O22 (A22/A24). The change must be confined to rank 4. (Noted as a consequence, not a proposed edit.) |
| **Quarantined diagnostics flip** | Low | `Σ`‑forms, GEM `B`, and (non‑vacuum) `MatterForm` flip, but GEM is `DoNotEvolve` (INV‑5) and `Σ` enters only the alternative (64) route, which is non‑operative. No evolution path consumes them. |
| **Test‑harness false negatives (`Simplify` without assumptions)** | **Medium / observed** | The first kernel run of the §9 suite reported the T1 residuals as *nonzero* (`Out[116]/Out[117]`) purely because bare `Simplify` cannot reduce `√(1−2M/r)·√(r/(r−2M))→1` without the domain assumptions; the residuals are in fact `{0,0,0}` (§9.1). Any orientation residual built from radical tetrad legs MUST use `FullSimplify[…, M>0 && r>2M && 0<theta<Pi]` (the modules' own `allZeroQ` pattern). Risk: a genuinely‑passing orientation change can be misread as a failure, or vice‑versa. |
| **Over‑fitting to Schwarzschild** | Medium | All sign/parity statements here are exact for Schwarzschild (and structural in general). A second genuine vacuum (e.g. Kerr on‑shell, non‑diagonal tetrad) should confirm before any production conclusion — particularly for the mixed‑parity `H`,`ρ`,`s`. |
| **Primary‑source agreement (mitigating)** | — | The convention claim itself is low‑risk: O22 (A18)+(A20)+(A22) and B25 (8) were read at source and unambiguously require `ϵ₀₁₂₃=−1`; Mathematica's default is `+1`. The mismatch is a fact, not an inference. |

---

## 11. Final Verdict

# Orientation hypothesis strongly supported

**Reasoning.**

1. **The convention mismatch is a proven fact, confirmed here against the primary sources.** O22 Appendix A fixes `ε_{abcd}=√(−g)ϵ_{abcd}` (A18), `ε_{0ijk}=−α ε_{ijk}` (A20), `ε_{ijk}=√γ ϵ_{ijk}` (A22); with `α√γ=√(−g)` these force `ϵ₀₁₂₃=−1`. B25 (8) writes `B=★F·n=+curl(A)`, which holds **only** for `ϵ₀₁₂₃=−1`. The implementation uses `DGREMLeviCivitaSymbol[4]=Normal[LeviCivitaTensor[4]]`, i.e. `ϵ₀₁₂₃=+1`. **O22 ⇒ −1, DGREM uses +1: confirmed, not assumed.**

2. **The flip is the proven — and now runtime‑confirmed — cause of the `D⁰̂`/`B`/`(117c)` family.** The orientation enters the field route through exactly one carrier, `B=★F·n`, and propagates cleanly to `D⁰̂=−ϵ₃B`. Flipping `ϵ₄` makes the field `D⁰̂` equal the orientation‑clean geometric `D⁰̂=−★u·n` **exactly** (sign‑for‑sign). The §9 kernel run verifies this directly: with the Schwarzschild assumptions applied, `D⁰̂_field,flip − D⁰̂_geom = {0,0,0}` and `D⁰̂_field,+1 + D⁰̂_geom = {0,0,0}` (§9.1). (The unsimplified `Out[116]/Out[117]` were a missing‑assumption artifact in the test harness, not a refutation — they reduce to zero once `√(1−2M/r)·√(r/(r−2M))→1` is applied.) The even‑`ε` self‑tests being blind to this is a *consistency check that passes* (`Out[119]={True,True}`), not a counter‑indication.

3. **The one caveat — not a refutation.** Whether the flip *also* closes the Gauss‑electric constraint (77) through the field‑**bilinear** `ρ` is genuinely unsettled in the project's own record: one orientation proof says yes, an earlier Hodge proof says a `2M/r³` residual remains, and the remaining‑residuals audit attributes that residual to a separate `n_μ`/`α²` normalization. This affects only the *extent* of the route equivalence (the `ρ`/`s` source sector), not the *diagnosis* that the orientation is the root convention error. It is exactly what the minimal suite's **T4** is built to decide.

4. **Why "strongly supported" and not "plausible":** the load‑bearing claims (the `−1` vs `+1` mismatch, and `D⁰̂_field → D⁰̂_geom` under the flip) are each provable by a single, cheap, decisive symbolic check and are corroborated by independent derivations and by the primary papers read at source. "Plausible" would understate evidence this convergent; "strongly supported" (rather than an unqualified endorsement) correctly reserves judgement on the `ρ`‑bilinear closure of (77).

**Operational corollary (consequence, not a recommendation to act):** an orientation change cannot be applied in isolation — it must be accompanied by reverting the Phase‑4 `(117c)` sign patch, must be confined to the **rank‑4** symbol (leaving `ϵ₁₂₃=+1`), and leaves the `(120)/(78)` density‑weight fix in place. With those couplings understood, every Phase‑1/2/3 identity gate remains green, the Bianchi/static Phase‑4 checks remain green, and the open source‑sector failures (77)/(78)/(89)/(83) move — closing fully iff the `ρ`‑bilinear question resolves in favour of the route‑equivalence proof.

---

*No file was modified, no patch implemented, no module regenerated, no code proposed. This document is the deliverable. Analysis halts here per instruction.*
