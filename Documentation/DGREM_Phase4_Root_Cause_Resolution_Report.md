# DGREM Phase 4 — Root-Cause Resolution Report (Paper-Driven)

**Type:** Independent mathematical investigation and remediation **design** only. No code modified, no patch, no implementation, no Phase 5. Prior audits are **not** treated as authority; everything below is re-derived from the papers and re-computed against the implementation.
**Authority order (as directed):** (1) original papers O22/B25; (2) `DGREM_Mathematical_Definitions_v1.0.md`; (3) `DGREM_Resolution_Report.md`; (4) runtime Mathematica evidence; (5) `DGREM_Architecture.md`; (6) implementation; (7) prior audits. Where a paper and the definitions disagree, the discrepancy is **documented, not silently resolved.**
**Method:** I re-extracted both PDFs, re-read the frozen field-strength/constitutive source, and **independently replicated the full frozen pipeline in an external CAS** (tetrad → `F=dA` → frozen-convention Hodge dual `★F` → `B=★F·n` → constitutive → remediation conversion), reproducing the kernel residuals exactly. The CAS results — not the prior audits — are the evidence.

---

## 1. Documents Read

| Document | Location | Purpose | Equations used |
|---|---|---|---|
| O22 (PRD 105,124038) | uploads (re-extracted) | **Authority #1.** (114),(115) field defns; (116),(117a–c),(119),(120),(121); (122)–(129) constitutive; (132)–(137) Sparling; (A20)–(A26) Levi-Civita/Hodge | (77),(78),(116)–(121),(122)–(129) |
| B25 (PRL 135,101401) | uploads (re-extracted) | **Authority #1.** (8) `B_μ=n_λ★F^{μλ}=ϵ_{μνκ}∂^νA^κ`; (10) `ω`; (11) `U`; (19),(20) constitutive | (8),(19),(20) |
| `DGREM_Mathematical_Definitions_v1.0.md` | `Documentation/` | Authority #2; §4 `ϵ`/`ε` convention; §7/§12 frame; §12.1/§12.2 eq forms | all |
| `DGREM_Resolution_Report.md` | `Documentation/` | Authority #3; (117c) √γ row; `ϵ`/`ε` row | (117c),(120) |
| `DGREM_Architecture.md` | `Documentation/` | INV-1; §5.6/§5.10 | — |
| Phase 1–3 Reports/Debug | `Documentation/` | frozen acceptance; Phase-3 §7 frame audit | — |
| `DGREM_Phase4_Report / _Forensic_Audit / _Frame_Proof / _PostRemediation_Audit` | `Documentation/` | claims under test (not authority) | all |
| `ClaudeInstructions.txt` | `Documentation/` | discipline | — |
| Kernel outputs (post-remediation) | prompt | **Authority #4** (empirical) | all 12 |

**Source files read:** all 13 frozen modules (esp. `DGREMFieldStrength.wl`, `DGREMConstitutive.wl`, `DGREMTetrad.wl`, `DGREMCharges.wl`) and the two Phase-4 modules (`DGREMMaxwellSystem.wl`, `DGREMConstraints.wl`).

---

## 2. Mathematical Re-Derivation (Phase A)

Index/frame/weight legend: hatted = tetrad slot, unhatted = coordinate slot; `ϵ` = Levi-Civita **symbol** (±1,0); `ε` = volume **tensor** (`ε_{ijk}=√γ ϵ_{ijk}`, `ε^{ijk}=ϵ^{ijk}/√γ`; Lorentzian `ε^{0123}=−1/√(−g)·ϵ`).

| Eq | Paper form | Definition v1.0 form | Implementation form | Equivalent? | Comment |
|---|---|---|---|---|---|
| (114) E | `E^{α̂}_μ=F^{α̂}_{μν}n^ν` (O22) | same | `fDown.nUp` | ✅ | coordinate-lower |
| (8)/(115) B | `B^{α̂}_μ=n_λ★F^{α̂μλ}=ϵ_{μνκ}∂^νA^κ` (B25) | `B=(★F)_{μν}n^ν`, vol-tensor ★, 1/p! | `dualF.nUp` | ✅ **(B is CORRECT — §4)** | both B25 forms and the frozen B agree (CAS-verified) |
| (116) | `∂_tA^{î}_i−∂_iβ^{î}=−αE^{î}_i−√γϵ_{ilk}β^lB^{îk}` | same (`√γ` restored, symbol) | `src116` w/ converted `ec,bc` | ✅ form | passes (static-trivial) |
| (117a) | `E^{0̂}_i=∂_i lnα` | same | `ec[1]−∂lnα` | ✅ | **passes post-remediation** |
| (117b) | `√γ B^{0̂i}=0` | same | `sg bc[1]` | ✅ | passes |
| (117c) | O22: `√γ B^{îk}=ϵ^{ijk}∂_iA^î_j` (deriv) / `B^{îk}=ϵ^{ijk}∂_iA^î_j` (summary, **√γ dropped**) | `√γ B^{âk}=ϵ^{ijk}∂_iA^â_j` | `sg bc − ϵ∂A` | ❌ **sign** | O22(117c) **+sign is inconsistent with B25(8)'s B** in curved space (§4) |
| (119) | `∂_i(√γ B^{α̂i})=0` | same | `∂_i(sg bc)` | ✅ | **passes** |
| (120) | `∂_t√γB^{α̂k}+∂_i√γ(αϵ^{ijk}E^{α̂}_j−β^iB^{α̂k}+β^kB^{α̂i})=0` | same (symbol `ϵ`) | `flux120` symbol `ϵ`×`√γ` | ❌ **weight** | curl term needs **tensor `ε`** (no net `√γ`); §5 |
| (78) | `∂_t√γD^{α̂k}−∂_i√γ(αϵ^{kij}H^{α̂}_j+β^iD^{α̂k}−β^kD^{α̂i})=−√γ(j^k+κJ^k)` | same | `flux78`/`src78` | ❌ **weight + current** | same `ε` issue on `H`-curl; plus current sector |
| (77) | `∂_i(√γ D^{α̂i})=√γ(ρ+κP)` | same | `gaussE` | ❌ | `D^{0̂}=−ϵ_{îĵk̂}B^{ĵk̂}` (122); Levi-Civita cluster (not closed, §6) |
| (89) | `∂_t√γρ+∂_i√γ(αs^i−β^iρ)=−κ√γQ` | same | (89) eq | ❌ | gravitational-current sector (not closed, §6) |
| (90),(121) | matter / `√γ` evolution | same (`−½`) | — | ✅ | pass |
| (122)–(127) | constitutive (tetrad, hatted) | same (`(127)` `+½`) | DGREMConstitutive | ✅ | frozen; tetrad-frame; not the defect |

**Demonstrated (not assumed):** the only equations whose *form* diverges are `(117c)` (sign) and `(120)`/`(78)` (curl-term weight). All field definitions and constitutive relations are equivalent across paper/definition/implementation.

---

## 3. Audit Verification (Phase B)

| # | Post-remediation audit claim | Verdict | Evidence |
|---|---|---|---|
| 1 | Frame mismatch was real | **CONFIRMED** | CAS: conversion legs correct (`AUpSpatial·SpatialBlock=I`, diagonal & Kerr); kernel: `(117a)`,`(119)` flipped FAIL→PASS after conversion |
| 2 | Density-weight defect in `(120)`/`(78)` | **CONFIRMED** (attribution refined to **specification**) | CAS: `∂_i[√γ α ϵ^{ijk}∂_j lnα]=Mr cosθ/(2M−r)` = kernel `(120)[0̂,3]` exactly; with tensor `ε` it is `ϵ^{ijk}∂_i∂_jα=0` |
| 3 | Sign defect exists **in B** | **REFUTED** | CAS: frozen `B_μ` (coord-lower) equals B25 (8) `ϵ_{μνκ}∂^νA^κ` **exactly**; the sign is in the **`(117c)` formula**, not in B |
| 4 | `(117c)` residual is `−2×curl(A)` | **CONFIRMED** | CAS: `√γ B^{âi}_coord = −(ϵ^{ijk}∂_iA_j)`; residual `{{0,0,0},{0,0,−2},{−2r cosθ,2 sinθ,0}}` reproduced exactly |
| 5 | FLRW failures are verification artifacts | **CONFIRMED** | CAS: FLRW `G_tt=3(a'/a)²`, `G_xx=−(2aa''+a'²)`≠0; FLRW+`T=0` is not a vacuum solution; kernel FLRW residuals = Einstein/Friedmann content; FLRW `(117c)` passes only because `B=0` (trivial) |
| 6 | A defect may live in a **frozen module** | **REFUTED** | The frozen `B` (and Hodge, constitutive) are correct; the remaining defects are in the **Phase-4 `(117c)`/`(120)`/`(78)` formulas** (transcribed from definitions §12.1/§12.2). Phase-4-only envelope is therefore **likely sufficient.** |

**Net:** the post-remediation audit is **PARTIALLY CONFIRMED** — its symptoms (claims 1,2,4,5) are correct, but its *root-cause attribution* (claims 3,6: "sign defect in B", "frozen-module defect") is **refuted**. The B-field is correct; the sign lives in the `(117c)` constraint formula (a paper/spec convention conflict).

---

## 4. B-Field Sign Trace (Phase C) — highest priority

Full chain `A → dA=F → ★F → B → (constitutive) → (remediation) → (117c)`, each stage CAS-verified for Schwarzschild, field label `φ̂`:

| Stage | Object | Result (CAS) | Sign/weight | Frame |
|---|---|---|---|---|
| Tetrad | `A^{φ̂}_μ` | `(0,0,0,r sinθ)` | + | coord-lower |
| `F=dA` | `F^{φ̂}_{μν}=∂_μA_ν−∂_νA_μ` | `∂_r(r sinθ),∂_θ(r sinθ)` | + | coord |
| Hodge | `★F` (vol tensor `√(−g)ϵ`, 1/2!, raise w/ g) | per frozen `DGREMHodgeDual` | Lorentzian | coord |
| Project | `B^{φ̂}_μ=(★F)_{μν}n^ν` | `B_θ=−cosθ/(√r√(r−2M) sinθ)` | — | coord-lower |
| **Paper check** | B25 (8) `ϵ_{μνκ}∂^νA^κ` | `B_θ=−cosθ/(√r√(r−2M) sinθ)` | — | coord-lower |
| **Paper check** | B25 (8) `n_λ★F^{μλ}` (lowered) | same | — | coord-lower |
| ⇒ | **frozen B = B25 (8)** | **EXACT MATCH** | **✅ no error in B** | — |
| Constitutive | `B^{φ̂}_{î}=B_μ A^μ_{î}` (=`B.AUp`) | tetrad-lower | + | tetrad |
| Remediation | `B^{φ̂i}=A^i_{î}B^{φ̂î}` (=`B.γ^{ij}` net) | coord-upper | + | coord |
| `√γ B^{φ̂i}` | LHS of (117c) | `(−r cosθ, sinθ, 0)` | — | coord |
| (117c) RHS | `ϵ^{ijk}∂_iA^φ̂_j` | `(+r cosθ, −sinθ, 0)` | + | coord |
| **(117c)** | `√γB − curl` | **`= −2×curl`** | **SIGN** | — |

**Earliest location of the sign mismatch:** **not** in `A`, `F`, `★F`, `B`, the constitutive step, or the remediation conversion — every one of those reproduces B25 (8). The mismatch first appears **at the comparison in `(117c)` itself**: O22 (117c) asserts `√γ B^{îk}=+ϵ^{ijk}∂_iA^î_j` (lowered `∂`,`A`), whereas the physically correct `B` (B25 (8), `ϵ_{μνκ}∂^νA^κ` with **raised** `∂`,`A`, carrying the Lorentzian Hodge sign) satisfies `√γ B^{îk}=−ϵ^{ijk}∂_iA^î_j` for Schwarzschild.

**Proof that B has no sign error:** frozen `B_μ` ≡ B25 (8) `ϵ_{μνκ}∂^νA^κ` ≡ B25 (8) `n_λ★F^{μλ}`, all three CAS-identical (§ trace above). The frozen `DGREMFieldStrengthInvariantCheck` (double-dual `★★F=−F`, reconstruction (115)) also passes (kernel `Out[23]`). **B is correct.**

**Documented paper discrepancy (per authority rule):** O22 (117c) `+ϵ^{ijk}∂_iA_j` (lowered indices) and B25 (8) `ϵ_{μνκ}∂^νA^κ` (raised indices) are **not equivalent in curved space** — they differ by a sign for Schwarzschild. This is an O22-vs-B25 convention conflict, inherited verbatim by definitions §12.2 and the Phase-4 `(117c)` implementation. The frozen code chose B25 (8) for `B` (correct, Coulomb-like, reproduces `E^{0̂}_R=M/R²`) but O22 (117c) for the constraint — hence the inconsistency.

---

## 5. Levi-Civita / Density-Weight Trace (Phase D)

Trace of `ϵ`, `ε`, `√γ`, `√(−g)` through (77),(78),(83),(117c),(119),(120):

| Eq | Curl/divergence term | Implementation uses | Correct (paper, for vacuum to vanish) | Divergence |
|---|---|---|---|---|
| (119) | `∂_i(√γ B^{α̂i})` | `√γ`×(coord-upper B) | same | **none** — passes (√γ·density correct; `ϵ` absent) |
| (117c) | `ϵ^{ijk}∂_iA_j` vs `√γB` | symbol `ϵ`, **+sign** | **−sign** (Lorentzian Hodge; §4) | **SIGN** |
| (120) | `√γ(α ϵ^{ijk}E_j)` | symbol `ϵ` × `√γ` | **tensor `ε^{ijk}=ϵ/√γ`** ⇒ net `α ϵ_symbol E_j` (no extra `√γ`) | **WEIGHT** (extra `√γ`) |
| (78) | `√γ(α ϵ^{kij}H_j)` | symbol `ϵ` × `√γ` | tensor `ε` (no extra `√γ`) | **WEIGHT** (same as 120) + current |
| (77) | `∂_i(√γ D^{α̂i})`, `D^{0̂}=−ϵ_{îĵk̂}B^{ĵk̂}` | symbol `ϵ` in (122) | (122) tetrad `ϵ` — to verify | not closed (§6) |
| (83) | inherits (77),(78) | — | — | inherited |

**Symbol/tensor confusion: CONFIRMED present** in the curl terms of `(120)`/`(78)`. Proof: with `√γ × ϵ_symbol`, `(120)[0̂]` residual `= ϵ^{ijk}(∂_i√γ)(∂_jα) = Mr cosθ/(2M−r)` (CAS-exact match to kernel); with the volume **tensor** `ε^{ijk}` the `√γ` cancels and the term is `ϵ^{ijk}∂_i(αE_j)=ϵ^{ijk}∂_i∂_jα=0`. **Earliest divergence:** definitions §12.1 (and §12.2 for the Hodge sign) transcribed O22's `ϵ` in the 3+1 flux/constraint forms as the **symbol with an explicit `√γ`**, where the curl terms in fact require the **volume tensor** (and, for `(117c)`, the Lorentzian-signed dual). The Phase-4 implementation faithfully copied the definitions. This is exactly the "`ϵ`/`ε` mixing — O22's self-identified most error-prone area" the spec warned of (§4, §17.3).

**Implementation matches definitions?** Yes (both use symbol `ϵ`×`√γ`). **Implementation matches papers?** No — the papers' curl terms require the tensor/Lorentzian-signed object for the identities to hold on Schwarzschild. ⇒ **specification (definitions) error, faithfully implemented.**

---

## 6. Runtime Reconciliation (Phase E)

| Eq | Kernel residual (Schwarzschild) | Exact source | Module / ownership | Status |
|---|---|---|---|---|
| (120) | `{{0,0,Mr cosθ/(2M−r)},0,0,0}` (only `0̂`) | extra `√γ` on `αϵE` curl term (`ε`-tensor needed) | `DGREMMaxwellSystem` `flux120`; defn §12.1 | **PROVEN: density-weight (spec)** |
| (78) | multi-component | extra `√γ` on `αϵH` curl term (same) + current sector | `DGREMMaxwellSystem` `flux78`/`src78` | density-weight (proven for H-term) + current (open) |
| (117c) | `−2×curl` | O22(117c)+sign vs B25(8) B (Lorentzian Hodge) | `DGREMConstraints` `c117c`; defn §12.2 | **PROVEN: sign (paper/spec); B correct** |
| (77) | `{2(r−M)sinθ/√(r(r−2M)),0,0,0}` (only `0̂`) | `D^{0̂}=−ϵB` (122) + divergence; Levi-Civita cluster | `DGREMConstraints` `gaussE` | **OPEN** — not independently closed |
| (89) | `{0, 2M(3M−2r)sinθ/√(r⁵(−2M+r)), −2Mcosθ/r², 0}` | gravitational current `s` (136)/(137) divergence | `DGREMMaxwellSystem` (89); `DGREMCharges`/`DGREMSparling` | **OPEN** — requires `s`/`ρ` pipeline |
| (83) | `{0,≠0,≠0,0}` | inherits (77)+(78) | `DGREMConstraints` propagation | inherited |

**Origin, not symptom:** the two proven defects (`(120)` weight, `(117c)` sign) both originate in the **Levi-Civita/Hodge convention** of the 3+1 formulas in definitions §12.1/§12.2, copied into Phase 4. `(77)`,`(89)` are consistent with the same convention family (via `(122)`'s `ϵ` and the Sparling `ϵ` in (135)/(136)) but are **not closed** in this report — they require reproducing the frozen Sparling/charge pipeline, recommended in §8.

---

## 7. Confirmed Root Causes

1. **Frame mismatch (implementation; REAL; ALREADY FIXED).** Tetrad-frame fields fed into coordinate-slot equations. Corrected by the remediation's slot conversion (proven: `(117a)`,`(119)` now pass). — *resolved.*
2. **Density-weight / `ϵ`-symbol-vs-`ε`-tensor defect (SPECIFICATION).** `(120)`/`(78)` curl terms carry an extra `√γ` (symbol used where the volume tensor is required). **Proven** (CAS-exact `(120)[0̂]`). Lives in definitions §12.1, implemented in `DGREMMaxwellSystem`.
3. **Sign defect in the `(117c)` constraint formula (PAPER/SPECIFICATION).** O22 (117c) `+ϵ^{ijk}∂_iA_j` is sign-inconsistent with B25 (8)'s (correct) magnetic field in curved space. **Proven** (`√γB=−curl`). Lives in O22(117c)/definitions §12.2/`DGREMConstraints`; **the frozen B is correct.**
4. **Verification-harness artifact.** FLRW+`T=0` is off-shell; its `(78)`/`(89)`/`GaussElectric` residuals are the Einstein tensor, not bugs. The freeze-condition `tr D≠0` test was mis-specified.
5. **Open:** `(77)`,`(89)` (and hence `(83)`) — same convention family suspected; not independently closed.

**What is NOT a root cause (refuted):** a sign error in the frozen `B` field; a defect inside any frozen module; the remediation being incorrect (its legs are proven correct).

---

## 8. Candidate Remediations (Phase F) — design only, NOT implemented

| ID | Target | Mathematical justification | Files | Frozen impact | Runtime impact (predicted) | Risk |
|---|---|---|---|---|---|---|
| **R1** | `(117c)` sign | Make the constraint consistent with the **actual** B (B25 (8)): use the Lorentzian-signed curl, i.e. `√γ B^{âk} = −ϵ^{ijk}∂_iA^â_j` (or equivalently the raised-index B25 (8) form). The frozen B is the source of truth. | `DGREMConstraints.wl` only | none | `(117c)`→0; helps `(77)`,`(83)` if D^{0̂} shares it | **Low** (isolated, proven) |
| **R2** | `(120)`/`(78)` weight | Use the volume **tensor** `ε^{ijk}=ϵ^{ijk}/√γ` on the `αϵE`/`αϵH` curl terms (net: no extra `√γ`), per the paper requirement that Faraday/Ampère vanish on vacuum. | `DGREMMaxwellSystem.wl` only | none | `(120)`→0; `(78)` curl part→0 (current sector separate) | **Low–Med** (proven for 120; confirm 78) |
| **R3** | `(77)`,`(89)` current/charge sector | Close the Sparling-current divergence and Gauss-electric/`ρ` consistency first; then apply the same `ε`/sign corrections if indicated. | `DGREMMaxwellSystem.wl`/`DGREMConstraints.wl` (TBD) | none expected | `(89)`,`(77)`,`(83)`→0 if confirmed | **Med–High** (not yet closed) |
| **R4** | Verification harness | Replace FLRW freeze test with a genuine `tr D≠0` **vacuum** slicing; FLRW cannot validate on-shell. | test scripts (outside module scope) | none | removes false failures | **Low** |
| **R0** | Documentation | Record the O22(117c)-vs-B25(8) sign conflict and the §12.1 `ϵ`/`ε` (extra-`√γ`) misreading as paper-vs-definitions discrepancies. | docs only | none | none | **Low** |

**Ranking.** Safest: **R0 → R1 → R4 → R2 → R3.** Most correct (addresses true origin): **R2 + R1** (the two proven spec defects) **+ R0** (document the paper conflict). Least invasive: **R1** (single sign in one Phase-4 file). All candidates are **Phase-4-only** (the frozen B is correct), so the remediation envelope is **sufficient** — contrary to the prior audit's "frozen-module" worry.

---

## 9. Risk Assessment

| Item | Severity | Note |
|---|---|---|
| `(120)`/`(78)` density-weight (spec) | High | breaks Faraday/Ampère on any non-unit-`√γ` spacetime; fix deviates from definitions §12.1 → **must document paper-vs-definitions** before changing |
| `(117c)` sign (paper conflict) | High | O22 vs B25 disagree; choosing B25 (8) for B is correct and validated; `(117c)` must be aligned to it — **document the O22 typo/convention** |
| `(77)`,`(89)` not closed | Medium | could be the same convention family or a distinct current-sector issue; do not patch before closing |
| Authority conflict (papers vs definitions) | Medium | definitions §12.1/§12.2 are **frozen authority #2** but conflict with papers (authority #1) on `ϵ`/`ε` and the (117c) sign; resolving requires explicit owner approval |
| Frozen modules | None | CAS + kernel regression confirm B, Hodge, constitutive correct and unchanged |
| Over-fitting to Schwarzschild | Medium | all proofs are Schwarzschild + the Kerr leg check; a second vacuum (e.g. Kerr on-shell) should confirm before acceptance |

---

## 10. Final Recommendation

**Investigate-then-fix, Phase-4-only, with two documented paper/spec corrections — pending explicit approval.** The two proven remaining defects are a **density-weight (`ϵ`-symbol-vs-`ε`-tensor) error in `(120)`/`(78)`** and a **sign error in the `(117c)` constraint formula** (O22-vs-B25 conflict; the frozen B is correct). Both live in the Phase-4 formulas/spec, not in frozen modules, so no frozen change is required. `(77)`/`(89)`/`(83)` must be closed against the Sparling/charge pipeline before any change there. The FLRW freeze test should be replaced by a genuine vacuum `tr D≠0` case. **No code is changed in this report.**

## FINAL VERDICT

# MIXED ROOT CAUSES

The remaining Phase-4 failures arise from **multiple distinct origins**, not one:
- a **frame mismatch** (implementation) — real, and **already corrected** by the remediation (`(117a)`,`(119)` now pass);
- a **specification density-weight error** (`ϵ` symbol × `√γ` instead of the volume tensor `ε`) in `(120)`/`(78)` — **proven**;
- a **paper/specification sign conflict** in the `(117c)` constraint (O22 (117c) `+` vs B25 (8) `B`) — **proven**; the **frozen B-field is correct**, refuting the prior audit's "sign defect in B" and "frozen-module defect" attributions;
- a **verification-harness artifact** (FLRW+`T=0` off-shell) — **proven**;
- with `(77)`,`(89)`,`(83)` **open** pending the charge/current sector.

The prior post-remediation audit is therefore **partially confirmed** (correct symptoms and the `(120)` weight defect; incorrect attribution of the sign to the frozen B-field). The dominant *correctable* origin is **specification-level Levi-Civita/Hodge convention** in the 3+1 formulas, faithfully copied into Phase 4 — fixable within the Phase-4-only envelope.

*No file was modified, no patch written, no fix implemented. Awaiting explicit approval before any remediation.*
