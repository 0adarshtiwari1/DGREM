# DGREM Phase 4 — Remaining-Residuals Audit (Source/Current Sector)

**Type:** Analysis only. No fix, no patch, no file modification, no module regeneration. Scope restricted to `(77)`, `(78)`, `(83)`, `(89)` and the quantities that directly enter them.
**Method:** runtime-first. The supplied kernel residuals are the primary evidence; I replicated the full Schwarzschild source sector (field-strength → constitutive `D,H` → Sparling charge/current `ρ,s` → `j`) in an independent CAS and reproduced the kernel `(77)` and `(78)` residuals **exactly**, then worked backward to the earliest source.
**Authority order:** Definitions v1.0 → Resolution Report → Specification Reconciliation → papers → runtime → implementation → audits.

---

## 1. Executive Summary

After the accepted remediation (frame conversion + `(117c)` sign + `(120)/(78)` curl-weight), the Bianchi/evolution sector is clean: `(116)`, `(120)`, `(121)`, `(90)`, `(117a)`, `(117b)`, `(117c)`, `(119)` all pass. The remaining failures — `(77)`, `(78)`, `(89)`, `(83)` — are **all in the gravitational source/charge sector** (the Sparling charge `ρ`, current `s`/`j`, and the constitutive `D`,`H`).

Two structural facts collapse the four failures to one root:

- **`(89)` is the divergence of `(78)`.** `∂_k[(78)\text{ residual}^k] = ∂_k(√γ j^k) − ∂_k∂_i(α ϵ^{kij}H_j) = ∂_k(√γ j^k) = (89)\text{ residual}` (the curl term's double divergence vanishes identically). So `(89)` carries no independent information; the current-sector root is `(78)`.
- **`(83)` inherits `(77)`+`(78)`** (it is `∂_t(√(−g)C_a)+∂_i(√(−g)F^i_a)` with `C_a=(77)`, `F^i_a=(78)`).

So the independent failures are `(77)` (Gauss-electric / Hamiltonian-momentum constraint) and `(78)` (Ampère / spatial Einstein equation).

**Decisive empirical finding (CAS, Schwarzschild, `0<θ<π`):** for the Gauss constraint `(77)` at field label `0̂`,
> `∂_i(√γ D^{0̂i}) = −α² · (√γ ρ_{0̂})`,  with `α² = 1 − 2M/r`.
The constraint requires `∂_i(√γ D^{0̂i}) = +√γ ρ_{0̂}`. The two sides therefore disagree by an exact factor **`−α²`** — not a sign, not a `√γ`, not a frame slot. The `−α²` signature is the fingerprint of an **`n_μ`-vs-`n^μ` (normal-index) / lapse-`α` normalization** inconsistency in the gravitational charge/current sector (the projection `ρ_a = n_μ t^μ_a`, `s^i_a = γ^i_μ t^μ_a`, and the bilinears `(134)–(137)`).

**Where it lives:** the offending quantities `ρ`, `s` (Sparling, §9), `j` (Charges, §11/§5.12), and `D`,`H` (Constitutive, §10) are all produced by **frozen Phase 1–3 modules** (`DGREMSparling`, `DGREMCharges`, `DGREMConstitutive`, `DGREMFields`). These modules' frozen verification tested field-strength antisymmetry/double-dual/reconstruction and the constitutive trace/`D`-symmetry — **but never the Gauss/Sparling constraint consistency** `∂_i(√γD^i)=√γρ`. So the inconsistency was never exercised before Phase 4 assembled `(77)`/`(78)`.

**Bottom line:** the Phase-4 remediation is complete and correct **for everything Phase 4 owns**. The remaining residuals are **genuine** (CAS-replicated exact closed forms, not artifacts) and originate in the **frozen source/charge/constitutive sector**, exhibiting a `−α²` normalization mismatch. They are **outside the Phase-4 remediation envelope** and cannot be resolved without examining (and, eventually, unfreezing) the relevant Phase 1–3 modules. No fix is proposed here.

---

## 2. Runtime Residual Inventory

From the supplied kernel (post-remediation), Schwarzschild, with `√γ = r²sinθ/α`, `α=√(1−2M/r)`:

| Check | Kernel residual | Status |
|---|---|---|
| `(78)` `0̂` | `{0,0,0}` | pass (E^{î}_i=0) |
| `(78)` `r̂` | `{2M√(−2M+r)sinθ/r^{3/2}, 2M cosθ/√(r³(−2M+r)), 0}` | **FAIL** |
| `(78)` `θ̂` | `{0, −2M sinθ/r², 0}` | **FAIL** |
| `(78)` `φ̂` | `{0, 0, −2M/r²}` | **FAIL** |
| `(89)` | `{0, 2M(3M−2r)sinθ/√(r⁵(−2M+r)), −2M cosθ/r², 0}` | **FAIL** (= div of `(78)`) |
| `(77)` GaussElectric | `{−2(M−r)sinθ/√(r(−2M+r)), 0,0,0}` (only `0̂`) | **FAIL** |
| `(83)` propagation | `{0, 2M(r cos²θ−M sin²θ)/√(r(−2M+r)), −2M sin2θ, 0}` | **FAIL** (inherits 77,78) |
| `(116)`,`(120)`,`(121)`,`(90)` | `0` | pass |
| `(119)`,`(117a)`,`(117b)`,`(117c)` | `0` | pass |
| Regression (FieldStrength, Constitutive checks) | all `True` | frozen intact |

**CAS replication:** my independent reconstruction reproduces `(77)` `0̂` = `2(r−M)sinθ/√(r(r−2M))`, `(78)` `θ̂` = `{0,−2M sinθ/r²,0}`, `(78)` `φ̂` = `{0,0,−2M/r²}`, `(78)` `r̂` = `{2M√(r−2M)sinθ/r^{3/2}, 2M cosθ/(r^{3/2}√(r−2M)),0}` — **identical to the kernel**. The residuals are therefore exact and genuine.

---

## 3. Provenance Tables

Frame: **T**=tetrad spatial slot, **C**=coordinate spatial slot (converted in Phase 4), **scalar/label**=indexed by field label only.

### (77) `∂_i(√γ D^{α̂i}) − √γ(ρ_{α̂}+κP_{α̂})`
| Quantity | Owning eq | Owning module | Object | Key | Frame | Weight | A/B/C/D/E/F |
|---|---|---|---|---|---|---|---|
| `D^{α̂i}` | (123)/(122) | **DGREMConstitutive** (frozen) | `DGREMConstitutiveObject`/`Fields` | `"D"` | T→C (Phase-4 convert) | 1 | A consumed, **D converted** |
| `ρ_{α̂}` | (134)/(135) | **DGREMSparling**→**DGREMCharges** (frozen) | `DGREMChargeCurrentObject` | `"RhoO22"` | scalar/label | 1 | A consumed |
| `√γ` | (121) | DGREMFoliation (frozen) | `DGREMFoliationObject` | `"SqrtGamma"` | scalar | density | A |
| `P_{α̂}` | (76) | DGREMMatter (frozen) | `"P"` | label; vacuum 0 | — | A (0) |

### (78) `∂_t(√γD^{α̂k}) − ∂_i[αϵ^{kij}H^{α̂}_j + √γ(β^iD^{α̂k}−β^kD^{α̂i})] = −√γ(j^k+κJ^k)`
| Quantity | Owning eq | Owning module | Key | Frame | A–F |
|---|---|---|---|---|---|
| `D^{α̂k}` | (123)/(122) | DGREMConstitutive (frozen) | `"D"` | T→C | converted |
| `H^{α̂}_j` | (125)/(124) | DGREMConstitutive (frozen) | `"H"` | T→C | converted |
| `j^k_{α̂}` | (79) `=αs^k−β^kρ` | **DGREMCharges** (frozen) | `"FluxCurrent"` | T→C | consumed+converted |
| `s^k_{α̂}` | (136)/(137) | **DGREMSparling** (frozen) | `"SO22"`/`"S"` | T | injected via `j` |
| `ρ_{α̂}` | (134)/(135) | DGREMSparling/Charges (frozen) | `"RhoO22"` | label | via `j` (β=0 here) |
| `J^k` | (80) | (vacuum 0) | — | — | 0 |
| `α,β,√γ,ϵ` | — | Foliation/Core (frozen) | — | C/scalar/numeric | A |

### (89) `∂_t(√γρ_{α̂}) + ∂_i(√γ(αs^i_{α̂}−β^iρ_{α̂})) = −κ√γ Q_{α̂}`
| Quantity | Module | Key | Frame |
|---|---|---|---|
| `ρ_{α̂}` | DGREMSparling/Charges (frozen) | `"RhoO22"` | label |
| `s^i_{α̂}`/`j^i` | DGREMSparling/Charges (frozen) | `"SO22"`/`"FluxCurrent"` | T→C |
| `Q_{α̂}` | DGREMCharges `DGREMExchangeTerm` (frozen) | — | label; vacuum 0 |

### (83) `∂_t(√(−g)C_a) + ∂_i(√(−g)F^i_a)`
| Quantity | Source |
|---|---|
| `C_a` | `(77)` (DGREMConstraints, consumes frozen `D,ρ`) |
| `F^i_a` | `(78)` operator (DGREMMaxwellSystem, consumes frozen `D,H,j`) |
| `√(−g)` | DGREMMetric `"SqrtDetG"` (frozen) |

**Every source/charge quantity (`ρ`, `s`, `j`, `D`, `H`) is owned by a frozen Phase 1–3 module.** Phase 4 only *consumes and frame-converts* them; it does not own or compute them.

---

## 4. Source/Current Sector Trace

`ρ, s` construction (frozen `DGREMSparling`, bilinears O22 (134)–(137)) → `j^k=αs^k−β^kρ` (frozen `DGREMCharges` `"FluxCurrent"`) → consumed by Phase-4 `(78)`/`(89)` (converted to coordinate via the tetrad leg) and `(77)`/`(89)` for `ρ`.

CAS-computed tetrad source quantities for Schwarzschild (`0<θ<π`):
- `E^{0̂}_{r̂}=M/(r^{3/2}√(r−2M))` (only nonzero E; Coulomb), `trE=trB=0`.
- `D^{0̂}_{r̂}=2√(r−2M)/r^{3/2}`, `D^{0̂}_{θ̂}=cosθ/r` (from (122) `D^{0̂}=−ϵB`).
- `ρ_{0̂}=−1/r²`, `ρ_{î}=0` (from (134)/(135)).
- `H`, `s` populated from (124)/(125)/(136)/(137).

**Consistency check against the constraint it must satisfy:**
- `∂_i(√γ D^{0̂i}) = √(r−2M)·sinθ/√r` (computed from the converted `D`).
- `√γ ρ_{0̂} = −√r·sinθ/√(r−2M)`.
- **Ratio `= −(r−2M)/r = −α²`.** The Sparling charge `ρ_{0̂}` and the displacement-divergence `∂_i(√γ D^{0̂i})` — which the Gauss constraint asserts equal — differ by `−α²`.

The frame conversion is **not** the culprit: `(119)` `∂_i(√γ B^{α̂i})=0` passes using the *same* upper-slot conversion that `(77)` applies to `D`. The difference is solely that `(77)` compares `div(√γD)` to the source `ρ`, and they are mutually inconsistent by `−α²`.

---

## 5. Equation-by-Equation Comparison

| Eq | Paper (O22) | Definitions v1.0 | Implementation (post-remediation) | Transcription correct? | Failure source |
|---|---|---|---|---|---|
| (77) | `∂_i(√γD_a^i)=√γ(ρ_a+κP_a)` | §8.2/§12.2 identical | `gaussE` (div of converted `D` − `√γρ`) | **Yes** | **input `ρ` vs `D` inconsistent (`−α²`)** |
| (78) | `∂_t(√γD^k)−∂_i√γ(αε^{kij}H_j+βD adv)=−√γ(j+κJ)` | §8.2/§12.1 (curl weight now corrected) | `flux78`(αϵH, no √γ)+`src78`(−√γj) | **Yes** (weight fixed) | **input `j`(=αs) vs `curl(αH)` inconsistent** |
| (89) | `∂_t√γρ+∂_i√γ(αs^i−β^iρ)=−κ√γQ` | §12.1 identical | (89) eq | **Yes** | = divergence of `(78)` |
| (83) | `∂_t√(−g)C_a+∂_i√(−g)F^i_a=0` | §8.2 identical | propagation helper | **Yes** | inherits `(77)`+`(78)` |

The Phase-4 **transcriptions are correct** (signs, density weights, source/current terms, frame conversions all match the papers/definitions after remediation). The failures are **not** in the equation forms; they are in the **input source quantities** `ρ`, `s`, `j`, `D`, `H` supplied by the frozen modules.

---

## 6. Root Cause Analysis

For each remaining failure, traced to earliest source (runtime → equation → variable → module):

| Eq | 1 Artifact | 2 Assum | 3 Weight | 4 Frame | 5 Source-constr | 6 Current-constr | 7 Sign | 8 Transcription | 9 Ownership | 10 Genuine math | Earliest source |
|---|---|---|---|---|---|---|---|---|---|---|---|
| (77) | — | — | — | (fixed; 119 confirms) | **YES** (`ρ` vs `D`, `−α²`) | — | — | — | — | YES | frozen Sparling/Charges `ρ` (134)/(135) and/or Constitutive `D` (122) |
| (78) | — | — | — | — | — | **YES** (`j=αs` vs `curl(αH)`) | possible | — | — | YES | frozen Sparling `s` (136)/(137) and/or Constitutive `H` (125) |
| (89) | — | — | — | — | — | inherited | — | — | — | — | = `∂_i(√γ j)` = div of `(78)` |
| (83) | — | — | — | — | inherited | inherited | — | — | — | — | `(77)`+`(78)` |

**Earliest common source:** the gravitational **charge/current projection** (`ρ_a=n_μt^μ_a`, `s^i_a=γ^i_μt^μ_a`, bilinears (134)–(137)) and/or the **constitutive `D,H`** (122)–(125), all in frozen modules. The exact, clean `−α²` factor between `div(√γD^{0̂})` and `√γρ_{0̂}` is the signature of a **normal-vector index normalization (`n_μ` vs `n^μ`) or lapse-`α` weighting** inconsistency in that sector — `n_t = g_{tt}n^t = −α²·(1/α) = −α`, so an `n_μ`↔`n^μ` swap or a missing/extra `α²` in the projection produces exactly an `α²` discrepancy.

---

## 7. Verification Artifacts vs Genuine Failures

| Failure | Class | Proof |
|---|---|---|
| `(77)`,`(78)`,`(89)`,`(83)` (Schwarzschild) | **GENUINE** | Schwarzschild is a true vacuum solution ⇒ all DGREM constraints must vanish; the residuals are exact nonzero closed forms, **reproduced independently by CAS** (not FullSimplify/assumption/branch artifacts); the same assumption machinery returns exact `0` for the passing checks |
| not assumption/branch | confirmed | residuals are rational/√ closed forms nonzero under `M>0,r>2M,0<θ<π` |
| not frame | confirmed | `(119)` (same upper-conversion of `B`) passes; conversion validated |
| not transcription | confirmed | post-remediation equation forms match papers/definitions exactly (§5) |

All four remaining failures are **genuine mathematical inconsistencies** localized to the frozen source/charge/constitutive sector.

---

## 8. Candidate Explanations Ranked by Confidence

1. **(High) `n_μ`-vs-`n^μ` / `α`-normalization in the Sparling charge–current projection.** The exact `−α²` factor between `div(√γD^{0̂})` and `√γρ_{0̂}` matches an `n_μ↔n^μ` swap (`n_t=−α²n^t/α…`) or a missing/extra `α²` in `ρ_a=n_μt^μ_a` / `s^i_a=γ^i_μt^μ_a`. Location: `DGREMSparling` (§9) projections and/or the bilinears (134)–(137) (frozen).
2. **(Medium) Constitutive `D^{0̂}`/`H` normalization.** `D^{0̂}=−ϵ_{îĵk̂}B^{ĵk̂}` (122) and `H^{k̂}` (125) feed the constraints; an `α`/weight inconsistency there would equally produce the mismatch. Location: `DGREMConstitutive` (§10) (frozen). (Less likely alone, since `(117c)`/`(119)`, which exercise `B`/`D` structurally, now pass.)
3. **(Medium) Bilinear `(134)/(135)` factor or sign.** O22 §V D notes (134),(135) are "algebraic constraints among independently evolved variables"; a factor/sign slip in the implemented bilinear would not be caught by the frozen checks. Location: `DGREMSparling` (frozen).
4. **(Low) `j=αs−βρ` assembly (`(79)`).** Static `β=0` makes the `β` term inert here, so any `(79)` issue would be `s`/`ρ`-driven, i.e. subsumed by (1)/(3).
5. **(Very low) Phase-4 transcription.** Excluded: forms verified correct (§5); `(119)` confirms the conversion.

---

## 9. Recommended Next Investigation

(Analysis directions only — **no fix proposed, no code to be modified here**; note that all candidate locations are **frozen Phase 1–3 modules**, so any correction would require an explicit unfreeze decision outside the Phase-4 envelope.)

1. **Compute the geometric Sparling charge `ρ_{0̂}=n_μt^μ_{0̂}` for Schwarzschild from the pseudotensor (132)/(133)** and compare to the bilinear `(134)` value `ρ_{0̂}=−1/r²`. A discrepancy isolates the bug to the bilinear; agreement shifts it to `D`/`H` or the projection normalization.
2. **Audit the normal-vector usage** (`n_μ` vs `n^μ`, and any `α` factors) in `DGREMSparling`'s `ρ=n·t`, `s=γ·t` projections — the `−α²` signature points here first.
3. **Check `DGREMConstitutive` `D^{0̂}` (122) and `H` (125)** for an `α`/weight factor by verifying `∂_i(√γD^{0̂i})` against an independent Schwarzschild Hamiltonian-constraint evaluation.
4. **Confirm the structural identity `(89)=div(78)`** on the kernel (predicted exactly) to validate that closing `(78)` closes `(89)`.
5. **Re-run after any source-sector correction** through the unchanged Phase-4 assembly; Phase 4 needs no further change for these equations.

*No file was modified, no fix implemented, no patch generated. This audit is the deliverable.*
