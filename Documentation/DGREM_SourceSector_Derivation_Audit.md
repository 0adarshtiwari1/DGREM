# DGREM Source-Sector — Independent Derivation Audit (charge construction)

**Type:** Independent derivation audit. **No file modified, no fix implemented, no code changed.** Built by reading the source and papers directly and re-deriving from scratch; **prior audits were not trusted** and one of their conclusions is corrected here (see "Supersedes").

**Method:** every claim is reproduced by running the **independent Python reference** (`PythonReference/DGREM.py`) symbolically for Schwarzschild and Reissner–Nordström, and by re-reading O22/B25 equations at the PDF source. The Python engine is treated as an independent implementation (authority level 3), not as correct a priori.

**Supersedes:** `DGREM_SourceSector_Discrepancy_Audit.md` verdict ("Routes equivalent but implementation diverges — geometric-vs-bilinear non-equivalence in the B·H sector"). That audit correctly localized the residual to the `B·H_E` term but mis-attributed its *cause* to an intrinsic route non-equivalence. **The routes are in fact equivalent; the `B·H_E` term carries a sign typo in the constitutive relation (125).** This audit proves it.

---

## 0. Executive Summary

The surviving `2M/r³` charge residual is a **sign convention error on a single term of the constitutive relation `H^{k̂}_{î}` (O22 (125))** — the `ϵ E⁰̂` coupling:

| Source | (125) `ϵE⁰̂` term | `ρ₀̂` (Schwarzschild) | `ρ₀̂` (Reissner–Nordström) |
|---|---|---|---|
| O22 (125), printed | **`− ϵ^{k̂}_{î l̂} E^{0̂}_{l̂}`** | — | — |
| B25 (19), printed | **`− ϵ^{k̂ î l̂} E^{l̂}_{0̂}`** (index‑order slip; `E^{l̂}_{0̂}≡0`) | — | — |
| `DGREMConstitutive.wl` | **`− ϵ₃[k,i,l] E⁰̂_l`** (matches O22 literally) | `−1/r²` ✗ | `(Q²−r²)/r⁴` ✗ |
| **DGREM.py** | **`+ ϵ₃[k,i,j] E⁰̂_j`** | `(2M−r)/r³` ✓ | `(2Mr−Q²−r²)/r⁴` ✓ |
| geometric Sparling `−t⁰̂_{0̂}` (133) | (no `ϵ`) | `(2M−r)/r³ = −α²/r²` | `−α²/r²` |

**Only the `+` sign (DGREM.py) reproduces the geometric charge** `−α²/r²`, and it does so for *both* test spacetimes. With the `+` sign and the orientation‑corrected `D`, the Hamiltonian constraint **(77) closes exactly (residual `0`)**. With the `−` sign it fails by `2M·sinθ/(r√((r−2M)/r))`.

**Two independent defects, both required to close (77)/(78)/(89)/(83):**
1. **Orientation `ϵ₀₁₂₃` (rank‑4):** sets the sign of `B` → `D⁰̂`. Fixes the **LHS** `∂_i(√γ D^{0̂i})` of (77). (Established separately; the orientation tests T1/T3 pass.)
2. **Constitutive (125) `ϵE⁰̂` sign:** fixes `ρ` to equal the geometric charge. Fixes the **RHS** `√γ ρ` of (77). **This is the cause of the surviving `2M/r³`.**

These are orthogonal: (1) acts on `D` via the 4D Hodge; (2) acts on `ρ` via the 3D `ϵ₃E⁰̂` term and is orientation‑independent (it makes the orientation‑odd cluster `E·D + B·H_E` cancel to `0`).

---

## TASK A — Definitions of E, B, D, H, ρ, s, q, j across the four sources

All contractions explicit. Field label `α̂` (0..3); spatial tetrad index `î,ĵ,k̂` (1..3); `n^{β̂}=(1,0,0,0)`, `n_{β̂}=(−1,0,0,0)`; spatial indices raise/lower with `δ` (so up/down placement is numerically vacuous in the orthonormal frame).

### A.1 Field strength and projections

| Qty | O22 | B25 | DGREM.py | Mathematica |
|---|---|---|---|---|
| `F^{α̂}_{μν}` | `∂_μ A^{α̂}_ν − ∂_ν A^{α̂}_μ` (108) | (7) | `F[u,v]=∂_u A_v − ∂_v A_u` | `fieldStrengthDown` |
| `E^{α̂}_μ` | `F^{α̂}_{μν} n^ν` (114) | `n_λ F^{α̂μλ}` (9) | `E[u]=Σ_v n_v F^{uv}` (raised) | `fDown.nUp` |
| `★F` | `½ ε_{μνλσ}F^{λσ}` (A25) | — | `dF[u,v]=−Σ_{s,r} ε_{uvsr}F_{sr}/(2√(−g))` | `DGREMHodgeDual` (vol tensor `√(−g)ϵ₄`, `1/p!`) |
| `B^{α̂}_μ` | `(★F)_{μν} n^ν` | `n_λ★F^{α̂μλ}=ϵ_{μνκ}∂^νA^{α̂κ}` (8) | `B[u]=Σ_v n_v dF[u,v]` | `dualF.nUp` |

The frame conversion to the tetrad spatial slot is equivalent across implementations: Mathematica `eHat = E^{α̂}_μ A^μ_{î}` (lower index × inverse tetrad); DGREM.py `E_hat[a,î]=Σ_μ E^{aμ}A^{î}_μ` (raised index × tetrad). For the orthonormal spatial block `A^{îν}=A^ν_{î}`, so both give the same `E^{α̂}_{î}`.

### A.2 Constitutive relations (the locus of the defect)

| Eq | O22 (PDF, verbatim) | DGREM.py | Mathematica |
|---|---|---|---|
| `D^{0̂}_{î}` (122) | `−ϵ_{îĵk̂} B^{ĵk̂}` | `Dh[0,i]=−Σ ϵ(i,j,k)Bh[j,k]` | `−Σ eps3[[i,j,k]] bHat[[j+1,k+1]]` |
| `D^{k̂}_{î}` (123) | `−½(E^{k̂}_{î}+E^{î}_{k̂})+δ^{k̂}_{î}E^{l̂}_{l̂}` | same, `+1` trace | same, `+1` trace |
| `H^{0̂}_{î}` (124) | `½ ϵ_{îĵk̂} E^{ĵk̂}` | `Hh[0,i]=½Σ ϵ(i,j,k)Eh[j,k]` | `½ Σ eps3[[i,j,k]] eHat[[j+1,k+1]]` |
| **`H^{k̂}_{î}` (125)** | `−B^{î}_{k̂}+½δ^{k̂}_{î}B^{l̂}_{l̂} ` **`− ϵ^{k̂}_{î l̂} E^{0̂}_{l̂}`** | `−Bh[i,k]+½δ trB ` **`+ Σ ϵ(k,i,j)Eh[0,j]`** | `−bHat[i,k]+½δ trB ` **`− Σ eps3[[k,i,l]] eHat[[1,l+1]]`** |

The **only** structural difference in the entire forward chain is the **sign of the `ϵE⁰̂` term in (125)**: DGREM.py `+`, O22/Mathematica `−`. `DGREMConstitutive.wl` documents the override verbatim: *"frozen (125) carries `−ϵ^{k̂}_{î l̂}E^{0̂}_{l̂}`, whereas DGREM.py prints `+ϵ(k,i,j) E_hat[0,j]` … the frozen MINUS sign is implemented"* (authority "frozen spec > DGREM.py").

### A.3 Charge / current — exactly how `ρ₀̂` is computed

`ρ₀̂` (O22 (134)): `ρ_{0̂} = −½ ( E^{α̂}_{k̂} D_{α̂}^{k̂} + B^{α̂}_{k̂} H_{α̂}^{k̂} )`, summed over field label `α̂=0..3` and spatial `k̂=1..3`. Equivalently `ρ₀̂ = −½(E·D + B·H)` with `A·B = A^{α̂}_{ĵ}B^{α̂}_{ĵ}`.

| Source | `ρ₀̂` computation | Notes |
|---|---|---|
| O22 (134) | `−½(E·D + B·H)` | `D,H` from (122)–(125) |
| B25 (25) | `q₀̂ = −(√γ/2)(E·D + B·H)`, `ρ₀̂ = q₀̂/√γ` | identical to O22 × `√γ` |
| DGREM.py | `rho[0] = −½(ED_scalar + BH_scalar)`, `ED_scalar=Σ_k Σ_α E_hat[α,k]D_hat[α,k]`, `BH_scalar=Σ_k Σ_α B_hat[α,k]H_hat[α,k]` | `H_hat` uses **`+ϵE⁰̂`** |
| Mathematica | `chargeDensity`: `ρ⁰̂ = −½(DGREMDot[e,d] + DGREMDot[b,h])` | `h` uses **`−ϵE⁰̂`** |

**The `ρ₀̂` formula is identical in all four sources; the only thing that differs is the `H` fed into `B·H`, via the (125) sign.** That single sign propagates into `B·H` and is the entire `2M/r³`.

Remaining quantities (no inter-source structural divergence beyond the inherited (125) sign and the documented (127) trace and orientation conventions):
`ρ_{î}=−ϵ_{îĵk̂}B^{α̂ĵ}D_{α̂}^{k̂}` (135); `s^{î}_{0̂}=−ϵ^{îĵk̂}E^{α̂}_{ĵ}H_{α̂k̂}` (136); `s^{î}_{ĵ}=E^{α̂}_{ĵ}D_{α̂}^{î}+B^{α̂î}H_{α̂}^{ĵ}−½δ^{î}_{ĵ}(E·D+B·H)` (137); `q_{α̂}=√γρ_{α̂}`, `j_{α̂}=√γ s_{α̂}` (B25 25–28); `j^k_{α̂}=αs^k_{α̂}−β^kρ_{α̂}` (79).

---

## TASK B — Re-derivation of (122)–(125), (132)–(135); is bilinear = geometric *required*?

**Provenance of the constitutive relations (O22, page 12, verbatim):** *"These constitutive relations can be obtained from Eqs. (95) and (110), which determine the relations between … H^{α̂}, D^{α̂}, E^{α̂}, B^{α̂}."* So (122)–(129) are **derived** by inverting the connection relations (95)/(110) and the reconstruction (115). They are the algebraic re-expression of the **same** Nester–Witten/Sparling objects, not an independent theory.

**Provenance of the bilinear charge (O22 (132)–(135)):** the Sparling pseudotensor `t^{γ̂}_{α̂}` (132)/(133) is `ω`‑quadratic; the charge is `ρ_{α̂}=n_μ t^μ_{α̂}=−t⁰̂_{α̂}` (76). The field‑bilinear forms (134)/(135) are obtained by substituting the reconstruction (115) `F^{α̂}=nE−En−εnB` (and the same for `★U`) into `t`. Hence **(134) is `(133)` re‑expressed in `(E,B,D,H)`** — an algebraic identity at the continuum level.

**Does O22 *require* `ρ_bilinear = ρ_geometric`?** **Yes, at the continuum/pointwise level.** O22 (page 14) states the only caveat explicitly: *"if the momentum densities are evolved using a **finite volume scheme**, these relations … should not be expected to hold strictly … the representation … is that of a **volume average**."* The non‑strictness is a property of **finite‑volume discretization**, not of the continuum algebra. For an exact symbolic evaluation on an analytic metric (Schwarzschild/RN), `(134)` is an exact algebraic identity and **must** equal `(133)`. The equality is therefore a **paper requirement**, not an assumption injected by an implementation.

**Proof / disproof for the implementation.** Computed exactly (Python engine, Schwarzschild):
- with O22's literal (125) `−ϵE⁰̂`: `ρ_bilinear = −1/r² ≠ ρ_geometric = (2M−r)/r³`. The required identity **fails**.
- with DGREM.py's (125) `+ϵE⁰̂`: `ρ_bilinear = (2M−r)/r³ = ρ_geometric`. The required identity **holds**.

**Conclusion:** the identity is required and *can* hold; it fails **iff** the (125) `ϵE⁰̂` term carries the printed `−` sign. Therefore the `−` sign is inconsistent with O22's own (76)/(133), and the `+` sign is the one the derivation demands.

---

## TASK C — Analytic Schwarzschild derivation (every step)

Tetrad `A^{α̂}_μ = diag(α, 1/α, r, r sinθ)`, `α=√(1−2M/r)`; `n_{β̂}=(−1,0,0,0)`. Only nonzero electric field: `E^{0̂}_{r̂} = M/(r^{3/2}√(r−2M))` (Coulomb, B25 (30) `E^{t̂}_R=M/R²`). Magnetic field `B^{0̂}=0`; spatial `B^{k̂}` nonzero (angular, `∼M/r³`, B25 "B≃M/R³").

**Step 1 — `D⁰̂` (122).** `D^{0̂}_{î} = −ϵ_{îĵk̂}B^{ĵk̂}`. With the implementation orientation `ϵ₀₁₂₃=+1`: `D^{0̂}_{r̂} = +2√(r−2M)/r^{3/2}`. Geometric `D^{0̂}_{r̂}=−2√(r−2M)/r^{3/2}` (Nester–Witten, `−★u·n`, no `ϵ`). They are equal under the orientation flip (`ϵ₀₁₂₃=−1`).

**Step 2 — `E·D`.** Only the `α̂=0̂` row of `E` is nonzero, so `E·D = E^{0̂}_{r̂}·D^{0̂}_{r̂} = [M/(r^{3/2}√(r−2M))]·[±2√(r−2M)/r^{3/2}] = ±2M/r³`. (`+` at `ϵ₀₁₂₃=+1`; `−` flipped.) **Orientation‑odd; independent of the (125) sign.**

**Step 3 — `B·H` (the (125)-sign-sensitive sector).** Split `H^{k̂}=H_B^{k̂}+H_E^{k̂}` with `H_B=−B^{î}_{k̂}+½δ trB` (magnetic part) and `H_E=∓ϵ₃^{k̂}_{î l̂}E^{0̂}_{l̂}` (the (125) term). Running the Python engine:

| sign of (125) | `E·D` | `B·H` | `ρ₀̂=−½(E·D+B·H)` |
|---|---|---|---|
| `+ϵE⁰̂` (DGREM.py) | `2M/r³` | `2/r² − 6M/r³` | `(2M−r)/r³` |
| `−ϵE⁰̂` (O22/Mma) | `2M/r³` | `2/r² − 2M/r³` | `−1/r²` |

The magnetic part `−½·B·H_B = (2M−r)/r³ = ρ_geom` **exactly** in both. The difference is entirely `B·H_E`: `+` sign ⇒ `B·H_E=−2M/r³` so `E·D+B·H_E=0`; `−` sign ⇒ `B·H_E=+2M/r³` so `E·D+B·H_E=4M/r³`. Thus

> `ρ_field = ρ_geom − ½(E·D + B·H_E)`, and `(E·D + B·H_E) = 0` **iff** (125) uses `+ϵE⁰̂`.

**Step 4 — `ρ_geom`.** O22 (133) `ρ₀̂=−t⁰̂_{0̂}` from the `ω`‑quadratic pseudotensor (`Commutation`×`DualU`, no `ϵ`): `(2M−r)/r³ = −α²/r²`. Independent of orientation and of (125).

**Step 5 — Hamiltonian constraint (77), `∂_i(√γ D^{0̂i}) − √γ ρ₀̂`** (Python, with the orientation‑corrected geometric `D`):
- `+ϵE⁰̂`: residual **`0`** (exact).
- `−ϵE⁰̂`: residual `2M·sinθ / (r√((r−2M)/r)) ≠ 0`.

**Reissner–Nordström cross‑check** (independent second spacetime, `α²=1−2M/r+Q²/r²`):
- `+ϵE⁰̂`: `ρ₀̂ = (2Mr−Q²−r²)/r⁴ = −α²/r²` ✓ (= geometric).
- `−ϵE⁰̂`: `ρ₀̂ = (Q²−r²)/r⁴` ✗.

The `+` sign reproduces `−α²/r²` for both spacetimes — confirming it is the general algebraic identity, not a Schwarzschild coincidence.

---

## TASK D — Four-way comparison; first point of divergence

| Stage | O22 | B25 | DGREM.py | Mathematica | First divergence |
|---|---|---|---|---|---|
| `F,E` | (108)/(114) | (7)/(9) | ✓ | ✓ | none |
| `★F`,`B` orientation | App A ⇒ `ϵ₀₁₂₃=−1` | (8) ⇒ `B=+curl` (needs `ϵ₀₁₂₃=−1`) | `ϵ₀₁₂₃=+1` (sympy `LeviCivita`) | `ϵ₀₁₂₃=+1` (Mma `LeviCivitaTensor`) | **(divergence 1) 4D orientation** — papers `−1`, both codes `+1` |
| `D⁰̂` (122),`D^{k̂}`(123),`H⁰̂`(124) | ✓ | ✓ | ✓ | ✓ | none (3D `ϵ₃` agrees) |
| **`H^{k̂}` (125) `ϵE⁰̂`** | **`−ϵ E^{0̂}_{l̂}`** | **`−ϵ E^{l̂}_{0̂}`** (index slip) | **`+ϵ E^{0̂}_{ĵ}`** | **`−ϵ E^{0̂}_{l̂}`** | **(divergence 2) sign of the `ϵE⁰̂` term** — DGREM.py `+`, everyone else `−` |
| `ρ₀̂` (134) | `−½(E·D+B·H)` | `q₀̂=√γ·(same)` | `+`‑sign `H` ⇒ `=ρ_geom` | `−`‑sign `H` ⇒ `≠ρ_geom` | inherited from divergence 2 |

**Two distinct first divergences, each a sign convention:**
- **Divergence 1 — the 4D Levi‑Civita orientation `ϵ₀₁₂₃`** (specific equation: the Hodge dual `★F`, O22 (A25) with App A (A18)/(A20)/(A22); contraction: `B=★F·n`). Papers fix `−1`; both DGREM.py and Mathematica use `+1`. Effect: flips `B` and hence `D⁰̂` relative to the geometric route. (DGREM.py reproduces `ρ` correctly *despite* this because `ρ` is orientation‑independent once (125) is correct — see Task E — but `D⁰̂`, and thus the LHS of (77), still needs the flip.)
- **Divergence 2 — the sign of the `ϵE⁰̂` term in (125)** (specific equation O22 (125); contraction `ϵ^{k̂}_{î l̂} E^{0̂}_{l̂}` in `H^{k̂}`; index placement: field‑label‑`0̂` electric field, spatial `l̂`). DGREM.py `+`; O22/B25/Mathematica `−`. Effect: the `2M/r³` charge residual.

**Index‑placement note (B25 (19)):** B25 prints the term as `−ϵ^{k̂î l̂} E^{l̂}_{0̂}`. The object `E^{l̂}_{0̂}` (field label `l̂`, frame slot `0̂`) is **identically zero** because `E⊥n` (`E^{α̂}_{β̂}n^{β̂}=0`). So B25 (19) as printed would annihilate the term — an index‑order transcription slip for O22's `E^{0̂}_{l̂}`. Both papers nonetheless carry the **minus** sign; B25's slip does not rescue it.

---

## TASK E — Origin of the surviving `2M/r³`

| Candidate origin | Verdict | Evidence |
|---|---|---|
| Constitutive relations | **YES — this is it** | Flipping *only* the (125) `ϵE⁰̂` sign moves `ρ_field` from `−1/r²` to `(2M−r)/r³=ρ_geom`, for Schwarzschild **and** RN. Nothing else changed. |
| Charge construction | partly (carrier) | (134) is correct as written; it merely *propagates* the (125) sign through `B·H`. The defect lives in (125), surfaced by (134). |
| Index placement | contributing (B25 only) | B25 (19) `E^{l̂}_{0̂}` index‑order slip (`≡0`); not the cause of the Mathematica residual (Mathematica uses the correct `E^{0̂}` index, wrong sign). |
| Tetrad / metric contraction | NO | frame conversions verified equivalent (Python `E^{aμ}A^{î}_μ` = Mma `E^a_μ A^μ_{î}`); `δ` raises/lowers spatial tetrad indices, numerically vacuous. |
| Normalization (`√γ`,`α`,`n_μ` vs `n^μ`) | NO | the `−α²` ratio `ρ_field/ρ_geom` is fully explained by the (125) sign; no `α`/`n` factor is needed. (This corrects `RemainingResiduals_Audit`'s `n_μ`‑vs‑`n^μ` hypothesis.) |
| Sign convention | **YES** | the defect *is* a sign — on the (125) `ϵE⁰̂` term. |
| Geometric‑vs‑bilinear non‑equivalence | **NO (refuted)** | with the correct (125) `+` sign, `ρ_bilinear = ρ_geometric` for Schwarzschild and RN, and (77) closes exactly. The routes **are** equivalent. (This corrects `Geometric_vs_Constitutive_Consistency_Audit` and the prior `SourceSector_Discrepancy_Audit`.) |
| Orientation | NO (for `ρ`) | `ρ_field` is orientation‑independent once (125) is correct (the cluster `E·D+B·H_E` cancels in both orientations). Orientation governs `D⁰̂`/(117c), a *separate* defect. |

**Diagnosis.** The source sector has **two independent sign defects**: (1) the 4D orientation `ϵ₀₁₂₃` (controls `D⁰̂`/`B`/(117c); both codes use `+1`, papers require `−1`); and (2) the `ϵE⁰̂` term sign in constitutive (125) (controls `ρ`; Mathematica/O22/B25 use `−`, DGREM.py and the geometric definition require `+`). The surviving `2M/r³` after the orientation tests is defect (2). With both corrected, `(77)` closes exactly (verified, residual `0`) and `ρ_bilinear=ρ_geometric=−α²/r²` for both Schwarzschild and Reissner–Nordström.

---

## Possible Corrections — ranked by confidence (NOT implemented; for approval)

1. **(95% — highest) Constitutive (125) `ϵE⁰̂` sign `−` → `+`.** Change `H^{k̂}_{î}` to `−B^{î}_{k̂}+½δ^{k̂}_{î}B^{l̂}_{l̂} + ϵ^{k̂}_{î l̂}E^{0̂}_{l̂}` (i.e. `DGREMConstitutive.wl` `hBlock` `−Sum[eps3…]` → `+Sum[eps3…]`, and spec §10). *Evidence:* matches the independent DGREM.py reference; makes `ρ_bilinear=ρ_geometric=−α²/r²` for Schwarzschild **and** RN; closes (77) exactly. *Caveat:* contradicts the literal O22 (125)/B25 (19) printed sign — i.e. asserts a shared O22→B25 typo (precedented: the (127) trace `−½→+½`, Resolution Report C2). Confidence in the *physics* is very high; the residual 5% is the open question of whether O22 intends `−` with some unstated index/sign convention that the symbolic reading misses.
2. **(90%) Re‑derive (125) from O22 (95)/(110)/(115) to confirm the `+` sign analytically.** Not a code change — a first‑principles check that would move item 1 from 95% to certainty, by deriving the `ϵE⁰̂` sign directly from the connection inversion rather than inferring it from `ρ`-consistency.
3. **(85%) Orientation `ϵ₀₁₂₃` `+1 → −1` (rank‑4 only).** Independent of item 1; fixes `D⁰̂`/`B`/(117c) (LHS of (77)). Required *in addition* to item 1 to close the full sector. Must revert the Phase‑4 (117c) sign patch; must leave rank‑3 `ϵ₃` untouched. (Same evidence as the orientation audits + T1.)
4. **(40%) Routing workaround (consume geometric `ρ,s` for the constraints) instead of fixing (125).** Closes (77)/(78) numerically by sidestepping the bilinear, but leaves the constitutive `H` (and thus the evolved Ampère sector (78), which *uses* `H`) carrying the wrong sign. Treats the symptom, not the cause. Lower confidence as a correctness fix.
5. **(10%) Leave (125) at `−` and treat the `2M/r³` as the finite‑volume "not strictly held" slack (O22 p14).** Disfavored: the caveat is explicitly about finite‑volume *discretization*; the symbolic Schwarzschild/RN evaluation is pointwise/continuum, where the identity must hold — and DGREM.py shows it does with `+`.

---

## STOP

No file has been modified, no fix implemented, no code changed. The above corrections are ranked candidates only. **Awaiting explicit approval before recommending or making any code change.**

*Which derivation is correct, per papers + code:* the **geometric Sparling charge `ρ=−t⁰̂` (O22 (76)/(133))** and the **field‑bilinear `ρ=−½(E·D+B·H)` (O22 (134))** are the same quantity and agree — provided the constitutive `H^{k̂}` (125) carries `+ϵE⁰̂` (the DGREM.py sign), not the `−` printed in O22/B25. The independent Python reference, which reproduces known solutions, uses `+`; the Mathematica implementation uses `−`; the `−` is the source of the `2M/r³`.
