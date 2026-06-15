# DGREM Specification — Resolution Report

**Purpose.** Final reconciliation pass over `DGREM_Mathematical_Definitions.md` against the audit
(`DGREM_Mathematical_Audit.md`), the two source papers, and the reference implementation. This report
records *how* each Critical finding and each Major finding that affects mathematical correctness was
resolved, and the resulting edits frozen into `DGREM_Mathematical_Definitions_v1.0.md`.

**This is not a new audit.** No new findings are raised. Each row resolves an existing finding.

## Authority hierarchy applied

1. **O22** — Olivares et al., *Phys. Rev. D* **105**, 124038 (2022). Primary derivation.
2. **B25** — Boyeneni, Wu & Most, *Phys. Rev. Lett.* **135**, 101401 (2025). Applies/visualises the formulation.
3. **DGREM.py** — reference implementation; reproduces Schwarzschild and Kerr (used to break ties where the papers are ambiguous or where both papers carry the same typo).

Both papers were read in full (O22 pp. 1–25 incl. Appendices A–C; B25 main text + Appendices A–C). The
disputed equations were checked at the source, not from the synthesised specification.

A key structural fact governs several rows below: **B25 derives its constitutive/stress equations from
O22 and cites it for them**, so where O22 carries a typo, B25 carries the *same* typo. Independent
arbitration therefore comes from (a) first-principles re-derivation from O22 (93)/(95)/(110)/(113), and
(b) the Python reference, which reproduces known solutions.

---

## Critical findings

| Issue | Source | Resolution | Impact on Mathematica implementation |
|---|---|---|---|
| **C1 — Sparling spatial stress (137): magnetic term index placement.** Audit: in `s^{î}_{ĵ}=E^{α̂}_{ĵ}D_{α̂}^{î}+B^{α̂}_{î}H_{α̂}^{ĵ}−…`, the magnetic term carries `î` down / `ĵ` up, transposed relative to the LHS `s^{î}_{ĵ}` and to the electric term. | O22 (137) [p.14] is *printed exactly as the spec has it* (magnetic term `B^{α̂}_{î}H_{α̂}^{ĵ}`). B25 (14) gives only the covariant `t^{β̂}_{α̂}` form, not the spatial bilinear, so it does not arbitrate. DGREM.py (`calculate_charges_and_currents`) implements the O22 form verbatim — `contract_alpha(B_hat,H_hat,i,j)` stored at `s[j,i]` — and reproduces Schwarzschild/Kerr. | **Resolved as NOTATIONAL, not a math error.** In the orthonormal tetrad frame spatial indices raise/lower with `δ_{îĵ}` (identity), so up/down placement is numerically vacuous; and on-shell the spatial stress is symmetric (it equals the symmetric Einstein projection `E_{ij}` via O22 (82)), so the transpose changes nothing physical. The O22 (137) form is retained verbatim as authoritative. A clarifying note is added. The audit's *observation* is correct; its *prescribed correction* (re-orient the term) is unnecessary and would diverge from O22 and the validated Python. | Implement `s^{î}_{ĵ}` with the **exact contraction the Python uses**: electric part `Σ_α̂ E^{α̂}_{ĵ} D_{α̂}^{î}`, magnetic part `Σ_α̂ B^{α̂}_{î} H_{α̂}^{ĵ}`, trace part `−½ δ^{î}_{ĵ}(E·D+B·H)`. No metric factors on spatial tetrad slots (use `δ`). Tag `α̂` as the contracted `CollectionLabel`. A symmetry self-check `s^{î}_{ĵ}=s^{ĵ}_{î}` may be asserted on constraint-satisfying data only. |
| **C2 — Constitutive trace contradiction (123) vs (127).** Audit: `tr` of (123) gives `E^l_l=½D^l_l`; `tr` of (127) gives `E^l_l=−5⁄2 D^l_l`; the two force `tr D = tr E = 0`, which would also nullify the √γ evolution (121). | **The contradiction is real and present in BOTH papers.** O22 (123) [p.13] has `+δ^{k̂}_{î}E^{l̂}_{l̂}` (⇒ `tr D = 2 tr E`); O22 (127) [p.13] and B25 (20) [p.3] *both* have `−½δ^{ĵ}_{k̂}D^{l̂}_{l̂}` (⇒ `tr E = −5⁄2 tr D`); O22 propagates the same `−5⁄2` into (121) and its derivation (C5, p.24). First-principles re-derivation from O22 (93)+(113) (D_{k̂}^{î}=−ω_{î0̂k̂}+δ_{îk̂}ω_{ĵ0̂ĵ}, E_{k̂î}=ω_{k̂0̂î}−ω_{k̂î0̂}) gives **`tr D = 2 tr E` unconditionally**, confirming (123). DGREM.py implements (123) with the `+1` trace coefficient and never uses (127). | **(123) is correct; the `−½` trace coefficient in (127) is a typo (shared O22→B25). Corrected to `+½`:** `E^{ĵ}_{k̂} = −D^{k̂}_{ĵ} + ½δ^{ĵ}_{k̂}D^{l̂}_{l̂} + ε^{ĵ}_{k̂l̂}H^{0̂}_{l̂}` ⇒ `tr E = ½ tr D`, consistent inverse of (123). **(121) coefficient `5⁄2` is the same typo propagated; corrected to `−½`:** `∂_t√γ − ∂_i(√γ β^i) = −½ α√γ D^{k̂}_{k̂}` (re-derived two ways: O22 (C5) chain with corrected trace, and directly from det-evolution of `√γ=det(A^{î}_i)` via (116), `∂_t ln√γ ⊃ −α tr E = −½ α tr D`). (123) unchanged. The user independently confirmed this as a paper typo. | Constitutive substitution `E^{ĵ}_{k̂}[D,H^{0̂}]` uses the **corrected** (127) with `+½`. The `√γ`-evolution module uses the **corrected** (121) with `−½`. Note: all DGREM.py test spacetimes are static so `tr D=0`, which is why the wrong coefficient was invisible there — **the Mathematica verification suite MUST add a dynamical or non-trivial-`tr D` test** (e.g. a slicing with `tr D ≠ 0`) to exercise the corrected coefficients; static cases will pass either sign. Keep `√γ` as an independently evolved variable per O22 §V D. |

---

## Major findings affecting mathematical correctness

| Issue | Source | Resolution | Impact on Mathematica implementation |
|---|---|---|---|
| **§2.4 Hodge dual missing `1/p!`.** `(★A)=ε A^{a1…ap}` lacks the factorial. | O22 (A25) [p.23] prints it without `1/p!` (factorial-absorbing GR shorthand, strict-ordered sum). DGREM.py computes `★F` with an explicit `/(2·sqrt_det_g)` — i.e. it **includes** `1/p! = 1/2` for a 2-form and sums over all index values. | Restore the explicit factor for the all-index-sum convention used in code: `(★A)_{a_{p+1}…a_4} = (1/p!) ε_{a_1…a_p a_{p+1}…a_4} A^{a_1…a_p}`. Note O22 (A25) is the same number under a strict-ordered sum. | Hodge routine must divide by `p!` when summing over **all** index permutations (matches Python `/2` for 2-forms). Omitting it double-counts by `p!`. Keep volume **tensor** `ε=√(−g)ϵ` distinct from symbol `ϵ`. |
| **§7.2 vs §12.1 — `√γ` weight on (116).** `√γ ε_{ilk}β^l B` vs `ε_{ilk}β^l B`. | O22 (116) [p.12] writes it both ways and states they are equal: `−αE^{î}_i − ε_{ilk}β^l B^{îk} = −αE^{î}_i − √γ ϵ_{ilk}β^l B^{îk}` (volume tensor `ε`=`√γ ϵ`). §12.1 dropped the `√γ` while using the **symbol** `ϵ`. | §12.1 (116) corrected to carry `√γ` with the symbol: `… − √γ ϵ_{ilk}β^l B^{îk}` (equivalently `− ε_{ilk}β^l B^{îk}` with the volume tensor). | Tetrad-evolution flux term must include the `√γ` density weight when the Levi-Civita **symbol** is used. A missing `√γ` corrupts the shift/transport term in curvilinear/non-unit-`√γ` coordinates. |
| **§7.2 vs §12.2 — `√γ` on constraint (117c).** `√γ B^{îk}=…` vs `B^{îk}=…`. | O22 derivation (117) [p.12] has `√γ B^{îk}=ϵ^{ijk}∂_i A^{î}_j`; O22 summary §VI B [p.14] drops the `√γ`. Internal O22 inconsistency. `ε^{ijk}=ϵ^{ijk}/√γ` (A23) shows the `√γ` form (with symbol) is correct. B25 (8) absorbs `√γ` into the orthonormal `ϵ`. DGREM.py builds `B` via the Hodge dual carrying the `√(−g)` weight. | (117c) corrected to `√γ B^{îk} = ϵ^{ijk}∂_i A^{î}_j` (symbol), matching O22 (117), spec §7.2 and §17.2(4). | Curl/constraint module: `B^{îk} = (1/√γ) ϵ^{ijk}∂_i A^{î}_j`. Track the `√γ` weight explicitly; it cancels only in unit-`√γ` Cartesian tests. |
| **§§7,8,12 — `ϵ` (symbol) vs `ε` (tensor) mixing.** Inconsistent tagging. | §4.1 mandates separation; O22 uses the volume tensor `ε` in derivations and the symbol `ϵ` with explicit `√γ`/`α` in 3+1 forms (A20–A24). | Adopt one global convention: **Levi-Civita symbol `ϵ` (numeric ±1,0) with `√γ`/`α` shown explicitly**, matching DGREM.py (`sp.LeviCivita` + explicit `√(−g)`). Every `ϵ`/`ε` in §§7,8,12 tagged accordingly in v1.0. | Two distinct objects in code: `LeviCivitaSymbol` (no weight) and `VolumeTensor=√(−g)·symbol`. Never let a contraction silently mix them; this is O22's self-identified most error-prone area (§17.3). |
| **§7.2/§12.2 — curl field-label/coordinate index clash.** `B^{îk}=ε^{ijk}∂_i A^{î}_j` reuses glyph `î`/`i`. | O22 (117c) carries the same glyph reuse; mathematically unambiguous but implementation-hazardous. | Relabel the field label to a distinct hatted letter: `√γ B^{âk} = ϵ^{ijk}∂_i A^{â}_j` (field label `â` ≠ summed coordinate `i`). | Curl must run **per field label**; the label index is carried separately from the summed spatial index. DGREM.py avoids the clash by computing `B` as `★(dA)·n` rather than the literal curl. |
| **§3.4 — Eulerian projection template sign/placement for `u_a`.** Template does not match §8 `u`-projections. | O22 (73)–(75) [p.9]: `H_a^μ=u_a^{μν}n_ν`, `D_a^μ=−★u_a^{μν}n_ν` (**extra minus on D**); reconstruction `u_a^{μν}=n^μH_a^ν−n^νH_a^μ+ε^{μναβ}n_α D_{aβ}`, `★u_a^{μν}=−n^μD_a^ν+n^νD_a^μ+ε^{μναβ}n_α H_{aβ}`. The `F`-projection (115) has `−εB`; the `u`-projection has `+εD` and the extra minus. They are **not** sign-identical. DGREM.py never projects `u` directly — it gets `D,H` from `E,B` via the constitutive relations. | The "implement once, reuse" template is valid for `F→(E,B)` only. The `u→(D,H)` projection is annotated with the O22 (73)–(75) signs (minus on `D`, `+ε` terms). | Provide the 2-form→(E,B) projector for `F`, and either (a) a separate `u→(D,H)` projector with the documented signs, or (b) follow DGREM.py and obtain `D,H` algebraically from `E,B` via (122)–(125). Do not blindly reuse the `F` signs for `u`. |
| **§9 — undefined hatted index `d̂` in (133).** Trace dummy `d̂` not in the five index families. | O22 (133) [p.13] uses `d̂`; B25 (14) uses `λ̂` for the same 0–3 tetrad trace dummy. | Relabel to a defined hatted 0–3 tetrad dummy `λ̂` (B25 convention) and add hatted early-Latin/Greek as an orthonormal-generic 0–3 dummy in §1.1. Purely a labelling fix. | Trace term `−¼ δ^{γ̂}_{α̂} F^{δ̂}_{β̂λ̂} ★u^{δ̂β̂λ̂}` sums `λ̂` over 0–3 in the tetrad frame. No functional change. |
| **§10 vs §12.5 — equation number for `D^{0̂}_î=−ε B^{ĵk̂}`.** Labeled (122) in §10, (123) in §12.5. | O22 *derivation* (p.13) labels it **(122)**; O22 *summary* §VI D (p.15) mislabels it **(123)** — O22's own internal inconsistency, inherited by the spec. | Standardise to **(122)** throughout (the derivation label). | Cross-reference scheme: one canonical number per relation. No math change. |
| **§10 — `D^{î}_ĵ=D^{ĵ}_î` symmetry citation.** Attributed to "(128)-summary" but (128) is the `B^{0̂}` relation. | O22 text (p.13) states (122)+(123) **imply** `D_{îĵ}` symmetric; O22 summary §VI D (p.15) lists the symmetry as (128) — again a derivation/summary number clash. | State the D-symmetry as a **derived** algebraic constraint (consequence of (122)+(123)), not a standalone numbered axiom; drop the spurious citation. | May be asserted as an invariant/self-check on `D`; it is enforced automatically once `D` is built from (122)+(123). |
| **§11.2 — undefined `I_î` in B25 (28).** `j_î=√γ(E:D_î+B:H_î+q_{0̂}I_î)`. | B25 (28)/(text, p.3) writes the colon product and `I_î` schematically; B25's own colon definition `A:B_î=A^{k̂}_{α̂}B^{α̂}_î` even leaves a free `k̂`. DGREM.py computes `j_î` via the **explicit O22 (137) Sparling stress × √γ**, never via the `I_î` packaging. Since `q_{0̂}=−(√γ/2)(E·D+B·H)`, the term `q_{0̂}I_î` is exactly the `−½δ(E·D+B·H)` trace term of (137), i.e. `I_î` is the Kronecker/identity structure. | `I_î` defined as the identity (Kronecker) structure folding the stress-trace term; the spatial current is implemented operationally via O22 (136)–(137). The dangling §17 cross-reference is supplied. The user confirmed this resolution is the one used in DGREM.py. | Implement `j^k_{α̂}=α s^k_{α̂}−β^k ρ_{α̂}` with `s` from (136)/(137); the B25 (25)–(28) `q,j` are the same quantities × `√γ` (thin diagnostic layer). Do **not** introduce a free-floating `I_î` object. |
| **§11.3 — Lorentz force (31) sign/operator.** `+(j×B)_î` vs vector `F=ρE−J×B`; ambiguous `·`. | B25 (31) [p.3] prints exactly `F_î=E_î·j_{0̂}+E^{0̂}_î q_{0̂}+(j×B)_î` and equates it to `F=ρE−J×B`; the index/vector sign reconciles through cross-product ordering (`j×B=−B×j`). The `·` is field-label contraction keeping the free spatial slot. Diagnostic only; not in the active DGREM.py path. | Present B25 (31) verbatim; annotate the cross-product ordering convention and that `·` contracts the field label `α̂` while retaining the spatial index. Marked diagnostic (off evolution path). | Optional diagnostic module. Define `·` here as `Σ_α̂`, not full §2.9 dot. Not required to freeze the evolution system. |
| **§12 — coordinate vs tetrad spatial slot on `D/E/B/H`.** State vector `D^{α̂}_i`, `A^{k̂}_i` (unhatted `i`) vs constitutive `D^{α̂}_î` (hatted). | **Intentional in O22.** Evolved/flux variables carry **coordinate** spatial slots `A^{î}_i`, `D^{α̂}_i` (O22 state vector p.12) for flux-conservative form; constitutive relations (122)–(129) hold in the **tetrad** frame (hatted slots), "where the constitutive relations are valid" (O22 §VI F). DGREM.py converts explicitly: `E_hat[a,î]=Σ_μ E[a][μ]·A^{î}_μ` before applying constitutive relations. | Document the two frames and the single conversion point (the tetrad `A^{î}_μ`). Not an inconsistency once the conversion is stated; v1.0 makes the frame of every spatial slot explicit. | Carry both representations; convert coordinate↔tetrad spatial slots **only** at the constitutive-relation boundary via `A^{î}_μ`/`A^μ_{î}` (exactly as DGREM.py does). Tag each field's spatial slot frame in the type system. |
| **§13 vs §14 — `DT_a=0` on the collection index.** §14 applies exterior-covariant `D` to non-tensorial `a`, which §8.4 forbids. | O22 footnote 4 (p.10) writes `DT_a=0` as shorthand for `∇_μ T^μ_ν=0`; the operational form actually used is O22 (85)/(87): `dT_a=ω^b_a∧T_b`, `∂_μ(√(−g)T^μ_a)=√(−g)ω^b_{aμ}T^μ_b`. | Clarify: `DT_a=0` is O22's formal/covariant shorthand; the **operational** implementation uses the `d+ω∧` form (§13). §8.4's prohibition stands — `D` is not applied to `a` in code. | Conservation implemented as `dT_a=ω^b_a∧T_b` (component form (87)), never as a covariant-exterior derivative acting on the collection label. |
| **§17.1/§17.3 — blanket `j^{B25}_{α̂}=√γ s_{α̂}` weight.** Audit: justified only for the `0̂` (Poynting) component. | B25 (25)–(28) all carry `√γ` (`q_{0̂}=√γρ_{0̂}`, `q_î=√γρ_î`, `j_{0̂}=√γ s_{0̂}`, and `j_î=√γ×(137)`). DGREM.py `calculate_PRL_charges_and_currents` multiplies **every** component (incl. the spatial `j_î` built from (137)) by `sqrt_gamma`. | The blanket relation **holds component-by-component**, including the spatial current. §17.3 corrected to state this (not `0̂`-only). | Single `√γ` diagnostic layer over the O22-unweighted core, applied uniformly to all `q,j` components. |
| **α typo `α=−1/g^{tt}`.** (Listed under verification items.) | O22 p.4 prints `α=−1/g^{tt}`; this gives `α^2`, not `α`. Correct relation `α=(−g^{tt})^{−1/2}`. DGREM.py uses the correct form throughout (e.g. `α=√(1−r_s/r)`). User confirmed typo. | Use `α=(−g^{tt})^{−1/2}` (equivalently `α^2=−1/g^{tt}`). §3.2/§17.2(5) already flagged it; frozen as the correction. | Lapse constructor: `α=(−g^{tt})^{−1/2}`. Never the literal `−1/g^{tt}`. |

---

## Minor findings folded in (cleanliness, non-blocking)

These do not affect mathematical correctness but were normalised in v1.0 for unambiguous implementation:
re-lettering the §2.5 covariant-derivative dummy off the reserved `i` family; normalising the field-collection
label to `α̂` per §17.1; adding the missing definitions of `δ^a_b` (Kronecker, §1.1) and the gauge generators
`λ_{α̂}` (§15.4, O22 (158)); and clarifying that the §7 magnetic-field formula `B^{α̂}_μ=ϵ_{μνκ}∂^ν A^{α̂κ}`
(B25 (8)) is a **spatial** curl with `√γ` absorbed into the orthonormal `ϵ`.

---

## Residual item (does NOT block architecture)

| Item | Status |
|---|---|
| **(126) coefficient `3⁄2`** in `E^{0̂}_î = 3⁄2 D^{0̂}_î − ½ ε_{îĵk̂}H^{ĵk̂}`. | Retained verbatim from O22 (126). It belongs to the `0̂`-block inverse relations and was **not** independently re-derived here. It is **off the evolution path**: `E^{0̂}_î` is fixed operationally by the gauge constraint (117a) `E^{0̂}_î=∂_î ln α`, and (126) is never used by DGREM.py. It is therefore a diagnostic-only consistency relation. Recommendation: re-derive the `3⁄2` only if (126) is later used as an independent diagnostic; it cannot affect the evolution system or any validated result. |

---

## Specification status

**READY FOR ARCHITECTURE.**

Rationale: Both Critical findings are resolved — C1 is purely notational (O22 + Python agree; no physics
change), and C2 is a genuine shared O22→B25 typo whose correction (`(127): −½→+½`, `(121): 5⁄2→−½`) is fixed
by first-principles re-derivation, corroborated by the Python (which implements the correct branch (123)),
and independently confirmed by the user. All Major findings that affect mathematical correctness are
resolved (Hodge `1/p!`, `√γ` weights on (116)/(117c), `ϵ`/`ε` tagging, frame-of-spatial-slot, conservation
operator, density-weight mapping, and the α typo), with each carrying an explicit implementation directive.
The single residual ((126) `3⁄2`) is diagnostic-only and off the evolution path, so it does not gate the
build. The frozen specification is `DGREM_Mathematical_Definitions_v1.0.md`.

**One verification requirement is attached to the freeze:** because every DGREM.py test spacetime is static
(`tr D = 0`), the corrected `+½` in (127) and `−½` in (121) are *not* exercised by the existing reference
cases. The Mathematica verification suite must include at least one configuration with `tr D ≠ 0` (a
non-static slicing or constructed test field) to confirm the corrected coefficients before production use.
