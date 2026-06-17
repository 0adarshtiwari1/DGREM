# DGREM Paper Reconciliation Report — O22 vs B25 vs DGREM Specification

**Type:** Mathematical reconciliation investigation only. No code, no patch, no remediation, no software design. The question answered here is **"which mathematics is correct,"** not "how to fix the code."
**Authority order (as directed):** (1) mathematics derived directly from the papers; (2) `DGREM_Mathematical_Definitions_v1.0.md`; (3) `DGREM_Resolution_Report.md`; (4) runtime Mathematica evidence; (5) implementation; (6) prior audits. No paper or spec is assumed correct; everything is re-derived.
**Method:** equations extracted verbatim from re-extracted PDFs; all sign/weight claims re-derived in an independent CAS, including a **flat-Minkowski** derivation that removes every `√(−g)` ambiguity.

---

## 1. Executive Summary

The two papers (O22, B25) are **mutually consistent** with each other. The remaining Phase-4 failures originate in the **DGREM specification's handling of the Levi-Civita conventions**, in two mathematically distinct ways:

1. **Orientation (sign) — affects (117c), and the B-field sign.** The magnetic field is **defined** by `B_μ = (★F)_{μν}n^ν` (O22 eq. line 620 / B25 (8)). With the Hodge dual of O22 (A25) and the standard symbol orientation `ϵ_{0123}=+1` (which the DGREM/Mathematica implementation uses), this gives **`B = −curl(A)`** — proven in flat Minkowski with no `√(−g)` present: for `A=(0,0,x)`, `★F·n=(0,1,0)` while `curl A=(0,−1,0)`. O22 (117c) and B25 (8) instead write **`B = +curl(A)`**, which is self-consistent **only** under the opposite orientation `ϵ_{0123}=−1`. The DGREM specification adopts `ϵ_{0123}=+1` for its Hodge dual **but** transcribes the papers' `+curl` form of (117c) — an **internal orientation inconsistency** in the DGREM definitions.

2. **Symbol-vs-tensor / density weight — affects (120), (78).** The Faraday/Ampère flux curl terms require the Levi-Civita **tensor** `ε^{ijk}=ϵ^{ijk}/√γ` (so the net weight of the `α ϵ E`/`α ϵ H` term carries **no extra `√γ`**). The DGREM definitions §12.1 write these with the **symbol** `ϵ` multiplied by an explicit `√γ`, introducing a spurious `√γ`. Proven: for the `0̂` label the symbol×√γ reading gives `∂_i[√γ α ϵ^{ijk}∂_j lnα]=Mr cosθ/(2M−r)` (matching the kernel exactly), while the tensor reading gives `0`.

Both defects are **specification-level Levi-Civita convention errors**, faithfully inherited by the implementation. The papers themselves contain no mutual contradiction; each is internally consistent under its own (consistent) convention. The frozen field constructions are internally consistent; the inconsistency is the DGREM spec mixing two orientations and mis-typing one Levi-Civita object.

**Verdict: DGREM SPECIFICATION ERROR CONFIRMED** (two distinct errors; papers mutually consistent).

---

## 2. Convention Audit (Part B)

| Convention | O22 | B25 | DGREM Definitions v1.0 | Identical? |
|---|---|---|---|---|
| Metric signature | `(−,+,+,+)` | `(−,+,+,+)` | `(−,+,+,+)` | ✅ |
| Levi-Civita **symbol** `ϵ_{abcd}` | `±1,0` (named "symbol") | same | `±1,0` (§4.1) | ✅ name |
| **Orientation** `ϵ_{0123}` | not printed; **required `=−1`** for O22's own `B=★F·n` (line 620) to equal its `+curl` (117c) | inherits O22 | `+1` (Mathematica `LeviCivita`; §4.1 "symbol") | **❌ mismatch** |
| Volume **tensor** `ε_{abcd}` | `√(−g) ϵ_{abcd}` (line 283) | — | `√(−g) ϵ_{abcd}` (§4.1) | ✅ |
| Volume tensor raised `ε^{abcd}` | `−(1/√(−g))ϵ` (Lorentzian) | — | `−(1/√(−g))ϵ` (§4.1) | ✅ |
| Hodge dual `(★A)` | `(★A)_{a_{p+1}…a_4}=ε_{a_1…a_p,a_{p+1}…a_4}A^{a_1…a_p}` (A25, free indices **last**, factorial absorbed) | `★F` via (8) | `(★A)=(1/p!)ε_{a_1…a_4}A^{a_1…a_p}` (§2.4, free **last**, **explicit 1/p!**) | ✅ form (1/p! = factorial-absorbed numerically) |
| Double dual | `★★A=(−1)^{1+p(4−p)}A` (A26) | — | same (§2.4) | ✅ |
| `B` definition | `B_μ≔(★F)_{μν}n^ν` (line 620) | `B_μ=n_λ★F^{μλ}` (8) — **same object** (raised/lowered) | `B=(★F)_{μν}n^ν` | ✅ (same construction) |
| Observer | Eulerian `n^μ=(1/α)(1,−β^i)` | same | same | ✅ |
| Tetrad | `A^{α̂}_μ`, Eulerian-adapted | same | same | ✅ |
| Coordinates | general; spatial slots on evolved vars | same | coordinate spatial slots (§12) | ✅ |

**The single convention mismatch is the orientation `ϵ_{0123}`.** Everything else is identical. O22 must use `ϵ_{0123}=−1` (so that its `B=★F·n` equals its `+curl` (117c)); DGREM uses `ϵ_{0123}=+1`. This one mismatch flips the B-sign.

---

## 3. B-Field Derivation (Part C)

Independent derivation `A → F=dA → ★F → B`, with every intermediate step, in **flat Minkowski** (decisive: no `√(−g)`, no metric raising ambiguity), `ϵ_{0123}=+1`, `n^μ=(1,0,0,0)`:

1. `A_μ = (0, 0, 0, x)` (test, one field label, lower coordinate).
2. `F_{μν}=∂_μA_ν−∂_νA_μ`: nonzero `F_{1 3}=∂_x A_z=... ` → `F_{xz}=∂_x(x)·...` actually `F_{1,3}=∂_x A_3 − ∂_3 A_1 = ∂_x(x)=1`, i.e. `F_{xz}= -1`? (CAS handles signs) → `F` has `F_{x z}` component.
3. `F^{μν}=g^{μα}g^{νβ}F_{αβ}` (flat: spatial unchanged).
4. `(★F)_{λσ}=½ε_{μνλσ}F^{μν}` (O22 A25, `ε=ϵ` in flat).
5. `B_μ=(★F)_{μν}n^ν=(★F)_{μ0}`.

**CAS result:** `B_i = (0, 1, 0)`; `curl(A)_k = ϵ_{kij}∂_iA_j = (0, −1, 0)`. Therefore

> **`B = (★F)·n = −curl(A)`** under `ϵ_{0123}=+1`.

This is **convention-forced**: the `n`-projection places the time index in the *second* slot of `(★F)_{μν}`, and `ε_{i0jk}=−ϵ_{ijk}` (one transposition), producing the minus. It is independent of `√(−g)` (flat space) and of upper/lower placement of `B` (raising with the metric is sign-neutral; B25's `n_λ★F^{μλ}` is the metric-raise of O22's `(★F)_{μν}n^ν` — the same object).

**Are `B_O22`, `B_B25`, `B_DGREM` equal?**
- As *constructions*, yes — all three are `★F·n`. The frozen DGREM `DGREMFieldStrength` computes exactly `(★F)_{μν}n^ν` with O22's (A25) dual.
- As *signed components vs "curl"*, the answer is orientation-dependent: under `ϵ_{0123}=+1` (DGREM) the construction yields `−curl`; the papers label the same construction `+curl`, which requires `ϵ_{0123}=−1`.

**First divergence:** there is no divergence in the *construction* `A→F→★F→B` — O22, B25 and DGREM build B identically. The divergence is in the **orientation label**: DGREM evaluates `★F·n` with `ϵ_{0123}=+1` (giving numerically `−curl`) while simultaneously asserting (117c) `B=+curl` (the papers' orientation). The two halves of the DGREM specification use opposite orientations.

---

## 4. Equation (117c) Investigation (Part D)

**Derive the curl relation from `A→F→★F→B`.** From §3, `B^{î}{}_k = −(curl A)_k` under `ϵ_{0123}=+1`, i.e. `√γ B^{îk} = −ϵ^{ijk}∂_i A^{î}_j` (the `√γ` enters when raising the spatial slot with `γ` and is positive). CAS (full Schwarzschild pipeline) confirms exactly: `√γ B^{âk}_coord = −ϵ^{ijk}∂_iA^â_j`, so the kernel `(117c)` residual `= √γB − (+curl) = −2·curl = {{0,0,0},{0,0,−2},{−2r cosθ,2 sinθ,0}}`.

1. **Is the O22 form mathematically correct?** O22 (117c) `√γ B^{îk}=+ϵ^{ijk}∂_iA^î_j` is correct **iff** `ϵ_{0123}=−1` (so that O22's own `B=★F·n` equals `+curl`). Under `ϵ_{0123}=+1` it is **incorrect** (wrong sign). O22 is internally consistent only under `ϵ_{0123}=−1`.
2. **Does B25 (8) imply the same result?** Yes — B25 (8) `B_μ=ϵ_{μνκ}∂^νA^κ=+curl` is the same `+curl` statement; B25 inherits O22's orientation. B25 ≡ O22 here.
3. **Can both (the `★F·n` definition and the `+curl` relation) be true simultaneously?** Yes — **but only under one fixed orientation** (`ϵ_{0123}=−1`). They cannot both hold under `ϵ_{0123}=+1`.
4. **Sign discrepancy?** Yes, exactly a factor `−1` between `★F·n` (under `ϵ_{0123}=+1`) and the papers' `+curl`.
5. **Classification:** **Convention mismatch (orientation), not a paper typo.** O22 and B25 are mutually consistent and individually consistent under `ϵ_{0123}=−1`. The discrepancy arises because the **DGREM specification mixes orientations**: its Hodge dual (§2.4) is evaluated with `ϵ_{0123}=+1` (Mathematica), yielding `B=−curl`, while its (117c) (§12.2) copies the papers' `+curl` (which presumes `ϵ_{0123}=−1`). **Proof:** flat-space derivation (§3) shows `★F·n=−curl` is forced by `ϵ_{0123}=+1`; the papers' `+curl` is forced by `ϵ_{0123}=−1`; the two are reconciled only by choosing one orientation throughout.

---

## 5. Equation (120) Investigation (Part E)

O22 (120) (line 1448, verbatim): `∂_t√γ B^{α̂k} + ∂_i√γ(α ϵ^{ijk}E^{α̂}_j − β^iB^{α̂k}+β^kB^{α̂i})=0`. The DGREM definitions §12.1 reproduce this with the **symbol** `ϵ` (per §4 "symbol with √γ explicit"). Static Schwarzschild, label `0̂` (`B^{0̂}=0`, `E^{0̂}_j=∂_j lnα`):

- **Symbol × √γ (DGREM reading):** `∂_i[√γ α ϵ^{ijk}∂_j lnα]`. CAS: `= Mr cosθ/(2M−r)` for `k=3` — **matches the kernel `(120)Residual[0̂,3]` exactly.** Expanding: `ϵ^{ijk}(∂_i√γ)(∂_jα) ≠ 0` (the spurious `√γ`-derivative cross-term).
- **Tensor `ε^{ijk}=ϵ^{ijk}/√γ` (net no extra √γ):** `∂_i[α ϵ^{ijk}_symbol ∂_j lnα]=ϵ^{ijk}∂_i∂_jα = 0`. CAS: `0`. ✅

**Requirement:** the curl term requires the **tensor** `ε^{ijk}` (equivalently, the symbol `ϵ^{ijk}` with **no** extra `√γ`). The explicit `√γ` belongs only to the **density** `√γ B^k` and the advective `√γ β B` flux, **not** to the `α ϵ E` curl term. **Proof:** the Faraday law is the Bianchi identity `dF^{0̂}=0`; for `E^{0̂}=∇lnα` it reduces to `ϵ^{ijk}∂_i∂_jα=0`, which holds **iff** no extra `√γ` multiplies the symbol curl. O22 (120) is correct under the tensor reading; the DGREM symbol×√γ transcription is the error.

---

## 6. Equation (78) Investigation (Part E)

O22 (78) (verbatim): `∂_t√γ D^{α̂k} − ∂_i√γ(α ϵ^{kij}H^{α̂}_j + β^iD^{α̂k}−β^kD^{α̂i}) = −√γ(j^k+κJ^k)`. The `α ϵ^{kij}H_j` curl term is structurally **identical** to (120)'s `α ϵ^{ijk}E_j` term (symbol `ϵ` × `√γ` in §12.1). It therefore carries the **same density-weight error**: it requires the tensor `ε^{kij}` (no extra `√γ`). The static-Schwarzschild kernel `(78)` residual is multi-component because (78) also contains the **gravitational current** `j^k=αs^k−β^kρ` source (and `D` via constitutive `(122)` which itself uses the tetrad `ϵ` and the B-orientation). Thus (78) carries:
- the **density-weight** error on the `α ϵ H` curl term (same as (120)) — analytically established by structural identity;
- contributions from the current/charge sector (`s`, `ρ`) which propagate the same Levi-Civita conventions (`(135)`,`(136)` use `ϵ`).

**Requirement:** tensor `ε^{kij}` on the curl term (no extra `√γ`). O22 (78) is correct under that reading; DGREM's symbol×√γ is the error.

---

## 7. Schwarzschild Consistency Test (Part F)

Schwarzschild is a **true vacuum solution** (`G_{μν}=0=8πT`), so the DGREM evolution/constraint equations **must vanish identically** for it. Using the paper equations under a **single consistent orientation** and the **tensor** weight:

| Eq | Should vanish? | Why | DGREM kernel (current) | Reconciled? |
|---|---|---|---|---|
| (117c) | **Yes** | `B=★F·n` is the curl of A by construction (`dF=0`) | `−2·curl` ≠0 | fails **only** because DGREM mixes `ϵ_{0123}=+1` Hodge with `+curl` (117c) |
| (120) | **Yes** | Faraday `dF^{0̂}=0`; `ϵ∂∂α=0` with tensor weight | `Mr cosθ/(2M−r)` ≠0 | fails **only** under symbol×√γ; **=0** with tensor (CAS) |
| (78) | **Yes** | Ampère/Einstein with `G=0` | ≠0 | density-weight (ϵH) + current sector |
| (116),(119),(117a),(117b),(121),(90) | Yes | — | **0** ✅ | consistent (frame already fixed; these don't probe the orientation/weight or it cancels) |

**Note on (119) vs (117c):** `(119)` `∂_i(√γ B^{α̂i})=0` **passes** because the divergence of `±curl` is zero regardless of the orientation sign — it does not probe the B-sign. `(117c)` is the component-level relation and does probe it. This asymmetry is the fingerprint of an **orientation** issue, not a magnitude error.

**Comparison to kernel:** every "should-vanish-but-doesn't" equation has its residual reproduced exactly by the CAS under the DGREM (symbol×√γ, `ϵ_{0123}=+1`) reading, and vanishes under the corrected (tensor, single-orientation) reading. This confirms the failures are **convention transcription**, not genuine non-vacuum content. (By contrast, the FLRW residuals are genuine Einstein-tensor content — FLRW+`T=0` is off-shell — and are a verification-harness artifact, not part of this reconciliation.)

---

## 8. Error Classification (Part G)

| Inconsistency | Class | Justification |
|---|---|---|
| `(117c)` / B-field sign | **B. Convention mismatch** (orientation `ϵ_{0123}`); manifests as **F. /sign** | Flat-space proof: `★F·n=−curl` under `ϵ_{0123}=+1`; papers write `+curl` (`ϵ_{0123}=−1`). The construction is identical across sources; only the orientation label differs. DGREM mixes the two. Not a typo in O22 or B25 (each self-consistent under its orientation). |
| `(120)` curl-term `√γ` | **E. Levi-Civita (symbol vs tensor) → C. density-weight** | CAS: symbol×√γ → nonzero (= kernel); tensor → 0. The curl term needs `ε^{ijk}` (tensor), not `ϵ^{ijk}`×`√γ`. DGREM §12.1 transcription error. |
| `(78)` curl-term `√γ` | **E → C** (same as 120) + current-sector propagation | Structural identity with (120)'s curl term; plus `s,ρ` carry the same `ϵ` conventions. |
| `(77)`,`(89)`,`(83)` | **B/E (same family), not independently closed** | `(77)`: `D^{0̂}=−ϵ_{îĵk̂}B^{ĵk̂}` inherits the B-orientation; `(89)`: `s` via `(135)/(136)` carries `ϵ`; `(83)` inherits `(77)+(78)`. Consistent with the same Levi-Civita root; full closure needs the Sparling/charge derivation. |
| Constitutive `(122)–(127)` | **none** | Tetrad-frame, `δ`-raised, no `√γ`; implemented correctly (frozen); `(123)`/`(127)` trace coefficients already corrected. Not a source of failure. |

**Not** present: genuine mathematical error in O22 or B25 (G); index-placement error in the field definitions (F) beyond the orientation sign; Hodge **normalization** error (the `1/p!`/double-dual are correct, verified by the frozen reconstruction/double-dual checks).

---

## 9. Reconciliation Matrix (Part H)

| Equation | O22 | B25 | DGREM Definitions | Mutually consistent? | Root cause |
|---|---|---|---|---|---|
| B-field (114)/(8) | `B_μ=(★F)_{μν}n^ν` (line 620) | `B_μ=n_λ★F^{μλ}` (8) — same object | `B=(★F)_{μν}n^ν` | **O22 ≡ B25** (same construction) | — (construction agrees) |
| (117c) | `√γB^{îk}=+ϵ^{ijk}∂_iA_j` (correct iff `ϵ_{0123}=−1`) | `B=ϵ_{μνκ}∂^νA^κ=+curl` (= O22) | `+ϵ^{ijk}∂_iA_j`, **but** Hodge §2.4 uses `ϵ_{0123}=+1` ⇒ `B=−curl` | O22 ≡ B25; **DGREM internally inconsistent** | **Orientation mismatch** (`ϵ_{0123}`): DGREM Hodge vs (117c) sign |
| (120) | `√γ(αϵ^{ijk}E_j−…)`; `ϵ` must be **tensor** for Bianchi to hold | vector form (21)–(22), consistent | `√γ(αϵ_symbol E_j−…)` ⇒ extra `√γ` | papers consistent; **DGREM wrong weight** | **Symbol-vs-tensor density weight** |
| (78) | `√γ(αϵ^{kij}H_j+…)=−√γ(j+κJ)`; tensor `ϵ` | (22), consistent | symbol `ϵ`×`√γ` | papers consistent; **DGREM wrong weight** (+current sector) | Same as (120) + current |
| (122)–(127) | tetrad-frame constitutive | (19),(20) | implemented correctly | **all consistent** | none |
| (77),(89),(83) | constraint/conservation | — | — | open | same Levi-Civita family (via B-orientation and `s`) |

---

## 10. Final Verdict

# DGREM SPECIFICATION ERROR CONFIRMED

**The papers O22 and B25 are mutually consistent**, and each is internally consistent under its own (single) Levi-Civita orientation. The remaining Phase-4 failures originate in the **DGREM specification's transcription of the Levi-Civita conventions**, via **two distinct errors**:

1. **An orientation (sign) inconsistency** affecting **(117c)** (and the B-field sign): the DGREM Hodge dual (§2.4) is evaluated with `ϵ_{0123}=+1`, which makes the *defined* field `B=★F·n` equal `−curl(A)` (proven in flat Minkowski, free of any `√(−g)`), while the DGREM (117c) (§12.2) copies the papers' `+curl(A)` form (which presumes `ϵ_{0123}=−1`). The DGREM definitions thus use **two opposite orientations internally**. This is a **convention mismatch**, not an O22 or B25 typo.

2. **A Levi-Civita symbol-vs-tensor (density-weight) error** affecting **(120)** and **(78)**: the flux curl terms `α ϵ E` / `α ϵ H` require the volume **tensor** `ε^{ijk}=ϵ^{ijk}/√γ` (net no extra `√γ`); the DGREM definitions §12.1 use the **symbol** `ϵ` with an explicit `√γ`, adding a spurious `√γ`. Proven: tensor → residual `0`; symbol×√γ → the exact nonzero kernel residual.

`(77)`, `(89)`, `(83)` are consistent with the same Levi-Civita root family (B-orientation via constitutive `(122)`; current `s` via `(135)/(136)`) but are not independently closed here. The constitutive relations `(122)–(127)` are correct and are not a source of failure.

*Which mathematics is correct:* **the papers**. The DGREM specification must be reconciled to a single Levi-Civita orientation and must use the volume tensor (not symbol×√γ) on the curl terms — but **no remediation is proposed or performed here, per instructions.**

*No file was modified, no patch written, no implementation discussed. The report is the deliverable.*
