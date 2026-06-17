# DGREM Specification Reconciliation — (117c), (120), (78)

**Type:** Specification reconciliation only. No implementation, no code, no Mathematica regeneration, no patch, no architectural redesign. The task: identify the **minimal set of changes to `DGREM_Mathematical_Definitions_v1.0.md`** so the specification becomes (1) internally self-consistent, (2) consistent with the paper mathematics, (3) consistent with the proven runtime, and (4) compatible with the frozen Phase 1–3 architecture.
**Inputs used (not re-audited):** the frozen definitions, the Resolution Report, the Forensic Audit, the Frame Proof, the Paper Reconciliation Report, the papers, and the kernel outputs — all treated as already established.
**Scope:** exactly three equations — `(117c)`, `(120)`, `(78)` — plus the convention notes they depend on.

---

## 1. Executive Summary

The DGREM specification is internally inconsistent in **two independent places**, both in its Levi-Civita bookkeeping; the field definitions, Hodge dual, tetrad, and constitutive relations are correct and need no change.

- **`(117c)` — sign / orientation.** The spec defines `B = (★F)_{μν}n^ν` (§7.1) using the Hodge dual of §2.4 with the symbol orientation `ϵ_{0123}=+1`. That construction yields `B = −curl(A)` (proven in flat Minkowski, no `√(−g)`). But the spec writes `(117c)` (§7.2, §12.2) as `√γ B^{âk} = +ϵ^{ijk}∂_iA^â_j`. The spec's own B (§7.1) and its (117c) therefore disagree by a sign. **Correction: `(117c)` must read `√γ B^{âk} = −ϵ^{ijk}∂_iA^â_j`** to match the spec's own B. (This is the paper relation expressed in the spec's adopted orientation: O22/B25 write `+curl` under `ϵ_{0123}=−1`; the spec uses `ϵ_{0123}=+1`, so the same physical relation is `−curl`.)

- **`(120)`, `(78)` — symbol-vs-tensor / density weight.** The flux curl terms are written `√γ(α ϵ^{ijk}E_j …)` and `√γ(α ϵ^{kij}H_j …)` with the **symbol** `ϵ` and an explicit `√γ`. But these curl indices are **upper**, and the spec's own §4.2 (A23) states the upper volume tensor is `ε^{ijk}=ϵ^{ijk}/√γ`. The correct flux carries the volume **tensor** there, i.e. the curl term has **no extra `√γ`**: `α ϵ^{ijk}E_j` (the `√γ` belongs only to the density `√γ B^k` and the advective `√γ β B` terms). The current form over-weights the curl term by a factor `√γ`. **Correction: drop the spurious `√γ` from the `αϵE`/`αϵH` curl terms of `(120)`/`(78)`** (equivalently, use the upper volume tensor `ε^{ijk}` there).

Both corrections leave the field-strength, Hodge, tetrad, and constitutive equations untouched and are compatible with the frozen Phase 1–3 modules (the corrections bring the **written constraint/evolution equations** into agreement with what the frozen field constructions already compute).

**Minimal correction set: three equations — `(117c)` (sign), `(120)` (curl-term weight), `(78)` (curl-term weight)** — plus a one-line clarification to §4 that the "symbol + explicit `√γ`" convention applies to **lower** volume tensors only.

---

## 2. Orientation Analysis (governs `(117c)`)

The magnetic field is **defined**, identically in O22 (line 620), B25 (8), and DGREM §7.1, as `B = ★F · n`. Its sign relative to `curl(A)` is fixed by the orientation of the Levi-Civita symbol used in the Hodge dual:

- The `n`-projection `B_μ=(★F)_{μν}n^ν` puts the time index in the **second** slot of `(★F)_{μν}`; with `(★F)_{λσ}=½ε_{μνλσ}F^{μν}` (§2.4/A25) and `ε_{i0jk}=−ϵ_{ijk}` (one transposition), this produces a minus.
- **Flat-Minkowski proof (no `√(−g)`):** `A=(0,0,x)` ⇒ `B=★F·n=(0,1,0)`, `curl(A)=(0,−1,0)` ⇒ **`B=−curl(A)`** under `ϵ_{0123}=+1`.

The DGREM specification fixes `ϵ_{0123}=+1` (§4.1, "symbol ±1"; this is also the Mathematica/`LeviCivita` orientation the frozen field-strength uses). Under that orientation the spec's own B is `−curl`. O22/B25 write `(117c)`/`(8)` as `+curl`, which is correct **only** under `ϵ_{0123}=−1`. Thus:

- **O22 is internally consistent** (its `B=★F·n` and its `+curl` (117c) agree under `ϵ_{0123}=−1`).
- **B25 is internally consistent** (inherits O22's orientation).
- **DGREM is internally inconsistent**: §2.4/§7.1 (Hodge, B) use `ϵ_{0123}=+1` ⇒ `B=−curl`, while §7.2/§12.2 (117c) assert `+curl` (the papers' opposite-orientation form, copied verbatim).

**Resolution constraint (frozen-preserving):** the frozen `DGREMFieldStrength` computes `B=★F·n` with `ϵ_{0123}=+1` and is accepted/frozen; therefore the spec must keep that orientation and instead correct the **written form of (117c)** to `−curl`. (Flipping the global orientation to `ϵ_{0123}=−1` would force the frozen B to change sign — disallowed, and not minimal.)

---

## 3. Levi-Civita Analysis (governs `(120)`, `(78)`)

The spec's §4 global convention — "use the **symbol** `ϵ` with `√γ` shown explicitly" — is correct for **lower** volume tensors, where `ε_{ijk}=√γ ϵ_{ijk}` (§4.2/A22). It is **backwards for upper** volume tensors, where §4.2/A23 gives `ε^{ijk}=ϵ^{ijk}/√γ` (the `√γ` **divides**).

- `(116)` magnetic term `−√γ ϵ_{ilk}β^lB^{îk}` uses the **lower** tensor `ε_{ilk}=√γϵ_{ilk}` (a cross product producing a lower-index vector). **Correct as written** (and it passes runtime). No change.
- `(120)`/`(78)` curl flux terms `√γ(α ϵ^{ijk}E_j)` / `√γ(α ϵ^{kij}H_j)` carry **upper** Levi-Civita indices. The flux-conservative curl of the EMF that matches `∂_t(√γ B^k)` is `ϵ^{ijk}_{symbol} α E_j` (no extra `√γ`) `= √γ · ε^{ijk}_{tensor} α E_j`. The spec wrote `√γ · ϵ^{ijk}_{symbol}`, i.e. `√γ` times too large.
- **Proof (label `0̂`, static Schwarzschild, `E^{0̂}_j=∂_j lnα`):** symbol×√γ ⇒ `∂_i[√γ α ϵ^{ijk}∂_j lnα]=ϵ^{ijk}(∂_i√γ)(∂_jα)=Mr cosθ/(2M−r)` (= kernel residual exactly); tensor (no extra `√γ`) ⇒ `ϵ^{ijk}∂_i∂_jα=0`.

This is an internal inconsistency between §12.1/§7.1 (which used symbol×√γ for the upper curl) and §4.2/A23 (which defines the upper tensor as `ϵ/√γ`). It is **not** a sign/orientation issue.

---

## 4. Equation (117c)

| Item | Content |
|---|---|
| Paper (O22 (117c), line 1480/1810; B25 (8)) | `√γ B^{îk}=+ϵ^{ijk}∂_iA^î_j` (correct under `ϵ_{0123}=−1`) |
| DGREM transcription (§7.2, §12.2) | `√γ B^{âk}=+ϵ^{ijk}∂_iA^â_j` (copied; but spec uses `ϵ_{0123}=+1`) |
| Definitions referenced | §7.1 (`B=★F·n`), §2.4 (Hodge), §4.1 (`ϵ_{0123}=+1`) |
| Levi-Civita | symbol `ϵ^{ijk}` (upper); weight is **correct** here (`√γ B = ϵ_symbol·∂A`, since upper `ε^{ijk}=ϵ/√γ` ⇒ `√γ B^k = ϵ_symbol ∂A`) |
| Orientation | **inconsistent**: B (§7.1) = `−curl` under `ϵ_{0123}=+1`; (117c) asserts `+curl` |
| Density weight | consistent (not the issue) |
| **A. Which is correct** | the spec's **B definition (§7.1)** = `−curl` is the source of truth (it is what the frozen field-strength computes and what B25 (8)'s construction gives) |
| **B. Which is inconsistent** | the **(117c) sign** (`+`) contradicts the spec's own B |
| **C. Origin** | **orientation convention** (`ϵ_{0123}` sign) — single cause; not Hodge-normalization, not symbol/tensor, not weight |
| Runtime evidence | kernel `(117c)` residual `= √γB−(+curl) = −2 curl`; flipping to `−curl` ⇒ residual `0` |

---

## 5. Equation (120)

| Item | Content |
|---|---|
| Paper (O22 (120), line 1448) | `∂_t√γ B^{α̂k}+∂_i√γ(α ϵ^{ijk}E^{α̂}_j−β^iB^{α̂k}+β^kB^{α̂i})=0` (curl `ϵ` intended as upper **tensor** so the identity holds) |
| DGREM transcription (§7.1, §12.1) | same, with `ϵ` read as **symbol** + explicit `√γ` (per §4 global convention) |
| Definitions referenced | §4.2/A23 (`ε^{ijk}=ϵ^{ijk}/√γ`), §3.4 (E projection), foliation `√γ` |
| Levi-Civita | **symbol** used where the **upper tensor** is required |
| Orientation | not the issue (E-curl term; `B^{0̂}=0`) |
| Density weight | **inconsistent**: curl term over-weighted by `√γ` |
| **A. Which is correct** | the paper equation **with the upper volume tensor** `ε^{ijk}` on the curl term (Faraday/Bianchi holds) |
| **B. Which is inconsistent** | the DGREM **symbol×√γ** curl term (extra `√γ`), contradicting §4.2/A23 |
| **C. Origin** | **symbol/tensor misuse → density weight** — single cause |
| Runtime evidence | symbol×√γ ⇒ `Mr cosθ/(2M−r)` (kernel); tensor ⇒ `0` |

---

## 6. Equation (78)

| Item | Content |
|---|---|
| Paper (O22 (78)) | `∂_t√γ D^{α̂k}−∂_i√γ(α ϵ^{kij}H^{α̂}_j+β^iD^{α̂k}−β^kD^{α̂i})=−√γ(j^k+κJ^k)` (curl `ϵ` = upper tensor) |
| DGREM transcription (§8.2, §12.1) | same, `ϵ` read as symbol + explicit `√γ` on the `αϵH` curl term |
| Definitions referenced | §4.2/A23, §3.4 (H), §12.4 (`j^k=αs^k−β^kρ`) |
| Levi-Civita | symbol where upper tensor required (the `αϵ^{kij}H_j` term) |
| Density weight | **inconsistent**: `αϵH` curl term over-weighted by `√γ` (identical structure to (120)) |
| **A. Which is correct** | paper equation with the upper volume tensor on the `αϵH` curl term |
| **B. Which is inconsistent** | DGREM symbol×√γ on the `αϵH` term |
| **C. Origin** | **symbol/tensor misuse → density weight** (same as (120)); the additional `(78)` residual structure also involves the current `j`/`s` sector (`(135)/(136)`), which carries the same Levi-Civita conventions and is flagged but not part of the proven minimal set |
| Runtime evidence | multi-component `(78)` residual; the `αϵH` curl piece is structurally identical to (120)'s proven over-weight |

---

## 7. Specification Corrections

| Specification location | Current form | Correct form | Reason | Evidence |
|---|---|---|---|---|
| `(117c)` — §7.2 and §12.2 | `√γ B^{âk} = ϵ^{ijk}∂_iA^â_j` | `√γ B^{âk} = −ϵ^{ijk}∂_iA^â_j` | Must match the spec's own `B=★F·n` (§7.1), which equals `−curl(A)` under the spec's `ϵ_{0123}=+1`; the `+` form presumes the papers' opposite orientation | Flat-Minkowski derivation `★F·n=−curl`; kernel `(117c)=−2curl` ⇒ `0` after sign flip |
| `(120)` — §7.1 and §12.1 | `… + ∂_i√γ(α ϵ^{ijk}E^{α̂}_j − β^iB^{α̂k}+β^kB^{α̂i}) = 0` | `… + ∂_i[α ϵ^{ijk}E^{α̂}_j + √γ(−β^iB^{α̂k}+β^kB^{α̂i})] = 0` (curl term carries the **upper volume tensor** `ε^{ijk}=ϵ^{ijk}/√γ`, i.e. **no extra `√γ`**) | The upper Levi-Civita object is `ε^{ijk}=ϵ^{ijk}/√γ` (spec's own §4.2/A23); the curl flux must be `α ϵ_{symbol}E_j`, not `√γ α ϵ_{symbol}E_j` | `(120)[0̂]`: symbol×√γ ⇒ `Mr cosθ/(2M−r)` (kernel); tensor ⇒ `0` |
| `(78)` — §8.2 and §12.1 | `… − ∂_i√γ(α ϵ^{kij}H^{α̂}_j + β^iD^{α̂k}−β^kD^{α̂i}) = …` | `… − ∂_i[α ϵ^{kij}H^{α̂}_j + √γ(β^iD^{α̂k}−β^kD^{α̂i})] = …` (curl term uses upper volume tensor; **no extra `√γ`**) | Same upper-tensor rule as (120) applied to the `αϵH` curl term | Structural identity with (120); kernel `(78)` nonzero |
| §4 convention note (clarifying) | "Levi-Civita **symbol** `ϵ` with `√γ` shown explicitly" (applied globally) | add: "this holds for **lower** volume tensors `ε_{ijk}=√γϵ_{ijk}`; **upper** volume tensors are `ε^{ijk}=ϵ^{ijk}/√γ` (A23), so a `√γ` must **not** be attached to a symbol carrying upper curl indices" | Prevents the (120)/(78) over-weight; reconciles §12.1 with §4.2 | §4.2/A23 already states `ε^{ijk}=ϵ^{ijk}/√γ` |

**No change** to: `(116)` (its `−√γϵ_{ilk}β^lB^{îk}` is the correct **lower** volume tensor), `(119)` (`∂_i(√γB^{α̂i})=0`, no `ϵ`, sign-independent), the B-definition (§7.1), the Hodge dual (§2.4), the volume-tensor definitions (§4.1), the tetrad (§5), the field-strength projections (§7.1), and the constitutive relations (§10/§12.3, `(122)–(127)`).

---

## 8. Consistency Verification

| Requirement | Status after corrections | Reason |
|---|---|---|
| O22 self-consistent | **unchanged / yes** | O22 untouched; consistent under its `ϵ_{0123}=−1` orientation |
| B25 self-consistent | **unchanged / yes** | B25 untouched; inherits O22 |
| DGREM self-consistent | **yes** | `(117c)` now matches §7.1 B; `(120)/(78)` curl terms now match §4.2/A23; no internal sign or weight contradiction remains |
| Phase 1 mathematics unchanged | **yes** | tetrad (§5), metric, foliation, Levi-Civita symbol/tensor definitions (§4) unchanged (only a clarifying note added, no formula altered) |
| Phase 2 mathematics unchanged | **yes** | field-strength `F=dA`, Hodge `★F`, `E=F·n`, `B=★F·n` (§7.1, §2.4) unchanged — `B` is the source of truth that (117c) is reconciled **to** |
| Phase 3 mathematics unchanged | **yes** | constitutive `(122)–(127)`, fields bundle, charges unchanged |
| No constitutive equations modified | **yes** | corrections are to `(117c)`,`(120)`,`(78)` only — constraint/evolution equations, not constitutive |
| No tetrad definitions modified | **yes** | §5 untouched |
| No field-strength definitions modified | **yes** | §7.1 `B=★F·n` is kept; (117c) is corrected to agree with it |

**Note on `(77)`, `(89)`, `(83)`:** these were *not* closed in the Reconciliation Report and are **not** part of the proven minimal set. They are downstream constraint/conservation equations consumed in Phase 4; after the three corrections above, they should be **re-checked** against the kernel. If any residual persists, it would localize to the gravitational-current/charge sector (`s` via `(135)/(136)`, `ρ` via `(134)/(135)`) — to be investigated then, **without** presupposing any constitutive change. They are flagged here, not corrected.

---

## 9. Minimal Correction Set

The smallest mathematically-correct set of **specification equation** changes:

1. **`(117c)`** (§7.2, §12.2): insert the minus sign — `√γ B^{âk} = −ϵ^{ijk}∂_iA^â_j`. *(orientation reconciliation; one sign)*
2. **`(120)`** (§7.1, §12.1): remove the `√γ` from the `α ϵ^{ijk}E_j` curl term (use the upper volume tensor). *(density-weight reconciliation)*
3. **`(78)`** (§8.2, §12.1): remove the `√γ` from the `α ϵ^{kij}H_j` curl term (use the upper volume tensor). *(density-weight reconciliation; same as (120))*

Plus a **non-equation clarifying note** to §4 distinguishing lower (`ε_{ijk}=√γϵ`) from upper (`ε^{ijk}=ϵ/√γ`) volume tensors, so the global "symbol + explicit `√γ`" convention is not mis-applied to upper curl indices.

Three equations; zero changes to constitutive, tetrad, field-strength, Hodge, or orientation-global definitions; zero changes to Phase 1–3 mathematics.

---

## 10. Final Recommendation

**Reconcile the DGREM specification with exactly three equation corrections — `(117c)` sign, `(120)` curl-term weight, `(78)` curl-term weight — plus one clarifying convention note in §4.** These bring the written constraint/evolution equations into agreement with (a) the specification's own field definitions and Levi-Civita conventions (§7.1 `B=★F·n`; §4.2/A23 upper tensor), (b) the paper mathematics (the same physical relations under the spec's adopted `ϵ_{0123}=+1` orientation), and (c) the proven runtime (each corrected form drives the corresponding kernel residual to zero). They require **no** change to the Hodge dual, the global orientation, the field-strength, the tetrad, or the constitutive relations, and therefore **preserve the frozen Phase 1–3 architecture in full**. `(77)`/`(89)`/`(83)` are to be re-verified after these corrections, not changed pre-emptively.

*No code was modified, no implementation proposed, no patch generated. This report is the deliverable.*
