# DGREM Phase 1 — Cleanup Report

**Scope:** Verification-layer correctness fix for assumption-sensitive zero tests.
**Files touched:** `Mathematica/DGREMTetrad.wl`, `Mathematica/DGREMFoliation.wl`, `Mathematica/DGREMMetric.wl`.
**Not touched:** tetrad mathematics, metric definitions, foliation mathematics, architecture, conventions.
**Kernel status:** No Wolfram kernel was available. This report provides a **static** correctness assessment only; no runtime verification is claimed.

---

## 1. Issue diagnosis

`DGREMTetradInvariantCheck` reported `"AllZeroQ" -> False` for the Schwarzschild natural tetrad even though the residuals are mathematically zero.

Root cause is a **domain mismatch**, not a mathematical error:

- The natural (metric-adapted, orthonormal) tetrad legs contain radicals such as `Sqrt[1 - 2M/r]` and `1/Sqrt[1 - 2M/r]`. A residual like
  `Sqrt[1/(-2M + r)] · Sqrt[-2M + r] - 1`
  equals `0` **only on the tetrad's reality domain** `r > 2M` (the radical product collapses to `1` only when `-2M + r > 0`).
- The assumptions stored in `metric["Assumptions"]` are deliberately **metric-level** (`r > 0`, `M > 0`, `0 < θ < π`). They do **not** assert `r > 2M`, because that inequality is a property of the *tetrad frame's domain of validity*, not of the metric.
- Consequently `FullSimplify[residual, metric["Assumptions"]]` cannot reach `0`, and the previous `AllZeroQ` (built on the metric assumptions only) returned `False`.

The tetrad object already documented this distinction in prose via the `DomainOfValidity` and `Limitations` metadata; what was missing was a **machine-readable** statement of that domain for the verification layer to consume.

A secondary, latent form of the same defect existed in the sibling helpers:
- `DGREMFoliationInvariantCheck` tested `normRes === 0` (structural equality, no assumptions).
- `DGREMMetricInvariantCheck` tested `Simplify[idRes == 0, assum] === True` (could leave assumption-true-only zeros, e.g. `Sqrt[r^4 Sin[θ]^2] - r^2 Sin[θ]`, unresolved).

---

## 2. Architecture-correct solution

Two principles drove the fix, both already implicit in the frozen architecture:

1. **Provenance / domain is data carried on the object** (INV-4 and the mandatory tetrad-metadata requirement). The tetrad's reality domain is therefore expressed as a **machine-readable companion** to the existing `DomainOfValidity` prose, stored on the object — not embedded as logic in the checker.
2. **The solution must be generic** — no metric-specific inequality is written anywhere. The tetrad-domain assumptions are *derived from the tetrad's own legs*.

### 2.1 Generic derivation of the tetrad domain (`DGREMTetrad.wl`)

A new private helper builds the assumptions from the components, with **no hardcoded inequality**:

```
deriveTetradAssumptions[aDown, spatialBlock] :=
  And @@ Join[
    { aDown[[1,1]]^2 > 0 },                          (* lapse leg α² > 0 *)
    (#^2 > 0 &) /@ DeleteCases[Diagonal[spatialBlock], 0]  (* spatial diagonal legs² > 0 *)
  ]
```

The mechanism is intentionally convention-free: because Mathematica auto-reduces `Sqrt[x]^2 -> x`, each `leg² > 0` condition becomes exactly the reality/positivity statement of that leg's radicand. For the Schwarzschild natural tetrad this yields `1 - 2M/r > 0`, `1/(1 - 2M/r) > 0`, `r² > 0`, `r² Sin[θ]² > 0` — which, together with the metric-level `r > 0`, imply `r > 2M` **without that inequality ever being typed**. For Kerr it yields `Σ Δ / A > 0`, `Σ/Δ > 0`, `Σ > 0`, `(A/Σ) Sin²θ > 0`; for Minkowski/FLRW it collapses to `True`.

The derived condition is stored on the tetrad object under the new key **`"TetradAssumptions"`** (plus `"MetricAssumptions"` for self-containment), and exposed through `DGREMTetradMetadata`.

### 2.2 Verification layer consumes domain ∧ metric assumptions

`DGREMTetradInvariantCheck` now simplifies and zero-tests under

```
assum = And[ metric["Assumptions"], tetrad["TetradAssumptions"] ]
```

and the boolean uses the assumption-aware test
`Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{...}])]`.

The same assumption-aware zero test was applied to the two sibling helpers so the verification layer is uniform.

---

## 3. Files modified

| File | Change | Mathematics changed? |
|---|---|---|
| `DGREMTetrad.wl` | Added private `deriveTetradAssumptions` (generic, component-derived). `assembleTetrad` now stores `"MetricAssumptions"` and `"TetradAssumptions"` on the object. `DGREMTetradMetadata` exposes `"TetradAssumptions"`. `DGREMTetradInvariantCheck` simplifies/zero-tests under metric ∧ tetrad assumptions. | No |
| `DGREMFoliation.wl` | `eulerianFoliation` stores `"MetricAssumptions"`. `DGREMFoliationInvariantCheck` uses assumption-aware `FullSimplify` zero tests; adds `"ProjectorIdempotencyOK"`. | No |
| `DGREMMetric.wl` | `DGREMMetricInvariantCheck` uses assumption-aware `FullSimplify` zero tests; adds `"SqrtDetGOK"`. | No |

No metric component, tetrad definition, foliation primitive, lapse formula, index placement, sign, Levi-Civita/Hodge convention, or module boundary was altered. All changes are confined to the verification/metadata layer.

### Schema additions (additive, non-breaking)

- `DGREMTetradObject` payload gains `"MetricAssumptions"`, `"TetradAssumptions"`.
- `DGREMFoliationObject` payload gains `"MetricAssumptions"`.

These extend the Phase 1 report §5 schema; no existing key changed meaning.

---

## 4. Rationale

- **Generic, not hardcoded.** The fix never writes `r > 2M` (or any metric-specific bound). The domain is computed from the tetrad legs, so it specialises correctly for every present and future spacetime (horizon for Schwarzschild/Kerr, throat conditions for wormholes, etc.) with zero per-metric code.
- **Architecture-consistent.** Domain-of-validity is already a first-class tetrad concept (frozen tetrad-metadata requirement; INV-6 keeps observer/tetrad gauge explicit). Adding the machine-readable `"TetradAssumptions"` is the data twin of the existing `DomainOfValidity` prose, kept on the object where provenance/validity belongs (INV-4). The checker stays generic and reads data.
- **Correct separation of concerns.** Metric-level identities (`g·g⁻¹ = δ`, `√(−g)` consistency) are still verified under metric assumptions only — they hold on the full metric domain and must not require the stronger tetrad domain. Only the tetrad orthonormality/inverse/determinant identities, which are frame-domain statements, use the conjoined assumptions.
- **Robust zero testing.** Replacing structural `===` / `Simplify[...==0]===True` with `Assuming[..., TrueQ[FullSimplify[# == 0]]]` eliminates false negatives from assumption-true-only zeros across all three helpers.

---

## 5. Expected Mathematica behaviour (static assessment)

Based on the generated code and standard Mathematica semantics (not executed here):

- For the **Schwarzschild natural tetrad**: `tetrad["TetradAssumptions"]` evaluates to a conjunction equivalent to `1 - 2M/r > 0 ∧ …`; conjoined with the metric `r > 0, M > 0` it entails `r > 2M`. `FullSimplify[Sqrt[1/(-2M + r)] Sqrt[-2M + r] - 1]` under these assumptions reduces to `0`, so every residual entry tests zero and `DGREMTetradInvariantCheck[…]["AllZeroQ"]` is expected to be `True`.
- For **Minkowski** and **FLRW**: `TetradAssumptions` reduces to `True`; residuals are structurally zero; `AllZeroQ` expected `True`.
- For **Kerr (Boyer–Lindquist)**: the conjoined assumptions supply `Σ > 0, Δ > 0, A > 0`; residuals are expected to reduce to `0`, though `FullSimplify` may be comparatively expensive (consistent with the "potentially expensive" labelling of the helper).
- `DGREMMetricInvariantCheck` now returns `"InverseOK"` and `"SqrtDetGOK"` as assumption-aware booleans (e.g. `Sqrt[r⁴ Sin²θ] - r² Sinθ → 0` under `r > 0, 0 < θ < π`).
- `DGREMFoliationInvariantCheck` returns `"NormalizationOK"` and `"ProjectorIdempotencyOK"` as assumption-aware booleans.

The displayed `*Residual` entries are unchanged in meaning; only the boolean verdicts became assumption-aware.

---

## 6. Remaining Phase 1 limitations

1. **Not executed in a kernel.** All assessments above are static; the four `Get`s and the three `*InvariantCheck` functions should be run in a real Wolfram 14.3 session to confirm residuals and booleans.
2. **`FullSimplify` cost on Kerr.** The assumption-aware boolean runs `FullSimplify` per residual entry under the conjoined assumptions; for Kerr this may be slow. This is acceptable for a verification-gate helper and does not affect construction.
3. **Derived-domain conservatism.** `deriveTetradAssumptions` asserts positivity of the lapse leg and the spatial *diagonal* legs. This is sufficient for all current library tetrads (diagonal, or single-off-diagonal Kerr–BL). A fully dense future tetrad (e.g. Kerr–Schild) may warrant an extended derivation (off-diagonal reality); the hook is isolated in one private function.
4. **Carried over from Phase 1.** The umbrella loader `DGREM.wl` remains deferred; only the `"Eulerian"` observer is implemented; coordinate/parameter symbols remain in the `Global`` context. (See `DGREM_Phase1_Report.md` §8.)

No Phase 2 file was generated as part of this cleanup.
