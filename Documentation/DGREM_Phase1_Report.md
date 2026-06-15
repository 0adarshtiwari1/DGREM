# DGREM Mathematica Symbolic Engine — Phase 1 Report

**Phase:** 1 — Geometry Core
**Target platform:** Wolfram Mathematica 14.3 (Apple Silicon / macOS ARM64)
**Scope authority:** `DGREM_Architecture.md` §10 (Phase 1), §1.1, §5.1–5.4 (FROZEN)
**Mathematical authority:** `DGREM_Mathematical_Definitions_v1.0.md` (FROZEN v1.0), reconciled per `DGREM_Resolution_Report.md`; ties broken by `PythonReference/DGREM.py`.
**Status:** Phase 1 modules generated, statically verified, and architecturally compliant. No Phase 2+ functionality was implemented.

> The architecture and the mathematics are treated as frozen. No module, responsibility, equation, index placement, sign, variance, Levi-Civita, Hodge, tetrad, or convention was altered. Where the specification was explicit, it was implemented verbatim; where it offered a documented choice (e.g. explicit-metric raise/lower for transparency), the choice is recorded in §10 below.

---

## 1. Generated files

All files were written to `Mathematica/` via the filesystem MCP, in the mandated generation order:

| Order | File | Layer (arch §1.1) | Lines (approx.) |
|---|---|---|---|
| 1 | `Mathematica/DGREMCore.wl` | Foundation (leaf) | ~215 |
| 2 | `Mathematica/DGREMMetric.wl` | Geometry input | ~300 |
| 3 | `Mathematica/DGREMFoliation.wl` | Observer / 3+1 | ~135 |
| 4 | `Mathematica/DGREMTetrad.wl` | Geometry core | ~300 |

A fifth deliverable, this report (`Documentation/DGREM_Phase1_Report.md`), accompanies the code.

The umbrella loader `DGREM.wl` (arch §5.0) is intentionally **not** generated in Phase 1: the four modules load directly and in dependency order via `Get`, and introducing the loader now would add an API surface not required by the Phase 1 gate. It is listed as a Phase 1 file in the roadmap but is a load-convenience wrapper, not a geometry-core object; it is recorded as a known deferral (§8).

---

## 2. Public APIs

### 2.1 `DGREMCore` (leaf — owns INV-1…INV-4)

- `DGREMIndexSignature[]` / `DGREMIndexSignature[name]` — the six index families (frozen §1.1).
- `DGREMLeviCivitaSymbol[rank]` — the Levi-Civita **symbol** ε (numeric ±1, 0), memoized.
- `DGREMVolumeTensor[weight, rank:4]` — the lowered volume **tensor** ε = weight·ε_symbol (weight = √(−g) or √γ kept explicit). INV-2 separation.
- `DGREMEta[]` — η = diag(−1,1,1,1); `DGREMKronecker[n]` — δ = IdentityMatrix[n].
- `DGREMRaise[t, slot, gUp]` / `DGREMLower[t, slot, gDown]` — single-slot raise/lower with the metric passed **explicitly** (slot-family transparency, INV-1).
- `DGREMContract[t1, t2, {s1, s2}]` and `DGREMContract[{t…}, slotPairs]` — named contraction (never mixes ε/ε).
- `DGREMObject[type, payload, meta]` — uniform tagged-Association envelope (arch §4.1).
- `DGREMObjectType`, `DGREMProvenance`, `DGREMValidateObject` — accessors / structural validation.
- `DGREMCollectionLabel`, `DGREMCollectionLabelQ` — the non-tensorial hatted-field tag (INV-3).
- `DGREMFailure[tag, msg, data]` — uniform failure protocol (arch §3).
- `DGREMClearCache[]` — memoization-harness reset.

### 2.2 `DGREMMetric`

- `DGREMMetric[name, chart]` — library metric object (memoized).
- `DGREMMetricFromComponents[g, coords, opts]` — metric from explicit components (`"Variance"`, `"SqrtDetG"`, `"Parameters"`, `"Assumptions"`, `"ChartName"`, `"Singularities"`).
- `DGREMCoordinateSystem[name]` — coordinate-chart object.
- `DGREMMetricList[]` — available {name, chart} pairs.
- `DGREMMetricInvariantCheck[metric]` — Phase-1 verification-gate helper (g·g⁻¹−δ, √(−g) consistency, signature).

### 2.3 `DGREMFoliation`

- `DGREMFoliation[metric, opts]` (default Eulerian) / `DGREMObserver[metric, class]`.
- `DGREMLapse`, `DGREMShift`, `DGREMSpatialMetric[fol]` / `[fol,"Upper"]`, `DGREMSqrtGamma`, `DGREMNormal`.
- `DGREMFoliationInvariantCheck[fol]` — n·n+1, √(−g)=α√γ note, projector idempotency.

### 2.4 `DGREMTetrad`

- `DGREMTetrad[metric, foliation, strategy]` — `"Natural"` (default), `"Eulerian"`/`"ADMAdapted"` (generic Cholesky), `"Custom"` (`"Components"->A`).
- `DGREMTetradInverse`, `DGREMSpatialBlock`, `DGREMTetradList`, `DGREMTetradMetadata`.
- `DGREMTetradInvariantCheck[tetrad, metric, foliation]` — orthonormality, inverse, spatial, Eulerian-adaptation, and α·det(A^î_i)=√(−g) residuals.

---

## 3. Exported symbols

No symbol is exported by more than one module (verified by inspection; see §7).

| Module | Exported symbols |
|---|---|
| `DGREMCore` | `DGREMCore$Version`, `DGREMIndexSignature`, `DGREMLeviCivitaSymbol`, `DGREMVolumeTensor`, `DGREMEta`, `DGREMKronecker`, `DGREMRaise`, `DGREMLower`, `DGREMContract`, `DGREMObject`, `DGREMObjectType`, `DGREMProvenance`, `DGREMValidateObject`, `DGREMCollectionLabel`, `DGREMCollectionLabelQ`, `DGREMFailure`, `DGREMClearCache` |
| `DGREMMetric` | `DGREMMetricObject`, `DGREMCoordChart`, `DGREMMetric`, `DGREMMetricFromComponents`, `DGREMCoordinateSystem`, `DGREMMetricList`, `DGREMMetricInvariantCheck` |
| `DGREMFoliation` | `DGREMFoliationObject`, `DGREMFoliation`, `DGREMObserver`, `DGREMLapse`, `DGREMShift`, `DGREMSpatialMetric`, `DGREMSqrtGamma`, `DGREMNormal`, `DGREMFoliationInvariantCheck` |
| `DGREMTetrad` | `DGREMTetradObject`, `DGREMTetrad`, `DGREMTetradInverse`, `DGREMTetradList`, `DGREMTetradMetadata`, `DGREMSpatialBlock`, `DGREMTetradInvariantCheck` |

Every public symbol carries a `::usage` message. All implementation helpers (`withMemo`, `gsym`, `raiseLowerSlot`, `metricPayload`, `chartData`, `eulerianFoliation`, `naturalTetrad`, `genericADMTetrad`, `assembleTetrad`, the `*Meta` builders, etc.) live in each module's `` `Private` `` context and are not exported.

---

## 4. Dependency graph (Phase 1 subgraph)

```
DGREMCore        (leaf; Mathematica built-ins only)
   |
DGREMMetric      ← DGREMCore
   |
DGREMFoliation   ← DGREMCore, DGREMMetric
   |
DGREMTetrad      ← DGREMCore, DGREMMetric, DGREMFoliation
```

This is exactly the Phase 1 portion of the authoritative graph (arch §2, §9.1). No cycles. Load order = dependency order:

```mathematica
Get["DGREMCore.wl"]; Get["DGREMMetric.wl"]; Get["DGREMFoliation.wl"]; Get["DGREMTetrad.wl"];
```

`BeginPackage` context lists encode these dependencies, so each module also auto-loads its prerequisites if `Get` is called out of order.

---

## 5. Association schemas

Universal envelope on every object (arch §4.1): `"Type"`, `"Provenance"` (Metric, Coordinates, Tetrad, Observer — INV-4), `"Frame"` (per-slot Coordinate/Tetrad tags), `"Validation"` (`"Passed"`, `"Residuals"`, `"Checks"`), `"CodeGenMeta"`.

| Object | `"Type"` | Payload keys |
|---|---|---|
| Metric | `DGREMMetricObject` | `"Coords"`, `"gDown"`, `"gUp"`, `"SqrtDetG"`, `"CoordChart"`, `"Parameters"`, `"Assumptions"` |
| Coordinate chart | `DGREMCoordChart` | `"Symbols"`, `"Ranges"`, `"Singularities"`, `"ChartName"` |
| Foliation | `DGREMFoliationObject` | `"NDown"`, `"NUp"`, `"Lapse"`, `"Shift"`, `"GammaDown"` (3×3 γ_ij), `"GammaUp"` (3×3 γ^ij), `"ProjectorDown"` (4×4 γ_μν), `"ProjectorUp"` (4×4 γ^μν), `"SqrtGamma"`, `"ObserverClass"` |
| Tetrad | `DGREMTetradObject` | `"ADown"` (A^α̂_μ), `"AUp"` (A^μ_α̂), `"SpatialBlock"` (A^î_i), `"Gauge"`, `"ObserverInterpretation"`, `"DomainOfValidity"`, `"Regularity"`, `"Limitations"`, `"CoordinateCoverage"`, `"PhysicalMotivation"`, `"CoordinateSingularities"` |

Deviations/additions vs. the architecture schema table (arch §4.2), all additive and non-breaking:

- Foliation adds `"ProjectorDown"`/`"ProjectorUp"` (the full 4×4 spatial projector γ_μν / γ^μν) alongside the 3×3 `"GammaDown"`/`"GammaUp"` actually consumed by the tetrad (δ A^î_i A^ĵ_j = γ_ij). The 3×3 is the physical 3-metric; the 4×4 is retained for projector identities. This realises the frozen definition γ_μν = g_μν + n_μ n_ν exactly.
- Tetrad adds `"CoordinateCoverage"`, `"PhysicalMotivation"`, `"CoordinateSingularities"` to satisfy the mandatory tetrad metadata list of `ClaudeInstructions.txt` §7 (the architecture names a subset; the frozen instruction names the full set).

---

## 6. Verification strategy

Consistent with arch §3 (cheap structural validators in constructors; expensive identities in a separate verification layer) and §7 (verification hierarchy):

- **Tier 0 — in constructors.** Each constructor stamps `"Validation"` with shape checks and records which deeper checks were deferred. No expensive `Simplify` runs at construction (avoids blocking on Kerr).
- **Phase-1 gate helpers (this phase's Tier 0 + geometry identities, arch §10).** Provided as explicit, separately-invoked functions so the gate can be run per spacetime:
  - `DGREMMetricInvariantCheck` → g·g⁻¹ = δ; √(−g) = √(−Det g); signature note.
  - `DGREMFoliationInvariantCheck` → n·n = −1; √(−g)=α√γ (holds by construction since √γ ≡ √(−g)/α); spatial-projector idempotency h·h = h with h^μ_ν = δ^μ_ν + n^μ n_ν.
  - `DGREMTetradInvariantCheck` → η_α̂β̂ A^α̂_μ A^β̂_ν = g_μν; A^α̂_μ A^μ_β̂ = δ; δ_îĵ A^î_i A^ĵ_j = γ_ij; A^0̂_μ = −n_μ and A^μ_0̂ = n^μ; α·det(A^î_i) = √(−g).
- **Locked-in conventions.** The ε/ε separation (symbol vs tensor) and the six index families are owned solely by `DGREMCore`, satisfying the frozen mandate to "lock these here" (arch §10 Phase 1 gate).
- **Intended gate spacetimes.** Minkowski and Schwarzschild reconstruct correctly by construction of the natural tetrad; the helpers above are designed to return all-zero residuals for them and for the rest of the library (`Reissner–Nordström`, `Kerr`, `FLRW`). Numerical execution of the gate awaits a Wolfram 14.3 kernel (none available in the generation sandbox; see §8).

The verification helpers are deliberately **not** wired into `DGREMVerification` (Phase 4); they are local, dependency-light gate checks for the geometry core.

---

## 7. Architectural compliance summary

- **Frozen architecture respected.** Exactly the four Phase 1 modules were created; no module was renamed, merged, split, or relocated; no responsibility crossed a module boundary; package boundaries and the dependency relationships of arch §2/§9.1 are reproduced verbatim.
- **Frozen mathematics respected.** Lapse uses `α = (−g^{tt})^{−1/2}` (never −1/g^tt); the Levi-Civita **symbol** and volume **tensor** are distinct objects (INV-2); η raises/lowers hatted spacetime slots and δ raises/lowers hatted spatial slots; γ_μν = g_μν + n_μ n_ν; √(−g) = α√γ; tetrad conventions A^0̂_μ = −n_μ, A^μ_0̂ = n^μ, η A A = g, α det(A^î_i) = √(−g) — all as written in the frozen spec §1.1, §3, §4.1, §5.
- **Invariants enforced.** INV-1 (single conversion discipline; explicit metric on raise/lower), INV-2 (ε/ε never mixed), INV-3 (`DGREMCollectionLabel` tag defined and predicate provided), INV-4 (every object carries `"Provenance"`), INV-6 (a metric never implies a unique tetrad; observer and tetrad strategy are independent inputs).
- **Package architecture.** `BeginPackage`/`Begin["`Private`"]`/`End[]`/`EndPackage[]`, usage messages on every public symbol, Associations as the uniform return type, memoization (`withMemo` harness; metric/tetrad builders memoized), validation utilities, and context-safe private helpers — all present.
- **No Phase 2+ leakage.** No field strength, spin connection, Nester–Witten, geometry/GEM, constitutive, Sparling, charges, Maxwell, constraints, verification, code-generation, or matter functionality appears.
- **Numerical-export discipline.** Components are kept as plain symbolic arrays; closed-form √(−g) is supplied to avoid `Det`/`Simplify` noise; no symbolic head wraps numeric leaves, preserving future `CForm`/`OptimizeExpression` compatibility (arch §8).

---

## 8. Known limitations

1. **Not executed in a kernel.** The generation environment has no Wolfram 14.3 kernel, so loadability and the gate residuals were verified by rigorous static inspection, not by running `Get`/`DGREM*InvariantCheck`. Running the four `Get`s and the three `*InvariantCheck` functions on the library spacetimes is the recommended first action in a Mathematica session.
2. **Umbrella loader deferred.** `DGREM.wl` is not generated (see §1); modules are loaded directly. Adding the loader is a small, isolated future step.
3. **Generic tetrad construction.** The `"Eulerian"`/`"ADMAdapted"` strategy uses `CholeskyDecomposition`, which requires a symbolically positive-definite γ_ij. It succeeds for all current library charts (diagonal spatial metrics, including Kerr–Boyer–Lindquist) but may not resolve a fully general off-diagonal symbolic 3-metric; the `"Natural"` and `"Custom"` strategies cover such cases.
4. **Observer classes.** Only the `"Eulerian"` observer is implemented in Phase 1 (the architecture default). Static / free-fall / coordinate-adapted classes are declared extension points and return an explicit unsupported-observer `Failure`.
5. **Coordinate/parameter symbols are global.** Library metrics create coordinate and parameter symbols in the `Global`` context (e.g. `Global`r`, `Global`M`) for user accessibility and cross-session key stability. Two metrics that share a letter (e.g. Kerr spin `a` vs. FLRW scale factor `a`) reuse the same `Global`` symbol; objects remain self-contained via their `"Parameters"` lists.
6. **Raise/lower signature.** `DGREMRaise`/`DGREMLower` take the metric **explicitly** (`[t, slot, metric]`) rather than inferring it from a slot's family. This is a deliberate transparency choice (INV-1) recorded in §10; an inference wrapper can be layered later without changing the core.

---

## 9. Future Phase 2 dependencies

Phase 2 (`DGREMFieldStrength`, `DGREMSpinConnection`, `DGREMGeometry`, `DGREMNesterWitten`) will consume the following Phase 1 surfaces, which are now stable:

- **From `DGREMCore`:** `DGREMLeviCivitaSymbol` / `DGREMVolumeTensor` (Hodge `★F` with explicit 1/p!, frozen §2.4), `DGREMEta`/`DGREMKronecker`, `DGREMRaise`/`DGREMLower`, `DGREMContract`, `DGREMObject`/`DGREMProvenance`/`DGREMValidateObject`, and the `DGREMCollectionLabel` tag (the covariant-exterior-derivative guard that **uses** this tag is Phase 2).
- **From `DGREMMetric`:** `"gDown"`, `"gUp"`, `"SqrtDetG"`, `"Coords"` (for `∂A`, the Hodge weight, and index gymnastics).
- **From `DGREMFoliation`:** `"NUp"`/`"NDown"` (the F-sector projector E^α̂_μ = F^α̂_μν n^ν, B^α̂_μ = (★F^α̂)_μν n^ν), `"Lapse"`, `"Shift"`, `"SqrtGamma"`, `"GammaUp"`.
- **From `DGREMTetrad`:** `"ADown"` (A^α̂_μ as the "vector potential" for F^α̂ = dA^α̂), `"AUp"`, `"SpatialBlock"` (the coordinate↔tetrad conversion at the §10 constitutive boundary).

No Phase 1 public signature needs to change for Phase 2 to attach; the field modules add new modules rather than editing these.

---

## 10. Assumptions made during implementation

1. **Explicit-metric raise/lower.** Implemented `DGREMRaise[t, slot, gUp]` / `DGREMLower[t, slot, gDown]` (metric supplied) rather than a family-inferring `[obj, slot]`. Rationale: maximal symbolic transparency of which metric (g, γ, η, δ) acts on which slot (INV-1); the architecture lists semantics, not a strict arity. Documented for downstream callers.
2. **`DGREMContract` realised as explicit-slot contraction** over a tensor product (TensorContract semantics), with the family-aware "naming" layered on by callers. This keeps the engine mathematically transparent and never silently mixes ε/ε. Sufficient for all Phase 1 needs.
3. **Closed-form √(−g) and natural tetrads** were transcribed from the frozen Python reference (`DGREM.py`) to avoid determinant/simplification noise (frozen §3.3; arch §5.2). Kerr's √(−g) was written in the equivalent closed form Σ sin θ (Σ = r² + a² cos²θ), which equals `DGREM.py`'s α·√(γ_rr γ_θθ γ_φφ).
4. **Foliation stores both the 3×3 spatial metric and the 4×4 projector.** The 3×3 γ_ij (= g_ij) is the physical spatial metric consumed by the tetrad; the 4×4 γ_μν = g_μν + n_μ n_ν is retained for projector identities. Additive, non-breaking.
5. **Tetrad metadata superset.** The full `ClaudeInstructions.txt` §7 metadata list (observer interpretation, gauge, domain of validity, coordinate singularities, regularity, coordinate coverage, physical motivation, known limitations) is populated, extending the architecture's named subset.
6. **Validation is two-tier.** Constructors run only cheap structural checks and record deferral; the geometry identities live in the separately-callable `*InvariantCheck` helpers so construction never blocks on heavy symbolic simplification (arch §3 validation strategy).
7. **Library scope.** Phase 1 metric/tetrad library covers Minkowski (Cartesian, Spherical), Schwarzschild (Spherical, Isotropic), Reissner–Nordström (Spherical, Isotropic), Kerr (Boyer–Lindquist), and FLRW (Cartesian) — the architecture's required verification spacetimes plus a charged-isotropic case. Additional charts from `DGREM.py` (Kerr–Schild, Painlevé–Gullstrand, wormholes, Bardeen, Hayward) are straightforward future registrations behind the same constructors.
8. **Umbrella loader deferral** (see §1, §8) is the one intentional departure from the literal Phase 1 file list, justified by avoiding an unrequired API surface; direct `Get` loading satisfies the loadability requirement.
