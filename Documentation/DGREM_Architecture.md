# DGREM Mathematica Symbolic Engine — Software Architecture Specification

**Version:** 1.0 (Architecture)
**Target platform:** Wolfram Mathematica 14.3 (Apple Silicon / macOS ARM64)
**Derived from:** `DGREM_Mathematical_Definitions_v1.0.md` (FROZEN), reconciled per `DGREM_Resolution_Report.md`.
**Authority:** This document is the architectural blueprint from which the Mathematica package will later be generated. It contains **no Mathematica code, no mathematical derivations, no tests, no notebooks, and no examples.** Object names, equation numbers (e.g. `(116)`, `(137)`), and field symbols are cited only to bind software objects to their frozen mathematical definitions.

> **Reading contract.** Every software object named here corresponds to exactly one mathematical object in the frozen specification. The package decomposition follows the *mathematical dependency graph*, never implementation convenience and never the structure of `DGREM.py`. The Python reference is consulted only to break ties already resolved in the frozen spec; it is not a translation source.

---

## 0. Architectural priorities and invariants

The architecture enforces the following strict priority order. Every design decision below is justified by this ordering, and conflicts are always resolved upward:

1. **Mathematical correctness** — fidelity to the frozen spec, including the `【v1.0】` corrections (Hodge `1/p!`, `(127)` trace `+½`, `(121)` coefficient `−½`, lapse `α=(−g^{tt})^{−1/2}`, `√γ` weights on `(116)`/`(117c)`).
2. **Physics preservation** — conventions are sacred (index placement, signs, Levi-Civita symbol-vs-tensor separation, raising/lowering, normalization). No convention is altered for convenience or speed.
3. **Symbolic transparency** — the geometry must remain visible and manipulable; mathematically equivalent implementations are chosen for clarity, not brevity.
4. **Geometric clarity** — each object exposes its geometric meaning (observer, gauge, frame).
5. **Extensibility** — new spacetimes, tetrads, constitutive laws, and observers plug in without core edits.
6. **Numerical compatibility** — every symbolic output remains exportable to a flux-conservative numerical form.
7. **Performance** — last; raw speed is explicitly not the objective.

**Global invariants enforced architecture-wide (owned by `DGREMCore`):**

- **INV-1 (index discipline).** Six index families (§1.1 of the frozen spec) are tagged symbol classes. Coordinate↔tetrad conversion happens **only** through the tetrad `A^{α̂}{}_μ` / inverse `A^μ{}_{α̂}`, at one declared boundary (the constitutive boundary, §10).
- **INV-2 (Levi-Civita separation).** The Levi-Civita **symbol** `ϵ` (numeric ±1,0) and the volume **tensor** `ε = √(−g) ϵ` are distinct objects. The 3+1 equations use the symbol with `√γ`/`α` shown explicitly. A contraction may never silently mix them.
- **INV-3 (collection-label protection).** The hatted field label `α̂` on `u, t, T, ρ, P, E, B, D, H` is a non-tensorial `CollectionLabel`. The covariant exterior derivative `D` is forbidden from acting on it (§8.4).
- **INV-4 (provenance).** Every returned object carries metadata recording the metric, coordinates, tetrad, and observer used in its construction. No DGREM quantity is meaningful without this provenance.
- **INV-5 (two field families never mix).** The tetrad-route DGREM fields (`F^{α̂}=dA^{α̂}`, Coulomb-like) and the curvature-route GEM fields (`R^{α̂β̂}{}_{μν}`, tidal) live in separate modules and never enter the same evolution path (§15.3 hazard).
- **INV-6 (gauge non-uniqueness).** A metric never implies a unique tetrad/observer. Tetrad, foliation, and `H^{0̂}{}_{î}` rotation gauge are independent inputs.

---

## 1. Evaluation of the proposed package layout

The task proposes a 13-file layout; `ClaudeInstructions.txt` §13 proposes a coarser 8-file layout. **Both are sound but incomplete:** neither exposes the index/Levi-Civita infrastructure the frozen spec §18 mandates "build first," neither separates the observer/foliation layer (central to the project's observer-dependence research questions), and neither isolates the constraint sector or the quarantined GEM curvature route. The architecture therefore **adopts the 13-file backbone and adds four justified modules**, plus the umbrella loader.

### 1.1 Recommended module set (18 files)

| # | File | Layer | Status vs. proposed |
|---|---|---|---|
| 0 | `DGREM.wl` | Umbrella loader / context manager | proposed (kept) |
| 1 | `DGREMCore.wl` | Foundation (leaf) | **added** — mandated by frozen §1.1/§18 |
| 2 | `DGREMMetric.wl` | Geometry input | proposed (kept) |
| 3 | `DGREMFoliation.wl` | Observer / 3+1 | **added** — split from Metric/Tetrad |
| 4 | `DGREMTetrad.wl` | Geometry core | proposed (kept) |
| 5 | `DGREMGeometry.wl` | Scaffolding + quarantined GEM | **added** — §15 forms + §15.3 isolation |
| 6 | `DGREMFieldStrength.wl` | Electrodynamic construction | proposed (kept) |
| 7 | `DGREMSpinConnection.wl` | Electrodynamic construction | proposed (kept) |
| 8 | `DGREMNesterWitten.wl` | Excitation construction | proposed (kept) |
| 9 | `DGREMFields.wl` | Field-object aggregation + field algebra | proposed (role clarified) |
| 10 | `DGREMConstitutive.wl` | Spacetime-as-medium closure | proposed (kept) |
| 11 | `DGREMSparling.wl` | Gravitational sources | proposed (kept) |
| 12 | `DGREMCharges.wl` | Source diagnostics + matter coupling | proposed (kept) |
| 13 | `DGREMMaxwellSystem.wl` | Evolution system | proposed (kept) |
| 14 | `DGREMConstraints.wl` | Constraint sector | **added** — distinct graph node |
| 15 | `DGREMVerification.wl` | Verification hierarchy | proposed (kept) |
| 16 | `DGREMCodeGeneration.wl` | Export scaffolding | proposed (kept) |
| 17 | `DGREMMatter.wl` | Pluggable matter provider | **added (thin)** — §14 interface |

### 1.2 Mapping to the coarse `ClaudeInstructions.txt` §13 layout

The fine-grained layout is a faithful refinement of the coarse one; the finer granularity is justified by the "one module per mathematical object" principle and by the requirement that every module be independently loadable and verifiable.

| Coarse module | Refined into |
|---|---|
| `Metrics.wl` | `DGREMMetric` |
| `Frames.wl` | `DGREMFoliation` + `DGREMTetrad` |
| `Electrodynamics.wl` | `DGREMFieldStrength` + `DGREMSpinConnection` + `DGREMNesterWitten` + `DGREMFields` + `DGREMConstitutive` |
| `Sources.wl` | `DGREMSparling` + `DGREMCharges` + `DGREMMatter` |
| `EvolutionEquations.wl` | `DGREMMaxwellSystem` + `DGREMConstraints` |
| `Verification.wl` | `DGREMVerification` |
| `CodeGeneration.wl` | `DGREMCodeGeneration` |
| (implicit) | `DGREMCore` + `DGREMGeometry` + `DGREM` |

### 1.3 Justification of the four additions and the one split

- **`DGREMCore` (added).** The frozen spec §1.1 says the index families are the *first* thing to fix in code, and §18 lists the index/Levi-Civita/`CollectionLabel` infrastructure as the foundation. Putting this in a leaf module guarantees a single source of truth for INV-1…INV-3 and prevents every higher module from re-implementing contraction conventions (O22's self-identified most error-prone area).
- **`DGREMFoliation` (split out).** Observer dependence is a primary research question (Project Goals §3). The foliation primitives (`n^μ, α, β^i, γ_ij, √γ`) define the observer against which all fields are projected and are a declared DGREM gauge freedom. Folding them into `DGREMMetric` would conflate the geometric input with the observer choice and violate INV-6; folding them into `DGREMTetrad` would wrongly couple the Eulerian normal to the tetrad gauge.
- **`DGREMGeometry` (added).** Hosts the §15 scaffolding (`Σ` forms, curvature/torsion 2-forms, Bianchi) needed for verification against curvature and for the "relationship to standard GR" research questions, **and** quarantines the curvature-route GEM fields (§15.3) so they can never leak into the DGREM evolution path (INV-5).
- **`DGREMConstraints` (added).** The mathematical dependency graph lists "Constraint Sector" as a node distinct from "Maxwell System." Constraints (`(77),(117),(119)`) and evolution (`(116),(78),(120)`) are *siblings* over the field layer — neither computes the other — so separating them introduces no cycle and lets verification target the constraint surface independently.
- **`DGREMMatter` (added, thin).** §14 makes matter a pluggable provider of `T^μ{}_{α̂}` (or `P_{α̂}, S^k_{α̂}`) with a vacuum default. Expressing it as an interface module keeps the gravitational core matter-agnostic and lets future matter models (fluids, fields) attach without touching `DGREMSparling`/`DGREMMaxwellSystem`.

---

## 2. The mathematical dependency graph (authoritative)

The frozen spec implies the following **true** computational dependencies (a refinement of the linear graph in the task: `E,B` depend only on `F` and the observer; `D,H` may arrive by two routes). No cycles exist.

```
                         DGREMCore  (index, Levi-Civita, contraction, schema, validation)
                              │
                         DGREMMetric ──────────────► DGREMGeometry (Σ, Ω, Ξ, GEM-quarantined)
                              │                            
                         DGREMFoliation (n, α, β, γ, √γ)   
                              │                            
                         DGREMTetrad (A^α̂_μ, inverse, gauge)
                              │
              ┌───────────────┼─────────────────────────┐
              ▼               ▼                         ▼
     DGREMFieldStrength   DGREMSpinConnection      (tetrad feeds both)
        (F=dA, ★F,            (c^α̂, ω)
         E,B)                    │
              │                  ▼
              │           DGREMNesterWitten (u_a, ★u_a, D,H via u-projection)
              ▼                  │
        DGREMConstitutive ◄──────┘   (D,H from E,B — primary "Python" route; (122)–(129))
              │
              ▼
        DGREMFields (E,B,D,H field objects + dot/colon/cross algebra)
              │
              ▼
        DGREMSparling (t_a, ρ, s)          DGREMMatter (T^μ_a; vacuum default)
              │                                  │
              ▼                                  ▼
        DGREMCharges (ρ,s exposure; B25 √γ q,j; Lorentz; matter Q-coupling)
              │
        ┌─────┴───────────────┐
        ▼                     ▼
  DGREMMaxwellSystem    DGREMConstraints
   (evolution, state,    ((77),(117),(119),
    fluxes, gauge)         propagation diagnostic)
        └─────┬───────────────┘
              ▼
        DGREMVerification ──────► DGREMCodeGeneration
        (identities, registry)    (CForm/Compile/LibraryLink/C/ET)
```

`DGREM.wl` sits above all modules as the loader; it introduces no mathematical dependency.

---

## 3. Uniform public API style (binding on every module)

Every module obeys one API contract so that ten independent implementers converge on identical call surfaces.

**Naming.** Public symbols are `DGREM`-prefixed PascalCase verbs/nouns reflecting the mathematical object: `DGREMMetric`, `DGREMTetrad`, `DGREMFieldStrength`, `DGREMSpinConnection`, `DGREMNesterWitten`, `DGREMSparling`, `DGREMConstitutiveFields`, `DGREMCharges`, `DGREMEvolutionSystem`, `DGREMConstraints`, `DGREMVerify`, `DGREMGenerateCode`. Private helpers live in each module's `` `Private` `` context and are never exported.

**Usage messages.** Every public symbol has a `::usage` string stating: the mathematical object returned, its defining equation number(s) in the frozen spec, the required input object types, and the metadata keys present in the result. Usage messages are specified as a *requirement* here; their text is authored at implementation time.

**Argument conventions.** Constructors take a primary object plus an `Options`-style trailing options sequence. The primary argument is always a DGREM object Association (or, for leaf constructors, a registry key/symbol). Optional behavior (observer choice, simplification policy, frame of output slots) is passed as options with documented defaults — never as positional flags.

**Return-object structure.** Every public function returns a single **tagged Association** (the uniform DGREM object; §4). Functions never return bare arrays. A function that would return several quantities returns one Association whose keys name them.

**Association structure.** Every returned Association contains, at minimum, the universal keys of §4.1 (`"Type"`, `"Provenance"`, `"Frame"`, `"Validation"`) plus object-specific payload keys. Keys are string-named for stability across sessions and code generation.

**Error handling.** A uniform failure protocol: recoverable misuse (wrong object type, missing metadata, incompatible frame) returns `Failure[tag, <|...|>]` with a machine-readable tag and a human-readable message; it never returns a partial or silently coerced result. Convention violations (e.g. mixing `ϵ`/`ε`, applying `D` to a `CollectionLabel`) raise a hard message and abort — they are bugs, not user errors.

**Validation strategy.** Each constructor runs cheap structural validators (array rank/shape, antisymmetry where required, normalization `n·n=−1`, tetrad orthonormality residual, frame-tag consistency) and stamps a `"Validation"` sub-Association with pass/fail and residual magnitudes. Expensive identity checks (Schwarzschild reproduction, constraint propagation) belong to `DGREMVerification`, not to constructors.

---

## 4. Data model (object schemas)

All objects are tagged Associations with a shared envelope and object-specific payload. This is the single data contract the whole framework shares.

### 4.1 Universal envelope (present on every object)

| Key | Contents | Owner |
|---|---|---|
| `"Type"` | object class symbol, e.g. `DGREMMetricObject`, `DGREMTetradObject` | constructor |
| `"Provenance"` | `<|"Metric"→…, "Coordinates"→…, "Tetrad"→…, "Observer"→…|>` (INV-4) | propagated |
| `"Frame"` | per-slot frame tags: `"Coordinate"` vs `"Tetrad"` for each index slot (frozen §12 frame note) | constructor |
| `"Validation"` | `<|"Passed"→Bool, "Residuals"→<|…|>, "Checks"→{…}|>` | validators |
| `"CodeGenMeta"` | hints for export: variable role (evolved/auxiliary/gauge/diagnostic), density weight, real/positive assumptions (§9) | constructor |

### 4.2 Object payload schemas

| Object | `"Type"` | Payload keys | Defining spec |
|---|---|---|---|
| Metric | `DGREMMetricObject` | `"Coords"`, `"gDown"`, `"gUp"`, `"SqrtDetG"`, `"CoordChart"`, `"Parameters"`, `"Assumptions"` | §1, §3.3 |
| Coordinate system | `DGREMCoordChart` | `"Symbols"`, `"Ranges"`, `"Singularities"`, `"ChartName"` | §3 |
| Foliation | `DGREMFoliationObject` | `"NDown"`, `"NUp"`, `"Lapse"`, `"Shift"`, `"GammaDown"`, `"GammaUp"`, `"SqrtGamma"`, `"ObserverClass"` | §3.1–3.3 |
| Tetrad | `DGREMTetradObject` | `"ADown"` (`A^{α̂}{}_μ`), `"AUp"` (`A^μ{}_{α̂}`), `"SpatialBlock"` (`A^{î}{}_i`), `"Gauge"`, `"ObserverInterpretation"`, `"DomainOfValidity"`, `"Regularity"`, `"Limitations"` | §5, §7 |
| Field strength | `DGREMFieldStrengthObject` | `"FDown"` (`F^{α̂}{}_{μν}`), `"DualF"` (`★F^{α̂}`), `"E"` (`E^{α̂}{}_μ`), `"B"` (`B^{α̂}{}_μ`) | §7 |
| Spin connection | `DGREMSpinConnectionObject` | `"Commutation"` (`c^{α̂}{}_{μ̂ν̂}`), `"Omega"` (`ω_{α̂μ̂ν̂}`), `"AntisymmetryResidual"` | §6 |
| Nester–Witten | `DGREMNesterWittenObject` | `"U"` (`u_{aμν}`), `"DualU"` (`★u_a`), `"D"` (`D^{α̂}{}_î`), `"H"` (`H^{α̂}{}_î`), `"H0Free"` (`H^{0̂}{}_î` gauge slot) | §8 |
| Constitutive fields | `DGREMConstitutiveObject` | `"D"`, `"H"`, `"Route"` (`"FromEB"`/`"FromU"`), `"GravitoPermittivity"`, `"GravitoPermeability"` | §10 |
| Field bundle | `DGREMFieldsObject` | `"E"`, `"B"`, `"D"`, `"H"` (all `4×3`, frame-tagged), `"Invariants"` (optional) | §7,§8,§10 |
| Sparling / sources | `DGREMSparlingObject` | `"T"` (`t^b{}_a`), `"Rho"` (`ρ_{α̂}`), `"S"` (`s^i{}_{α̂}`) | §9 |
| Charge/current | `DGREMChargeCurrentObject` | `"RhoO22"`, `"SO22"`, `"QB25"` (`√γ`-weighted), `"JB25"`, `"LorentzForce"` (diagnostic) | §9, §11 |
| Matter | `DGREMMatterObject` | `"TUp"` (`T^μ{}_a`), `"P"` (`P_{α̂}`), `"S"` (`S^k_{α̂}`), `"Model"` (`"Vacuum"` default) | §14 |
| Evolution system | `DGREMEvolutionSystemObject` | `"StateVector"`, `"Auxiliary"`, `"Gauge"`, `"Fluxes"`, `"Sources"`, `"Equations"` (`(116),(78),(120),(89),(90),(121)`) | §12 |
| Constraint set | `DGREMConstraintObject` | `"GaussElectric"` `(77)`, `"GaussMagnetic"` `(119)`, `"Cartan"` `(117a-c)`, `"PropagationResidual"` `(83)` | §12.2 |
| Verification report | `DGREMVerificationReport` | `"Spacetime"`, `"Identities"`, `"Pass"`, `"Residuals"`, `"FailureCriteria"` | §16 |

### 4.3 Required metadata categories (cross-cutting)

- **Coordinate metadata** — chart name, symbol list, coordinate ranges, known coordinate singularities (`DGREMCoordChart`).
- **Observer metadata** — observer class (Eulerian/static/free-fall/coordinate-adapted), `n^μ`, physical interpretation (`DGREMFoliationObject`, propagated into `"Provenance"`).
- **Tetrad metadata** — gauge choice, observer interpretation, domain of validity, regularity, coordinate coverage, known limitations (`DGREMTetradObject`, frozen §7 of `ClaudeInstructions.txt`).
- **Verification metadata** — which identities were checked and their residuals (`"Validation"` + `DGREMVerificationReport`).
- **Code-generation metadata** — variable role, density weight, simplification policy, real/positive assumptions (`"CodeGenMeta"`).

---

## 5. Module specifications

Each module is specified against a fixed 16-field template: Purpose, Scientific Role, Mathematical Objects Owned, Inputs, Outputs, Public API, Private API, Dependencies, Memoized Quantities, Verification Requirements, Code Generation Requirements, Future Numerical Relativity Requirements, Future Einstein Toolkit Requirements, Future Extension Points, Expected Computational Cost, Potential Failure Modes. API entries are *specifications* (signature + semantics), not implementations.

### 5.0 `DGREM.wl` — umbrella loader / context manager

- **Purpose.** Single entry point; loads sub-packages in dependency order, manages the shared context, exposes the consolidated public API.
- **Scientific role.** None directly; guarantees that the mathematical dependency order (§2) is the load order.
- **Mathematical objects owned.** None.
- **Inputs.** Package load request; global option defaults (simplification policy, default observer class).
- **Outputs.** A loaded, namespaced framework; a `DGREMVersion`/`DGREMConfig` surface.
- **Public API.** `Needs`-style umbrella; `DGREMConfig[]` → global options Association; `DGREM$Modules` → load manifest.
- **Private API.** Context-management and load-order helpers.
- **Dependencies.** All modules (load-time only).
- **Memoized quantities.** None.
- **Verification requirements.** Each sub-package loads independently and in isolation; load order matches §2.
- **Code generation requirements.** None.
- **Future NR requirements.** Provides the single import a code-gen/NR driver targets.
- **Future Einstein Toolkit requirements.** Hosts a future `DGREMConfig` switch selecting symbolic vs export build profiles.
- **Future extension points.** Module manifest is data-driven so new modules register without editing the loader.
- **Expected computational cost.** Negligible (load only).
- **Potential failure modes.** Load-order violation; context shadowing; partial load leaving stale symbols.

### 5.1 `DGREMCore.wl` — index, Levi-Civita, contraction, schema, validation **[LEAF]**

- **Purpose.** Single source of truth for INV-1…INV-4: index families, Levi-Civita objects, the named tensor-contraction engine, the Association schema, validation, and the memoization harness.
- **Scientific role.** Encodes the sacred conventions (§5 of `ClaudeInstructions.txt`); makes O22's most error-prone area (`ϵ`/`ε` mixing) structurally impossible.
- **Mathematical objects owned.** Index family tags (§1.1, incl. the added hatted 0–3 generic `λ̂`); Kronecker `δ^a_b`; Levi-Civita **symbol** `ϵ`; volume **form** `ε_{abcd}=√(−g)ϵ`; raised Levi-Civita **tensor** `ε^{abcd}=−(1/√(−g))ϵ`; the `CollectionLabel` tag.
- **Inputs.** Raw symbolic arrays + slot frame/role declarations.
- **Outputs.** Tagged arrays; validated Associations; contraction results with conserved frame tags.
- **Public API.** `DGREMIndexSignature[...]`; `DGREMContract[tensors, pattern]` (named contraction respecting families, carrying `CollectionLabel` separately); `DGREMLeviCivitaSymbol[rank]`; `DGREMVolumeTensor[metric]`; `DGREMRaise`/`DGREMLower[obj, slot]` (via `g`/`γ`/`η`/`δ` per family); `DGREMValidateObject[obj]`; `DGREMObject[type, payload, meta]` (envelope constructor).
- **Private API.** Permutation/parity kernels; frame-tag propagation; assumption registry; memo key canonicalization.
- **Dependencies.** None (leaf). Imports only Mathematica built-ins (`TensorContract`, `TensorTranspose`, `TensorProduct`, `TensorReduce`, `LeviCivitaTensor`).
- **Memoized quantities.** Levi-Civita arrays by rank; index-family membership tests; canonical contraction patterns.
- **Verification requirements.** `ε`/`ϵ` round-trips; `δ` identities; raise∘lower = identity; rejection of any contraction mixing symbol and tensor or touching a `CollectionLabel` with `D`.
- **Code generation requirements.** All tagged arrays must degrade to plain nested lists carrying no symbolic head that blocks `CForm`/`OptimizeExpression`; tags stored as metadata, not wrappers around numeric leaves.
- **Future NR requirements.** Contraction patterns must be expressible as static index maps a code generator can unroll.
- **Future Einstein Toolkit requirements.** Index/role tags map onto ET tensor declarations (group, weight, symmetry).
- **Future extension points.** New index families and new metric-compatible raise/lower rules register via data.
- **Expected computational cost.** Low and amortized; the harness is touched by every module so its kernels must be allocation-light.
- **Potential failure modes.** A convention leak here corrupts the entire framework; silent symbol/tensor confusion; memo keys colliding across frames; tag loss on `Simplify`.

### 5.2 `DGREMMetric.wl` — metric objects, coordinate systems, metric library

- **Purpose.** Own the fundamental geometric input and the chart registry; remain wholly independent of DGREM field calculations.
- **Scientific role.** The metric is the root of the dependency graph; the library enumerates verification and research spacetimes.
- **Mathematical objects owned.** `g_{μν}`, `g^{μν}`, `√(−g)`; coordinate charts; spacetime parameters and their assumptions.
- **Inputs.** Registry key (e.g. Schwarzschild/Kerr/RN/FLRW/Minkowski + chart) or a user-supplied metric + chart.
- **Outputs.** `DGREMMetricObject`; `DGREMCoordChart`.
- **Public API.** `DGREMMetric[name, chart, opts]`; `DGREMMetricFromComponents[gDown|gUp, coords, opts]`; `DGREMCoordinateSystem[name]`; `DGREMMetricList[]`.
- **Private API.** Per-spacetime component builders; exact `√(−g)` providers (avoid `Det`/`Simplify` where the closed form is known); chart-specific assumption setup.
- **Dependencies.** `DGREMCore`.
- **Memoized quantities.** `g^{μν}`, `√(−g)` per (metric, chart, parameters).
- **Verification requirements.** `g·g⁻¹ = δ`; signature `(−,+,+,+)`; `√(−g)` matches the closed form; chart singularities recorded.
- **Code generation requirements.** Parameters carry real/positive assumptions; components stay in a form `OptimizeExpression` can subexpression-share.
- **Future NR requirements.** Metric library doubles as initial-data source; components must accept numerical substitution.
- **Future Einstein Toolkit requirements.** Chart metadata maps to ET coordinate/grid descriptors.
- **Future extension points.** New spacetimes (wormholes, regular BHs, dynamical metrics) and new charts (Kerr–Schild, Painlevé–Gullstrand, isotropic) register without core edits.
- **Expected computational cost.** Low for closed-form metrics; moderate if `√(−g)` must be derived rather than supplied.
- **Potential failure modes.** Wrong/over-simplified `√(−g)`; chart symbol clashes; missing assumptions causing branch errors; accidental coupling to field layers.

### 5.3 `DGREMFoliation.wl` — 3+1 primitives and observer model

- **Purpose.** Construct the Eulerian observer and the 3+1 split that defines the projection frame for all DGREM fields.
- **Scientific role.** The observer is a declared DGREM gauge freedom and the subject of the project's observer-dependence research questions.
- **Mathematical objects owned.** `n_μ, n^μ`; lapse `α=(−g^{tt})^{−1/2}` `【v1.0】`; shift `β^i`; spatial metric `γ_{μν}=g_{μν}+n_μn_ν`; `γ^{ij}`; `√γ` with identity `√(−g)=α√γ`.
- **Inputs.** `DGREMMetricObject`; optional explicit `n^μ`/observer class.
- **Outputs.** `DGREMFoliationObject`.
- **Public API.** `DGREMFoliation[metric, opts]` (default Eulerian); `DGREMObserver[metric, class]`; `DGREMLapse`/`DGREMShift`/`DGREMSpatialMetric`/`DGREMSqrtGamma[foliation]`.
- **Private API.** Normal-vector builder from `α,β`; `√γ` extractor (independently carryable per §3.3); normalization asserter.
- **Dependencies.** `DGREMCore`, `DGREMMetric`.
- **Memoized quantities.** `n_μ,n^μ,γ_{ij},γ^{ij},√γ` per (metric, observer).
- **Verification requirements.** `n·n=−1`; `α` uses the corrected `(−g^{tt})^{−1/2}` (never `−1/g^{tt}`); `√(−g)=α√γ`; spatial projector idempotent.
- **Code generation requirements.** `√γ` exported as an independent evolved variable (frozen §3.3); lapse formula export-stable.
- **Future NR requirements.** Supports algebraic gauge and supplementary gauge evolution (Z4c / moving-puncture).
- **Future Einstein Toolkit requirements.** `α,β^i,γ_{ij}` map directly onto ADMBase/ET slicing variables.
- **Future extension points.** Pluggable observer classes (static, free-fall, coordinate-adapted, future dynamically evolved); custom `n^μ`.
- **Expected computational cost.** Low.
- **Potential failure modes.** The lapse typo if re-introduced; shift index placement; conflating observer normal with tetrad timelike leg; `√γ` sign on non-unit charts.

### 5.4 `DGREMTetrad.wl` — tetrad objects, library, inverse, gauge metadata

- **Purpose.** Treat the tetrad `A^{α̂}{}_μ` as a first-class object — the DGREM "vector potential" — supporting many gauges for one metric (INV-6).
- **Scientific role.** Tetrads are the central research question; every constructor documents its observer interpretation and gauge.
- **Mathematical objects owned.** `A^{α̂}{}_μ`, inverse `A^μ{}_{α̂}`, spatial block `A^{î}{}_i`; tetrad gauge data; the `√(−g)=α det(A^{î}{}_i)` relation.
- **Inputs.** `DGREMMetricObject` + `DGREMFoliationObject`; a tetrad-construction strategy (natural/Eulerian/ADM-adapted/custom).
- **Outputs.** `DGREMTetradObject` with full gauge/observer/domain metadata.
- **Public API.** `DGREMTetrad[metric, foliation, strategy, opts]`; `DGREMTetradInverse[tetrad]`; `DGREMTetradList[]`; `DGREMTetradMetadata[tetrad]`.
- **Private API.** Per-strategy builders; orthonormality solver; inverse-by-construction; spatial-block isolator.
- **Dependencies.** `DGREMCore`, `DGREMMetric`, `DGREMFoliation`.
- **Memoized quantities.** Inverse tetrad; spatial block; `det(A^{î}{}_i)` per (metric, foliation, strategy).
- **Verification requirements.** `η_{α̂β̂}A^{α̂}{}_μA^{β̂}{}_ν=g_{μν}`; `A^{α̂}{}_μA^μ{}_{β̂}=δ^{α̂}_{β̂}`; `δ_{îĵ}A^{î}{}_iA^{ĵ}{}_j=γ_{ij}`; Eulerian-adapted forms `A^{0̂}{}_μ=−n_μ`, `A^μ{}_{0̂}=n^μ`; `α det(A^{î}{}_i)=√(−g)`.
- **Code generation requirements.** Tetrad is the primary evolved variable; export must preserve the `4×4` array and isolate the evolved spatial `3×3` block.
- **Future NR requirements.** DGREM evolves the tetrad, not `γ_{ij}`; constructors must allow numerically-supplied tetrads (Kerr quasi-isotropic).
- **Future Einstein Toolkit requirements.** Tetrad spatial block maps to evolved triad variables; rotation gauge `H^{0̂}` exposed for ET gauge drivers.
- **Future extension points.** Custom user tetrads; future dynamically-evolved tetrads; per-strategy regularity/coverage declarations.
- **Expected computational cost.** Low–moderate (inverse of a sparse `4×4`; higher for dense Kerr–Schild tetrads).
- **Potential failure modes.** Non-orthonormal user tetrad; silent assumption of a unique gauge (INV-6 violation); index-placement drift on the spatial block; coordinate-singular tetrads used outside their domain.

### 5.5 `DGREMGeometry.wl` — scaffolding forms + quarantined GEM route

- **Purpose.** Provide the §15 geometric building blocks for verification and GR-comparison, and **isolate** the curvature-route GEM fields so they never touch the DGREM evolution path (INV-5).
- **Scientific role.** Anchors the "relationship to standard GR" research questions (Riemann/Weyl/Ricci, ADM, 3+1) and supplies `Σ`-forms used to *define* `u_a, t_a, T_a`.
- **Mathematical objects owned.** Hypersurface forms `Σ_{a_1…a_r}` `(50)`; curvature/torsion 2-forms `Ω^a{}_b, Ξ^a` `(52)–(53)`; curvature↔tensor maps `(55),(57)–(59)`; the **separate** GEM fields `R^{α̂β̂}{}_{μν}` `(162)` and their tidal `E^{α̂β̂}, B^{α̂β̂}`.
- **Inputs.** `DGREMMetricObject`, `DGREMTetradObject`, `DGREMSpinConnectionObject`.
- **Outputs.** `Σ`-form arrays; curvature objects; clearly-named `DGREMGEMObject` (quarantined).
- **Public API.** `DGREMHypersurfaceForm[tetrad, rank]`; `DGREMCurvatureForms[connection]`; `DGREMGEMFields[metric, foliation]` (curvature route — comparison only, never evolved).
- **Private API.** `Σ`-generators from `ε` + coframe; Bianchi-identity checkers; GR-invariant builders.
- **Dependencies.** `DGREMCore`, `DGREMMetric`, `DGREMTetrad`, `DGREMSpinConnection`.
- **Memoized quantities.** `Σ`-forms per tetrad; curvature 2-forms per connection.
- **Verification requirements.** `Ξ^a=0` in GR (torsion-free); curvature↔Riemann/Ricci/Einstein projections reproduce standard tensors on test metrics; GEM fields are *tidal* (Schwarzschild `E^{r̂r̂}_0∼−2M/r³`) and explicitly distinct from DGREM Coulomb fields.
- **Code generation requirements.** GEM objects carry a `"DoNotEvolve"` code-gen tag; export pipelines refuse to place them in a state vector.
- **Future NR requirements.** Curvature diagnostics (constraint monitors, Weyl scalars) available alongside the DGREM evolution.
- **Future Einstein Toolkit requirements.** GR-comparison outputs map to ET analysis thorns (Weyl, ADM mass).
- **Future extension points.** Torsionful generalization (`Ξ^a≠0`); additional curvature invariants for spacetime classification.
- **Expected computational cost.** Moderate–high (curvature is two derivatives of the metric); used in verification, not the hot path.
- **Potential failure modes.** **GEM leakage into DGREM evolution (the central §15.3 hazard)**; one-order-too-high field confusion; `Σ`-form sign/normalization errors.

### 5.6 `DGREMFieldStrength.wl` — `F=dA`, Hodge `★F`, and `E,B`

- **Purpose.** Build the tetrad field strength and project it onto the Eulerian observer to obtain the gravitational electric/magnetic fields.
- **Scientific role.** `F^{α̂}=dA^{α̂}` is the DGREM analog of the EM field tensor; `E,B` are the Coulomb-like fields whose interpretation is a primary research goal.
- **Mathematical objects owned.** `F^{α̂}{}_{μν}=∂_μA^{α̂}{}_ν−∂_νA^{α̂}{}_μ` `(108)`; `★F^{α̂}` (Hodge, with explicit `1/p!` `【v1.0】`); `E^{α̂}{}_μ=F^{α̂}{}_{μν}n^ν` `(114)`; `B^{α̂}{}_μ=(★F^{α̂})_{μν}n^ν` `(8)`; reconstruction `(115)`.
- **Inputs.** `DGREMTetradObject`, `DGREMFoliationObject` (for `n^μ`, `√(−g)`).
- **Outputs.** `DGREMFieldStrengthObject`.
- **Public API.** `DGREMFieldStrength[tetrad, opts]`; `DGREMHodgeDual[form, metric]` (`1/p!` enforced); `DGREMElectricField`/`DGREMMagneticField[fieldstrength]`; `DGREMFProjector[twoform, foliation]` (the single reusable `F`-sector projector, §3.4).
- **Private API.** Antisymmetrized derivative builder; Hodge kernel routed through `DGREMCore` volume tensor; `n`-contraction.
- **Dependencies.** `DGREMCore`, `DGREMFoliation`, `DGREMTetrad`.
- **Memoized quantities.** `F^{α̂}{}_{μν}`, `★F^{α̂}`, `E`, `B` per (tetrad, observer).
- **Verification requirements.** Schwarzschild: only nonzero electric component `E^{t̂}{}_R=M/R²`, `B^{0̂i}=0`; Hodge double-dual sign `(A26)`; `1/p!` present (no `p!`-fold over-count); reconstruction `(115)` round-trips `F↔(E,B)`.
- **Code generation requirements.** `F` as antisymmetrized `∂A`; the `F`-projector implemented once and reused; Hodge weight `1/√(−g)` kept explicit for export.
- **Future NR requirements.** `(120)` Faraday flux assembled downstream from `E,B`; outputs must be substitutable numerically.
- **Future Einstein Toolkit requirements.** `E,B` map to evolved/auxiliary ET grid functions with density weights tagged.
- **Future extension points.** Alternative observers reuse the same `F` with a different `n^μ`; non-Eulerian projections.
- **Expected computational cost.** Low–moderate (first derivatives of the tetrad; Hodge sum over 4 indices).
- **Potential failure modes.** Dropping `1/p!`; mixing `ϵ`/`ε` in the Hodge step; using the `F`-signs for the `u`-sector (forbidden, §3.4); spurious `B^{0̂}` from chart noise.

### 5.7 `DGREMSpinConnection.wl` — commutation coefficients and `ω`

- **Purpose.** Build the spin connection from the tetrad via the 2-form (commutation-coefficient) route, preserving the EM analogy.
- **Scientific role.** `ω` carries the antisymmetric data that the Nester–Witten form repackages; its first-two-index antisymmetry is structural.
- **Mathematical objects owned.** `c^{α̂}{}_{μ̂ν̂}=F^{α̂}{}_{μ̂ν̂}` `(107)–(109)`; `ω_{α̂μ̂ν̂}=½(c_{μ̂α̂ν̂}+c_{ν̂α̂μ̂}−c_{α̂μ̂ν̂})` `(110)`; inverse `(113)`; generalized covariant derivative `(111)` (O22 minus sign adopted, §17.2(1)).
- **Inputs.** `DGREMTetradObject`, `DGREMFieldStrengthObject` (2-form route).
- **Outputs.** `DGREMSpinConnectionObject`.
- **Public API.** `DGREMCommutationCoefficients[tetrad]`; `DGREMSpinConnection[tetrad, opts]`; `DGREMCovariantDerivative[obj, connection]` (refuses `CollectionLabel`, INV-3).
- **Private API.** Boxed closed-form builder; antisymmetry enforcer; 2-form-vs-commutator route guard.
- **Dependencies.** `DGREMCore`, `DGREMTetrad`, `DGREMFieldStrength`.
- **Memoized quantities.** `c^{α̂}{}_{μ̂ν̂}`, `ω_{α̂μ̂ν̂}` per tetrad.
- **Verification requirements.** Metricity antisymmetry `ω_{α̂β̂μ̂}=−ω_{β̂α̂μ̂}` (residual ≈ 0); 2-form route reproduces the inverse `(113)`; covariant-derivative sign convention matches O22 `(111)`.
- **Code generation requirements.** `ω` as a rank-3 hatted array; antisymmetry exploited to reduce stored components for export.
- **Future NR requirements.** `ω` feeds the matter-exchange `Q_a` and the conservation operator `(87)`; must be numerically substitutable.
- **Future Einstein Toolkit requirements.** `ω` components map to connection grid functions if a tetrad-evolution thorn is built.
- **Future extension points.** Christoffel-like form `(B25 (10))` as an alternative diagnostic; torsionful extension.
- **Expected computational cost.** Moderate (derivatives of the tetrad; reused by Nester–Witten and Sparling).
- **Potential failure modes.** Sign convention drift between O22/B25; applying `D` to the collection label; commutator-vs-2-form route confusion.

### 5.8 `DGREMNesterWitten.wl` — `u_a`, `★u_a`, and `D,H` (u-route)

- **Purpose.** Construct the Nester–Witten form (the field "excitation"/medium response) and, optionally, project it to `D,H` via the documented `u`-sector signs.
- **Scientific role.** The antisymmetric part of `ω` is entirely determined by `u_a`; `D^{α̂}{}_î` are primary evolved gravitational variables.
- **Mathematical objects owned.** `u_{aμν}` `(64)`; `★u_a` via the connection `(93)`; contraction `(94)`; inversion `(95)`; `H_a{}^μ=u_a{}^{μν}n_ν`, `D_a{}^μ=−(★u_a)^{μν}n_ν` `(73)` (note the minus on `D`); free `H^{0̂}{}_î` rotation-gauge slot (§8.3).
- **Inputs.** `DGREMSpinConnectionObject`, `DGREMFoliationObject`; the `CollectionLabel` tagging from `DGREMCore`.
- **Outputs.** `DGREMNesterWittenObject`.
- **Public API.** `DGREMNesterWitten[connection, opts]`; `DGREMDualU[nesterwitten]`; `DGREMExcitationFields[nesterwitten, foliation]` (u-route `D,H` with `(73)–(75)` signs); `DGREMRotationGauge[nesterwitten]` → `H^{0̂}{}_î`.
- **Private API.** `Σ`-contraction builder (via `DGREMGeometry`); `u`-sector projector (distinct from the `F`-projector); collection-label guard.
- **Dependencies.** `DGREMCore`, `DGREMFoliation`, `DGREMSpinConnection`, `DGREMGeometry` (for `Σ`).
- **Memoized quantities.** `u_a`, `★u_a` per connection; u-route `D,H` per (connection, observer).
- **Verification requirements.** `(★u_c)^{bc}=−2ω^{[bc]}{}_c` `(94)`; inversion `(95)` recovers `ω^{[bc]}{}_a`; **the minus on `D` and `+ε` reconstruction signs `(74)–(75)` must be used — never the `F`-sector signs**; `H^{0̂}{}_î` left free.
- **Code generation requirements.** `u_a` stored as a list of antisymmetric matrices indexed by the collection label; export keeps `D^{α̂}{}_î` flagged as evolved.
- **Future NR requirements.** `D^{α̂}{}_î` is the Ampère-sector evolved variable; the u-route is the geometry-faithful alternative to the constitutive route for cross-checks.
- **Future Einstein Toolkit requirements.** `D` maps to evolved grid functions; `H^{0̂}` to a tetrad-rotation gauge driver.
- **Future extension points.** Direct `u`-evolution schemes; alternative excitation models in modified gravity.
- **Expected computational cost.** Moderate–high (depends on `ω` and `Σ`).
- **Potential failure modes.** Reusing `F`-signs for `D` (the §3.4 trap); applying `D` to the collection label (INV-3); treating `H^{0̂}` as determined rather than gauge.

### 5.9 `DGREMFields.wl` — field-object aggregation and field algebra

- **Purpose.** Bundle `E,B,D,H` into one frame-consistent field object and provide the B25 field-collection algebra (dot/colon/cross) used by diagnostics.
- **Scientific role.** The unified field bundle is the working surface for invariant studies and observer-dependence comparisons (Project Goals §1,§2,§7).
- **Mathematical objects owned.** The `4×3` field bundle `(E,B,D,H)^{α̂}{}_î`; the dot product `A·B` (§2.9); the cross product (§2.9); the colon as **schematic only** (resolved to `(137)`, never a standalone operator).
- **Inputs.** `DGREMFieldStrengthObject` (`E,B`) + `DGREMConstitutiveObject` or `DGREMNesterWittenObject` (`D,H`).
- **Outputs.** `DGREMFieldsObject`.
- **Public API.** `DGREMFields[fieldstrength, constitutive, opts]`; `DGREMDot[A,B]`; `DGREMCross[A,B]`; `DGREMFieldInvariants[fields]` (optional research surface).
- **Private API.** Frame-consistency checker; field-label-preserving contraction wrappers (not `Dot`/`Cross` built-ins).
- **Dependencies.** `DGREMCore`, `DGREMFieldStrength`, and one of `DGREMConstitutive`/`DGREMNesterWitten`.
- **Memoized quantities.** Assembled bundle; invariant scalars on request.
- **Verification requirements.** Frame tags of all four fields agree at the point of bundling; dot/cross obey §2.9 index ranges; colon is never materialized as an operator.
- **Code generation requirements.** Field-algebra contractions emit as explicit index sums (export-friendly), carrying the field label separately.
- **Future NR requirements.** Bundle is the diagnostic input to Poynting/stress monitors.
- **Future Einstein Toolkit requirements.** Invariants map to ET analysis outputs.
- **Future extension points.** New invariants for spacetime classification; observer-transformation operators on the bundle.
- **Expected computational cost.** Low (algebra over precomputed fields).
- **Potential failure modes.** Implementing the schematic colon as a real operator (index-unbalanced); using built-in `Dot`/`Cross` (loses the field label); silently bundling fields in mismatched frames.

### 5.10 `DGREMConstitutive.wl` — spacetime-as-medium closure

- **Purpose.** Close the system by mapping `(E,B)` ↔ `(D,H)` through the constitutive relations — the primary "Python route" for obtaining `D,H` — with the `【v1.0】` `(127)` correction.
- **Scientific role.** The constitutive fields encode gravito-permittivity/permeability; their geometric meaning is a major research objective (Project Goals §4).
- **Mathematical objects owned.** `(122)–(129)`, including `D^{0̂}{}_î` `(122)`, `D^{k̂}{}_î` `(123)`, `H^{0̂}{}_î` `(124)`, `H^{k̂}{}_î` `(125)`, the **corrected** `E^{ĵ}{}_{k̂}` `(127)` (trace `+½`), `B` relations `(128),(129)`; the evolution-critical pair `(125),(127)`; derived `D`-symmetry; diagnostic-only `(126)`.
- **Inputs.** `DGREMFieldsObject` partial (`E,B`) **in the tetrad frame**; tetrad `A^{î}{}_μ` for the coordinate↔tetrad conversion at this boundary.
- **Outputs.** `DGREMConstitutiveObject` (`D,H`, gravito-permittivity/permeability, route tag).
- **Public API.** `DGREMConstitutiveFields[fields, opts]`; `DGREMConstitutivePair[fields]` (evolution-critical `(125),(127)`); `DGREMGravitoPermittivity`/`DGREMGravitoPermeability[constitutive]`.
- **Private API.** Forward-substitution rule set `(122)–(129)`; the single coordinate↔tetrad slot converter (frozen §12 frame note); `D`-symmetry enforcer.
- **Dependencies.** `DGREMCore`, `DGREMTetrad` (for `A^{î}{}_μ`), `DGREMFieldStrength`.
- **Memoized quantities.** `D,H` per (fields, observer); the converted tetrad-frame `E,B`.
- **Verification requirements.** `tr D = 2 tr E` from `(123)`; **corrected** inverse `tr E = ½ tr D` from `(127)` (the C2 fix); `D_{îĵ}=D_{ĵî}` symmetry; conversion happens **only** at this boundary; a `tr D ≠ 0` configuration must exercise the corrected coefficient (static cases pass either sign — frozen freeze condition).
- **Code generation requirements.** Constitutive relations emit as substitution rules with the corrected `+½`; export must not silently fall back to the typo coefficient.
- **Future NR requirements.** `(125),(127)` are the closure the Ampère evolution `(78)` consumes; must be numerically stable.
- **Future Einstein Toolkit requirements.** Constitutive map is the "material law" thorn input.
- **Future extension points.** **Constitutive-law experimentation** (modified/effective-medium gravity) plugs in here behind a stable interface — a first-class research axis.
- **Expected computational cost.** Low (algebraic).
- **Potential failure modes.** Re-introducing the `(127)` `−½` typo; applying relations in the coordinate frame instead of the tetrad frame; missing `D`-symmetry; using diagnostic `(126)` on the evolution path.

### 5.11 `DGREMSparling.wl` — Sparling form and gravitational charge/current

- **Purpose.** Build the Sparling pseudotensor and project it to the gravitational charge density and current.
- **Scientific role.** `du_a = t_a + κT_a` *is* the Einstein equation; `ρ,s` are the geometric sources whose meaning is a research objective (Project Goals §5).
- **Mathematical objects owned.** `t_a` `(66)`, `t^b{}_a` `(67)`; the quadratic-in-connection form `(132)–(133)` (trace dummy `λ̂`); projections `ρ_a=n_μ t^μ{}_a`, `s^i_a=γ^i{}_μ t^μ{}_a` `(76)`; field-bilinear forms `(134)–(137)`, with `(137)` reproduced verbatim (C1: magnetic term `B^{α̂}{}_î H_{α̂}{}^{ĵ}`, notational transpose).
- **Inputs.** `DGREMFieldsObject` (`E,B,D,H`), and/or `DGREMSpinConnectionObject` + `DGREMNesterWittenObject` for the `ω`-quadratic form.
- **Outputs.** `DGREMSparlingObject`.
- **Public API.** `DGREMSparlingForm[connection, nesterwitten]` (ω-quadratic `(133)`); `DGREMChargeDensity[fields]` (`ρ`, `(134)–(135)`); `DGREMCurrent[fields]` (`s`, `(136)–(137)`).
- **Private API.** `(133)` builder; field-bilinear builders `(134)–(137)`; `α`-contraction over the field label (Python `contract_alpha` analog — reimplemented from the math, not translated).
- **Dependencies.** `DGREMCore`, `DGREMFields`; optionally `DGREMSpinConnection`, `DGREMNesterWitten`, `DGREMGeometry` (for `Σ`).
- **Memoized quantities.** `t^b{}_a`, `ρ_a`, `s^i_a` per (fields, observer).
- **Verification requirements.** `(133)` ω-quadratic and `(134)–(137)` field-bilinear forms agree on test data; `s^{î}{}_{ĵ}` spatial-stress symmetry asserted **only on constraint-satisfying data** (C1); `ρ_{0̂}` matches the energy-density bilinear; no metric factors on spatial tetrad slots (use `δ`).
- **Code generation requirements.** Provide both the `ω`-quadratic and field-bilinear forms; the bilinear forms are the export-preferred (algebraic in the fields).
- **Future NR requirements.** `ρ,s` are evolved/auxiliary state; `(134),(135)` are algebraic constraints holding up to volume-averaging error in a finite-volume scheme.
- **Future Einstein Toolkit requirements.** `ρ,s` map to source grid functions feeding the Ampère/conservation thorns.
- **Future extension points.** Torsionful Sparling corrections; alternative pseudotensor decompositions.
- **Expected computational cost.** Moderate (bilinear forms) to high (ω-quadratic form).
- **Potential failure modes.** "Correcting" the `(137)` transpose (forbidden — it is notational, C1); asserting stress symmetry off-shell; treating `t_a` as a genuine tensor (it is a pseudotensor, non-unique).

### 5.12 `DGREMCharges.wl` — source diagnostics, B25 packaging, matter coupling

- **Purpose.** Expose the O22 `ρ,s` core and the B25 `√γ`-weighted `q,j` diagnostic layer; provide the Lorentz-force diagnostic and the gravity↔matter exchange term.
- **Scientific role.** The `q,j` packaging is the visualization/diagnostic surface used in B25; the Lorentz force probes the EM analogy.
- **Mathematical objects owned.** B25 `q_{α̂}=√γρ_{α̂}`, `j_{α̂}=√γ s_{α̂}` `(25)–(28)` (uniform `√γ`, component-by-component, §17.3); the spatial current via `(136)/(137)` (no free-floating `I_î`); Lorentz force `(31)` (diagnostic); exchange `Q_a` `(91),(138)–(139)`; `j^k_a=α s^k_a−β^kρ_a` `(79)`, `J^k_a` `(80)`.
- **Inputs.** `DGREMSparlingObject`, `DGREMFoliationObject` (for `√γ`, `α`, `β`), `DGREMMatterObject` (for `Q`).
- **Outputs.** `DGREMChargeCurrentObject`.
- **Public API.** `DGREMCharges[sparling, foliation, opts]` (O22 core + B25 layer); `DGREMSpacetimeCharge`/`DGREMSpacetimeCurrent` (B25 `q,j`); `DGREMLorentzForce[fields]` (diagnostic); `DGREMExchangeTerm[fields, matter]` (`Q_a`).
- **Private API.** Uniform `√γ` weighting; flux assembly `(79)–(80)`; cross-product-ordering annotator for `(31)`.
- **Dependencies.** `DGREMCore`, `DGREMFoliation`, `DGREMSparling`, `DGREMMatter`.
- **Memoized quantities.** `q,j` per (sparling, observer); `Q_a` per (fields, matter).
- **Verification requirements.** `q=√γρ`, `j=√γ s` component-by-component (incl. spatial current); no `I_î` object exists; `(31)`↔`F=ρE−J×B` reconciliation via cross-product ordering; Schwarzschild Lorentz check `F^{R̂}≈q_{0̂}M/R²`.
- **Code generation requirements.** O22-unweighted core + thin `√γ` diagnostic layer; the boundary weighting applied uniformly and exported as a single multiply.
- **Future NR requirements.** `j^k_a` is the Ampère source; `Q_a` couples gravity and matter in the conservation equations.
- **Future Einstein Toolkit requirements.** `q,j` are the natural visualization fields; map to ET output variables.
- **Future extension points.** Additional diagnostic packagings; observer-dependent vs invariant source studies.
- **Expected computational cost.** Low (algebraic over precomputed `ρ,s`).
- **Potential failure modes.** Applying `√γ` to only the Poynting component (must be uniform, §17.3); introducing `I_î`; sign error in the Lorentz cross product.

### 5.13 `DGREMMatter.wl` — pluggable matter provider

- **Purpose.** Supply the matter energy-momentum to the gravitational system behind a stable interface, with a vacuum default reproducing B25.
- **Scientific role.** Keeps the gravitational core matter-agnostic; matter closure is model-dependent and not part of DGREM proper.
- **Mathematical objects owned.** `T_a=T^μ{}_aΣ_μ` `(69)`; projections `P_a=n_μ T^μ{}_a`, `S^i_a=γ^i{}_μ T^μ{}_a` `(76)`; conservation `dT_a=ω^b{}_a∧T_b` `(85)/(87)` (operational form; `DT_a=0` is shorthand only, never applied to the collection label).
- **Inputs.** A matter-model specification; `DGREMFoliationObject`, `DGREMSpinConnectionObject` (for the conservation operator).
- **Outputs.** `DGREMMatterObject` (vacuum default `T_a=0`).
- **Public API.** `DGREMMatter[model, opts]`; `DGREMVacuum[]`; `DGREMMatterProjections[matter, foliation]` (`P,S`).
- **Private API.** `Σ`-form contraction; conservation via `d+ω∧` (never exterior-covariant `D` on `a`).
- **Dependencies.** `DGREMCore`, `DGREMFoliation`, `DGREMSpinConnection`, `DGREMGeometry` (for `Σ`).
- **Memoized quantities.** `P_a, S^i_a` per (model, observer).
- **Verification requirements.** Vacuum default yields `T_a=0`; conservation implemented as `(87)`; `D` never applied to the collection index `a`.
- **Code generation requirements.** Matter provider is an interface; concrete models export their own `T^μ{}_a`.
- **Future NR requirements.** Pluggable fluids/fields for matter-coupled numerical evolution.
- **Future Einstein Toolkit requirements.** Maps to ET matter thorns (hydro, scalar fields).
- **Future extension points.** Perfect fluid, scalar field, EM stress; the central matter-model registry.
- **Expected computational cost.** Model-dependent; vacuum is trivial.
- **Potential failure modes.** Applying covariant-exterior `D` to `a` (INV-3); inconsistent matter closure breaking conservation.

### 5.14 `DGREMMaxwellSystem.wl` — the consolidated evolution system

- **Purpose.** Assemble the complete first-order flux-conservative DGREM system: state vector, evolution equations, fluxes, gauge inputs, and matter coupling.
- **Scientific role.** This is the DGREM formulation of the Einstein equations as nonlinear Maxwell-like equations — the object of the NR-formulation research questions (Project Goals §9).
- **Mathematical objects owned.** State vector `ûU={A^{k̂}{}_i, D^{α̂}{}_i, ρ_{α̂}, P_{α̂}}`; evolution eqs first Cartan `(116)`, Faraday `(120)`, Ampère/Einstein `(78)`, grav. conservation `(89)`, matter conservation `(90)`, `√γ` evolution `(121)` (corrected `−½`); fluxes `(79)–(80)`; source-free total `(92)`; gauge inputs `{α,β^i,H^{0̂}{}_î}`.
- **Inputs.** `DGREMFieldsObject`, `DGREMConstitutiveObject`, `DGREMChargeCurrentObject`, `DGREMFoliationObject`, `DGREMMatterObject`.
- **Outputs.** `DGREMEvolutionSystemObject`.
- **Public API.** `DGREMEvolutionSystem[fields, constitutive, charges, opts]`; `DGREMStateVector[system]`; `DGREMFluxes[system]`; `DGREMGaugeInputs[system]`; `DGREMMinimalEvolvedSet[system]` (§12.6, reduce to `(116)`+`(78)`).
- **Private API.** Flux-conservative assembler; constitutive-substitution applier (corrected `(127)`); `√γ`-as-independent-variable carrier; gauge/matter binders.
- **Dependencies.** `DGREMCore`, `DGREMFoliation`, `DGREMFields`, `DGREMConstitutive`, `DGREMCharges`, `DGREMMatter`.
- **Memoized quantities.** Assembled flux/source expressions per (system, gauge).
- **Verification requirements.** Schwarzschild reproduces `E^{t̂}{}_R=M/R²`, `B^{0̂i}=0` through the full pipeline; corrected `(121)` `−½` and `(127)` `+½` exercised by a `tr D ≠ 0` test; source-free total conservation `(92)` holds; `(116)` carries the `√γ` flux weight.
- **Code generation requirements.** Output is the flux-balance form numerical schemes consume; variable roles (evolved/auxiliary/gauge) tagged; the minimal evolved set `(116)+(78)` selectable for staggered schemes (21-variable minimum, §12.6).
- **Future NR requirements.** Compatible with finite-volume, discontinuous-Galerkin, constraint-transport; outputs the flux-conservative RHS those schemes integrate.
- **Future Einstein Toolkit requirements.** State vector + fluxes map onto an ET evolution thorn (GRHydro-like layout); gauge inputs to ET gauge drivers.
- **Future extension points.** Alternative evolution variable sets; constrained-transport staggering; comparison harnesses vs ADM/BSSN/Z4c.
- **Expected computational cost.** Moderate symbolic assembly; the dominant downstream cost is numerical, out of symbolic scope.
- **Potential failure modes.** Dropping `√γ` weights (`(116)`/`(120)`); using the typo `(121)`/`(127)` coefficients; placing GEM fields in the state vector (INV-5); mixing coordinate/tetrad spatial slots away from the constitutive boundary.

### 5.15 `DGREMConstraints.wl` — the constraint sector

- **Purpose.** Own the differential constraints and the constraint-propagation diagnostic, independently of evolution (sibling module).
- **Scientific role.** Constraint structure is central to the "does DGREM improve constraint preservation?" research question (Project Goals §9).
- **Mathematical objects owned.** Gauss-electric (Hamiltonian+momentum) `(77)`; Gauss-magnetism `(119)`; Cartan constraints `(117a-c)` (with `√γ` on `(117c)`, field label de-clashed `â`); constraint propagation `(83)`; constraint↔Einstein map `(82)`.
- **Inputs.** `DGREMFieldsObject`, `DGREMConstitutiveObject`, `DGREMFoliationObject`, `DGREMChargeCurrentObject`.
- **Outputs.** `DGREMConstraintObject`.
- **Public API.** `DGREMConstraints[fields, foliation, opts]`; `DGREMGaussElectric`/`DGREMGaussMagnetic`/`DGREMCartanConstraints[constraints]`; `DGREMConstraintPropagation[system]` (`(83)` residual).
- **Private API.** Per-constraint builders with explicit `√γ`; curl-per-field-label `(117c)`; propagation residual evaluator.
- **Dependencies.** `DGREMCore`, `DGREMFoliation`, `DGREMFields`, `DGREMConstitutive`, `DGREMCharges`.
- **Memoized quantities.** Constraint residuals per (fields, observer).
- **Verification requirements.** All constraints vanish on test spacetimes (to simplification tolerance); `(117c)` curl runs per field label with `√γ`; propagation `(83)` consistent with evolution fluxes.
- **Code generation requirements.** Constraints emit as residual functions (constraint monitors) for numerical diagnostics; `√γ` weights explicit.
- **Future NR requirements.** Constraint monitors and (future) constraint-damping / divergence-cleaning hooks consume these residuals.
- **Future Einstein Toolkit requirements.** Maps to ET constraint-analysis thorns.
- **Future extension points.** Constraint-damping schemes; alternative constraint formulations.
- **Expected computational cost.** Low–moderate (one spatial-derivative order).
- **Potential failure modes.** Dropping `√γ` on `(117c)`/`(119)`; field-label/coordinate-index glyph clash; treating constraints as evolution (creating a false cycle).

### 5.16 `DGREMVerification.wl` — verification hierarchy and spacetime registry

- **Purpose.** House the independent verification system: the spacetime registry, the identity checks, and the pass/fail criteria, kept separate from the implementation it tests.
- **Scientific role.** No result is accepted until verification passes; verification reproduces known DGREM results and the frozen freeze condition (`tr D ≠ 0`).
- **Mathematical objects owned.** None new; it *checks* objects owned elsewhere.
- **Inputs.** Any DGREM object; a target spacetime + expected-result spec.
- **Outputs.** `DGREMVerificationReport`.
- **Public API.** `DGREMVerify[object, spacetime, opts]`; `DGREMVerificationSuite[]`; `DGREMVerifyIdentity[name, data]`; `DGREMTrDTest[]` (the mandated `tr D ≠ 0` case).
- **Private API.** Per-spacetime expected-value tables; residual evaluators; tolerance policy; report assembler.
- **Dependencies.** `DGREMCore` + every module under test (test-time only).
- **Memoized quantities.** Expected-value tables; nothing physical.
- **Verification requirements.** Self-consistent: the suite must itself be independent of the code paths it validates wherever possible.
- **Code generation requirements.** None (verification is symbolic/diagnostic).
- **Future NR requirements.** Becomes the regression harness for numerical kernels (symbolic-vs-numerical agreement).
- **Future Einstein Toolkit requirements.** Provides reference values for ET thorn unit tests.
- **Future extension points.** New verification spacetimes added whenever available; convergence and observer-transformation checks.
- **Expected computational cost.** High (runs the full pipeline on each spacetime); off the production hot path.
- **Potential failure modes.** Tolerance too loose (typo coefficients pass); verification entangled with implementation (loses independence); static-only suite missing the `tr D ≠ 0` case.

### 5.17 `DGREMCodeGeneration.wl` — export scaffolding

- **Purpose.** Translate verified symbolic objects into optimized numerical artifacts while preserving conventions and density weights.
- **Scientific role.** Bridges the symbolic laboratory to numerical relativity without altering physics.
- **Mathematical objects owned.** None; it transforms representations.
- **Inputs.** Verified `DGREMEvolutionSystemObject`, `DGREMConstraintObject`, field objects with `CodeGenMeta`.
- **Outputs.** `CForm`/`OptimizeExpression` blocks, `Compile` functions, `LibraryLink`/C scaffolding, Einstein Toolkit interface descriptors.
- **Public API.** `DGREMGenerateCode[system, target, opts]` (targets: `"CForm"`, `"Compile"`, `"LibraryLink"`, `"C"`, `"EinsteinToolkit"`); `DGREMOptimize[expr]`; `DGREMExportProfile[system]`.
- **Private API.** Common-subexpression extraction; assumption injection (real/positive); density-weight bookkeeping; variable-role-to-grid-function mapping.
- **Dependencies.** `DGREMCore`, `DGREMMaxwellSystem`, `DGREMConstraints`, `DGREMVerification` (must pass before export).
- **Memoized quantities.** Optimized subexpression graphs.
- **Verification requirements.** Generated numerical output reproduces the symbolic result on test spacetimes (round-trip); refuses to export unverified or GEM-tagged objects.
- **Code generation requirements.** This module *is* the requirement; all upstream objects must remain `CForm`/`OptimizeExpression`-clean (no tags wrapping numeric leaves; no `FullSimplify` residue blocking export).
- **Future NR requirements.** Emits the flux-conservative RHS, constraint monitors, and constitutive closure as compilable kernels.
- **Future Einstein Toolkit requirements.** Generates thorn interface (parameter files, variable declarations, schedule) descriptors.
- **Future extension points.** GPU kernels; AMR-aware export; alternative C++/CUDA backends.
- **Expected computational cost.** Moderate (optimization passes); one-time per export.
- **Potential failure modes.** Exporting unverified objects; losing density weights in translation; tags blocking `CForm`; silently exporting the typo coefficients if upstream regressed.

---

## 6. Tetrad architecture

The tetrad subsystem (`DGREMTetrad` + `DGREMFoliation`) is designed for research, not only for current examples, and **never assumes a unique tetrad gauge** (INV-6). A metric admits many tetrads; each is a distinct physical observer/frame.

**Required tetrad classes (each a registered construction strategy):**

| Strategy | Meaning | Observer | Notes |
|---|---|---|---|
| Natural | Diagonal/metric-specific orthonormal frame | metric-adapted | the closed-form diagonal tetrads of the test metrics |
| Eulerian | Adapted to the unit normal `n^μ` | Eulerian (zero-velocity) | `A^{0̂}{}_μ=−n_μ`, `A^μ{}_{0̂}=n^μ` |
| ADM-adapted | Aligned with the `(α,β,γ)` split | foliation-adapted | spatial block from `A^{î}{}_i`, `δ_{îĵ}A^{î}{}_iA^{ĵ}{}_j=γ_{ij}` |
| Custom | User-supplied components | arbitrary | orthonormality validated; metadata mandatory |
| Future dynamic | Tetrad evolved between slices | dynamical | rotation gauge `H^{0̂}{}_î` exposed |

**Mandatory tetrad metadata (every constructor populates, per `ClaudeInstructions.txt` §7):** observer interpretation, gauge choice, domain of validity, coordinate singularities, regularity properties, known limitations, coordinate coverage, physical motivation. A tetrad without this metadata is rejected by `DGREMValidateObject`.

**Gauge structure.** Three independent gauge freedoms are kept orthogonal in the type system: the foliation/observer (`n^μ`, owned by `DGREMFoliation`), the shift `β^i`, and the spatial-tetrad rotation `H^{0̂}{}_î` (owned by `DGREMNesterWitten`, consumed by `DGREMMaxwellSystem`). None is fixed by an evolution equation; all are inputs. There is **no** additive EM-style gauge `A→A+dψ` (since `√γ=det A^{î}{}_i`), so `(116)` must be evolved.

---

## 7. Verification architecture

Verification is a **hierarchy** of increasing stringency, owned by `DGREMVerification` and kept independent of the code under test.

**Tier 0 — structural (in constructors).** Array rank/shape, antisymmetry, `n·n=−1`, tetrad orthonormality residual, frame-tag consistency.

**Tier 1 — identity (per object).** Hodge double-dual sign; `ω` metricity antisymmetry; `(★u_c)^{bc}=−2ω^{[bc]}{}_c`; inversion `(95)`; `tr D = 2 tr E` and corrected `tr E = ½ tr D`; `D`-symmetry.

**Tier 2 — spacetime reproduction (per metric).** Full-pipeline reproduction of known DGREM fields (table below).

**Tier 3 — system identities.** Constraint vanishing `(77),(117),(119)`; constraint propagation `(83)`; source-free total conservation `(92)`; the mandated `tr D ≠ 0` test exercising corrected `(121)`/`(127)`.

**Tier 4 — export round-trip.** Generated numerical output matches the symbolic result.

### 7.1 Required verification spacetimes

| Spacetime | Required identities | Expected DGREM fields | Expected constitutive behaviour | Expected charge/current | Failure criteria |
|---|---|---|---|---|---|
| **Minkowski** | all constraints trivial; `ω=0` | `E=B=D=H=0` | trivial (`tr D=tr E=0`) | `ρ=s=q=j=0` | any nonzero field/source |
| **Schwarzschild** | Tier 1+2; `(115)` round-trip | only `E^{t̂}{}_R=M/R²`; `B^{0̂i}=0`; `B∼M/R³` | static `tr D=0`; `D,H` from corrected `(127)` | `ρ_{0̂}` Coulomb-like; Lorentz `F^{R̂}≈q_{0̂}M/R²` | `E^{t̂}{}_R≠M/R²`; nonzero `B^{0̂}` |
| **Reissner–Nordström** | Tier 1+2 | charged-BH electric field; `B^{0̂i}=0` | static; consistent `D,H` | charge-modified `ρ` | wrong charge scaling; constraint violation |
| **FLRW** | Tier 1+3; **`tr D ≠ 0`** | homogeneous/isotropic fields; time-dependent `√γ` | **non-static `tr D ≠ 0`** — exercises corrected `(121)`/`(127)` | cosmological `ρ,s` | passing with the typo `5/2`/`−½` coefficients (proves the test is inert) |
| **Kerr** | Tier 1+2; far-field | far-field `E^{t̂R}≈M/R²+O(R⁻⁴)`; Wald-like toroidal `B`; horizon penetration at high spin | stationary; rotational `D,H` | frame-dragging `ρ,s`; toroidal Poynting | wrong far-field scaling; non-toroidal `B` geometry |

FLRW (or another non-static slicing) is the **load-bearing** verification case: it is the configuration with `tr D ≠ 0` mandated by the frozen freeze condition, because every static test passes for either the correct or the typo coefficients.

---

## 8. Code generation architecture

The symbolic representation is designed so the following remain possible without re-architecting, owned by `DGREMCodeGeneration` and constrained by `CodeGenMeta` discipline throughout:

- **`CForm`** — every leaf expression stays free of symbolic heads that block translation; tags live in metadata, never wrapping numeric leaves.
- **`OptimizeExpression`** — common-subexpression sharing is preserved; `FullSimplify` is avoided so the expression graph remains regular and shareable.
- **`Compile`** — field arrays degrade to packed numeric arrays; index contractions become explicit loops a compiler can unroll.
- **`LibraryLink` / C** — the flux-conservative RHS, constraint monitors, and constitutive closure export as self-contained kernels with declared real/positive assumptions and density weights.
- **Einstein Toolkit interfaces** — variable roles (evolved/auxiliary/gauge), density weights, and index symmetries map onto ET thorn declarations (variable groups, schedule, parameter files).

**Hard rule:** only verified objects export; GEM-tagged objects (`"DoNotEvolve"`) are refused. Density weights (`√γ`, `√(−g)`) are tracked symbolically end-to-end so the generator never has to guess them.

---

## 9. Dependency analysis

### 9.1 Full dependency graph (compile/runtime, not load-only)

```
DGREMCore
  ← DGREMMetric
      ← DGREMFoliation
          ← DGREMTetrad
              ← DGREMFieldStrength
              ← DGREMSpinConnection
              ← DGREMGeometry            (also ← Metric)
      DGREMSpinConnection ← DGREMFieldStrength
      DGREMNesterWitten   ← DGREMSpinConnection, DGREMFoliation, DGREMGeometry
      DGREMConstitutive   ← DGREMFieldStrength, DGREMTetrad
      DGREMFields         ← DGREMFieldStrength, (DGREMConstitutive | DGREMNesterWitten)
      DGREMMatter         ← DGREMFoliation, DGREMSpinConnection, DGREMGeometry
      DGREMSparling       ← DGREMFields, (DGREMSpinConnection, DGREMNesterWitten)
      DGREMCharges        ← DGREMSparling, DGREMFoliation, DGREMMatter
      DGREMMaxwellSystem  ← DGREMFields, DGREMConstitutive, DGREMCharges, DGREMFoliation, DGREMMatter
      DGREMConstraints    ← DGREMFields, DGREMConstitutive, DGREMFoliation, DGREMCharges
      DGREMVerification   ← (all)
      DGREMCodeGeneration ← DGREMMaxwellSystem, DGREMConstraints, DGREMVerification
DGREM (umbrella) ← (all, load-only)
```

No cycles. `DGREMMaxwellSystem` and `DGREMConstraints` are siblings over the field layer (neither depends on the other); their coupling identity `(83)` is checked in `DGREMVerification`.

### 9.2 Module classification

| Class | Modules | Rationale |
|---|---|---|
| **Leaf** | `DGREMCore` | no DGREM dependencies; foundation of every invariant |
| **Core** | `DGREMMetric`, `DGREMFoliation`, `DGREMTetrad` | the geometry/observer root every field needs |
| **High-risk** | `DGREMCore` (convention leak), `DGREMConstitutive` (C2 typo), `DGREMSparling` (C1 transpose), `DGREMFieldStrength` (Hodge `1/p!`, `ϵ`/`ε`), `DGREMNesterWitten` (`u`-sign trap), `DGREMGeometry` (GEM leakage) | each hosts a documented correctness hazard from the resolution report |
| **NR-facing** | `DGREMMaxwellSystem`, `DGREMConstraints`, `DGREMCodeGeneration`, `DGREMFoliation` (`√γ`) | produce/consume the flux-conservative numerical form |
| **Physics-facing** | `DGREMFieldStrength`, `DGREMNesterWitten`, `DGREMConstitutive`, `DGREMSparling`, `DGREMCharges` | own the physical DGREM quantities and their interpretation |
| **Geometry-facing** | `DGREMMetric`, `DGREMFoliation`, `DGREMTetrad`, `DGREMSpinConnection`, `DGREMGeometry` | own the differential-geometric scaffolding |

---

## 10. Implementation roadmap

Each phase lists the files to implement, the dependencies that must already exist, and the verification gate that must pass before proceeding.

### Phase 1 — Geometry Core
- **Files:** `DGREM.wl`, `DGREMCore.wl`, `DGREMMetric.wl`, `DGREMFoliation.wl`, `DGREMTetrad.wl`.
- **Dependencies required first:** none (this phase builds the foundation).
- **Verification gate:** Tier 0 + the geometry identities — `g·g⁻¹=δ`, signature, `n·n=−1`, `α=(−g^{tt})^{−1/2}`, `√(−g)=α√γ`, tetrad orthonormality and inverse, `α det(A^{î}{}_i)=√(−g)`, Minkowski + Schwarzschild metric/tetrad reconstruct correctly. **The `ϵ`/`ε` separation and index families must be locked here.**

### Phase 2 — Field Construction
- **Files:** `DGREMFieldStrength.wl`, `DGREMSpinConnection.wl`, `DGREMGeometry.wl`, `DGREMNesterWitten.wl`.
- **Dependencies required first:** Phase 1.
- **Verification gate:** Tier 1 — `F=dA` antisymmetry; Hodge `1/p!` and double-dual sign; Schwarzschild `E^{t̂}{}_R=M/R²`, `B^{0̂i}=0`; `ω` metricity antisymmetry; `(★u_c)^{bc}=−2ω^{[bc]}{}_c` and inversion `(95)`; the `u`-sector minus-on-`D` signs used (not `F`-signs); GEM fields confirmed *tidal* and quarantined.

### Phase 3 — DGREM Physics
- **Files:** `DGREMConstitutive.wl`, `DGREMFields.wl`, `DGREMSparling.wl`, `DGREMMatter.wl`, `DGREMCharges.wl`.
- **Dependencies required first:** Phases 1–2.
- **Verification gate:** Tier 1 physics — `tr D = 2 tr E` `(123)` and **corrected** `tr E = ½ tr D` `(127)`; `D`-symmetry; constitutive applied in the tetrad frame via the single conversion boundary; `(133)` ω-quadratic vs `(134)–(137)` bilinear agreement; `(137)` transpose left verbatim; `q=√γρ`, `j=√γ s` uniformly; vacuum matter default.

### Phase 4 — Verification
- **Files:** `DGREMMaxwellSystem.wl`, `DGREMConstraints.wl`, `DGREMVerification.wl`.
- **Dependencies required first:** Phases 1–3.
- **Verification gate:** Tier 2 + Tier 3 — all five spacetimes reproduce expected fields; constraints vanish; propagation `(83)` and total conservation `(92)` hold; **the `tr D ≠ 0` case passes only with the corrected `(121)`/`(127)` coefficients** (and is shown to be insensitive in static cases). The full system is not accepted until this gate passes.

### Phase 5 — Code Generation
- **Files:** `DGREMCodeGeneration.wl`.
- **Dependencies required first:** Phases 1–4 (verification must pass).
- **Verification gate:** Tier 4 — `CForm`/`OptimizeExpression`/`Compile` round-trip reproduces symbolic results on test spacetimes; density weights preserved; GEM-tagged objects refused; corrected coefficients present in generated output.

### Phase 6 — Numerical Relativity Extensions
- **Files:** extensions to `DGREMMaxwellSystem` (alternative variable sets, staggering hooks), `DGREMConstraints` (constraint damping/cleaning hooks), `DGREMCodeGeneration` (`LibraryLink`/C/Einstein Toolkit descriptors); new `DGREMMatter` models.
- **Dependencies required first:** Phases 1–5.
- **Verification gate:** symbolic-vs-numerical regression on the verification suite; ET interface descriptors validated against reference values; constraint monitors confirmed against Phase 4 residuals.

---

## 11. Critical restrictions (reaffirmed)

This document is architecture only. It contains no Mathematica code, no package implementations, no tests, no notebooks, and no examples. API entries are signatures and semantics, not bodies. Equation numbers and symbols bind software objects to the frozen specification; they are not derivations. Implementation begins only after this blueprint is accepted.

---

## 12. Convergence statement

The architecture is fully determined by the mathematical dependency graph of the frozen specification: one module per mathematical-object cluster, a single leaf owning all conventions (INV-1…INV-3), a uniform tagged-Association API, an explicit per-object data model with mandatory provenance, an observer/tetrad layer that refuses to assume a unique gauge, an independent verification hierarchy anchored by the mandated `tr D ≠ 0` case, and a code-generation layer gated on verification. Ten researchers implementing from this document — following the same dependency graph, the same object-to-module mapping, the same API contract, and the same frozen corrections — would converge on essentially the same Mathematica package architecture.

---

# FINAL CLASSIFICATION

**ARCHITECTURE READY FOR IMPLEMENTATION**

Basis: the blueprint is derived directly from the frozen, audit-resolved specification (`DGREM_Mathematical_Definitions_v1.0.md`); it follows the mathematical dependency graph with no cycles; every software object maps to a named mathematical object; all `【v1.0】` corrections (Hodge `1/p!`, `(127)` `+½`, `(121)` `−½`, lapse `(−g^{tt})^{−1/2}`, `√γ` on `(116)`/`(117c)`, `ϵ`/`ε` separation, frame-of-spatial-slot, conservation operator) are bound to specific module verification gates; and the single residual (`(126)` `3/2`, diagnostic-only, off the evolution path) does not gate the build. The one attached freeze condition — a `tr D ≠ 0` verification configuration — is embedded as the load-bearing Tier-3 gate in Phase 4.
