# DGREM Phase 4.5 — Exploration & Analysis Layer (Architecture)

**Module:** `DGREMExplore.wl`
**Position:** between Phase 4 (Verification) and Phase 5 (Code Generation).
**Status:** new research/publication layer. **It does not modify, redesign, or re-derive any Phase 1–4 mathematics.** It *consumes* already‑verified DGREM objects and exposes, contracts, compares, and renders them.

---

## 1. Scientific purpose

Phase 4.5 is the **DGREM research laboratory and publication engine**. A scientist points it at a metric (optionally with a chosen observer and tetrad) and receives a complete, self‑consistent analysis object: every physically meaningful DGREM quantity, a registry of scalar invariants, and publication‑quality LaTeX / notebook output.

It serves six workflows:

1. **Scientific exploration** — one call assembles the full Phase 1→4 pipeline and exposes all fields, sources, and geometry.
2. **Invariant analysis** — an extensible registry of scalar contractions (field‑strength, Nester–Witten, constitutive, source, and mixed invariants), used to characterise spacetimes frame‑invariantly.
3. **Publication support** — LaTeX export with correct index placement, hats, Greek symbols, Levi‑Civita, and Hodge notation.
4. **Observer comparison** — `DGREMCompareObservers` quantifies how `E,B,D,H,ρ,s` and the invariants change between foliations (and which invariants are observer‑independent).
5. **Tetrad comparison** — `DGREMCompareTetrads` does the same across tetrad gauges.
6. **Metric diagnostics** — exposes the (quarantined) curvature/GEM diagnostics and the geometry‑identity residuals for a quick health read on any new metric.

**Hard boundaries (INV‑E, Phase‑4.5 invariants):**

- **INV‑E1 (read‑only).** Phase 4.5 never computes a physical DGREM quantity from scratch; it only *consumes* keys from frozen Phase 1–4 objects (or invokes their public constructors) and *contracts/renders* them. No constitutive/Sparling/field formula is re‑implemented.
- **INV‑E2 (non‑evolving).** Phase 4.5 is not on the evolution path and not part of the verification hierarchy. Nothing it produces feeds `DGREMMaxwellSystem` / `DGREMConstraints` / Phase 5. It honours INV‑5: the curvature‑route GEM diagnostics it exposes remain `DoNotEvolve`.
- **INV‑E3 (convention‑faithful).** It inherits — never overrides — the Phase‑4 validated conventions: `ϵ₀₁₂₃ = −1` (rank‑4), the reverted `(117c)`, the `(125)`/`(127)` signs, and the `(78)` `−αϵ³H` Ampère sign. It performs no orientation or sign choices of its own; contractions use `DGREMCore` primitives (`DGREMEta`, `DGREMKronecker`, `DGREMLeviCivitaSymbol`, `DGREMVolumeTensor`, `DGREMRaise/Lower/Contract`).
- **INV‑E4 (provenance‑preserving).** Every exposed quantity carries a provenance breadcrumb back to its owning module and object key (see §8 audit), so the report is traceable and reproducible.

---

## 2. Dependency graph

Phase 4.5 sits *above* the whole stack and imports the public contexts only (no `Private` reach‑in):

```
                         ┌───────────────────────── DGREMExplore (Phase 4.5) ─────────────────────────┐
                         │  orchestrate · expose · contract (invariants) · render (LaTeX/NB) · compare │
                         └───────▲───────▲───────▲───────▲───────▲───────▲───────▲───────▲───────▲─────┘
   build order (left→right):     │       │       │       │       │       │       │       │       │
   DGREMMetric ─► DGREMFoliation ─► DGREMTetrad ─► DGREMFieldStrength ─► DGREMSpinConnection ─► DGREMGeometry
        │              │                │                │                      │                    │
        │              │                │                ├──────────────► DGREMNesterWitten ◄────────┘ (Σ dep)
        │              │                │                │                      │
        │              │                │                └──► DGREMConstitutive ─► DGREMFields ─► DGREMSparling ─► DGREMCharges
        │              │                │                                                  ▲             ▲
        │              │                │                          (DGREMSparling consumes sc + nw for t,─quad)
        └─ DGREMCore (conventions, object envelope, contraction primitives) underlies every box ────────────┘
```

**Imported contexts (BeginPackage dependency list):** `DGREMCore`, `DGREMMetric`, `DGREMFoliation`, `DGREMTetrad`, `DGREMFieldStrength`, `DGREMSpinConnection`, `DGREMGeometry`, `DGREMNesterWitten`, `DGREMConstitutive`, `DGREMFields`, `DGREMSparling`, `DGREMCharges`, `DGREMMatter`. (`DGREMMaxwellSystem`/`DGREMConstraints` are **not** imported — Phase 4.5 is off the evolution path.)

**Build is exactly the frozen pipeline** (no duplicated calculation):

```
fol  = DGREMFoliation[met]                       (or the user's "Observer")
tet  = DGREMTetrad[met, fol, strategy]           (or the user's "Tetrad")
fs   = DGREMFieldStrength[met, fol, tet]
sc   = DGREMSpinConnection[tet, fs]
nw   = DGREMNesterWitten[sc, fol]
geom = DGREMCurvatureForms[met, tet, sc]         (diagnostics; optional)
con  = DGREMConstitutiveFields[fs, tet]
fld  = DGREMFields[fs, con]                       ("Route"->"FromU" => DGREMFields[fs,con,"DHFrom"->nw])
spar = DGREMSparling[fld, "Connection"->sc, "NesterWitten"->nw]
chg  = DGREMCharges[spar, fol]
```

Each box is invoked **once** and memoised; Phase 4.5 holds the handles and reads keys.

---

## 3. Object model

`DGREMExplore[...]` returns a `DGREMExplorationObject` — a standard `DGREMObject` envelope (`Type`, `Provenance`, `Frame`, `Validation`, `CodeGenMeta`) joined with the Phase‑4.5 payload:

```
<| "Type" -> DGREMExplorationObject,
   "Stages"     -> <| "Metric"->met, "Foliation"->fol, "Tetrad"->tet, "FieldStrength"->fs,
                      "SpinConnection"->sc, "Geometry"->geom, "NesterWitten"->nw,
                      "Constitutive"->con, "Fields"->fld, "Sparling"->spar, "Charges"->chg |>,
   "Geometry"   -> <| "gDown","gUp","gammaDown","gammaUp","alpha","shift","sqrtGamma","sqrtDetG",
                      "nDown","nUp" |>,
   "TetradData" -> <| "ADown","AUp","SpatialBlock" |>,
   "DGREMFields"-> <| "FDown","DualF","E","B","D","H" |>,         (* D,H per "Route" *)
   "NesterWitten"-> <| "U","DualU","Dgeo","Hgeo","H0Free" |>,
   "SparlingSec"-> <| "t","Rho","S" |>,
   "ChargeSec"  -> <| "q","j","FluxCurrent" |>,
   "Diagnostics"-> <| "Riemann","Ricci","RicciScalar","Torsion","GEM"(DoNotEvolve) |>,
   "Invariants" -> <| name -> value, ... |>,                      (* if "Invariants"->True *)
   "Symbols"    -> $DGREMSymbolTable,                             (* LaTeX symbol map used *)
   "Route"      -> "FromEB" | "FromU",
   ... envelope keys ... |>
```

Nothing is recomputed: each payload value is a *reference read* of a frozen object's key (or a contraction of such reads). The full `"Stages"` handles are retained so the user can drill into any underlying object.

---

## 4. Public API

| Symbol | Signature | Returns |
|---|---|---|
| `DGREMExplore` | `DGREMExplore[metric_Association, opts]` · `DGREMExplore[name_String, chart_String, opts]` | `DGREMExplorationObject` |
| `DGREMExploreReport` | `DGREMExploreReport[expl, "Summary"｜"Association"｜"Latex"｜"Notebook"]` | rendered output |
| `DGREMInvariants` | `DGREMInvariants[expl]` · `DGREMInvariants[expl, sectorOrList]` | `<|name->value|>` |
| `DGREMInvariantRegistry` | `DGREMInvariantRegistry[]` | the registry `<|name-><|Sector,Latex,Compute|>|>` |
| `DGREMRegisterInvariant` | `DGREMRegisterInvariant[name, sector, latex, fn]` | updates registry (extension point) |
| `DGREMLatex` | `DGREMLatex[expl]` · `DGREMLatex[expl, "key"]` · `DGREMLatex[expr, "symbol"]` | LaTeX string |
| `DGREMCompareObservers` | `DGREMCompareObservers[metric, obs1, obs2, opts]` | `DGREMComparisonObject` |
| `DGREMCompareTetrads` | `DGREMCompareTetrads[metric, tet1, tet2, opts]` | `DGREMComparisonObject` |
| `DGREMExploreInvariantCheck` | `DGREMExploreInvariantCheck[expl]` | verification residuals |
| accessors | `DGREMExploreStage[expl, name]`, `DGREMExploreGeometry`, `DGREMExploreFields`, `DGREMExploreSources` | payload sub‑associations |

**Options for `DGREMExplore`:**

| Option | Default | Meaning |
|---|---|---|
| `"Observer"` | `Automatic` (Eulerian) | a `DGREMFoliationObject`, or an observer‑class string |
| `"Tetrad"` | `"Natural"` | a `DGREMTetradObject`, or a strategy string (`"Natural"｜"ADMAdapted"｜"Custom"`) |
| `"Route"` | `"FromEB"` | which `D,H` populate `"DGREMFields"` (`"FromEB"` constitutive ↔ `"FromU"` Nester–Witten) |
| `"Invariants"` | `True` | `True`｜`False`｜a sector name｜a list of invariant names |
| `"Matter"` | `"Vacuum"` | matter model passed to `DGREMMatter`/`DGREMCharges` sector |
| `"Diagnostics"` | `False` | also build the (quarantined, `DoNotEvolve`) curvature/GEM diagnostics |
| `"Output"` | `Association` | shortcut for an immediate `DGREMExploreReport` mode |
| `"Assumptions"` | inherited | domain assumptions threaded to the invariant simplifier |

---

## 5. Invariant engine (extensible registry)

A scalar invariant is an entry `name -> <|"Sector"->str, "Latex"->str, "Compute"->fn|>`, where `fn[ctx]` consumes a **context association** (the raw arrays + metrics gathered from the stages) and returns a scalar. The registry is a package variable; `DGREMRegisterInvariant` appends to it (the extension point). The default registry ships the requested sectors:

| Sector | Invariants | Built from (contraction) |
|---|---|---|
| **F‑sector** | `FF`, `FdualF`, `EE`, `BB`, `EB` | `F^{α̂}{}_{μν}F_{α̂}{}^{μν}`, `F·★F` (coordinate 2‑forms, `gUp`+`η`); `E·E,B·B,E·B` via `DGREMDot` on the 4×3 tetrad blocks |
| **U‑sector** | `uu`, `uDualu`, `DualuDualu` | tetrad rank‑3 contraction with `η` on all three indices (`U`,`DualU`) |
| **Constitutive** | `DD`, `HH`, `DH`, `ED`, `BH` | `DGREMDot` on the 4×3 blocks (`DGREMFieldInvariants`) |
| **Source** | `rhorho`, `ss`, `qq`, `jj` | label contraction with `η` (`ρ`,`q`) and `η`+`δ` (`s`,`j`) |
| **Mixed** | `FU`, `FdualU`, `dualFU`, `dualFdualU` | convert `F,★F` to the tetrad frame via `AUp`, then rank‑3 `η`‑contraction with `U,★U` |

Each `Compute` uses only `DGREMCore` contraction primitives and `DGREMFields\`DGREMDot`. Invariants are tagged by sector so the report and the comparison engine can group them and flag the **observer‑independent** ones (the genuine scalars: `FF, FdualF, uu, …`) versus the **frame‑dependent** projections (`E·E`, `ρ·ρ`, …, which depend on `n`).

---

## 6. LaTeX / Notebook engine

**Two‑part rendering** so symbol *names* and component *values* are both publication‑grade:

1. **Symbol table** `$DGREMSymbolTable` maps every payload key to its LaTeX *symbol* with correct structure — e.g. `"FDown" -> "F^{\\hat{\\alpha}}{}_{\\mu\\nu}"`, `"DualF" -> "{\\star F}^{\\hat{\\alpha}}{}_{\\mu\\nu}"`, `"D" -> "D^{\\hat{\\alpha}}{}_{\\hat{i}}"`, `"U" -> "u_{a}{}^{\\hat{b}\\hat{c}}"`, `"T" -> "t^{\\mu}{}_{a}"`, `"Rho" -> "\\rho_{\\hat\\alpha}"`. Index placement, hats (`\hat`), Greek, Levi‑Civita (`\epsilon`), and Hodge (`\star`) are preserved exactly. The table is exposed and overridable.
2. **Value rendering** via `TeXForm` of the component array (matrices → `\left(\begin{array}{…}…\end{array}\right)`; scalars → inline). Domain assumptions are applied (`Simplify`) before `TeXForm` so the output is clean.

`DGREMExploreReport[expl, "Latex"]` emits a complete document skeleton: `\section` per stage (Geometry, Tetrad, Fields, Nester–Witten, Sparling, Charges, Invariants), each row `symbol = value` inside `align*`/`equation*`. `"Notebook"` emits a list of `Cell[...]` expressions (TextCell headers + `ExpressionCell` of `MatrixForm`/`TraditionalForm`) ready to splice into a notebook. `"Summary"` returns a `Grid`/`Dataset` for interactive reading. `"Association"` returns the raw payload.

---

## 7. Observer & tetrad comparison

`DGREMCompareObservers[metric, obs1, obs2]` builds two `DGREMExplore` objects sharing the same metric and tetrad but differing in the foliation, then returns a `DGREMComparisonObject`:

```
<| "Quantities" -> <| "E"->{E1,E2,ΔE}, "B"->…, "D"->…, "H"->…, "Rho"->…, "S"->… |>,
   "Invariants" -> <| name -> <|"obs1"->v1, "obs2"->v2, "Equal?"->bool|> |>,
   "ObserverInvariant" -> { names where Equal? is True },   (* the genuine scalars *)
   "ObserverDependent" -> { names where Equal? is False },  (* the n-projections *)
   ... envelope ... |>
```

`DGREMCompareTetrads[metric, tet1, tet2]` is the dual: same metric and observer, two tetrad gauges; it additionally reports the gauge‑covariant change of `A^{α̂}{}_μ` and which invariants are tetrad‑gauge‑invariant. Both reuse the `DGREMExplore` build (no new physics) and the same invariant registry.

---

## 8. Quantity‑origin audit (no duplication)

Every quantity Phase 4.5 exposes is a **read** of a frozen object's key (or a `DGREMCore` contraction of such reads). Nothing is recomputed.

| Quantity | LaTeX | Owning module | Object · key | Frame |
|---|---|---|---|---|
| `g_{μν}`, `g^{μν}`, `√(−g)` | `g_{\mu\nu}`, `g^{\mu\nu}`, `\sqrt{-g}` | DGREMMetric | metric · `"gDown"`,`"gUp"`,`"SqrtDetG"` | coord |
| `γ_{ij}`, `γ^{ij}`, `α`, `β^i`, `√γ`, `n_μ`,`n^μ` | `\gamma_{ij}`,… | DGREMFoliation | fol · `"GammaDown"`,`"GammaUp"`,`"Lapse"`,`"Shift"`,`"SqrtGamma"`,`"NDown"`,`"NUp"` | coord |
| `A^{α̂}{}_μ`, `A^μ{}_{α̂}` | `A^{\hat\alpha}{}_{\mu}` | DGREMTetrad | tet · `"ADown"`,`"AUp"`,`"SpatialBlock"` | tetrad↔coord |
| `F^{α̂}{}_{μν}`, `(★F)^{α̂}` | `F^{\hat\alpha}{}_{\mu\nu}` | DGREMFieldStrength | fs · `"FDown"`,`"DualF"` | coord |
| `E^{α̂}{}_μ`, `B^{α̂}{}_μ` | `E^{\hat\alpha}{}_{\mu}` | DGREMFieldStrength | fs · `"E"`,`"B"` | coord |
| `E,B` (tetrad blocks) | — | DGREMConstitutive | con · `"Etetrad"`,`"Btetrad"` (also fld · `"E"`,`"B"`) | tetrad |
| `D^{α̂}{}_{î}`, `H^{α̂}{}_{î}` (FromEB) | `D^{\hat\alpha}{}_{\hat i}` | DGREMConstitutive | con · `"D"`,`"H"` (bundle fld · `"D"`,`"H"`) | tetrad |
| `D,H` (FromU) | — | DGREMNesterWitten | nw · `"D"`,`"H"` | tetrad |
| `u_a`, `(★u_a)`, `H^{0̂}{}_{î}` gauge | `u_{a}{}^{\hat b\hat c}`, `\star u` | DGREMNesterWitten | nw · `"U"`,`"DualU"`,`"H0Free"` | tetrad |
| `ω` (Ricci rot.), `c` (commutation) | `\omega_{\hat\alpha\hat\mu\hat\nu}` | DGREMSpinConnection | sc · `"Omega"`,`"OmegaMixed"`,`"Commutation"` | tetrad |
| `t^{γ̂}{}_{α̂}` | `t^{\hat\gamma}{}_{\hat\alpha}` | DGREMSparling | spar · `"T"` (`DGREMSparlingForm`) | tetrad |
| `ρ_{α̂}`, `s^{î}{}_{α̂}` | `\rho_{\hat\alpha}`, `s^{\hat i}{}_{\hat\alpha}` | DGREMSparling | spar · `"Rho"`,`"S"` | tetrad |
| `q_{α̂}`, `j^{î}{}_{α̂}`, `j^k`(79) | `q_{\hat\alpha}`, `j^{\hat i}{}_{\hat\alpha}` | DGREMCharges | chg · `"QB25"`,`"JB25"`,`"FluxCurrent"` | tetrad |
| Riemann/Ricci/`R`, torsion, GEM | `R^{\hat\alpha}{}_{\hat\beta\hat\gamma\hat\delta}` | DGREMGeometry | `DGREMRiemannTensor`,`DGREMRicciTensor`,`DGREMRicciScalar`; `DGREMGEMFields` (`DoNotEvolve`) | tetrad/diag |
| all invariants | per §5 | DGREMExplore | contractions of the above via `DGREMCore`/`DGREMDot` | scalar |

---

## 9. Verification requirements (Phase‑4.5 gate)

Phase 4.5 is **not** in the verification hierarchy, but it carries its own non‑gating self‑checks (`DGREMExploreInvariantCheck`):

1. **Object validity.** Every consumed stage `DGREMValidateObject`‑passes; the exploration object carries the envelope.
2. **No recomputation.** Each payload value is `===`‑identical to the corresponding frozen object key (a structural check that Phase 4.5 read, not recomputed).
3. **Convention inheritance.** `DGREMLeviCivitaSymbol[4][[1,2,3,4]] == −1` and the `(78)/(117c)/(125)/(127)` signs are inherited (asserted via a one‑line probe), so the lab cannot silently diverge from the frozen conventions.
4. **Invariant frame‑consistency.** The genuine scalars (`FF`, `FdualF`, `uu`, …) are **observer‑independent**: `DGREMExploreInvariantCheck` confirms they agree between the Eulerian observer and a second supplied observer (this is the lab's correctness anchor). Frame‑dependent projections are reported, not asserted.
5. **Route separation.** `"FromEB"` vs `"FromU"` `D,H` are never silently merged; the object records its `"Route"` (INV honoured).

---

## 10. Extension points

- **Invariants:** `DGREMRegisterInvariant[name, sector, latex, fn]` — add any new scalar; it appears automatically in reports, LaTeX, and comparisons.
- **Symbol table:** `$DGREMSymbolTable` is overridable per call (`"Symbols"->…`) for alternative notations (e.g., abstract‑index vs component).
- **Output renderers:** `DGREMExploreReport` dispatches on a mode string; new modes (e.g., `"Markdown"`, `"JSON"`) attach by adding a renderer rule.
- **New stages:** because the build is option‑driven, a future diagnostic stage (e.g., Weyl/Petrov classification) plugs in as an additional `"Stages"` entry without touching Phase 1–4.
- **Comparison axes:** `DGREMCompareObservers`/`DGREMCompareTetrads` generalise to any pair of build options via a shared `compare[buildA, buildB]` core.

---

*This document is the design. The implementation is `Mathematica/DGREMExplore.wl`. No Phase 1–4 module is modified; all Phase‑4 convention fixes are inherited unchanged.*
