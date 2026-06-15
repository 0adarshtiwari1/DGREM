# DGREM Mathematica Symbolic Engine — Phase 2 Report (Field Construction Layer)

**Phase:** 2 — Field Construction
**Target:** Wolfram Mathematica 14.3 (Apple Silicon / macOS ARM64)
**Authority hierarchy:** (1) `DGREM_Mathematical_Definitions_v1.0.md`; (2) `DGREM_Resolution_Report.md`; (3) `DGREM_Architecture.md`; (4) `PythonReference/DGREM.py`.
**Kernel status:** No Wolfram kernel available. All assessments are **static**; no runtime verification is claimed. Runtime checks are provided in "Runtime Verification Commands".

> This report is written incrementally — one checkpoint per module as mandated — so progress is preserved if execution stops midway.

---

## Implemented modules (running checklist)

| # | File | Status |
|---|---|---|
| 1 | `Mathematica/DGREMFieldStrength.wl` | ✅ written + statically audited |
| 2 | `Mathematica/DGREMSpinConnection.wl` | ✅ written + statically audited |
| 3 | `Mathematica/DGREMGeometry.wl` | ✅ written + statically audited + **Patch 1 applied** |
| 4 | `Mathematica/DGREMNesterWitten.wl` | ✅ written + statically audited |

---

## Runtime status and Debug Resolution (Patch 1)

A live Wolfram 14.3 run of the verification script (Schwarzschild chain) returned:

- **FieldStrength** — `AntisymmetryOK`, `DoubleDualOK`, `ReconstructionOK` → True; Hodge − Python diff → `0`. **PASS.**
- **SpinConnection** — `MetricityAntisymmetryOK`, `CartanRouteOK` → True. **PASS.**
- **NesterWitten** — `ContractionOK(94)`, `ReconstructionOK(74)` → True. **PASS.**
- **Geometry** — `TorsionFreeOK` → **False** and Ricci(Schwarzschild) ≠ 0. **FAILED → fixed by Patch 1.**
- **GEM** — `DoNotEvolve` → True (INV-5 OK); field values were derived from the wrong curvature → corrected by Patch 1.

**Root cause (see `DGREM_Phase2_Debug_Report.md` for the full audit).** The frozen `(110)`/`(113)` spin connection equals the **negative** of the standard `∇_{e_c}e_b = ω^a_{bc}e_a` Levi-Civita connection that the Cartan structure equations `(52)`/`(53)` assume. Verified on Schwarzschild by hand and at runtime: `ω_{θ̂r̂θ̂} = −√f/r` (stored) vs `+√f/r` (standard), so `Ξ^{θ̂} = dθ^{θ̂} + ω_{(110)}∧θ = 2(√f/r)θ^{r̂}∧θ^{θ̂} = 2c ≠ 0`. With `ω_std = −ω_{(110)}` the same component gives `Ξ^{θ̂} = 0`. Origin: frozen §6.1 identifies `c = F = dθ`, whereas the standard `(110)` formula takes the commutator coefficients `C = −F` (the two differ by a sign; §6.1's "coincide numerically" is imprecise). `DGREM.py` never builds `ω`/`Ω`/`Ξ`, so this latent sign first surfaced in Phase 2's Geometry module.

**Patch 1 (applied).** In `DGREMGeometry.wl`, the single helper `connectionCoordinate` now returns `−ω^a_{bμ}` (the standard-convention Levi-Civita connection), used **uniformly** in both Cartan equations. This makes `Ξ → 0`, `Ω → ` the true Riemann (`Ricci(Schwarzschild) → 0`), and the GEM fields correctly tidal — in one contained line. `DGREMSpinConnection`, `DGREMFieldStrength`, and `DGREMNesterWitten` were **not** modified (all three pass), and no frozen equation, convention, index placement, or Phase 1 file was changed. The `(110)`/`(113)` connection consumed by the DGREM physics route is untouched.

**Patch 2 (test-code only).** The one-off `(95)` runtime probe had an index-ordering bug (`omU[[b,c,a]]` should be `omU[[a,b,c]]`); corrected, it returns zero, confirming the derived inverse and the printed-`(95)` sign typo. No package module is affected.

**Re-verification commands** (run after Patch 1) are in `DGREM_Phase2_Debug_Report.md` §5 and reproduced at the end of this section's module entry (Module 3).

---

## Module 1 — `DGREMFieldStrength`

**Mathematical ownership.** `F^α̂ = dA^α̂` (O22 (108)); `F^α̂_{μν} = ∂_μ A^α̂_ν − ∂_ν A^α̂_μ`; Hodge dual `★F^α̂` (frozen §2.4, explicit `1/p!`, volume **tensor**); `E^α̂_μ = F^α̂_{μν} n^ν` (O22 (114)); `B^α̂_μ = (★F^α̂)_{μν} n^ν` (O22 (8)); reconstruction (O22 (115)).

**Exported API.**

- `DGREMFieldStrength[metric, foliation, tetrad]` → `DGREMFieldStrengthObject`.
- `DGREMHodgeDual[form, metric]` — generic p-form Hodge, explicit `1/p!`, volume tensor.
- `DGREMFProjector[twoform, foliation]` — the single reusable F-sector projector `Φ_μ = Φ_{μν} n^ν` (F-sector only).
- `DGREMElectricField[fs]`, `DGREMMagneticField[fs]`.
- `DGREMFieldStrengthInvariantCheck[fs, metric, foliation]`.
- Type tag: `DGREMFieldStrengthObject`.

**Association schema (payload).** `"FDown"` (4×4×4, `[α̂,μ,ν]`), `"DualF"` (4×4×4), `"E"` (4×4, `[α̂,μ]`), `"B"` (4×4), `"MetricAssumptions"`, `"TetradAssumptions"`, plus the universal envelope. Frame tags: field label = `CollectionLabel(Tetrad)` (INV-3); form slots and projection slot = `Coordinate` (frozen §12 frame note).

**Dependencies.** Package contexts: `DGREMCore`, `DGREMFoliation`, `DGREMTetrad`. The metric object is consumed as **data** (coordinate symbols, `g^{μν}`, `Sqrt[-g]`); the `DGREMMetric` context is **not** imported, preserving the frozen package dependency graph (arch §5.6: Core, Foliation, Tetrad).

**Hodge audit (high-risk).** `DGREMHodgeDual` implements frozen §2.4 verbatim: `(★A)_{a_{p+1}…a_4} = (1/p!) ε_{a_1…a_4} A^{a_1…a_p}` with the **volume tensor** `ε = Sqrt[-g] ϵ` (built via `DGREMVolumeTensor`, kept strictly distinct from the symbol `ϵ` per INV-2), and the p form indices raised with `g^{μν}` (via `DGREMRaise`). The explicit `1/p!` is present (factor `1/2` for a 2-form), matching DGREM.py's `/(2·sqrt_det_g)` and the Resolution Report's directive ("omitting it double-counts by p!"). The Python writes the same dual with **lower** `F` and `1/(2√(−g))` plus a sign; that is the algebraically-identical form (raising the two `F` indices moves `√(−g) → 1/√(−g)` and supplies the Lorentzian sign). Equivalence and the Schwarzschild physical values are listed under Runtime Verification Commands. The self-consistency of the chosen convention is checked by `DoubleDualOK` (`★★F = −F`, frozen A26) and `ReconstructionOK` (115) in `DGREMFieldStrengthInvariantCheck`.

**Architecture compliance.** Owns exactly the §5.6 objects; reuses the F-projector once; ε/ε separation enforced via Core; field label tagged as the non-tensorial collection index; E/B carry coordinate slots (conversion to the tetrad frame is deferred to the Phase 3 constitutive boundary). No Phase 3 symbols referenced.

**Unresolved issues (Module 1).** None structurally. The Hodge **sign** convention (overall `±`) and the Schwarzschild field values require kernel confirmation (commands provided); the reconstruction residual is the discriminating self-consistency test.

---

## Module 2 — `DGREMSpinConnection`

**Mathematical ownership.** Commutation coefficients `c^α̂_{μ̂ν̂} = A^μ_{μ̂} A^ν_{ν̂} F^α̂_{μν}` (2-form route, O22 (107)–(109)); Ricci rotation coefficients / spin connection `ω_{α̂μ̂ν̂} = ½(c_{μ̂α̂ν̂} + c_{ν̂α̂μ̂} − c_{α̂μ̂ν̂})` (O22 (110)); mixed connection 1-form `ω^α̂_{β̂γ̂}` (O22 (96)); Cartan inverse route `F^α̂_{μ̂ν̂} = ω^α̂_{ν̂μ̂} − ω^α̂_{μ̂ν̂}` (O22 (113)). **No curvature forms** (those are Module 3).

**Exported API.**

- `DGREMSpinConnection[tetrad, fieldStrength]` → `DGREMSpinConnectionObject`.
- `DGREMCommutationCoefficients[tetrad, fieldStrength]` → `c^α̂_{μ̂ν̂}` (4×4×4).
- `DGREMRicciRotationCoefficients[sc]` → `ω_{α̂μ̂ν̂}`.
- `DGREMConnectionOneForm[sc]` → `ω^α̂_{β̂γ̂}`.
- `DGREMSpinConnectionInvariantCheck[sc, tetrad, fieldStrength]`.
- Type tag: `DGREMSpinConnectionObject`.

**Association schema (payload).** `"Commutation"` (`c`, 4×4×4), `"Omega"` (`ω_{α̂μ̂ν̂}`, all lower, antisymmetric in the first two), `"OmegaMixed"` (`ω^α̂_{β̂γ̂}`), `"AntisymmetryResidual"` (deferred tag), `"MetricAssumptions"`, `"TetradAssumptions"`, plus envelope. Frame tags: all slots `Tetrad`.

**Dependencies.** Package contexts: `DGREMCore`, `DGREMTetrad`, `DGREMFieldStrength`. No metric/coordinate dependency (the derivatives are already inside `F`; `c` uses the inverse tetrad `A^μ_α̂`, `ω` uses only `η`). This matches arch §5.7 inputs.

**Static correctness (analytic, kernel-independent).** Two identities were verified by hand from (110):
- **Metricity antisymmetry** `ω_{α̂β̂μ̂} = −ω_{β̂α̂μ̂}`: `ω_{α̂μ̂ν̂}+ω_{μ̂α̂ν̂} = ½(c_{ν̂α̂μ̂}+c_{ν̂μ̂α̂}) = 0` using `c`'s antisymmetry in its last two indices. ✓
- **Cartan route (113)**: substituting (110) into `ω^α̂_{ν̂μ̂} − ω^α̂_{μ̂ν̂}` collapses to `c_{α̂μ̂ν̂}`. ✓

Both are exposed as residuals (`MetricityAntisymmetryOK`, `CartanRouteOK`) for kernel confirmation.

**Architecture compliance.** Owns exactly the §5.7 objects; 2-form route (frozen §6.1) used to preserve the EM analogy; `ω` is rank-3 hatted, antisymmetric in the first two indices; the covariant-derivative utility (architecture §5.7) is intentionally **omitted** from Phase 2 because the task's Module 2 deliverable list does not include it and it would be an unrequired placeholder API needing coordinate data (it attaches later when matter conservation needs it). No curvature forms present.

**Unresolved issues (Module 2).** None. Both identity residuals are analytically zero; kernel confirmation is via the commands below.

---

## Module 3 — `DGREMGeometry`

**Mathematical ownership.** Hypersurface forms `Σ_{a1..ar}` (O22 (50)); torsion 2-form `Ξ^a = dθ^a + ω^a_b∧θ^b` (O22 (52)); curvature 2-form `Ω^a_b = dω^a_b + ω^a_c∧ω^c_b` (O22 (53)); curvature→tensor diagnostics Riemann/Ricci/scalar (O22 (55),(57)–(59)); and the **quarantined** curvature-route GEM diagnostics `R^{α̂β̂}_{μν}`, `E^{α̂β̂}_μ`, `B^{α̂β̂}_μ` (O22 (162)–(164); frozen §15.3).

**Exported API.**

- `DGREMHypersurfaceForm[tetrad, r]` → `Σ_{a1..ar}` (orthonormal frame = the rank-4 LC symbol, split `[r | 4−r]`).
- `DGREMCurvatureForms[metric, tetrad, spinConnection]` → `DGREMGeometryObject` (`Ω^a_{bμν}`, `Ξ^a_{μν}`, `ω^a_{bμ}`).
- `DGREMRiemannTensor[geom, tetrad]`, `DGREMRicciTensor[geom, tetrad]`, `DGREMRicciScalar[geom, tetrad]` (GR-comparison diagnostics).
- `DGREMGEMFields[metric, foliation, tetrad, spinConnection]` → `DGREMGEMObject` (**`"DoNotEvolve"->True`**).
- `DGREMGeometryInvariantCheck[geom, metric]`.
- Type tags: `DGREMGeometryObject`, `DGREMGEMObject`.

**Association schema (payload).** `DGREMGeometryObject`: `"Curvature"` (`Ω^a_{bμν}` = `R^a_{bμν}`, 4×4×4×4), `"Torsion"` (`Ξ^a_{μν}`, 4×4×4), `"ConnectionCoordinate"` (`ω^a_{bμ}`, 4×4×4). `DGREMGEMObject`: `"RUp"` (`R^{α̂β̂}_{μν}`), `"E"`, `"B"` (4×4×4 / 4×4×4), and **always** `"DoNotEvolve"->True` (payload **and** `CodeGenMeta`).

**Dependencies.** Package contexts: `DGREMCore`, `DGREMMetric`, `DGREMTetrad`, `DGREMSpinConnection` (matches arch §5.5; the frozen graph notes Geometry also depends on Metric). Foliation is passed as data to `DGREMGEMFields`.

**INV-5 enforcement (mandatory).** Every `DGREMGEMObject` carries the machine-readable guard `"DoNotEvolve" -> True` in both its payload and its `"CodeGenMeta"`. The provenance is stamped `CurvatureRoute(162)-DIAGNOSTIC-ONLY`. No function in this module returns a GEM object into any evolution-bound structure; the GEM fields are computed from the curvature 2-form and never flow into `DGREMFields`/`DGREMConstitutive`/`DGREMSparling`/`DGREMCharges`/`DGREMMaxwellSystem` (none of which exist yet). A downstream evolution assembler / code generator is expected to refuse any variable tagged `DoNotEvolve`.

**Static correctness (analytic).** The torsion residual `Ξ^a` is an **identity equal to 0**: the connection produced by (110) in Module 2 is precisely the metric-compatible torsion-free (Levi-Civita) spin connection of the coframe, so `dθ^a + ω^a_b∧θ^b ≡ 0`. This makes `TorsionFreeOK` an end-to-end check of the entire `F=dA → c → ω → Ω,Ξ` chain. Riemann `[μν]` antisymmetry holds by the antisymmetric construction of `Ω`.

**Architecture compliance.** Owns exactly the §5.5 objects; GEM strictly quarantined (INV-5); curvature is two derivatives of the metric (expected moderate–high cost, off the hot path). No Phase 3 symbols referenced.

**Resolved issue (Module 3, Patch 1).** The initial runtime run reported `TorsionFreeOK → False` and nonzero Ricci for Schwarzschild. Root cause and fix are documented in the "Runtime status and Debug Resolution" section above and in `DGREM_Phase2_Debug_Report.md`: the connection from frozen `(110)` is the negative of the standard Cartan-convention Levi-Civita connection. **Patch 1** negates `connectionCoordinate` so Geometry uses `ω_std = −ω_(110)` uniformly in `(52)`/`(53)`. Expected post-patch: `TorsionFreeOK → True`, `Ricci(Schwarzschild) → 0`, GEM tidal — confirmed analytically; kernel re-run commands below.

**Post-Patch-1 re-verification commands.**

```mathematica
geo = DGREMCurvatureForms[met, tet, sc];
DGREMGeometryInvariantCheck[geo, met]            (* expect TorsionFreeOK -> True *)
FullSimplify[DGREMRicciTensor[geo, tet],
  Assumptions -> (Global`M > 0 && Global`r > 2 Global`M && 0 < Global`theta < Pi)]
                                                 (* expect 4x4 zero (vacuum) *)
gem = DGREMGEMFields[met, fol, tet, sc];
gem["DoNotEvolve"]                               (* expect True (INV-5 unchanged) *)
gem["CodeGenMeta"]["DoNotEvolve"]                (* expect True *)
(* regression: upstream modules unchanged *)
DGREMFieldStrengthInvariantCheck[fs, met, fol]   (* all True *)
DGREMSpinConnectionInvariantCheck[sc, tet, fs]   (* all True *)
DGREMNesterWittenInvariantCheck[nw, sc]          (* all True *)
```

**Remaining documented simplification (Module 3).** The full curvature→tensor wedge maps (55),(57)–(59) are provided in their **contracted tensor form** (Riemann/Ricci/scalar) rather than as literal `Ω∧Σ` 4-form extractions; mathematically equivalent for the GR-comparison purpose. Not a deviation.

---

## Module 4 — `DGREMNesterWitten`

**Mathematical ownership.** Nester–Witten form `u_a`; dual `★u_a` via the connection (O22 (93)); u-sector projections `D^α̂_î`, `H^α̂_î` (O22 (73)); reconstruction (O22 (74)–(75)); free rotation-gauge slot `H^0̂_î` (frozen §8.3).

**Exported API.**

- `DGREMNesterWitten[spinConnection, foliation]` → `DGREMNesterWittenObject`.
- `DGREMDualU[spinConnection]` → `★u_a^{b̂ĉ}` (O22 (93)).
- `DGREMExcitationFields[nw]` → `<|"D"→, "H"→|>`.
- `DGREMRotationGauge[nw]` → `H^0̂_î`.
- `DGREMNesterWittenInvariantCheck[nw, spinConnection]`.
- Type tag: `DGREMNesterWittenObject`.

**Association schema (payload).** `"U"` (`u_a^{b̂ĉ}`, 4×4×4), `"DualU"` (`★u_a^{b̂ĉ}`, 4×4×4), `"D"` (`D^α̂_î`, 4×3), `"H"` (`H^α̂_î`, 4×3), `"H0Free"` (`H^0̂_î`, length 3), `"MetricAssumptions"`, `"TetradAssumptions"`, plus envelope. Field label = `CollectionLabel(Tetrad)` (INV-3).

**Dependencies.** Package contexts: `DGREMCore`, `DGREMFoliation`, `DGREMSpinConnection`, `DGREMGeometry`. Geometry is the declared dependency of the frozen graph (NesterWitten ← Geometry, "for Σ"); the operative path uses the connection route (93) which yields `★u_a` directly from `ω`, while Geometry's `Σ` forms back the alternative (64) definition.

**Construction.** `★u_a` from (93) in the tetrad frame; `u_a = −★(★u_a)` via the orthonormal double dual (frozen A26: `★★ = −1` on a 2-form); projections in the tetrad frame using the Eulerian-adapted normal `n^α̂ = (1,0,0,0)`, `n_α̂ = (−1,0,0,0)` (guaranteed by `A^0̂_μ = −n_μ`, frozen §5).

**Architecture compliance.** Owns exactly the §5.8 objects; uses u-sector signs only; never reuses the F-sector signs; the covariant exterior derivative is never applied to the collection label (no such call exists here); `H^0̂_î` exposed as a gauge slot. No Phase 3 symbols.

**Unresolved issues (Module 4).** See the **Sign Audit** below — the printed inversion (95) shows a sign tension against (93)+(94); it is **not** used by any operative path and is intentionally **not exposed** as an API. The reconstruction residual (74) is the discriminating runtime check.

---

# Final audit sections

## Implemented modules

`DGREMFieldStrength.wl`, `DGREMSpinConnection.wl`, `DGREMGeometry.wl`, `DGREMNesterWitten.wl` — all written, statically audited, and reported above. Phase 2 is complete; no Phase 3 module was created.

## Exported APIs (consolidated)

| Module | Exports |
|---|---|
| `DGREMFieldStrength` | `DGREMFieldStrengthObject`, `DGREMFieldStrength`, `DGREMHodgeDual`, `DGREMFProjector`, `DGREMElectricField`, `DGREMMagneticField`, `DGREMFieldStrengthInvariantCheck` |
| `DGREMSpinConnection` | `DGREMSpinConnectionObject`, `DGREMSpinConnection`, `DGREMCommutationCoefficients`, `DGREMRicciRotationCoefficients`, `DGREMConnectionOneForm`, `DGREMSpinConnectionInvariantCheck` |
| `DGREMGeometry` | `DGREMGeometryObject`, `DGREMGEMObject`, `DGREMHypersurfaceForm`, `DGREMCurvatureForms`, `DGREMRiemannTensor`, `DGREMRicciTensor`, `DGREMRicciScalar`, `DGREMGEMFields`, `DGREMGeometryInvariantCheck` |
| `DGREMNesterWitten` | `DGREMNesterWittenObject`, `DGREMNesterWitten`, `DGREMDualU`, `DGREMExcitationFields`, `DGREMRotationGauge`, `DGREMNesterWittenInvariantCheck` |

All 28 Phase 2 public symbols are unique and disjoint from the Phase 1 exports (verified by inspection). Every public symbol carries a `::usage`. All helpers are in `` `Private` `` contexts.

## Association schemas (Phase 2)

Universal envelope (from Core): `"Type"`, `"Provenance"`, `"Frame"`, `"Validation"`, `"CodeGenMeta"`. Phase 2 objects also carry `"MetricAssumptions"` / `"TetradAssumptions"` for the assumption-aware verification layer.

| Object | Type | Payload |
|---|---|---|
| Field strength | `DGREMFieldStrengthObject` | `"FDown"`, `"DualF"`, `"E"`, `"B"` |
| Spin connection | `DGREMSpinConnectionObject` | `"Commutation"`, `"Omega"`, `"OmegaMixed"`, `"AntisymmetryResidual"` |
| Geometry | `DGREMGeometryObject` | `"Curvature"`, `"Torsion"`, `"ConnectionCoordinate"` |
| GEM (quarantined) | `DGREMGEMObject` | `"RUp"`, `"E"`, `"B"`, **`"DoNotEvolve"->True`** |
| Nester–Witten | `DGREMNesterWittenObject` | `"U"`, `"DualU"`, `"D"`, `"H"`, `"H0Free"` |

## Dependency graph (Phase 1 + Phase 2)

```
DGREMCore
  ← DGREMMetric
      ← DGREMFoliation
          ← DGREMTetrad
              ← DGREMFieldStrength            (Core, Foliation, Tetrad; metric as data)
                  ← DGREMSpinConnection       (Core, Tetrad, FieldStrength)
                      ← DGREMGeometry         (Core, Metric, Tetrad, SpinConnection)
                          ← DGREMNesterWitten (Core, Foliation, SpinConnection, Geometry)
```

No cycles; no Phase 3 dependencies; the load order below is a topological sort.

## Mathematical ownership (Phase 2)

| Object | Owner | Defining eqs |
|---|---|---|
| `F^α̂_{μν}`, `★F^α̂`, `E^α̂_μ`, `B^α̂_μ` | FieldStrength | (108),(2.4),(114),(8),(115) |
| `c^α̂_{μ̂ν̂}`, `ω_{α̂μ̂ν̂}`, `ω^α̂_{β̂γ̂}` | SpinConnection | (107)–(110),(113),(96) |
| `Σ_{a..}`, `Ω^a_b`, `Ξ^a`, Riemann/Ricci/R, GEM `R^{α̂β̂}` | Geometry | (50),(52)–(59),(162)–(164) |
| `u_a`, `★u_a`, `D^α̂_î`, `H^α̂_î`, `H^0̂_î` | NesterWitten | (64),(93)–(95),(73)–(75) |

## Sign audit (HIGH RISK — u-sector, Resolution Report §3.4)

The u-sector signs differ from the F-sector and were implemented verbatim from the frozen spec; the audit findings:

1. **D carries the extra minus (O22 (73)).** `D_a^μ = −(★u_a)^{μν} n_ν` while `H_a^μ = +u_a^{μν} n_ν`. In the orthonormal frame the Eulerian-adapted tetrad gives `n_{α̂} = (−1,0,0,0)`, so the projections evaluate to `D^α̂_î = +(★u_a)^{î0̂}` and `H^α̂_î = −u_a^{î0̂}`. The opposite explicit signs in the two projections reproduce the §3.4 asymmetry exactly; the F-sector "implement once, reuse" template is **not** used here.
2. **`★u_a` from (93) verified against the contraction (94).** Analytically, with `ΩU[b,c,a] = ω^{[bc]}_a` and `V[k] = Σ_d ΩU[k,d,d]`, the implemented `(★u_a)^{bc} = ΩU[b,c,a] + δ^b_a V[c] − δ^c_a V[b]` gives `Σ_c (★u_c)^{bc} = (V[b] + V[b] − 4V[b]) = −2V[b] = −2 ω^{[bc]}_c`, i.e. **(94) holds exactly**. This is exposed as `ContractionOK`.
3. **`u_a` recovered by the orthonormal double dual.** `u_a = −★(★u_a)` uses `★★ = (−1)^{1+p(4−p)} = −1` for a 2-form (frozen A26), consistent with the spec's `★^{−1}` (A27).
4. **NEW FINDING — printed inversion (95) sign tension (flagged, not silently altered).** Algebraically inverting the implemented (93) yields
   `ω^{[bc]}_a = (★u_a)^{bc} + ½ δ^b_a (★u_d)^{cd} − ½ δ^c_a (★u_d)^{bd}`,
   whereas the frozen spec prints (95) with the **opposite** signs on the two correction terms (`− ½ … + ½ …`). Both cannot simultaneously be the exact inverse of (93)+(94). Per the project rule "never silently modify; document any discrepancy," (95) is reproduced here only as documentation and is **not** implemented or exposed as an API (no Phase 2 path needs it). **Recommendation:** confirm the (95) correction-term signs against O22 directly, and against a kernel run of the runtime command provided below, before any module relies on (95). This does not affect the operative D/H path, which uses (93)+(73) only.
5. **Reconstruction (74) as the discriminating test.** `DGREMNesterWittenInvariantCheck` rebuilds `u_a^{μ̂ν̂} = n^μ̂ H_a^ν̂ − n^ν̂ H_a^μ̂ + ε^{μ̂ν̂α̂β̂} n_α̂ D_{aβ̂}` in the orthonormal frame and compares to the computed `u_a`. A zero residual confirms the projection signs end-to-end; kernel confirmation is required (command below).

## Hodge audit (HIGH RISK — Resolution Report §2.4)

- `DGREMHodgeDual` implements frozen §2.4 with the **explicit `1/p!`** and the **volume tensor** `ε = Sqrt[-g] ϵ` (built via `DGREMVolumeTensor`, strictly distinct from the symbol `ϵ`, INV-2). For a 2-form the factor is `1/2`, matching DGREM.py's `/(2·sqrt_det_g)`.
- The Python writes the dual with **lower** `F` and `1/(2√(−g))` plus a sign; that is the algebraically-identical form (raising `F`'s two indices moves `√(−g) → 1/√(−g)` and supplies the Lorentzian sign). The convention's self-consistency is checked by `DoubleDualOK` (`★★F = −F`) and, decisively, by `ReconstructionOK` (115). The overall Hodge **sign** and the Schwarzschild physical values require kernel confirmation (commands below).
- The GEM module reuses the same volume-tensor convention for its diagnostic `★R` (computed via Core primitives, not via the FieldStrength context).

## Architecture compliance audit

- **Modules:** exactly the four Phase 2 files; none renamed, merged, split, or relocated; responsibilities match arch §5.5–5.8; the frozen package dependency graph (arch §2, §9.1) is reproduced.
- **INV-2 (ε vs ϵ):** the Levi-Civita symbol and the volume tensor are distinct everywhere (Hodge, reconstruction, GEM dual); no contraction mixes them.
- **INV-3 (CollectionLabel):** the hatted field label is tagged as a non-tensorial collection index on `F`/`E`/`B` and `u`/`D`/`H`; the covariant exterior derivative is never applied to it (the spin-connection covariant-derivative utility was intentionally not built in Phase 2).
- **INV-4 (provenance):** every object carries `"Provenance"` (metric, coordinates, tetrad, observer, plus the route used).
- **INV-5 (GEM quarantine):** every `DGREMGEMObject` carries `"DoNotEvolve"->True` in payload and `CodeGenMeta`, stamped `DIAGNOSTIC-ONLY`; GEM never enters any evolution-bound structure (none exist yet). **This is enforced as a hard invariant.**
- **Frame discipline:** `E,B,D,H` carry the documented frame tags; tetrad-frame projections rely on the Eulerian-adapted property; coordinate↔tetrad conversion for evolved variables is deferred to the Phase 3 constitutive boundary.
- **No Phase 3:** no Phase 3 context is imported and no Phase 3 symbol is referenced (verified by search).

## Unresolved limitations

1. **No kernel execution.** All correctness statements are static/analytic. The identity residuals (`AntisymmetryOK`, `DoubleDualOK`, `ReconstructionOK`, `MetricityAntisymmetryOK`, `CartanRouteOK`, `TorsionFreeOK`, `ContractionOK`, NW `ReconstructionOK`) must be confirmed in a Wolfram 14.3 session.
2. **Hodge / u-sector overall sign** require kernel confirmation via Schwarzschild physical values and the reconstruction residuals.
3. **(95) sign tension** (Sign Audit item 4) — open finding for human/runtime confirmation; not on any operative path.
4. **Curvature→tensor maps** are provided in contracted Riemann/Ricci/scalar form rather than as literal `Ω∧Σ` 4-form extractions (equivalent for GR comparison).
5. **Covariant exterior derivative** (arch §5.7 API) deliberately omitted from Phase 2 (not in the Module 2 deliverable list; would be an unrequired placeholder needing coordinate data). Attaches in a later phase.
6. **`tr D ≠ 0` freeze condition** (Resolution Report) is a Phase 4 verification requirement; Phase 2 provides the `D` field that a non-static slicing will exercise.

## Runtime Verification Commands

Run in Wolfram Mathematica 14.3 from the `Mathematica/` directory. (No kernel was available at authoring time; these are unexecuted.)

```mathematica
(* ---- load the full Phase 1 + Phase 2 stack (dependency order) ---- *)
SetDirectory[NotebookDirectory[]];   (* or the folder holding the .wl files *)
Get["DGREMCore.wl"]; Get["DGREMMetric.wl"]; Get["DGREMFoliation.wl"]; Get["DGREMTetrad.wl"];
Get["DGREMFieldStrength.wl"]; Get["DGREMSpinConnection.wl"];
Get["DGREMGeometry.wl"]; Get["DGREMNesterWitten.wl"];

(* ---- build the Schwarzschild geometry chain --------------------- *)
met = DGREMMetric["Schwarzschild", "Spherical"];
fol = DGREMFoliation[met];
tet = DGREMTetrad[met, fol, "Natural"];
fs  = DGREMFieldStrength[met, fol, tet];

(* ---- FieldStrength: physics + self-consistency ------------------ *)
(* Coulomb electric field: expect E^{t-hat}_R = M/R^2 (B25 (30)); B^{0-hat i}=0 *)
FullSimplify[ DGREMElectricField[fs], Assumptions -> (Global`M > 0 && Global`r > 2 Global`M) ]
FullSimplify[ DGREMMagneticField[fs][[1]] ]    (* alpha-hat = 0-hat row -> all zero *)
DGREMFieldStrengthInvariantCheck[fs, met, fol]  (* expect AntisymmetryOK/DoubleDualOK/ReconstructionOK -> True *)

(* ---- Hodge equivalence vs DGREM.py normalization ---------------- *)
(* Python: (*F)_{uv} = (-1/(2 Sqrt[-g])) eps_{uvsr} F_{sr} (lower F).  Compare: *)
With[{F = fs["FDown"][[2]], g = met["gUp"], sdg = met["SqrtDetG"], eps = LeviCivitaTensor[4]},
 FullSimplify[ DGREMHodgeDual[F, met]
   - Table[(-1/(2 sdg)) Sum[eps[[u,v,s,r]] F[[s,r]], {s,4},{r,4}], {u,4},{v,4}] ]
]  (* expect a 4x4 zero matrix if the conventions agree *)

(* ---- SpinConnection: metricity + Cartan route (113) ------------- *)
sc = DGREMSpinConnection[tet, fs];
DGREMSpinConnectionInvariantCheck[sc, tet, fs]  (* expect MetricityAntisymmetryOK & CartanRouteOK -> True *)

(* ---- Geometry: torsion-free (end-to-end chain check) ------------ *)
geo = DGREMCurvatureForms[met, tet, sc];
DGREMGeometryInvariantCheck[geo, met]            (* expect TorsionFreeOK -> True (Ricci of Schwarzschild = 0) *)
FullSimplify[ DGREMRicciTensor[geo, tet] ]       (* expect 4x4 zero (vacuum) *)

(* ---- GEM quarantine: tidal + DoNotEvolve tag -------------------- *)
gem = DGREMGEMFields[met, fol, tet, sc];
gem["DoNotEvolve"]                               (* expect True *)
gem["CodeGenMeta"]["DoNotEvolve"]                (* expect True *)
(* tidal scaling ~ M/R^3 in the E^{r-hat r-hat} channel (frozen 15.3) *)

(* ---- NesterWitten: (94) contraction + (74) reconstruction ------- *)
nw = DGREMNesterWitten[sc, fol];
DGREMNesterWittenInvariantCheck[nw, sc]          (* expect ContractionOK & ReconstructionOK -> True *)
DGREMRotationGauge[nw]                            (* H^{0-hat}_{i-hat} gauge slot *)

(* ---- (95) sign-tension probe (Sign Audit item 4) ---------------- *)
(* Compare the algebraic inverse of (93) against the printed (95) on this data: *)
With[{du = nw["DualU"], om = sc["Omega"], eta = DiagonalMatrix[{-1,1,1,1}]},
 Module[{omU = Table[Sum[eta[[b,x]] eta[[c,y]] om[[x,y,a]], {x,4},{y,4}], {a,4},{b,4},{c,4}],
         tr},
  tr[k_] := Sum[du[[d,k,d]], {d,4}];   (* (*u_d)^{k d} = -2 V[k] *)
  (* derived inverse (+1/2, -1/2):   omega^{[bc]}_a = du[a,b,c] + 1/2 dba tr[c] - 1/2 dca tr[b] *)
  FullSimplify[ Table[ omU[[b,c,a]] -
     ( du[[a,b,c]] + 1/2 KroneckerDelta[a,b] tr[c] - 1/2 KroneckerDelta[a,c] tr[b] ),
     {a,4},{b,4},{c,4}] ]   (* expect all-zero -> confirms the DERIVED inverse, not printed (95) *)
 ]
]
```

## Phase 3 prerequisites

Phase 3 (`DGREMConstitutive`, `DGREMFields`, `DGREMSparling`, `DGREMMatter`, `DGREMCharges`) will consume these now-stable Phase 2 surfaces:

- **From `DGREMFieldStrength`:** `"E"`, `"B"` (`E^α̂_μ`, `B^α̂_μ`, coordinate slots) — the constitutive boundary converts these to the tetrad frame via `A^î_μ` before applying (122)–(129); `DGREMHodgeDual` and `DGREMFProjector` for any further projections.
- **From `DGREMSpinConnection`:** `ω_{α̂μ̂ν̂}` for the Sparling ω-quadratic form (133) and the conservation operator (87).
- **From `DGREMNesterWitten`:** `"D"`, `"H"` (the u-route excitation fields) as the geometry-faithful cross-check against the constitutive (Python) route; `"H0Free"` (`H^0̂_î`) as the rotation-gauge input to the Maxwell system.
- **From `DGREMGeometry`:** `DGREMHypersurfaceForm` (`Σ`) for the Sparling form `t_a` (66) and matter `T_a` (69); the quarantined GEM strictly excluded from all of the above (INV-5).

**Phase 3 must add the `tr D ≠ 0` verification configuration** (Resolution Report freeze condition) to exercise the corrected (127)/(121) coefficients, since every static reference spacetime is insensitive to them.

## Stop condition

Phase 2 stops here. Created: `DGREMFieldStrength.wl`, `DGREMSpinConnection.wl`, `DGREMGeometry.wl`, `DGREMNesterWitten.wl`, `DGREM_Phase2_Report.md`. No Phase 3 module (`DGREMFields`, `DGREMConstitutive`, `DGREMSparling`, `DGREMCharges`, `DGREMMaxwellSystem`, …) was begun.
