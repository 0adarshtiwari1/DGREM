# DGREM Engine — Fable Forensic Audit Report

**Scope.** Full physics-and-Mathematica correctness audit of the DGREM engine (16 `.wl` modules, Phase 1–4.5 frozen state) per `DGREM/Prompts/DGREM_Fable_Audit_MasterPrompt.md`, in the shape of `KerrVaidya_Fable5_Audit_Report.md`. Physics FROZEN: every finding is flagged with an exact location and a proposed UNAPPLIED fix; **no engine file was modified**. Two additive audit-only scripts were added under `Tests/` (`_audit_fable_suiteA.wl`, `_audit_fable_probe.wl`), following the KV `_audit_fable5_*` precedent; they change nothing frozen.

**Method.** (i) PRIMARY oracle: Mathematica engine ⟷ `PythonReference/DGREM.py` diff on the SAME four spacetimes (Schwarzschild symbolic, Reissner–Nordström symbolic, Kerr/BL at the exact point {M=1, a=1/2, r=5, θ=7/10}, Hayward regular BH at {M=1, l=1/2, r=3, θ=7/10}), comparing hatted E, B, D, H, ρ, s, q, j under the project's documented convention map — and verifying that map itself. (ii) From-scratch SymPy 1.14 (sandbox, `outputs/fable_audit.py`, `fable_audit2.py`): spin-connection sign vs true Levi-Civita, flat-space B-vs-curl orientation, FLRW (121) coefficient, RN Gauss constraint (77) **with genuine EM matter** (the first non-vacuum closure test in the project's history), constitutive traces, B25 (30) E^{t̂R}=M/R². (iii) Suite re-runs via `wolframscript` with ACTUAL counts (§7). (iv) Frame-invariance: the smoke test's 45° tetrad rotation (all 21 registered scalars invariant). Both papers were re-read at PDF source (O22 pp. 8–15, App. A–C; B25 in full).

**Overall verdict: NO PHYSICS DEFECT FOUND in the frozen engine.** The engine's convention set (ε₀₁₂₃ = −1 rank-4, (125)/(127) `+ϵ` signs, (127) trace +½, (121) −½, (78) `−αϵH` curl) is *internally consistent, cross-checked against an independent implementation, and — new in this audit — closes the Gauss constraint exactly on a genuinely non-vacuum spacetime (RN + EM matter, the first test able to detect a wrong matter-coupling or global connection sign)*. The two engines agree exactly on every convention-invariant quantity (E, ρ₀̂, q₀̂, E·D+B·H, all squares) and their B/D/H/ρ_î/s differences are *fully reproduced* by the per-sector orientation parity map (verified component-by-component on all four spacetimes). Several **latent/cosmetic defects** in tests and comments (D1–D3) and **flags** (F1–F7) were found, plus paper-level findings (P1–P3) that Opus should record but not "fix" in code. The most prominent index/hatted-unhatted findings are all **already correctly handled** in the frozen code; the residual risks live in the matter sector and the test harness.

---

## 1. Conventions & core tensor algebra (DGREMCore)

| Item | Source/Expected | Computed (independent check) | Residual | Status |
|---|---|---|---|---|
| `raiseLowerSlot` slot permutation | contract metric slot 2 with tensor slot k, new index back at position k | hand-check r=3, k=2: `perm=Join[{2},Delete[{1,2,3},2]]={2,1,3}` places slots correctly (this is exactly the *fixed* form of the KV D1 bug — `Join[{k},Delete[...]]`, not `Insert[...,1,k]`) | 0 | **PASS** |
| Levi-Civita symbol/tensor separation (INV-2) | `ϵ` numeric ±1,0; `ε = √(−g)·ϵ` explicit weight | `DGREMVolumeTensor[w,r] = w·symbol`; no silent mixing found in any module (all 3+1 curls use the rank-3 symbol with explicit √γ/α; Hodge uses the weighted tensor) | — | **PASS** |
| 4D orientation `ϵ₀₁₂₃ = −1` (rank 4 only), rank-3 `ϵ₁₂₃ = +1` | O22 (A20)+(A22)+(A18-def) ⇒ effective −1; O22 (C1) `(Σ₀̂)_{μνλ} = −ε_{αμνλ}n^α` carries the same minus | Suite + smoke print `eps4[0123]=−1, eps3[123]=+1`; flat-space SymPy: with −1, `★F·n = +curl A` = O22 (117c)/B25 (8) equality; with +1 it is −curl (`fable_audit.py` §6). RN Gauss (77) closes only in the −1 branch (§5) | 0 | **PASS** (see P1 for the paper-level tension) |
| η, δ raising | η=diag(−1,1,1,1); spatial hatted with δ | verbatim; spatial up/down numerically vacuous as v1.0 §1.1 states | — | **PASS** |
| Orientation comment in `DGREMCore.wl` (l. ~150) | — | comment says "(A18)+(A20)+(A22) … force [0123] = −1"; strictly, (A18) *defines* ϵ₀₁₂₃=+1 and it is (A20)/(C1) that carry the extra minus — the flip implements the (A20)/(C1) branch, overriding literal (A18) | n/a | **FLAG F6** (comment precision) |

## 2. Tetrad & hatted↔unhatted discipline (DGREMTetrad, boundary conversions)

The stated most-likely culprits — index gymnastics and the hatted/unhatted distinction — were hunted first. Every boundary conversion in the engine was traced explicitly:

| Item | Source/Expected | Computed | Residual | Status |
|---|---|---|---|---|
| Eulerian-adapted tetrad `A^{0̂}_μ=−n_μ`, `A^μ_{0̂}=n^μ`; `S^T S=γ`; `α·det S = √−g` | O22 (98)–(106) | naturalTetrad library + Cholesky generic route verbatim; Kerr/BL tetrad carries `β^{3̂}=A^{3̂}_φ β^φ` correctly (O22 (101)) | 0 | **PASS** |
| Constitutive-boundary conversion `E^{α̂}_{β̂} = E^{α̂}_μ A^μ_{β̂}` (`toTetradFrame = X . aUp`) | frozen §10/§12 frame note | matrix orientation checked by hand (`aUp` indexed [μ, α̂]); equals DGREM.py's raised-slot conversion `Σ E^{aμ}A^{î}_μ` (both = E^{α̂}_{î}; cross-verified numerically on Kerr to 12 digits) | 0 | **PASS** |
| Phase-4 tetrad→coordinate conversions: lower slot `X.aBlock`, upper slot `X.Transpose[aUpSpatial]` (DGREMMaxwellSystem l. ~100–110, DGREMConstraints l. ~95–100) | frozen §12: evolved/flux vars carry coordinate spatial slots | hand-checked index orientation of both legs; RN from-scratch (77)/(78) with independently-converted slots reproduces the engine residuals (0) | 0 | **PASS** |
| NW projections in tetrad frame with `n_{ν̂}=(−1,0,0,0)`: `D^{â}_{î} = +(★u_a)^{î0̂}`, `H^{â}_{î} = −u_a^{î0̂}` (DGREMNesterWitten l. ~120–125) | O22 (73): minus on D, none on H; u-sector signs ≠ F-sector signs | sign chain re-derived by hand; (94) contraction and (74) reconstruction pass in suite; FromU ≡ FromEB natively on Schwarzschild, RN, Kerr (numeric, 12 digits), Hayward | 0 | **PASS** |
| Tetrad-rotation invariance | scalars must be tetrad-independent | smoke test §3: 45° r–θ rotation; all 21 registered invariants unchanged; E,B,D,H,ρ,s all transform (ΔE ≠ 0) | 0 | **PASS** |
| Editor's notes inside `DGREMConstitutive.wl` header | — | notes 1–2 describe the ±ϵ signs as "η^{0̂0̂} raising" bookkeeping and the header "DISCREPANCY" block still claims *"the frozen MINUS sign is implemented"* while the code now implements **+ϵ** (l. ~130); Closure-Report Q3 already labels the note framing "slightly inconsistent" | n/a | **DEFECT D2** (stale comments contradict code) |

## 3. Field strength, Hodge, E & B (DGREMFieldStrength)

| Item | Source/Expected | Computed | Residual | Status |
|---|---|---|---|---|
| `F^{α̂}_{μν}=∂_μA^{α̂}_ν−∂_νA^{α̂}_μ`; antisymmetry | O22 (108) | verbatim; suite AntisymmetryOK True on all 4 spacetimes | 0 | **PASS** |
| Hodge `(★A)_{a_{p+1}…a₄} = (1/p!) ε_{a₁…a₄}A^{a₁…a_p}` (free indices last, explicit 1/p!) | O22 (A25) + v1.0 §2.4 | slot bookkeeping hand-checked; double-dual `★★F=−F` and reconstruction (115) True on all spacetimes; matches DGREM.py's `/(2√−g)` | 0 | **PASS** |
| `E=F·n`, `B=★F·n` projections | O22 (114) | Schwarzschild `E^{0̂}_{r̂}=M/(r^{3/2}√(r−2M))`; **B25 (30) check: raising the coordinate slot, `E^{t̂R} = g^{RR}E^{t̂}_R = M/r² exactly** (SymPy, both engines) | 0 | **PASS** |
| Schwarzschild anchors | B=0? No — B25: `B ≃ M/r³` toroidal, `B^{0̂}=0` | engine: `B^{0̂}=0` ✓; spatial B nonzero (α/r, cotθ/r entries — includes the flat-spherical baseline, consistent with B25's "nonvanishing in the chosen tetrad") | — | **PASS** |
| Minkowski/Cartesian ⇒ all fields, sources 0 | sanity anchor | suite: all identities + Phase-4 closure True, everything zero | 0 | **PASS** |

## 4. Constitutive relations (DGREMConstitutive)

| Item | Source/Expected | Computed | Residual | Status |
|---|---|---|---|---|
| (122)/(123)/(124) verbatim; (123) trace +1 | O22 p.13 (verified at PDF) | verbatim; `tr D = 2 tr E` True on all spacetimes; FLRW SymPy: trE=−3ȧ/a ≠ 0 and trD−2trE=0 (**the trD≠0 freeze-condition case, exercised**) | 0 | **PASS** |
| (125) ϵ-term sign: code `+ϵ E^{0̂}` vs O22/B25 printed `−` | O22 (125), B25 (19) print −; DGREM.py uses +; SourceSector Derivation Audit proved + is required (ρ_bilinear = ρ_geom for Schwarzschild AND RN; (77) closes) | this audit adds: **RN + EM matter (77) closes exactly with the + sign** (probe §B, SymPy from scratch); with − it fails by 2Q²sinθ/(r√(…)) | 0 | **PASS** (paper typo/convention — see P2) |
| (127) trace +½ and +ϵH^{0̂} (corrected C2) | v1.0; O22/B25 print −½ (shared typo) | synthetic trD≠0 round-trip in suite: `E_recovered − E_true = 0` exactly; SymPy FLRW (121): coefficient −½ residual 0, printed 5/2 residual `18a²ȧ` ≠ 0 | 0 | **PASS** |
| (126) 3/2 diagnostic | retained verbatim, off evolution path | not implemented anywhere on the evolution path (grep) | n/a | **PASS** (documented residual) |
| D-symmetry | derived from (122)+(123) | DSymmetryOK True on all spacetimes | 0 | **PASS** |

## 5. Charges & currents — the two definitions (DGREMSparling, DGREMCharges; `calculate_charges_and_currents` vs `calculate_PRL_charges_and_currents`)

**Reconciliation of the two Python definitions (master-prompt question).** `calculate_charges_and_currents` implements the O22 unweighted Sparling projections (134)–(137) verbatim, storing `s[ĵ-label, î-spatial] = s^{î}{}_{ĵ}` (C1 layout). `calculate_PRL_charges_and_currents` is **identically the same contractions multiplied uniformly, component-by-component, by √γ = √−g/α** — verified line-by-line (`j[leg,comp] = √γ·s[leg,comp]` including the (137) trace term; `q = √γρ`). **Both are internally consistent; the PRL version matches B25 (25)–(28) with the `I_î` term correctly resolved to the (137) Kronecker trace structure; neither is superseded.** The Mathematica `DGREMCharges` implements the same uniform-√γ layer (`QB25 = √γ·RhoO22`, `JB25 = √γ·SO22`) — the three implementations of the q/j layer are equivalent.

| Item | Source/Expected | Computed | Residual | Status |
|---|---|---|---|---|
| (134)/(135) ρ; (136) Poynting; (137) verbatim (C1 transpose kept) | O22 p.13–14 (verified at PDF) | code contraction identical in both engines (electric `Σ E^{α̂}_ĵD_{α̂}^î`, magnetic `Σ B^{α̂}_îH_{α̂}^ĵ`, trace −½δ(E·D+B·H)) | 0 | **PASS** |
| ρ₀̂, q₀̂ cross-engine | orientation-invariant | Schwarzschild: both `(2M−r)/r³`, `−α sinθ`; RN: both `(2Mr−Q²−r²)/r⁴ = −α²/r²`; Kerr point: both `−0.0235308597979`; Hayward point: both `−0.0383838383838` | 0 | **PASS** |
| ρ_î, q_î cross-engine | orientation-ODD (one ϵ₃·B per (135)) | Kerr: MMA `+0.00116001095428` vs py `−0.00116001095428` — exactly the predicted parity flip | map-exact | **PASS** (convention) |
| s^{î}_{ĵ} cross-engine | mixed parity | Schwarzschild: recomputing (136)/(137) from the parity-mapped fields reproduces the MMA-printed s **exactly** (SymPy, symbolic zero) | 0 | **PASS** |
| ω-quadratic (133) vs bilinear (134)–(137) | equal on-shell with route-consistent D,H | kernel `QuadVsBilinear = 0` (closure report); this audit: FromU ≡ FromEB D,H on all four spacetimes ⇒ projections identical | 0 | **PASS** |
| Lorentz-force diagnostic realization | B25 (31): `F_î = E_î·j₀̂ + E^{0̂}_î q₀̂ + (j×B)_î` | engine `DGREMLorentzForce` implements the *summed-species* form `Σ_α̂ q_α̂E^{α̂}_î − (j×B)_î` (the `F=ρE−J×B` realization), not the literal three-term (31) split | n/a | **FLAG F4** (diagnostic-only deviation from the printed B25 (31) packaging) |
| Matter exchange (138)/(139) index placement | `Q₀̂ = E^{î}_ĵ S_î{}^ĵ − …`; `Q_î ∋ E^{k̂}_î S_k̂{}^{0̂}` | engine uses `S^{ĵ}{}_î` and `S^{0̂}{}_{k̂}` (transposed mixed components) — equal to O22's placement **only for symmetric T_{μν}**; exact for every physical matter model and for the vacuum default, but an index-placement latency | n/a | **FLAG F3** |

## 6. Nester–Witten & Sparling forms; spin connection

| Item | Source/Expected | Computed | Residual | Status |
|---|---|---|---|---|
| ω from (110), c = F(2-form route), first-two-index antisymmetry | O22 (109)/(110)/(97) | verbatim (`ricciRotation` hand-checked against (110)); MetricityAntisymmetryOK + CartanRoute (113) True on all spacetimes | 0 | **PASS** |
| **ω(110)-from-F vs true Levi-Civita spin connection** | O22 §V C 1 claims commutator and 2-form coefficients "coincide" in the orthonormal basis | **SymPy from scratch (Schwarzschild): ω(110)-from-F = −(true LC spin connection), every nonzero component** (`fable_audit.py` §5: ω_{θ̂r̂θ̂}: −√f/r vs +√f/r). Mathematically `c(dθ) = −C(commutator)`, so O22's "coincide" is off by a global sign | exact −1 | **PASS** for the engine (the whole O22 system — constitutive, Sparling, constraints, matter coupling — is built self-consistently on the (110)-from-F connection, proven by the RN+matter closure; the Geometry module's documented "convention bridge" `ω_std = −ω_(110)` is *necessary and correct* for GR diagnostics: torsion 0, vacuum Ricci 0 verified). Paper-level finding **P3** |
| `(★u_a)^{bc}` (93), contraction (94), inversion (95) | O22 App. B | `dualUFromOmega` verbatim; (94) residual 0 in suite | 0 | **PASS** |
| `u = −★(★u)`; orthonormal Hodge uses flipped rank-4 symbol with ε=ϵ (A24) | A26/A27 | (74) reconstruction with `ε^{…}` raised via η (automatically −ϵ per A19) — residual 0 in suite on all spacetimes | 0 | **PASS** |
| Sparling (133) trace dummy λ̂ 0–3 | v1.0 | `traceTerm` sums all three indices 1..4 | 0 | **PASS** |
| Stress symmetry `s^{î}_ĵ = s^{ĵ}_î` | on-shell only (pseudotensor; C1) | reported, never asserted; Schwarzschild residual ∝ cotθ = the documented θ̂-leg rotation term | n/a | **PASS** |

## 7. Constraints / Maxwell system, and suite runs (ACTUAL results)

| Item | Source/Expected | Computed | Residual | Status |
|---|---|---|---|---|
| (77),(119),(117a–c) assembly; (117c) `√γB − ϵ∂A` | O22 (117) derivation form (√γ carried; summary form drops it — O22-internal) | Suite: ConstraintsInvariantCheck **True** (all five) on Minkowski + Schwarzschild; probe: RN (119)=0, (117c)=0 | 0 | **PASS** |
| **(77) with matter (κP term)** — first non-vacuum closure | O22 (77): `∂_i(√γD^{α̂i}) = √γ(ρ_α̂+κP_α̂)`; RN: P₀̂ = Q²/(8πr⁴) | probe §B + SymPy from scratch: residual **{0,0,0,0} exactly with +κP**; `2Q²sinθ/(r√…)` with −κP; also fails in the Python-orientation D (residual `2(r−2M)sinθ/(r√…)`) | 0 | **PASS** — closes the vacuum-blindness gap: the engine's global connection/orientation sign and κ=8π coupling are pinned by a genuinely non-vacuum test |
| (120) Faraday, (78) Ampère `−αϵ³H`, (89), (90), (121) −½ | closure-report conventions | Suite: EvolutionInvariantCheck **True** (all six) Minkowski + Schwarzschild; (83) propagation `{0,0,0,0}` both; FLRW (121) coefficient re-proven from scratch (§4) | 0 | **PASS** ((78) sign vs O22's print: see P2) |
| Suite runs (actual counts) | — | `DGREMExplore_SmokeTest.wl`: **25 PASS / 3 FAIL** (§ below); `_audit_fable_suiteA.wl` (= FullSuite minus the 600 s Kerr box, which exceeds the MCP transport ceiling): Minkowski Full ✓, Schwarzschild Full ✓, RN identities ✓, FLRW identities ✓ except P1.Metric, (127) round-trip 0; **Kerr covered instead at an exact numeric point via the probe** (all pipeline stages, route equivalence to 12 digits) | — | **PASS with harness defects D1/D3/F1/F2** |

**Suite-harness dissection (why the printed summary says `identities False` while the math is green):**

- `P1.Tetrad → "n/a"`: `DGREMTetradInvariantCheck` returns `"AllZeroQ"` — no key ends in `"OK"`, so the suite's `okFlags` filter **silently never asserts the tetrad identities** (D1).
- `P3.Sparling → False` on every spacetime (even Minkowski, where everything is 0): `QuadVsBilinearRhoOK` returns the *string* `"NotApplicable…"` under the default FromEB route, and `allOK` treats any non-True as failure; additionally StressSymmetry is unasserted by design. The summary lines `identities False` are this artifact, not a math failure (D3).
- `FLRW P1.Metric → False`: `√(−Det g) − a³` cannot simplify because the FLRW payload's `Assumptions` omit `a(t) > 0` (F1).
- Smoke-test 3 FAILs: the Verbose report's head is `Framed` (the module deliberately wraps the Column for theming) while the test still expects `Column` (F2).

## 8. Metrics

| Preset | Check | Status |
|---|---|---|
| Minkowski (Cart./Sph.), Schwarzschild (Sph./Iso.), RN (Sph./Iso.), Kerr/BL, FLRW | `g·g⁻¹`, signature, closed-form √−g; suite InverseOK/SqrtDetGOK True (FLRW √detG: F1 assumption gap only) | **PASS** |
| Kerr/BL components | cross-checked against DGREM.py's `get_kerr_boyer_lindquist` (identical Σ, Δ, A-term, shift, tetrad incl. `β^{3̂}` leg) | **PASS** |
| Hayward / Bardeen / wormholes | **absent from the Mathematica library** (present in DGREM.py); Hayward exercised in this audit via the public `DGREMMetricFromComponents` + Custom tetrad, which works cleanly | **FLAG F5** (library gap, not a defect) |
| Regular-BH core anchor | Hayward ρ₀̂ = −(2l²M−2Mr²+r³)/(r²(2l²M+r³)); subtracting the flat-spherical-tetrad baseline −1/r²: `ρ₀̂+1/r² = 2M/(2l²M+r³) → 1/l²` **finite at the core** (both engines agree; Schwarzschild's same subtraction gives 2M/r³ → ∞) | **PASS** |

## 9. Cross-engine diff — the oracle table

Convention map (project-documented, **verified per-sector in this audit**): E even; B odd (all rows); D odd on the 0̂ row only ((122) has one ϵ₃B), spatial rows even ((123) is E-only); H even on the 0̂ row ((124) is E-only), spatial rows `H_MMA = −H_py + 2ϵ^{k̂}{}_{îĵ}E^{0̂}_ĵ`; ρ₀̂/q₀̂ even; ρ_î/q_î odd; s mixed (maps exactly under the sector map).

| Spacetime | Quantities diffed | Result |
|---|---|---|
| Schwarzschild (symbolic) | E, B, D, H, ρ, s, q, j + B25(30) | **all zero** under the map (H residuals reduce to 0 symbolically; s recomputed from mapped fields ≡ MMA-printed s) |
| Reissner–Nordström (symbolic) | E, B, D, H, ρ, q + (77)±κP | **all zero** under the map; ρ₀̂ identical; charge-modified Coulomb `E^{0̂}_{r̂}=(Mr−Q²)/(r²√f)` identical |
| Kerr/BL (exact point, 12 digits) | E, B, D, H (incl. Dgeo/Hgeo), ρ, q | E identical; B flip exact; D 0̂-row flip/spatial equal exact; H sector map exact; ρ₀̂/q₀̂ identical; ρ_φ̂/q_φ̂ parity flip exact; FromU ≡ FromEB to 12 digits (non-diagonal tetrad — the closure report's outstanding recommendation, now done) |
| Hayward (exact point, 12 digits) | E, B, D, H, ρ, q | all exact under the map; core-finiteness anchor passes |

**Physics-completeness verdict.** Every intended DGREM quantity (A, F, ★F, E, B, ω, u, ★u, D, H both routes, t, ρ, s, q, j, flux current, Q-exchange, all six evolution equations, all five constraints, (83) propagation, GEM-quarantined diagnostics, invariant registry) is defined, mutually consistent, and reproduces the known limits: flat/Cartesian ⇒ all zero; Schwarzschild ⇒ E^{t̂R}=M/R², B^{0̂}=0, spatial B∼M/r³-type; Kerr ⇒ B≠0 with frame-dragging momentum density ρ_φ̂≠0; RN ⇒ genuine EM charge enters (77) with κ=8π and closes; regular BH ⇒ core-finite (baseline-subtracted) charge density. The engine is **physically complete** for its declared static/stationary symbolic scope; dynamical (trD≠0) spacetimes are exercised only algebraically ((121)/(123)/(127) via FLRW traces and the synthetic round-trip), not as a full pipeline run (F7).

---

## 10. Consolidated ledger (nothing applied; for Opus)

### Defects (Mathematica/test-level; none affects a green physics result)

| ID | Severity | Where | Exact issue | Violates | Proposed UNAPPLIED fix |
|---|---|---|---|---|---|
| **D1** | DEFECT (test blind spot) | `Tests/DGREM_Phase1to4_FullSuite.wl` `okFlags`/`allOK` + `DGREMTetrad.wl` `DGREMTetradInvariantCheck` | Tetrad check returns `"AllZeroQ"`, not `…OK`; the suite filter `StringEndsQ[#, "OK"]` misses it ⇒ tetrad orthonormality/inverse/determinant identities are computed but **never asserted** (`P1.Tetrad → n/a`) | suite's own intent | either rename the key to `"AllZeroOK"` in `DGREMTetradInvariantCheck` (one word), or extend `okFlags` to also accept `"AllZeroQ"`; then re-run |
| **D2** | DEFECT (doc/code divergence) | `DGREMConstitutive.wl` header (~l. 60–95) | header "DISCREPANCY (documented, frozen overrides DGREM.py): … the frozen MINUS sign is implemented" contradicts the code, which implements `+Sum[eps3[[k,i,l]] eHat[[1,l+1]]]` (l. ~130); editor's notes 1 describe the sign as an η^{0̂0̂} bookkeeping choice while the Closure Report records it as required physics (ρ/constraint closure) | maintainability; future re-freeze risk (a "restore the documented minus" edit would re-open the 2M/r³ defect) | rewrite the header block: state that (125)/(127) carry `+ϵ` per the Phase-4 closure (ρ_bilinear=ρ_geom for Schwarzschild AND RN; (77)+κP closes — this audit), that O22/B25 print `−`, and delete the obsolete "frozen MINUS implemented" sentence |
| **D3** | DEFECT (harness semantics) | `Tests/DGREM_Phase1to4_FullSuite.wl` `allOK`/summary | `QuadVsBilinear…OK = "NotApplicable…"` strings (FromEB route) count as False ⇒ `P3.Sparling → False` everywhere and `identities False` in the SUMMARY even when every asserted identity is green (incl. Minkowski) | suite readability; masks real regressions | treat string verdicts as "n/a" (exclude from the conjunction) exactly as `Length[f]===0` already yields "n/a"; or run the Sparling check on a FromU bundle where the assertion is applicable |

### Flags (preconditions / gaps; no current result affected)

| ID | Where | Issue | Proposed UNAPPLIED fix |
|---|---|---|---|
| **F1** | `DGREMMetric.wl` FLRW payload | `Assumptions` lack `a(t) > 0` ⇒ `SqrtDetGOK` False (√(a⁶) ↛ a³) | add `gsym["a"][t] > 0` to the FLRW assumptions |
| **F2** | `Tests/DGREMExplore_SmokeTest.wl` §7 | expects `Head === Column` for Verbose; module returns `Framed[Column[…]]` (deliberate theming wrapper) — 3 stale FAILs | update the three expectations to `Framed` (or `MatchQ[…, _Framed | _Column]`) |
| **F3** | `DGREMCharges.wl` `DGREMExchangeTerm` | (138)/(139) consume `S^{ĵ}{}_î`, `S^{0̂}{}_{k̂}` where O22 writes `S_î{}^ĵ`, `S_k̂{}^{0̂}` — equal only for symmetric T_{μν} (all physical matter; vacuum default exact). Latent index-placement risk if an asymmetric effective T is ever plugged in | either transpose via η/δ explicitly to O22's placement, or stamp a validation requiring `T_{μν}` symmetry on non-vacuum input |
| **F4** | `DGREMCharges.wl` `DGREMLorentzForce` | implements `Σ_α̂ q_α̂E^{α̂}_î − (j×B)_î`, not the literal B25 (31) three-term split (`E_î·j₀̂ + E^{0̂}_î q₀̂ + (j×B)_î`); diagnostic-only, off evolution path; the Schwarzschild Coulomb term is contained in it | document the realization in the usage string; optionally add the literal (31) as an alternative diagnostic for paper comparison |
| **F5** | `DGREMMetric.wl` library | Hayward/Bardeen/wormholes absent (present in DGREM.py; Reference Description lists them as current scope). Workaround via `DGREMMetricFromComponents` + Custom tetrad verified to work (probe §C) | register the DGREM.py presets (metric + natural tetrad + closed-form √−g + assumptions incl. f>0) |
| **F6** | `DGREMCore.wl` orientation comment; `DGREM_Hodge_Orientation_Proof.md` / `DGREM_Orientation_Proof_RouteEquivalence.md` | the "(A18)+(A20)+(A22) force −1" proof is imprecise: O22 (A18) *defines* ϵ₀₁₂₃=+1; it is (A20) and (C1) (the −ι_n spatial-orientation convention) that are inconsistent with literal (A18). The flip is the correct implementation of the (A20)/(C1) branch — the branch O22's own 3+1 equations and B25 (8) require — but the stated justification should cite (A20)/(C1) as *overriding* (A18), not following from it | one-paragraph comment/doc correction; no code change |
| **F7** | verification scope | no full-pipeline run on a genuinely dynamical (trD≠0, time-dependent) spacetime; (121)/(127) exercised only via FLRW traces (SymPy) + synthetic round-trip; (116)/(120) shift terms exercised only trivially (all library slicings have β=0 except Kerr's β^φ) | add a Painlevé–Gullstrand Schwarzschild preset (β≠0, √γ=r²sinθ, DGREM.py already has it) and an FLRW Full run to the suite |

### Paper-level findings (record; do NOT "fix" in code)

| ID | Finding | Evidence |
|---|---|---|
| **P1** | O22 Appendix A is internally inconsistent on orientation: (A18) defines ϵ₀₁₂₃=+1, while (A20) `ε_{0ijk}=−αε_{ijk}` and (C1) `(Σ₀̂)_{μνλ}=−ε_{αμνλ}n^α` embed the opposite effective 4D↔3D orientation. B25 inherits it: eq. (8)'s asserted equality `n_λ★F^{μλ} = +curl A` holds only in the (A20) branch (SymPy flat-space proof, both orientations), while the Supplemental analytic Schwarzschild B/D/H components (reproduced by DGREM.py) sit in the literal-(A18) branch. **The engine's −1 choice is the branch in which the constraint sector closes** (RN+matter (77): engine branch 0, literal branch ≠0); the two branches differ only by the documented parity map and agree on every physical invariant | `fable_audit.py` §6, `fable_audit.py` §2 (`(77)` in both conventions), probe §B |
| **P2** | Confirmed shared O22→B25 print defects relative to their own system: (127) trace −½ (C2, corrected +½ — re-proven here via FLRW (121) and the trD≠0 round-trip); (125) ϵ-term − (corrected +, required by ρ/constraint closure on Schwarzschild, RN, and now RN+matter); (78) curl `+αϵH` (engine −, required by the covariant Einstein–Sparling reduction; O22's + conflicts with its own (73) minus-on-D asymmetry); (121) 5/2 (corrected −½); α=−1/g^{tt} typo; (117c)/(116) √γ dropped in the O22 summary section | Resolution Report + Closure Report; independently re-derived in `fable_audit.py` §§2,7 and probe §B |
| **P3** | O22 §V C 1's statement that the commutator and 2-form (dθ) commutation coefficients "coincide when expressed in the orthonormal basis" is wrong by a global sign (c = −C); consequently the (109)/(110) connection is the **negative of the textbook Levi-Civita spin connection** (proven from scratch: every nonzero Schwarzschild component). O22's *system* is self-consistent on its own connection (RN+matter closure proves the resulting G=+κT sign is right); only GR-diagnostic comparisons need the sign bridge, which `DGREMGeometry.wl` implements and documents (torsion 0, vacuum Ricci 0 verified in suite) | `fable_audit.py` §5; smoke test Ricci/Torsion results |

### Recommended resolution order for Opus

1. **D2** (comment/code divergence in `DGREMConstitutive.wl`) — cheapest, highest re-freeze risk if left.
2. **D1 + D3** (suite assertion gaps) — restores a truthful green/red summary; re-run `_audit_fable_suiteA.wl` after.
3. **F1, F2** (assumption + stale expectations) — turns the remaining harness noise green.
4. **F6** (orientation justification wording) — doc-only.
5. **F5 + F7** (Hayward/Bardeen/PG presets; FLRW/PG Full runs) — extends coverage; PG is the cheapest β≠0 case.
6. **F3, F4** (matter-sector index placement guard; Lorentz diagnostic doc) — before any non-vacuum matter model is added.

## 11. Cross-check inventory (what proves what)

- **Mathematica↔Python diff** (`fable_audit.py` §§1–4, probe §§A–C): Schwarzschild symbolic (E,B,D,H,ρ,s,q,j — all zero under the sector map), RN symbolic (E,B,D,H,ρ,q), Kerr/BL exact point 12-digit (E,B,D,H,Dgeo,Hgeo,ρ,q incl. parity of ρ_φ̂), Hayward exact point (E,B,D,H,ρ,q + core limit). Proves: field pipeline, constitutive relations, both charge definitions, and the convention map itself.
- **SymPy from scratch** (`fable_audit.py`): §5 ω(110) = −LC (P3); §6 flat B-vs-curl in both orientations (P1); §7 FLRW (121) −½ vs 5/2 (P2/C2); §8 traces incl. the trD≠0 case; §1 B25 (30) M/R²; §2 RN (77)+κP in both orientations (P1 + matter coupling). `fable_audit2.py` (launched; log `outputs/fable_audit2.log`): corrected-sector-map Kerr ρ/s prediction + a fully independent third implementation of the RN pipeline in the engine convention with the (78) curl-sign adjudication under genuine EM current — supplementary confirmation of results already established above.
- **Engine probes** (`Tests/_audit_fable_probe.wl`, additive): Kerr numeric pipeline + route equivalence; RN (77) with ±κP (the decisive non-vacuum test); (119)/(117c) on RN; Hayward via public custom-metric API + core limit.
- **Suite re-runs (actual counts):** SmokeTest **25/28** (3 stale-expectation FAILs, F2) including the tetrad-rotation frame-invariance study (21/21 scalars invariant) and vacuum Ricci=0; `_audit_fable_suiteA.wl` (FullSuite minus the >MCP-timeout Kerr box): Minkowski + Schwarzschild **Phase-4 closure all True, (83)={0,0,0,0}**; RN + FLRW identities True modulo D1/D3/F1 harness artifacts; (127) round-trip exact.

## GATE

**Nothing was changed in any frozen module or document; all findings await Opus.** Structural (Mathematica/test) items: D1, D2, D3, F1, F2, F5, F7. Physics-convention (paper-reconciliation) items: P1, P2, P3, F3, F4, F6 — of these, the index/hatted-unhatted hot spots called out in the master prompt were each explicitly traced (constitutive boundary `X.aUp`, Phase-4 slot conversions, NW u-sector signs, (137)/C1 layout, the ε-orientation, ω-sign) and **all are correctly implemented in the frozen engine**; the only surviving index-placement latencies are in the vacuum-inert matter-exchange sector (F3) and comments/tests, not in any evaluated physics path.
