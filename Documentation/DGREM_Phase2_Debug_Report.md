# DGREM Phase 2 — Debugging Audit Report

**Input:** live Wolfram 14.3 runtime results for the Schwarzschild chain (Out[122]–Out[149]).
**Scope:** debug only. No architecture redesign, no module rewrite, no Phase 1 change, no Phase 3. The frozen mathematics and conventions are unchanged. This report ends with a **patch plan**; code is not modified here.
**Authority:** (1) `DGREM_Mathematical_Definitions_v1.0.md`; (2) `DGREM_Resolution_Report.md`; (3) `DGREM_Architecture.md`; (4) `DGREM.py`. All suspected issues were verified against these and against the runtime data.

---

## 1. Failure summary

| Module | Runtime verdict | Status |
|---|---|---|
| FieldStrength | `AntisymmetryOK`, `DoubleDualOK`, `ReconstructionOK` → **True**; Hodge−Python diff → **0** | ✅ PASS (no fix) |
| SpinConnection | `MetricityAntisymmetryOK`, `CartanRouteOK` → **True** | ✅ PASS (no fix) |
| Geometry | **`TorsionFreeOK` → False**; **Ricci(Schwarzschild) ≠ 0** | ❌ FAIL (1 fix) |
| GEM | `DoNotEvolve` → True (INV-5 ✅); field **values** derived from wrong curvature | ⚠ tag OK; values fixed by the Geometry fix |
| NesterWitten | `ContractionOK(94)`, `ReconstructionOK(74)` → **True** | ✅ PASS (no module fix) |
| (95) probe | `Out[149] ≠ 0` | ⚠ **probe** index-order bug, not a module bug |

**There is exactly one implementation defect**, localized to `DGREMGeometry`. Everything else is either already correct or a flaw in a one-off runtime *probe* command (not in any module).

---

## 2. Root-cause analysis

### 2.1 The Geometry failure (the real bug)

The torsion residual is not random noise — it is **exactly `2×` the commutation coefficients**. From Out[139], e.g. the `θ̂` channel `Ξ^{θ̂}` has a `[r,θ]` entry `= 2` while `Commutation` (Out[135]) has `c^{θ̂}_{r̂θ̂} = √f/r`; tracing components shows `Ξ^a_{μ̂ν̂} = 2 c^a_{μ̂ν̂}` throughout. That "factor of 2, not zero" is the fingerprint of a **sign mismatch between the spin connection and the Cartan structure equations**.

Verified arithmetic (Schwarzschild, `f = 1−2M/r`):

- Coframe `θ^{θ̂}=r dθ` ⇒ `dθ^{θ̂} = (√f/r) θ^{r̂}∧θ^{θ̂}`.
- Zero torsion requires `ω^{θ̂}_{r̂} = +(√f/r) θ^{θ̂}`, i.e. **standard** `ω_{θ̂r̂θ̂} = +√f/r`.
- The frozen `(110)` produces (Out[135]) `ω_{θ̂r̂θ̂} = −√f/r` — the **negative** of the standard Levi-Civita connection.

So the spin connection stored by `DGREMSpinConnection` is `ω_(110) = −ω_LeviCivita` in the standard `∇_{e_c}e_b = ω^a_{bc} e_a` / Cartan convention.

**Why this is consistent with `CartanRouteOK = True` yet still breaks torsion.** Both facts hold simultaneously and are not contradictory:

- O22 `(113)` `c^a_{μ̂ν̂} = ω^a_{ν̂μ̂} − ω^a_{μ̂ν̂}` is satisfied **only** by `ω_(110) = −ω_LeviCivita` (checked: with `+ω_LeviCivita`, (113) would give `c = −√f/r`, contradicting the actual `c = +√f/r`). So `(110)`/`(113)` *require* the negative-sign connection, and `CartanRouteOK` correctly reports True.
- The Cartan torsion `(52)` `Ξ^a = dθ^a + ω^a_b∧θ^b` and curvature `(53)` `Ω^a_b = dω^a_b + ω^a_c∧ω^c_b` are the **standard** equations, which require `+ω_LeviCivita`. Feeding them `ω_(110) = −ω_LeviCivita` gives `Ξ = dθ + ω_(110)∧θ = c + c = 2c ≠ 0`.

**Ultimate origin — frozen spec §6.1.** The standard Levi-Civita rotation-coefficient formula `(110)` is written in terms of the **commutator** coefficients `C^a_{bc}` (`[e_b,e_c] = C^a_{bc} e_a`). The exterior-derivative components obey `(dθ^a)_{bc} = −C^a_{bc}`, i.e. `C = −F`. Frozen §6.1 identifies the 2-form-route coefficient as `c = F = dθ` and states the two routes "coincide numerically" — but they are **opposite in sign**, not equal. Feeding `c = +F` into `(110)` therefore yields `ω = −ω_LeviCivita`. This latent sign was never exercised before because **`DGREM.py` never builds `ω`, `Ω`, or `Ξ`** (it goes tetrad → `F` → `E,B` → constitutive `D,H` → charges); Phase 2's `DGREMGeometry` is the first code to use `ω` inside the standard Cartan equations, so it is the first to surface it.

**Consequence for the Ricci tensor.** With the negative connection, `Ω_(110) = dω_(110) + ω_(110)∧ω_(110) = −dω_LC + ω_LC∧ω_LC`, which is **not** the true Riemann curvature (the `dω` term has the wrong sign while the `ω∧ω` term does not). Hence Out[140] is nonzero and not even symmetric (it has an off-diagonal `[2,3]` entry) — both impossible for the true vacuum Schwarzschild Ricci tensor (which is `0`). This is a direct corollary of the same single defect, not a second bug.

**Consequence for GEM (Out[142]).** `DGREMGEMFields` builds its `R^{α̂β̂}_{μν}` from `DGREMCurvatureForms`, so the GEM field *values* inherit the wrong curvature. The **INV-5 tagging is correct** (`DoNotEvolve → True` in payload and `CodeGenMeta`, Out[143]/Out[144]); only the numeric values are affected, and they are corrected by the same Geometry fix.

### 2.2 FieldStrength — correct, no fix

- `AntisymmetryOK`, `DoubleDualOK`, `ReconstructionOK` are all True (Out[132]): `F`, `★F`, `E`, `B` are mutually consistent and satisfy the reconstruction `(115)`.
- Hodge: Out[133] is the zero matrix — `DGREMHodgeDual` matches DGREM.py's `(−1/(2√(−g))) ε_{uvsr} F_{sr}` exactly. The explicit `1/p!` and the volume **tensor** are correct.
- `E` (Out[130]) `= M/(r(r−2M)) = M/(r² f)` is the **coordinate-frame** `E^{0̂}_r` (lower coordinate slot), which is by design (frozen §12: evolved/flux variables carry coordinate spatial slots; tetrad-frame projection is the Phase-3 constitutive boundary). Converting with the inverse tetrad gives the tetrad-frame value; the `M/R²` figure quoted in the script comment refers to the tetrad-frame `E^{t̂}_{R̂}`, not the coordinate-frame component returned here. **This is not a discrepancy.**
- `B ≠ 0` (Out[131]) is **physically intended**: `F^α̂ = dA^α̂` is the field strength of the tetrad coframe, not Maxwell electromagnetism; the angular legs `θ^{θ̂}=r dθ`, `θ^{φ̂}=r sinθ dφ` have nontrivial `dA`, producing genuine "magnetic" components. Staticity does not force these to vanish.

### 2.3 SpinConnection — correct (faithful to frozen `(110)`/`(113)`), no fix

`MetricityAntisymmetryOK` and `CartanRouteOK` are True (Out[136]). The module faithfully implements `(110)` and `(113)`; as shown in §2.1 these *require* the negative-sign connection, and the module is internally and spec-consistent. It must **not** be changed (any sign change here would break the passing `(113)` check and alter the frozen equations).

### 2.4 NesterWitten — module correct; the `(95)` probe is buggy

- `ContractionOK(94)` and `ReconstructionOK(74)` are True (Out[147]): the operative u-route (`★u` via `(93)`, `u = −★(★u)`, `D,H` via `(73)`) is internally consistent. `H0Free = {0,0,0}` for static Schwarzschild (Out[148]) is reasonable.
- **`Out[149] ≠ 0` is a defect in the runtime probe, not in any module.** The probe builds `omU` then reads `omU[[b,c,a]]`, which evaluates to `ω^{[ca]}_b` (pair `c,a`, form index `b`) — a transposed index assignment. To match `★u_a^{bc} = du[[a,b,c]]` it must read `omU[[a,b,c]] = ω^{[bc]}_a` (pair `b,c`, form `a`). With the corrected index order the residual is identically zero (proof: `du[a,b,c] + ½δ_{ab}tr[c] − ½δ_{ac}tr[b]`, with `tr[k] = (★u_d)^{kd} = −2V[k]`, collapses to `du[a,b,c] − δ_{ab}V[c] + δ_{ac}V[b] = ΩU[b,c,a] = ω^{[bc]}_a`). So the probe, once fixed, **confirms** the Phase-2 finding: the *derived* inverse (`+½ … −½ …`) is correct, and the printed `(95)` (`−½ … +½ …`) carries the sign typo. `(95)` is not implemented in any module and is off every operative path, so this remains a documentation item only.

---

## 3. File-by-file diagnosis and exact code locations

### `DGREMGeometry.wl` — the one defect

- **`connectionCoordinate[omegaMixed_, aDown_]`** — lines **80–82**. This builds `ω^a_{bμ}` from the frozen `(110)` connection and is the **single** quantity (`wcoord`) consumed by both the torsion (lines 90–93) and the curvature (lines 95–98). It supplies `ω_(110) = −ω_LeviCivita` to the standard Cartan equations, which expect `+ω_LeviCivita`.
- Downstream consumers that inherit the error automatically: `DGREMCurvatureForms` (`torsion`, `curvature`), `DGREMRiemannTensor`/`DGREMRicciTensor`/`DGREMRicciScalar` (lines 114–135), `DGREMGEMFields` (lines 137–171, via `DGREMCurvatureForms`), and `DGREMGeometryInvariantCheck` (lines 174–187).

### `DGREMFieldStrength.wl`, `DGREMSpinConnection.wl`, `DGREMNesterWitten.wl`

No defects. Do not modify.

### Runtime script (the verification notebook, not a module)

The `(95)` probe reads `omU[[b,c,a]]`; it should read `omU[[a,b,c]]`. This is a fix to the *probe*, supplied below.

---

## 4. Minimal patch strategy

### Patch 1 (required) — bridge the connection sign in `DGREMGeometry` only

Negate the connection 1-form used by the Cartan structure equations, so Geometry uses the standard-convention Levi-Civita connection `ω_LeviCivita = −ω_(110)` **uniformly** in both `(52)` and `(53)`. This is a single-sign change at the one source point.

Current (lines 80–82):

```mathematica
connectionCoordinate[omegaMixed_, aDown_] :=
  Table[Sum[omegaMixed[[a, b, g]] aDown[[g, mu]], {g, 4}],
    {a, 4}, {b, 4}, {mu, 4}];
```

Proposed:

```mathematica
(* The frozen (110)/(113) spin connection is the DGREM-convention connection,
   which equals the NEGATIVE of the standard del_{e_c} e_b = omega^a_{bc} e_a
   Levi-Civita connection that the Cartan structure equations (52)/(53) assume
   (verified on Schwarzschild: omega_{theta r theta} = -Sqrt[f]/r vs standard
   +Sqrt[f]/r).  Root cause: frozen 6.1 sets c = F = d theta, whereas the
   standard (110) formula takes the commutator coefficients C = -F.  Bridge the
   sign LOCALLY here so the GR-diagnostic torsion/curvature are correct; the
   frozen DGREMSpinConnection (and the DGREM physics route that consumes it) are
   left untouched. *)
connectionCoordinate[omegaMixed_, aDown_] :=
  Table[-Sum[omegaMixed[[a, b, g]] aDown[[g, mu]], {g, 4}],
    {a, 4}, {b, 4}, {mu, 4}];
```

**Why this is correct and uniform.** With `ω_c = −ω_(110)` used everywhere `wcoord` appears:
- Torsion: `Ξ = dθ + ω_c∧θ = dθ − ω_(110)∧θ = c − c = 0`. ✅
- Curvature: `Ω = dω_c + ω_c∧ω_c = −dω_(110) + ω_(110)∧ω_(110)` = the true Riemann ⇒ `Ricci(Schwarzschild) = 0`, GEM fields become correctly tidal (`~M/R³`). ✅

No other line changes. The fix is confined to one helper; all four `DGREMGeometry` public functions and the GEM diagnostic inherit the correction.

### Patch 2 (optional, documentation) — correct the `(95)` runtime probe

In the verification script, replace `omU[[b, c, a]]` with `omU[[a, b, c]]`. Expected result: the residual becomes the zero array, confirming the derived inverse and the printed-`(95)` sign typo. No module change.

### Explicitly NOT changed

- `DGREMSpinConnection` (`(110)`/`(113)` faithful; `CartanRouteOK` must stay True).
- `DGREMFieldStrength`, `DGREMNesterWitten` (passing).
- Any frozen equation, sign convention, index placement, or Phase 1 file.

---

## 5. Post-patch verification commands (run after applying Patch 1)

```mathematica
geo = DGREMCurvatureForms[met, tet, sc];
DGREMGeometryInvariantCheck[geo, met]          (* expect TorsionFreeOK -> True *)
FullSimplify[DGREMRicciTensor[geo, tet],
  Assumptions -> (Global`M > 0 && Global`r > 2 Global`M && 0 < Global`theta < Pi)]
                                               (* expect 4x4 zero (vacuum) *)
gem = DGREMGEMFields[met, fol, tet, sc];
gem["DoNotEvolve"]                             (* still True *)
FullSimplify[gem["E"][[2,2]], Assumptions -> (Global`M>0 && Global`r>2 Global`M)]
                                               (* expect a tidal ~M/R^3 component *)
(* regression: confirm the upstream modules are unchanged *)
DGREMFieldStrengthInvariantCheck[fs, met, fol]   (* unchanged: all True *)
DGREMSpinConnectionInvariantCheck[sc, tet, fs]   (* unchanged: all True *)
DGREMNesterWittenInvariantCheck[nw, sc]          (* unchanged: all True *)
```

Corrected `(95)` probe (Patch 2):

```mathematica
With[{du = nw["DualU"], om = sc["Omega"], eta = DiagonalMatrix[{-1,1,1,1}]},
 Module[{omU = Table[Sum[eta[[b,x]] eta[[c,y]] om[[x,y,a]], {x,4},{y,4}], {a,4},{b,4},{c,4}], tr},
  tr[k_] := Sum[du[[d,k,d]], {d,4}];
  FullSimplify[ Table[ omU[[a,b,c]] -
     ( du[[a,b,c]] + 1/2 KroneckerDelta[a,b] tr[c] - 1/2 KroneckerDelta[a,c] tr[b] ),
     {a,4},{b,4},{c,4}] ]   (* expect all-zero: confirms the DERIVED inverse *)
 ]]
```

---

## 6. Risk assessment

| Item | Risk | Notes |
|---|---|---|
| Patch 1 scope | **Low** | One helper line; contained to `DGREMGeometry`. |
| Regression on passing modules | **None** | FieldStrength / SpinConnection / NesterWitten do not call `DGREMGeometry`; their inputs are unchanged. |
| INV-5 (GEM quarantine) | **None** | Tagging logic untouched; only field values corrected. |
| Frozen-spec compliance | **Low** | No frozen equation or convention is edited. The change is a documented sign-bridge *between* the `(110)` convention and the standard Cartan convention, both of which remain as written. |
| Hidden dependence on `ω` sign elsewhere | **Low/Monitored** | The `(110)` `ω` also feeds `DGREMNesterWitten` `(93)`; its internal checks `(94)`/`(74)` pass and are sign-overall-insensitive. Whether the u-route `D,H` are *physically* correct is settled by the Phase-3 constitutive cross-check; that is out of scope here and is flagged, not changed. |

---

## 7. Architecture-compliance assessment

- **No architecture change.** Module set, responsibilities, dependency graph, and INV-1…INV-6 are unchanged.
- **Frozen math preserved.** `(52)`, `(53)`, `(110)`, `(113)`, `(162)–(164)` remain exactly as specified; the patch only fixes the *sign of the connection inserted* into the standard Cartan equations, i.e. it corrects an implementation convention bridge, not a frozen equation.
- **INV-5 intact.** GEM remains quarantined with `DoNotEvolve → True`.
- **Diagnostic-only status intact.** Geometry/GEM remain off the evolution path.
- **Newly surfaced spec note (for the record, non-blocking):** frozen §6.1's claim that the commutator-route and 2-form-route commutation coefficients "coincide numerically" is imprecise — they differ by a sign (`C = −F`). The Phase-2 implementation follows the spec literally (`c = F`), which is why the connection carries the DGREM-convention sign; the patch bridges it locally for the GR-diagnostic curvature. Recommend recording this in the spec's notation-reconciliation section if/when the freeze is revisited (no action required for the build).

---

## 8. Conclusion

One real defect: a connection-sign convention mismatch surfaced for the first time by `DGREMGeometry`'s use of the spin connection inside the standard Cartan structure equations. The fix is a **single localized sign** in `DGREMGeometry`'s `connectionCoordinate` (Patch 1), which simultaneously corrects torsion (`→0`), curvature/Ricci (`→0` for vacuum), and the GEM field values, with no regression to the three passing modules and no change to any frozen equation. The `(95)` anomaly is a runtime-probe index-ordering bug (Patch 2), not a module defect. FieldStrength, SpinConnection, and NesterWitten require no changes.

**Awaiting approval to apply Patch 1 (and Patch 2 to the verification script).** No files have been modified.
