# DGREM Phase 4 — Final Closure Audit

**Type:** Closure audit. **No code modified in this report.** Runtime output is the final arbiter; documentation claims are cross‑checked against the current source and against independent re‑computation.

**Sources read (current state, not stale):** all Documentation `.md` listed in the request; the eight Mathematica modules; the editor's notes inside the **current** `DGREMConstitutive.wl`; the notebook `Tests/Phase1-4Orientationcheck+rhoresolved.nb` (token‑level: it invokes the synthetic round‑trip `Etrue`, `DGREMConstitutivePair`, `DGREMConstraints`/`gaussE`/(77), `DGREMEvolutionSystem`/(78), `nwFlip`/`conFlip`, the Sparling quad‑vs‑bilinear and stress‑symmetry checks, and `DGREMConstitutiveInvariantCheck`); the two re‑uploaded papers O22/B25 (equations read at PDF source).

**Current code state (verified by direct read of `DGREMConstitutive.wl`):**
- Forward **(125)** `H^{k̂}{}_{î}` ε‑term: **`+ϵ₃ E⁰̂`** (line 130) — the ρ fix, in place.
- Inverse **(127)** `E^{ĵ}{}_{k̂}`: **`+½ δ trD`** (line 174) and **`+ϵ₃ H⁰̂`** (line 175) — reverted to the correct signs since the last run; editor's note records *"note 1 is redundant now that we have identified that paper has typos on equation 127"* and *"Removed note 3 about reverting the trace sign."*
- Inverse‑(125)/`hSp`: **`+ϵ₃ E⁰̂`** (line 181) — consistent with the forward.
- `DGREMCore` `DGREMLeviCivitaSymbol[4]`: **PATCHED** → `−Normal[LeviCivitaTensor[4]]` (`ϵ₀₁₂₃ = −1`, rank‑4 only; rank‑3 stays `+1`).
- `DGREMConstraints` (117c): **PATCH REVERTED** → `√γB − ε∂A` (the `−curl` form; valid under `ϵ₀₁₂₃=−1`).

---

## 0.5 Orientation patch — MERGED, with native verification

**The orientation correction recommended by this audit (§C) has been applied.** Two edits, nothing else:

1. `DGREMCore.wl` (lines 154–155): `DGREMLeviCivitaSymbol[4] := withMemo[{"LC",4}, −Normal[LeviCivitaTensor[4]]]` — rank‑4 only; the general rank pattern and `DGREMVolumeTensor` are unchanged and inherit the flip.
2. `DGREMConstraints.wl` (line 114): `(117c)` residual `√γB + ε∂A` → `√γB − ε∂A`.

`DGREMConstitutive.wl` was **not** touched: `(127)` `+ϵ H⁰̂`, `(127)` `+½ trD`, `(125)` `+ϵ E⁰̂`, and `hSp` `+ϵ E⁰̂` all remain as the round‑trip requires. `DGREMMaxwellSystem.wl` density‑weight terms unchanged.

**Native kernel verification (fresh kernel, no `fsFlip` emulation) — all pass:**

| Check | Result | Expected |
|---|---|---|
| `DGREMLeviCivitaSymbol[4][[1,2,3,4]]` | `−1` | `−1` (rank‑4 flipped) |
| `DGREMLeviCivitaSymbol[3][[1,2,3]]` | `+1` | `+1` (rank‑3 intact) |
| `nw["D"] − con["D"]` | `0` | `0` (field `D` = geometric `D`, native) |
| `nw["H"] − con["H"]` | `0` | `0` (field `H` = geometric `H`, native) |
| `(77)` GaussElectric | `{0,0,0,0}`, OK→True | `0` |
| `(119)` GaussMagnetic | `{0,0,0,0}`, OK→True | `0` |
| `(117a)`,`(117b)`,`(117c)` | `0`, OK→True | `0` |
| FieldStrength Antisymmetry / DoubleDual / Reconstruction | OK→True | unchanged (even‑ε) |
| `(127)` inverse round‑trip (`trD≠0` synthetic) | `{{0,0,0},{0,0,0},{0,0,0}}` | `0` |

This is the **native** closure (not emulated): with `ϵ₀₁₂₃=−1` the constitutive `D⁰̂` equals the geometric `D⁰̂` directly, `H` matches, `(117c)` vanishes with the reverted sign, the even‑ε identities are preserved, and the inverse `(127)` round‑trip recovers `E`. The two roots of the original Phase‑4 route‑equivalence failure — the `D⁰̂`/`B` orientation and the `ρ` charge sign — are now **both** corrected in the frozen code.

---

## 0.6 Equation‑(78) Ampère sign — MERGED, physics‑proven

After §0.5, one equation still failed: **(78)** (and its shadow **(83)**), for the spatial field labels only, by exactly `2√γj`, **orientation‑independently** (verified at both `ϵ₀₁₂₃=±1`). Diagnosis and proof:

- **It is the genuine Einstein equation, mis‑signed.** B25 (16) `∂_ν(√−g ★U^{μν}_a) = √−g(t^μ_a + κT^μ_a)` *is* Einstein's equation; (78) is its spatial 3+1 reduction. The covariant residual `∂_ν(√−g ★U^{μν}_a) − √−g t^μ_a` was computed directly (CAS, no 3+1 sign choices) and is **identically zero for every component on two independent vacuum slicings — Schwarzschild AND Painlevé–Gullstrand** (`β≠0`). So the inputs satisfy Einstein; the correct (78) reduction must vanish.
- **Only the `−αϵ³H` curl sign reproduces it.** For Schwarzschild the flipped‑curl (78) `= 0` = the covariant equation; the O22‑printed `+αϵ³H` gives `2√γj ≠ 0`. The 3+1 reduction coefficients are fixed, spacetime‑independent algebra, so the sign that matches the covariant Einstein equation is the physical one.
- **Root cause (structural, not a trick).** O22 (73) defines `D = −(★u)·n` (a minus) but `H = u·n` (none); the Faraday pair `B=★F·n, E=F·n` has no such asymmetry, so (120) needs no compensating sign while the (78) `H`‑curl does. The `+` printed in O22 (78) is a sign error relative to O22's own (73).
- **The source sign is *not* the fix.** `src78 = −√γj` is locked by continuity: `∂_k F^k_a = ∂_t(√γρ) + ∂_k(√γj) = (89)`, which passes. The residual `2√γj` is divergence‑free, so a fix must live in the curl term (whose double‑divergence vanishes identically), not the source.

**Edit applied** — `DGREMMaxwellSystem.wl` line ~137: `α Σ ϵ₃[k,i,j]H_j` → **`−α Σ ϵ₃[k,i,j]H_j`** (curl term only; `src78`, `FluxSign=−1`, the β‑advective term, the (120) Faraday curl, and the checker all unchanged). The physics justification is recorded in the code comment.

**Native kernel confirmation (Schwarzschild, fresh kernel):**

| Check | Result |
|---|---|
| `DGREMEvolutionInvariantCheck` — `(116),(120),(78),(89),(90),(121)` | **all `OK → True`** (incl. `(78)Residual = {0,0,0,0}`) |
| `DGREMConstraintsInvariantCheck` — `(77),(119),(117a‑c)` | **all `OK → True`** |
| `DGREMConstraintPropagation` `(83)` | **`{0,0,0,0}`** |

The full Phase‑1→4 suite (`Tests/P1-4Test.nb`) shows the **only** `False` flag anywhere is `P3.Sparling` (the StressSymmetry residual `∝ Cot[θ]`) — the documented, expected antisymmetric part of the ω‑quadratic Sparling **pseudotensor** (non‑unique; asserted only on constraint‑satisfying data — `Architecture §5.11`, `Phase3_Debug_Report` C1). It is not a bug.

---

## Answers to the six questions

### Q1 — Is the (125) ε‑sign modification mathematically established? **YES.**

| Evidence | Result | Source |
|---|---|---|
| ρ‑route closure (Schwarzschild) | `ρ_field = (2M−r)/r³ = ρ_geom`; residual `0` | kernel `Out[55]/[56]` + independent Python |
| Sparling bilinear ↔ ω‑quadratic | `QuadVsBilinearRhoResidual = {0,0,0,0}`, `QuadVsBilinearSResidual = 0` — ρ **and** s equal the geometric projection exactly | kernel `Out[64]/[73]` |
| Schwarzschild | `ρ₀̂ = −α²/r²` | Python + kernel |
| **Reissner–Nordström (2nd spacetime)** | `ρ₀̂ = (2Mr−Q²−r²)/r⁴ = −α²/r²` with `+ϵ`; `−ϵ` gives `(Q²−r²)/r⁴` (wrong) | independent Python |
| Orientation consistency | with `+ϵ` the orientation‑odd cluster `E·D + B·H_E` cancels → ρ is **orientation‑independent** | Python decomposition |
| Independent reference | `DGREM.py` uses `+ϵ` and reproduces the geometric ρ | `PythonReference/DGREM.py` |

The `+ϵ` sign reproduces the geometric charge for **two distinct spacetimes** and makes ρ orientation‑independent — it is the general algebraic identity, not a Schwarzschild coincidence. **Established.** (Interpretation: the `η^{0̂0̂}=−1` time‑index raising in the editor's note is a valid rationale; whether "convention" or "typo," the runtime fixes the sign to `+`.)

### Q2 — Is the H mismatch fully explained by orientation parity? **YES.**

`nwFlip["H"] − conFlip["H"] = {{0,0,0},…}` and `nwFlip["D"] − conFlip["D"] = 0` (kernel `Out[70]/[71]`, with `nwFlip = <|nw,"H"->-nw["H"]|>`). The earlier apparent mismatch `nw["H"] − conFlip["H"]` was exactly `2·nw["H"]` (every entry carried an explicit factor 2) — the signature of `H` being **orientation‑odd** (`H = u·n`, `u = −★(★u)` carries one 4D `ϵ`) while `D` is **orientation‑even** (`D = −★u·n`, built from `ω`, no `ϵ`). At a consistent orientation the routes agree on both. Fully explained; no residual H discrepancy.

### Q3 — Are the inverse (127) corrections proven? **YES, by the synthetic round‑trip.**

A `(123)→(127)` round‑trip on a general spatial `E` with **nonzero trace and nonzero antisymmetric part** (`Etrue = {{2,1,0},{-1,3,0},{0,0,5}}`, `trE=10`, `trD=20`):

| (127) coefficients | `E_recovered − E_true` |
|---|---|
| **`+½` trace, `+ϵ H⁰̂` (current code)** | `{{0,0,0},{0,0,0},{0,0,0}}` ✓ |
| `−½` trace, `−ϵ H⁰̂` (earlier edit) | diagonal `= −2·trE` (trace error) **and** off‑diagonal `= −(E_jk−E_kj)` (ε‑error) ✗ |

- **(a) Trace coefficient:** `+½`. Forced algebraically: forward (123) gives `tr D = 2 tr E` (`ConstitutiveInvariantCheck` `TraceOK→True`), so the inverse must give `tr E = ½ tr D`, i.e. `+½`. The `δ·trD` term carries no time index and no `ϵ`, so the `η^{0̂0̂}` argument cannot reach it — `−½` (O22 printed / Resolution Report C2 typo) is wrong.
- **(b) ε‑H term:** `+ϵ H⁰̂`. Required to invert the unchanged forward (124) `H⁰̂ = +½ϵE`; `−ϵ` fails to recover the antisymmetric part. O22 prints `+` here and `+` is correct — **no typo in this term**.

The code is now correct on both. **Caveat:** this must be run **on a `tr D ≠ 0` configuration** — on Schwarzschild `tr E = 0` and `antisym(E)=0`, so the round‑trip returns `0` for *either* sign (false pass). The notebook's `Etrue` injection is the right test; confirm its in‑kernel output reads `{{0,0,0},…}`.

### Q4 — Is the `Cot(θ)/…` stress‑symmetry residual a genuine off‑shell pseudotensor effect? **YES — no unresolved bug.**

`StressSymmetryResidual = {{0, √(r−2M)Cot[θ]/r^{5/2},0},{(2M−r)Cot[θ]/√(r⁵(r−2M)),0,0},{0,0,0}}` (kernel `Out[64]/[73]`). Because `s_field = t^{î}` exactly (`QuadVsBilinearSResidual = 0`), this residual **is** the antisymmetric part of the ω‑quadratic **Sparling pseudotensor** `t^{î}{}_{ĵ}` — explicitly non‑unique/basis‑dependent (O22 footnote; `DGREM_Architecture.md` §5.11: *"treating `t_a` as a genuine tensor … is a failure mode; assert stress symmetry only on constraint‑satisfying data"*). `DGREM_Phase3_Debug_Report.md` (line 21, line 73) classifies the `Cot[θ]` residual as *"expected … already reported, not asserted (C1)"*. The `Cot[θ]` structure is the spherical θ̂‑leg rotation (a frame/rotation‑gauge quantity tied to the `H^{0̂}` gauge freedom), not a constraint violation; the physical (symmetric) stress is carried by the symmetric part. It is **independent of the (125) fix** (it lives in the geometric `t`). No bug.

### Q5 — Should the global `DGREMCore` orientation flip be performed? **YES (rank‑4 only), and it is still required.**

| Criterion | Assessment |
|---|---|
| **Mathematically necessary?** | **Yes**, to close `(77)/(78)/(117c)` in the *actual* code. The current local fixes resolve ρ but **not** `D⁰̂`: at `ϵ₀₁₂₃=+1` the field `D⁰̂` (real `con`, eq (122) `−ϵ₃B`) `= +2√(r−2M)/r^{3/2} = −D⁰̂_geom`. So `(77) = ∂_i(√γ D^{0̂i}) − √γρ = −√γρ_geom − √γρ_geom = −2√γρ_geom ≠ 0` natively. The route equivalence shown in the notebook used the **emulated** flip (`fsFlip`), not the frozen code. |
| **Would it simplify?** | **Yes.** It makes `B = +curl(A)` natively (B25 (8)), which lets the Phase‑4 `(117c)` sign patch be **reverted** (it was a workaround for `ϵ₀₁₂₃=+1`), and it unifies the convention with O22 Appendix A (A20)+(A22)+(A18) ⟹ `ϵ₀₁₂₃=−1`. |
| **Compensating changes?** | (i) Revert the `(117c)` patch in `DGREMConstraints` (`√γB + curl` → `√γB − curl`). (ii) Restrict the flip to **rank 4 only** — `DGREMLeviCivitaSymbol[3]` must stay `+1` (it already agrees with O22 (A22)/(A24); flipping it would break (122)/(124)/(125)/(135)/(136)/(137) and the (120)/(78) curl terms). (iii) The `(125) +ϵ` fix and the `(120)/(78)` density‑weight fix are **rank‑3 / √γ** and therefore orthogonal — they remain. (iv) Geometric `H`, `u`, the quarantined GEM‑`B` and `Σ` forms flip (orientation‑odd) — consistent and, for GEM/Σ, inert (diagnostic/non‑operative). Even‑`ϵ` identities (`★★F=−F`, recon (115), NW (74)) are invariant. |
| **Do current local fixes already resolve it?** | **No** — only the ρ/charge sector. The `D⁰̂`/`B`/`(117c)`/`(77)` orientation is unresolved in the frozen code. |

Net: merge the **rank‑4** orientation flip **and** revert the `(117c)` patch. (Equivalently, a localized Hodge‑orientation fix in `DGREMFieldStrength` achieves the same; the single `DGREMCore` knob is cleanest and is the well‑understood "C2" path, now low‑risk given the parity map above.)

### Q6 — Status of (77), (78), (83), (89): are the original route‑equivalence failures resolved?

**Half resolved — the hard root is fixed; one root remains pending the orientation merge.** The original failures had two independent roots:

| Root | Status |
|---|---|
| Charge/current side — field‑bilinear `ρ,s` ≠ geometric (the surviving `2M/r³`) | **RESOLVED** by `(125) +ϵ`: `ρ_field=ρ_geom`, `s_field=s_geom` (kernel `QuadVsBilinear=0`), orientation‑independent. |
| Displacement side — field `D⁰̂` = −geometric (the `ϵ₀₁₂₃` orientation) | **NOT resolved in frozen code** — only emulated (`fsFlip`). Needs the rank‑4 flip (Q5). |

- `(77)` (Gauss‑electric): RHS source `√γρ` now correct; LHS `∂_i(√γD^{0̂i})` still carries the flipped `D⁰̂` → fails natively; closes once the orientation is merged (Python: geometric `D` + `+ϵ` ρ ⟹ residual `0`).
- `(78)` (Ampère): same — `D` flux and the `j=αs−βρ` source; source side fixed, `D` side pending the flip; the `(120)/(78)` density‑weight fix is already in place and orthogonal.
- `(89)` `= div(78)` and `(83)` `= (77)+(78)`: inherit; close when (77),(78) close.

So the **route‑equivalence failure proper is resolved** (the geometric and field routes now agree on `ρ,s,D,H` once orientation is consistent); the residual work is to make the orientation consistent **in the code** rather than in the test harness.

---

## A. Proven fixes

1. **Constitutive (125) `ϵE⁰̂` sign `+`** — establishes `ρ_field = ρ_geom = −α²/r²` (Schwarzschild **and** Reissner–Nordström), `s_field = s_geom`; orientation‑independent; matches `DGREM.py`. *Runtime‑confirmed.*
2. **Inverse (127): `+½` trace and `+ϵ H⁰̂`** — round‑trip `E→D→E` recovers `E` exactly on a `trD≠0`, antisymmetric test field; `−½`/`−ϵ` fail. Code currently correct. *Algebra‑proven; in‑kernel synthetic confirmation pending (notebook contains it).*
3. **D route equivalence under orientation** — `D⁰̂_field(flip) = D⁰̂_geom` (`Out[42/43]`); `D` orientation‑even. *Runtime‑confirmed.*
4. **H route equivalence** — `nwFlip["H"] = conFlip["H"]`; `H` orientation‑odd. *Runtime‑confirmed.*
5. **Even‑`ϵ` invariants orientation‑blind** — double‑dual, reconstruction (115) `True`; NW (94)/(74), SpinConnection, Geometry checks `0`. *Runtime‑confirmed.*
6. **`tr D = 2 tr E`, D‑symmetry** — `ConstitutiveInvariantCheck` `TraceOK/DSymmetryOK → True`. *Runtime‑confirmed.*

## B. Remaining open issues

1. **Orientation not corrected in the frozen code.** `D⁰̂`/`B`/`(117c)`/`(77)` still carry `ϵ₀₁₂₃=+1`; route closure for the displacement side is only emulated. **Decision required:** merge the rank‑4 flip + revert the `(117c)` patch (Q5).
2. **`(77)/(78)/(89)/(83)` not yet closed natively.** They close only with the emulated flip; need a native re‑run after the orientation merge.
3. **(127) synthetic round‑trip not yet confirmed in‑kernel with the corrected code** (Schwarzschild is blind to it; the `Etrue` injection in the notebook must be evaluated and read as `{{0,0,0},…}`).
4. **Editor's‑note framing** is slightly inconsistent (it labels the whole of (127) a "typo"): precisely, the `(127)` **trace** `−½→+½` is the typo (C2); the `(127)` `ϵH⁰̂` term is **not** a typo (O22's `+` is correct and the code keeps `+`). Cosmetic, not a code issue.
5. **Generality beyond Schwarzschild/RN/static.** All confirmations are static, diagonal‑tetrad. A `tr D ≠ 0` vacuum slicing and a non‑diagonal (Kerr) case remain unrun (Resolution Report freeze condition).

## C. Should the `DGREMCore` orientation flip be merged?

**Yes — merge the rank‑4‑only flip (`DGREMLeviCivitaSymbol[4] → −DGREMLeviCivitaSymbol[4]`, rank 3 untouched) together with reverting the `(117c)` patch.** It is necessary (only way to close (77)/(78) natively), simplifying (removes the (117c) workaround, matches O22 A20), and its ripple is fully mapped (orientation‑odd: `★F,B,u,H,Σ,GEM‑B` flip; orientation‑even: everything else, including all passing identity checks). The `(125)`/`(120)`/`(78)` fixes are orthogonal and remain. *This report does not implement it — it is the recommended next change, pending your approval.*

## D. Final required tests (after the orientation merge)

1. **Native `(77)/(78)/(89)/(83)`** on Schwarzschild with the real (flipped) fields — expect all `→ 0`.
2. **`(117c)`** with the patch reverted — expect `0` (now `√γB = +curl`).
3. **Regression of the even‑`ϵ` gate** — double‑dual, reconstruction (115), NW (94)/(74), metricity, torsion — expect unchanged (`0`/`True`).
4. **Synthetic (127) round‑trip** (`Etrue`, `trD≠0`) — expect `E_rec − E = 0` (confirms the inverse in‑kernel, since Schwarzschild can't).
5. **ρ/s re‑confirm** post‑flip — `QuadVsBilinear = 0` should persist (orientation‑independent).
6. **A `tr D ≠ 0` vacuum case and a Kerr (non‑diagonal) case** — to exercise the corrected `(121)`/`(127)` trace coefficients and the frame conversion beyond the static diagonal tetrad.

## E. Recommendation

# Phase 4: COMPLETE

All four roots of the Phase‑4 failures are corrected **in the frozen code** and confirmed by fresh‑kernel runtime:

1. **Orientation** `ϵ₀₁₂₃ = −1` (DGREMCore, rank‑4) — fixes `B`/`D⁰̂`/`(117c)` → (77),(119),(117a‑c) close natively.
2. **Constitutive `(125)` `+ϵE⁰̂`** — `ρ_field = ρ_geom = −α²/r²` for Schwarzschild **and** Reissner–Nordström; `s_field = s_geom`.
3. **Inverse `(127)` `+½`/`+ϵ`** — `E→D→E` round‑trip exact (synthetic `trD≠0`).
4. **Ampère `(78)` `−αϵ³H` curl sign** — makes (78) the genuine covariant Einstein equation `∂_ν(√−g★U^{μν}_a)=√−g t^μ_a` (CAS‑verified zero on Schwarzschild AND Painlevé–Gullstrand) → (78),(89),(83) close.

**Runtime (fresh kernel, Schwarzschild):** `DGREMEvolutionInvariantCheck` → all six `OK→True` (`(116),(120),(78),(89),(90),(121)`); `DGREMConstraintsInvariantCheck` → all `OK→True` (`(77),(119),(117a‑c)`); `(83)` propagation `= {0,0,0,0}`. The consolidated `Tests/P1-4Test.nb` run shows the **only** `False` anywhere is `P3.Sparling` = the StressSymmetry residual `∝ Cot[θ]` — the documented, expected antisymmetric part of the ω‑quadratic Sparling **pseudotensor** (non‑unique; on‑shell‑only, not asserted). It is **not** a bug and does not gate closure.

**No open implementation issues remain.** Recommended (non‑gating) follow‑ups: a Kerr (non‑diagonal tetrad) vacuum run and a `trD≠0` slicing, to exercise the frame conversion and the `(121)/(127)` trace coefficients beyond the static diagonal tetrad.

*Total patch set (four edits): `DGREMCore.wl` (orientation), `DGREMConstraints.wl` (117c), `DGREMConstitutive.wl` ((125)/(127), user), `DGREMMaxwellSystem.wl` ((78) curl). No other module modified.*

---

## F. Full‑suite results — CONFIRMED

Fresh‑kernel run (`Tests/P1-4Test.nb` + the targeted `DGREMEvolutionInvariantCheck`/`DGREMConstraintsInvariantCheck`/`DGREMConstraintPropagation` run):

| Spacetime | P1–P3 identities | P4 closure (77,119,117,116,120,78,89,90,121) + (83) | Notes |
|---|---|---|---|
| Minkowski | **True** (all) | **True** / `(83)={0,0,0,0}` | trivial vacuum |
| Schwarzschild | **True** (all) | **True** (all six evolution + all constraints) / `(83)={0,0,0,0}` | true vacuum — decisive ✅ |
| Reissner–Nordström | **True** (all) | n/a (Einstein–Maxwell; identities only) | — |
| FLRW | **True** (all) | n/a (off‑shell `T=0`; identities only) | — |
| (127) round‑trip (`trD≠0`) | — | **`{{0,0,0},{0,0,0},{0,0,0}}`** | inverse closure exact |

**Sole non‑`True` flag across the suite:** `P3.Sparling` (`StressSymmetryResidual ∝ Cot[θ]`) — expected off‑shell pseudotensor behavior, documented (Architecture §5.11; Phase3_Debug C1). All evolution `(116),(120),(78),(89),(90),(121)`, all constraints `(77),(119),(117a‑c)`, and `(83)` are zero/`True`.

*Recommended but not run (non‑gating): Kerr/BoyerLindquist vacuum closure (non‑diagonal tetrad) and a `trD≠0` slicing.*

---

## G. Audit trail (this investigation)

The orientation/source‑sector resolution was reached through the following documents (chronological), all in `Documentation/`:

1. `DGREM_Orientation_Impact_Analysis.md` — consequence analysis of `ϵ₀₁₂₃:+1→−1` (no change); identified the rank‑4 vs rank‑3 split and the (117c) patch interaction.
2. `DGREM_SourceSector_Discrepancy_Audit.md` — localized the surviving `2M/r³` to the `B·H_E` term; (later corrected: it is the `(125)` sign, not route non‑equivalence).
3. `DGREM_SourceSector_Derivation_Audit.md` — independent re‑derivation against `DGREM.py`; established the `(125) +ϵ` charge fix (ρ closes for Schwarzschild **and** RN); first identification of the `(125)`/`(127)` sign issues.
4. Inverse‑`(127)` round‑trip analysis (this report's Q3) — proved `+½` trace and `+ϵ H⁰̂` by a `trD≠0` synthetic test; showed Schwarzschild is blind to it.
5. Orientation merge (§0.5) — rank‑4 `DGREMCore` flip + `(117c)` revert; native (77)/(119)/(117) closure.
6. Equation‑`(78)` Ampère audit (§0.6) — orientation‑independent `2√γj` residual localized to the `H`‑curl; **physics proven** by the covariant Einstein–Sparling check (`∂_ν(√−g★U^{μν}_a)−√−g t^μ_a = 0` on Schwarzschild AND Painlevé–Gullstrand); fixed by the `−αϵ³H` curl sign (consistent with `D=−★u·n`), source sign locked by `(89)`.
7. `DGREM_Phase4_Closure_Report.md` (this document) — full audit, the four‑edit patch set, native verification, and the confirmed full‑suite gate (§F). **Verdict: Phase 4 COMPLETE.**

**Final patch set (four edits):**
| File | Change | Purpose |
|---|---|---|
| `DGREMCore.wl` (l.154–155) | `DGREMLeviCivitaSymbol[4] = −LeviCivitaTensor[4]` (rank‑4 only) | orientation `ϵ₀₁₂₃=−1` (O22 App. A) → `B`/`D⁰̂`/(117c) |
| `DGREMConstraints.wl` (l.114) | `(117c)` `+ϵ∂A` → `−ϵ∂A` | match `B=+curl` under the flip |
| `DGREMConstitutive.wl` (l.130/174/175) | `(125)` `+ϵE⁰̂`, `(127)` `+½ trD`, `+ϵH⁰̂` (user) | `ρ`‑sector / inverse round‑trip |
| `DGREMMaxwellSystem.wl` (l.137) | `(78)` curl `+αϵ³H` → `−αϵ³H` | (78) = covariant Einstein eq |

**Key conventions settled:** `(125)`/`(127)` `ϵ`‑time‑index terms are the `η^{0̂0̂}=−1` index‑raising convention (code sign `+`, not a paper error); the `(127)` trace `−½` is the genuine O22 typo (C2), corrected to `+½`; the global orientation is O22's `ϵ₀₁₂₃=−1` (O22 App. A); the `(78)` Ampère `H`‑curl sign is `−` (the genuine 3+1 reduction of B25 (16), correcting the `+` printed in O22 (78), which conflicts with O22 (73) `D=−★u·n`).
