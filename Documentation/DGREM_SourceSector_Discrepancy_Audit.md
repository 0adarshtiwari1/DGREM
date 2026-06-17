# DGREM Phase 4 — Source-Sector Discrepancy Audit (Bilinear Charge vs Geometric Charge)

**Type:** Diagnosis only. **No file was modified, no fix implemented, no code proposed, no architecture changed.** This audit explains the residual that survives the orientation‑equivalence tests: after the orientation flip closes `D⁰̂` (T1) and leaves the even‑`ε` identities invariant (T3), the field‑bilinear gravitational charge `ρ⁰̂` (T4) still differs from the geometric `ρ⁰̂` by `2M/r³` for Schwarzschild.

**Authority order applied:** (1) `DGREM_Mathematical_Definitions_v1.0.md`; (2) `DGREM_Resolution_Report.md`; (3) O22 (PRD 105,124038); (4) B25 (PRL 135,101401); (5) `DGREM_Architecture.md`; (6) frozen source; (7) existing audits.

**Method:** the supplied kernel outputs are the primary evidence; every value below is reproduced/decomposed by an independent symbolic check, and each term is pinned to its owning equation and module line.

---

## 1. Runtime Evidence

Schwarzschild (Spherical), Eulerian tetrad, assumptions `M>0, r>2M, 0<θ<π`. Verbatim kernel outputs:

| Out | Expression evaluated | Value | Meaning |
|---|---|---|---|
| `Out[258]` | `FullSimplify[D0fieldFlip − DfromU, assum]` | `{0,0,0}` | **T1a** flipped field `D⁰̂` = geometric `D⁰̂` |
| `Out[259]` | `FullSimplify[con["D"][[1]] + DfromU, assum]` | `{0,0,0}` | **T1b** current (`+1`) field `D⁰̂` = −geometric `D⁰̂` |
| `Out[261]` | `{chk["DoubleDualOK"], chk["ReconstructionOK"]}` | `{True,True}` | **T3** even‑`ε` identities orientation‑blind |
| `Out[268]` | `FullSimplify[rhoField0Flip, assum]` | `(4M−r)/r³` | **T4** field‑bilinear `ρ⁰̂`, flipped orientation |
| `Out[269]` | `FullSimplify[rhoGeom0, assum]` | `(2M−r)/r³` | geometric `ρ⁰̂ = −t⁰̂_{0̂} = −α²/r²` |
| `Out[270]` | `FullSimplify[rhoField0Flip − rhoGeom0, assum]` | `2M/r³` | **T4 residual (does not close)** |
| `Out[271]` | `FullSimplify[DGREMSparling[DGREMFields[fs,con]]["Rho"][[1]], assum]` | `−1/r²` | field‑bilinear `ρ⁰̂`, current (`+1`) orientation |

**The decisive observation.** The residual is `2M/r³` after the flip and `−2M/r³` before it (`ρ_field(+1) − ρ_geom = −1/r² − (2M−r)/r³ = −2M/r³`). **Same magnitude, opposite sign.** The orientation flip does not reduce the discrepancy; it merely changes its sign. Therefore the `ρ` discrepancy is **orientation‑independent in magnitude** — it is not an orientation effect.

---

## 2. Verification of T1–T4

Each output reproduced independently (closed forms from the audits + symbolic algebra). `−α²/r² = −(1−2M/r)/r² = (2M−r)/r³`.

| Test | Claim | Independent check | Verdict |
|---|---|---|---|
| **T1a** `Out[258]` | `D⁰̂_field,flip = D⁰̂_geom` | `D⁰̂_field = −ϵ₃·B` (122); `B` carries one `ε₄` (O22 A25), so `B→−B` under `ε₄→−ε₄` ⇒ `D⁰̂_field → −D⁰̂_field,(+1)`. With `Out[259]` giving `D⁰̂_field,(+1) = −D⁰̂_geom`, the flip yields `+D⁰̂_geom`. Residual `0`. | **CONFIRMED** |
| **T1b** `Out[259]` | `D⁰̂_field,(+1) = −D⁰̂_geom` | matches `Geometric_vs_Constitutive_Consistency_Audit` §5 (`D⁰̂_FromEB = −D⁰̂_FromU`). | **CONFIRMED** |
| **T3** `Out[261]` | double‑dual `★★F=−F`, reconstruction (115) unchanged | both contain `ε₄` an **even** number of times (A26; (115) pairs `ε₄` with `B`’s `ε₄`) ⇒ orientation‑invariant. | **CONFIRMED** |
| **T4** `Out[268]`–`[271]` | `ρ_field,flip = (4M−r)/r³`, `ρ_geom = (2M−r)/r³`, residual `2M/r³`, `ρ_field,(+1) = −1/r²` | reproduced exactly by the decomposition in §3: `ρ_field = −½(E·D + B·H)` with `E·D = ±2M/r³`, `B·H = 2/r² − 2M/r³` (+1) / `2/r² − 6M/r³` (flip). | **CONFIRMED** |

`Out[268] = (4M−r)/r³` confirms the prediction of `DGREM_Hodge_Orientation_Proof.md` §3 (flipped field‑route `ρ⁰̂ = (4M−r)/r³`) and **refutes** `DGREM_Orientation_Proof_RouteEquivalence.md` §3 ("flipping `D⁰̂` turns the bilinear `−1/r²` into the geometric `−α²/r²`"), which assumed `B·H` invariant under the flip — it is not (§3).

---

## 3. Bilinear Charge Decomposition

**Owning equation.** `ρ_{0̂} = −½ (E^{α̂}_{k̂} D_{α̂}^{k̂} + B^{α̂}_{k̂} H_{α̂}^{k̂}) = −½(E·D + B·H)` — O22 **(134)**; B25 **(25)** (`q_{0̂}=√γρ_{0̂}`).
**Implementation.** `DGREMSparling.wl` `chargeDensity[e,b,d,h]`: `ρ⁰̂ = −(1/2)(DGREMDot[e,d] + DGREMDot[b,h])` (lines ≈79–88); `DGREMDot` sums over field label `α̂` and spatial `k̂` (`DGREMFields.wl` line 75).

### 3.1 E·D sector

| Item | Content |
|---|---|
| Equation | `E·D = Σ_{α̂,k̂} E^{α̂}_{k̂} D_{α̂}^{k̂}`. For Schwarzschild only `E⁰̂_{r̂}` is nonzero, so `E·D = E⁰̂_{r̂} · D⁰̂_{r̂}`. |
| Paper ref | `E` (114)/(9); `D⁰̂` (122). |
| Impl. location | `E⁰̂` from `DGREMFieldStrength.wl` `E=F·n`; `D⁰̂=−ϵ₃B` from `DGREMConstitutive.wl` `dBlock` `a==1` (lines ≈97–98). |
| Result | `E⁰̂_{r̂}=M/(r^{3/2}√(r−2M))`, `D⁰̂_{r̂}(+1)=+2√(r−2M)/r^{3/2}` ⇒ **`E·D(+1)=+2M/r³`**; flipped `D⁰̂_{r̂}=−2√(r−2M)/r^{3/2}` ⇒ **`E·D(flip)=−2M/r³`**. **Orientation‑odd (flips cleanly).** |

### 3.2 B·H sector

| Item | Content |
|---|---|
| Equation | `B·H = Σ_{α̂,k̂} B^{α̂}_{k̂} H_{α̂}^{k̂}`; `B⁰̂=0` (Schw.), so only spatial field labels contribute. `H^{k̂}_{î} = −B^{î}_{k̂} + ½δ^{k̂}_{î} trB − ϵ^{k̂}_{îl̂} E⁰̂_{l̂}` — O22 **(125)**. |
| Paper ref | `H` (125)/(17); the `−ϵE⁰̂` coupling is the (125) gauge term. |
| Impl. location | `DGREMConstitutive.wl` `hBlock` `True` branch (lines ≈108–111): `−bHat + ½δ trB − Sum[eps3[[k,i,l]] eHat[[1,l+1]]]`; the final term **is** `−ϵ₃E⁰̂`. |
| Result | From the runtime (`B·H = −2ρ − E·D`): **`B·H(+1)=2/r²−2M/r³`**, **`B·H(flip)=2/r²−6M/r³`**, **`Δ=−4M/r³`**. **B·H is NOT orientation‑invariant.** |

### 3.3 Why B·H changes — the responsible term

Split `H^{k̂} = H_B^{k̂} + H_E^{k̂}` by the two pieces of (125):
- `H_B^{k̂} = −B^{î}_{k̂} + ½δ trB` (the **magnetic** part) — flips sign under `B→−B`.
- `H_E^{k̂} = −ϵ₃^{k̂}_{îl̂} E⁰̂_{l̂}` (the **electric/gauge** part) — **invariant** under `B→−B` (`ϵ₃`, `E⁰̂` unchanged).

Therefore, under the flip:
- `B·H_B`: `(−B)·(−H_B) = B·H_B` → **orientation‑even (invariant)**.
- `B·H_E`: `(−B)·(H_E) = −B·H_E` → **orientation‑odd (flips)**.

So `B·H(flip) − B·H(+1) = −2·B·H_E(+1) = −4M/r³` ⇒ **`B·H_E(+1)=+2M/r³`**, and `B·H_B = 2/r² − 4M/r³` (invariant).

### 3.4 Sector table (all values independently reproduced)

| Quantity | `+1` orientation | flipped (`−1`) | parity |
|---|---|---|---|
| `E·D` | `+2M/r³` | `−2M/r³` | **odd** |
| `B·H_B` (magnetic part of (125)) | `2/r² − 4M/r³` | `2/r² − 4M/r³` | **even** |
| `B·H_E` (the `−ϵ₃E⁰̂` term of (125)) | `+2M/r³` | `−2M/r³` | **odd** |
| `B·H = B·H_B + B·H_E` | `2/r² − 2M/r³` | `2/r² − 6M/r³` | mixed |
| `ρ_field = −½(E·D + B·H)` | `−1/r²` (`Out[271]`) | `(4M−r)/r³` (`Out[268]`) | — |
| `−½·B·H_B` | `(2M−r)/r³` | `(2M−r)/r³` | even |
| `ρ_geom = −t⁰̂_{0̂}` | `(2M−r)/r³` (`Out[269]`) | `(2M−r)/r³` | clean |
| **`ρ_field − ρ_geom`** | **`−2M/r³`** | **`+2M/r³`** (`Out[270]`) | **odd** |

**The exact responsible term.** `−½·B·H_B = (2M−r)/r³ = ρ_geom` **exactly** — i.e. the geometric charge is reproduced entirely by the orientation‑**even** magnetic sector. The field bilinear adds the two orientation‑**odd** terms `E·D` and `B·H_E`, which would have to satisfy `E·D + B·H_E = 0` for the routes to agree, but instead

> `E·D + B·H_E = +4M/r³` (`+1`) and `−4M/r³` (flip),

so `ρ_field = ρ_geom − ½(E·D + B·H_E) = ρ_geom ∓ 2M/r³`. **The residual is `−½(E·D + B·H_E)`, carried by the `E·D` (122) and the `−ϵ₃E⁰̂` term of (125) — the orientation‑odd cluster.** The orientation flip sign‑flips this cluster; it never zeroes it.

*(Direct kernel confirmation of the split: `FullSimplify[DGREMDot[fb["E"],fb["D"]],assum]`, `FullSimplify[DGREMDot[fb["B"],fb["H"]],assum]` for `fb=DGREMFields[fs,con]` and `fbF=fldFlip` reproduce `±2M/r³` and `2/r²−{2,6}M/r³`.)*

---

## 4. Geometric vs Bilinear Route Comparison

| Route | Defining equation | Paper ref | Implementation | Schwarzschild `ρ⁰̂` |
|---|---|---|---|---|
| **Geometric** | `ρ_{α̂} = n_μ t^μ_{α̂} = −t⁰̂_{α̂}`, with `t^{γ̂}_{α̂}` the **ω‑quadratic** Sparling pseudotensor | O22 **(76)** + **(132)/(133)** | `DGREMSparling.wl` `DGREMSparlingForm[sc,nw]` (lines ≈108–116), built from `Commutation` (`c`) and `DualU` (`★u`) — **no `ε`** | `(2M−r)/r³ = −α²/r²` |
| **Bilinear (field)** | `ρ_{0̂} = −½(E·D + B·H)` | O22 **(134)** | `DGREMSparling.wl` `chargeDensity` (lines ≈79–88), consuming the constitutive `D,H` ((122)–(125)) and `E,B` | `−1/r²` (`+1`) / `(4M−r)/r³` (flip) |

Both routes share `A → F → E → ω`, and — after the orientation flip — also share `D⁰̂` (T1). They first disagree in the **charge construction itself**: the ω‑quadratic projection (133) equals `−½·B·H_B` only, whereas the field bilinear (134) additionally contains the orientation‑odd `E·D + B·H_E`. The geometric route is `ε`‑free and therefore orientation‑clean (`Out[269]` identical in both orientations); the bilinear route carries the `2M/r³` term that (133) does not.

---

## 5. O22 Compliance

| Item | Content |
|---|---|
| Equation | `ρ_{α̂} = n_μ t^μ_{α̂}` (76); `t^{γ̂}_{α̂}` ω‑quadratic (132)/(133); field bilinears `ρ_{0̂}=−½(E·D+B·H)` (134), `ρ_{î}=−ϵBD` (135). |
| Paper ref | O22 §V (definitions), §VI (constitutive (122)–(129)), **§V D**. |
| Requirement | O22 §V D states **(134),(135) are "constraints among independently evolved variables."** That is, `ρ_bilinear (134) = ρ_geometric (133)` is required **on the constraint surface (on‑shell)**, not as an off‑shell algebraic identity. |
| Schwarzschild status | Schwarzschild is a **true vacuum, on‑shell** solution, so (134) **should** equal (133) there. |
| Result | **The implementation violates this on‑shell equivalence for Schwarzschild by `2M/r³`** — in *both* orientations. O22 does **not** require them equal off‑shell, but it **does** require equality on‑shell, which Schwarzschild satisfies; the bilinear (134) nonetheless fails to reproduce (133). |

So O22 requires `ρ_bilinear = ρ_geometric` **under the on‑shell (constraint‑surface) condition**, which Schwarzschild meets — and the implementation does not satisfy it.

---

## 6. B25 Compliance

| Item | Content |
|---|---|
| Equation | `q_{α̂}=√γ ρ_{α̂}` with `ρ_{0̂}=−½(E·D+B·H)` (25); covariant Sparling `t^{β̂}_{α̂}` (14); `D=n·★U`, `H=n·U` (17)/(18). |
| Paper ref | B25 (14),(17)–(20),(25)–(28). |
| Requirement | B25 reuses O22’s definitions verbatim (the `q,j` layer is O22’s `ρ,s` × `√γ`, applied uniformly — `Resolution_Report` §17.1/§17.3). It introduces **no** off‑shell identity beyond O22’s on‑shell constraint status. |
| Result | **B25 does not change the requirement.** Same on‑shell equivalence; same Schwarzschild expectation; same `2M/r³` failure (the `√γ` weight is a common positive factor and cannot create or remove the gap). |

---

## 7. Earliest Point of Divergence

| Stage | Geometric route | Bilinear route | Diverge? |
|---|---|---|---|
| `A`, `F=dA`, `E=F·n` | shared | shared | no |
| `ω`, `★u` (93) | from `ω` | — | no |
| `D⁰̂` | `−★u·n` (73) | `−ϵ₃B` (122) | **no, after the orientation flip** (T1: `Out[258]=0`) |
| `H` (125) | (from `u`, even part only contributes to (133)) | `H_B + H_E`, with `H_E=−ϵ₃E⁰̂` | — |
| **charge `ρ⁰̂`** | `−t⁰̂_{0̂} = −½·B·H_B` (133) | `−½(E·D + B·H_B + B·H_E)` (134) | **YES — first divergence** |

**Earliest divergent equation:** O22 **(134)** `ρ_{0̂}=−½(E·D+B·H)` versus O22 **(133)/(76)** `ρ_{0̂}=−t⁰̂_{0̂}`.
**Divergent term:** the orientation‑odd cluster `E·D + B·H_E` (the `D⁰̂=−ϵ₃B` electric coupling (122) and the `−ϵ₃E⁰̂` term of `H^{k̂}` (125)), which equals `±4M/r³` instead of `0`.
**Implementation locations:** `DGREMSparling.wl` `chargeDensity` ((134), lines ≈79–88) vs `DGREMSparlingForm` ((133), lines ≈108–116); the divergent inputs are `DGREMConstitutive.wl` `dBlock a==1` ((122)) and `hBlock` `−Sum[eps3 eHat[[1,…]]]` ((125), the `−ϵ₃E⁰̂` term).
**Result:** the routes are identical up to and including `D⁰̂` (post‑flip) and the magnetic `B·H_B` part of the charge; they first part company in the **on‑shell evaluation of the field‑bilinear charge (134) against the ω‑quadratic projection (133)**, by `2M/r³`, independent of orientation.

---

## 8. Diagnosis

1. **The orientation hypothesis is correct for what it covers, and now fully closed for `D`.** `ϵ₀₁₂₃=−1` makes `D⁰̂_field = D⁰̂_geom` exactly (`Out[258]`), and the even‑`ε` identities are invariant (`Out[261]`). This is the proven cause of the `B`/`D⁰̂`/`(117c)` family. Nothing here disturbs that.

2. **The `ρ` residual is a separate, orientation‑independent defect.** Its magnitude is `2M/r³` in *both* orientations (`Out[270]=+2M/r³`; `ρ_field(+1)−ρ_geom=−2M/r³`). The flip only flips its sign. Orientation is therefore **excluded** as the cause of the `ρ` (and hence (77)/(89)/(83)) failure.

3. **The defect is the on‑shell non‑equivalence of (134) and (133).** The geometric charge equals exactly the orientation‑even magnetic contraction `−½·B·H_B`. The field bilinear (134) adds the orientation‑odd `E·D + B·H_E = ±4M/r³`, which O22’s on‑shell constraint (§V D) requires to vanish for a vacuum solution. It does not, in either orientation. This matches `SourceSector_Consistency_Audit` (geometric route closes (77); field‑bilinear does not) and `RemainingResiduals_Audit`’s `−α²` signature (`ρ_field(+1)/ρ_geom = (−1/r²)/(−α²/r²) = 1/α²`), now resolved to the specific orientation‑odd term `E·D + B·H_E`.

4. **Audit reconciliation.** `Hodge_Orientation_Proof` §3 (flipped field `ρ⁰̂=(4M−r)/r³`) is **confirmed** (`Out[268]`). `Orientation_Proof_RouteEquivalence` §3 (flip closes `ρ`) is **refuted**: it assumed `B·H` invariant under the flip, but `B·H` changes by `−4M/r³` because its `B·H_E` part is orientation‑odd (§3.3). `Phase4_RouteEquivalence_Decision_Audit`’s recommendation to route the constraints through the **geometric** quantities (C1) rather than re‑orient (C2) is consistent with this finding: orientation alone cannot close the source sector.

5. **No paper contradiction.** O22 and B25 define the bilinear and geometric charges to be equal **on‑shell**; they are not distinct quantities. Schwarzschild is on‑shell, so equality is required and is what the geometric route delivers; the implementation’s field‑bilinear route does not reproduce it.

---

## 9. Final Verdict

# Routes equivalent but implementation diverges

O22 (76)/(132)/(133)/(134) and B25 (14)/(17)–(20)/(25) define the geometric (ω‑quadratic) and field‑bilinear gravitational charges to be the **same quantity on the constraint surface** (O22 §V D). They are **not** distinct quantities, and the evidence is **not** inconclusive — the runtime is decisive. For Schwarzschild (an on‑shell vacuum, where equality is required) the **implementation’s field‑bilinear charge (134) diverges from the geometric projection (133) by `2M/r³`**, carried by the orientation‑odd cluster `E·D + B·H_E` (the `(122)` `D⁰̂=−ϵ₃B` coupling and the `(125)` `−ϵ₃E⁰̂` term), and this divergence is **orientation‑independent in magnitude** — the `ϵ₀₁₂₃` flip only flips its sign. The geometric route reproduces the correct charge `−α²/r²` exactly and is orientation‑clean; the field‑bilinear route, as implemented, does not.

*No file was modified, no fix implemented, no patch proposed, no architecture changed. This audit is the deliverable. Analysis halts here per instruction.*
