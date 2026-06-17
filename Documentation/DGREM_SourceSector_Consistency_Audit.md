# DGREM Source-Sector Consistency Audit (Phase 1–3)

**Type:** Mathematical consistency audit only. No fix, no patch, no module modification, no regeneration. Scope: the remaining post-remediation failures `(77)`, `(78)`, `(89)`, `(83)` and the source/charge quantities entering them.
**Method:** runtime-first. I replicated the full frozen source-sector pipeline in an independent CAS (tetrad → field strength → spin connection → Nester–Witten `★u` → constitutive `D,H` → Sparling charge/current `ρ,s` → `j`), reproduced the kernel residuals **exactly**, then computed the **geometric (u-route + ω-quadratic Sparling)** quantities and tested the constraints against them. The CAS results — not prior summaries — are the evidence.
**Authority order:** Definitions v1.0 → Resolution Report → Specification Reconciliation → papers (O22, O25=B25) → runtime → implementation → audits.

---

## 1. Executive Summary

The remaining failures `(77)`, `(78)`, `(89)`, `(83)` are **genuine** and localize to the gravitational source/charge sector. The decisive finding settles the open question:

> **The constraint/conservation equations are mathematically CORRECT and CONSISTENT.** I proved by CAS that `(77)` and `(78)` vanish **exactly** for Schwarzschild when evaluated with the **geometric** quantities — the Nester–Witten u-route displacement `D,H` and the ω-quadratic Sparling charge/current `ρ,s` (eq (133)). `(89)=div(78)` and `(83)` inherit `(77)+(78)`, so the entire failing sector closes with the geometric route.

The implementation **fails** because the Phase-4 assembly and the test pipeline consume the **field route** instead: the **FromEB constitutive** `D,H` (O22 (122)–(125)) and the **field-bilinear** `ρ,s` (O22 (134)–(137)). For Schwarzschild these differ from the geometric route:
- `D^{0̂}_{FromEB} = −D^{0̂}_{FromU}` (a **sign** flip), and
- `ρ_{0̂}^{bilinear} = −1/r²` vs `ρ_{0̂}^{geometric} = −α²/r²` (a factor **`α²`**, `α²=1−2M/r`).

The earliest common source is the **Levi-Civita orientation** (`ϵ_{0123}=+1`, the DGREM/Mathematica choice) used in the field route: it makes `B=★F·n=−curl(A)` (the same orientation already identified for `(117c)`/`(120)`), which propagates through the constitutive `D^{0̂}=−ϵB` (122) and `H^{0̂}=½ϵE` (124) and the bilinears (135)/(136), so the **field-route source quantities carry an orientation that disagrees with the orientation-free u-route** the constraints are derived from. The Sparling pseudotensor `★u` (eq (93)) is built from `ω` alone (no `ϵ`), so the u-route is orientation-clean and satisfies the constraints; the field route is not.

**This is the same single root cause as the already-fixed `(117c)`/`(120)`** — a Levi-Civita orientation inconsistency — now manifest in the **frozen** source sector (DGREMFieldStrength Hodge → DGREMConstitutive (122)/(124) → DGREMSparling bilinears).

**Verdict: SPECIFICATION CONSISTENT / IMPLEMENTATION INCONSISTENT.** The GR/constraint specification is self-consistent (the constraints hold for the geometric quantities — PROVEN); the implementation is inconsistent because the field-route source quantities it feeds the constraints carry the `ϵ_{0123}=+1` orientation and disagree with the geometric route. A **minimal, frozen-formula-preserving** reconciliation exists (consume the already-available u-route/geometric quantities for the source sector); the alternative (re-orienting the field route) is **drastic** and would conflict with the Phase-4 `(117c)`/`(120)` fixes (§9).

---

## 2. Documents Read

Authorities: `DGREM_Mathematical_Definitions_v1.0.md`, `DGREM_Resolution_Report.md`, `DGREM_Architecture.md`, `DGREM_Mathematical_Audit.md`, `DGREM_Paper_Reconciliation_Report.md`, `DGREM_Specification_Reconciliation.md`, Phase 2/3 Reports + Debug, Phase 4 Forensic/Frame-Proof/PostRemediation/RemainingResiduals audits, `ClaudeInstructions.txt`, and the papers O22 (PRD 105,124038) and O25/B25 (PRL 135,101401) directly. Kernel outputs treated as empirical evidence.

## 3. Modules Audited (read, not modified)

`DGREMConstitutive.wl`, `DGREMFields.wl`, `DGREMSparling.wl`, `DGREMMatter.wl`, `DGREMCharges.wl`, and (for dependency tracing) `DGREMFieldStrength.wl`, `DGREMNesterWitten.wl`, `DGREMSpinConnection.wl`, `DGREMTetrad.wl`, `DGREMFoliation.wl`. All frozen Phase 1–3.

---

## 4. Provenance Tables

Two parallel "routes" exist in the frozen modules for the excitation/charge sector:

| Quantity | Field route (used by pipeline) | Geometric / u-route (exists, unused for constraints) |
|---|---|---|
| `D^{α̂}_{î}`,`H^{α̂}_{î}` | DGREMConstitutive `"D","H"` (FromEB, O22 (122)–(125), from `E,B`) | DGREMNesterWitten `"D","H"` (FromU, O22 (73), `D=−★u·n`) |
| `ρ_{α̂}`,`s^{î}_{α̂}` | DGREMSparling `"Rho","S"` (field-bilinear, O22 (134)–(137), from `E,B,D,H`) | DGREMSparling `"T"` via `DGREMSparlingForm` (ω-quadratic, O22 (133), from `ω`,`★u`); `ρ_a=−t^{0̂}_a`, `s^i_a=t^{î}_a` |
| `j^k_{α̂}` | DGREMCharges `"FluxCurrent"` `=αs^k−β^kρ` (from field-route `s,ρ`) | same formula on geometric `s,ρ` |
| `√γ,α` | DGREMFoliation (frozen) — scalars | — |
| `C_a`,`F^i_a` | DGREMConstraints/MaxwellSystem (consume field route) | — |
| `P,Q,J` | DGREMMatter / ExchangeTerm — vacuum 0 | — |

A–F per source quantity: `D,H,ρ,s,j` are **consumed** from frozen objects; **none recomputed in Phase 4**; `D,H,j` are **frame-converted** (tetrad→coordinate) by the remediation; `ρ` is a frame-invariant per-label scalar. The pipeline's choice is the **field route**; the **geometric route is produced by the frozen modules but not consumed** for `(77)/(78)/(89)`.

---

## 5. O22 vs O25 Comparison

| Eq | O22 | O25/B25 | Definitions v1.0 | Implementation | Equivalent? |
|---|---|---|---|---|---|
| (79) `j^k=αs^k−β^kρ` | (79) | — | §12.4 | DGREMCharges verbatim | ✅ |
| (80) `J^k=αS^k−β^kP` | (80) | — | §12.4 | vacuum 0 | ✅ |
| (89) conservation | (89) | — | §12.1 | DGREMMaxwellSystem | ✅ form |
| (132)/(133) `t^{γ̂}_{α̂}` (ω-quadratic) | (132)–(133) | (14) `t^{β̂}_{α̂}` | §9 | DGREMSparlingForm verbatim | ✅ |
| (134) `ρ_{0̂}=−½(E·D+B·H)` | (134) | (25) `q_{0̂}=√γρ_{0̂}` | §9/§11 | DGREMSparling verbatim | ✅ (×√γ in B25) |
| (135) `ρ_{î}=−ϵBD` | (135) | (26) | §9 | verbatim | ✅ |
| (136) `s^{î}_{0̂}=−ϵEH` | (136) | (27) | §9 | verbatim | ✅ |
| (137) `s^{î}_{ĵ}` | (137) | (28) schematic | §9 (verbatim, C1) | verbatim | ✅ |

**All source-sector formulas are transcribed verbatim** from O22; O22 and O25 are mutually consistent (O25's `q,j` are `√γ×` O22's). **The failure is not a formula/transcription error.** O22 itself states (§V D) that (134),(135) are "constraints among independently evolved variables," equal to the geometric projections only consistently — exactly the route/orientation dependence we observe.

---

## 6. Specification Consistency Analysis

The constraint `(77)` `∂_i(√γ D^{α̂i})=√γ(ρ_{α̂}+κP_{α̂})` and `(78)` are the 3+1 projections of the **Sparling equation** `du_a=t_a+κT_a`, with `D=−★u·n` and `ρ=n·t`. They are therefore **u-route identities** by construction. The field-bilinear `ρ,s` and FromEB `D,H` are O22's *claimed-equivalent* field forms. The specification is consistent **iff** the field forms equal the geometric forms — which holds under a single consistent Levi-Civita orientation. The GR content (constraints + Sparling) is consistent; the inconsistency enters only through orientation bookkeeping.

---

## 7. Normalization Audit (`n^μ`,`n_μ`,`α`,`√γ`,`√(−g)`,`ϵ`)

- **Bilinears (134)–(137) and constitutive (122)–(125):** pure tetrad field bilinears, `δ`-contracted; **no `α`, no `√γ`, no `n`** — verified in source. They cannot introduce `−α²` by self-normalization.
- **`★u` (93):** built from `ω` alone — **no `ϵ`** (orientation-clean). u-route `D,H` use `n_ν=(−1,0,0,0)` per the Eulerian tetrad.
- **`B=★F·n` (DGREMFieldStrength):** uses the 4D Hodge with `ϵ_{0123}=+1` ⇒ `B=−curl(A)` (proven in flat Minkowski, Paper Reconciliation Report). This orientation enters `D^{0̂}=−ϵB` (122) and `H^{0̂}=½ϵE` (124) and the `ϵ`-bilinears (135)/(136).
- **The mismatch:** CAS, Schwarzschild —
  - `D^{0̂}_{r̂}`: FromEB `=+2√(r−2M)/r^{3/2}`, FromU `=−2√(r−2M)/r^{3/2}` → **sign**.
  - `ρ_{0̂}`: bilinear `=−1/r²`, geometric `=−α²/r²` → factor **`α²`**.
  - `∂_i(√γD^{0̂i})`: FromEB `=√(r−2M)sinθ/√r`; FromU `=−√(r−2M)sinθ/√r·…` matching `√γρ_geo` exactly.
- **Earliest source:** the **Levi-Civita orientation `ϵ_{0123}=+1`** applied to the field route (Hodge `B` → constitutive `ϵ`-relations (122)/(124) → bilinears), inconsistent with the `ϵ`-free u-route. This is the **same orientation root cause** as `(117c)`/`(120)`.

---

## 8. Residual Root-Cause Analysis (PROVEN)

Decisive CAS results, Schwarzschild, `0<θ<π`:

| Test | Quantities | Result |
|---|---|---|
| `(77)` with **FromU D** + **geometric ρ** | u-route / ω-quadratic | **residual = 0 (exact)** ✅ |
| `(78)` with **FromU H** + **geometric s** | u-route / ω-quadratic | **residual = 0 (exact), all field labels** ✅ |
| `(77)` with FromEB D + bilinear ρ (pipeline) | field route | `2(r−M)sinθ/√(r(r−2M))` = kernel ✗ |
| `(78)` with FromEB H + bilinear s/j (pipeline) | field route | kernel residual ✗ |
| `(89)` | — | `= ∂_k(√γ j^k) = div of (78)` (structural identity) |
| `(83)` | — | inherits `(77)+(78)` |

Per-equation classification (A constitutive / B Sparling / C charge-current / D matter / E spec / F O22 / G O25 / H verification):

| Eq | Root | Earliest source |
|---|---|---|
| (77) | **A+B+C combined: Levi-Civita orientation in the field route** | `B=★F·n` (`ϵ_{0123}=+1`) → `D^{0̂}=−ϵB` (122, DGREMConstitutive) and bilinear `ρ` (134, DGREMSparling) |
| (78) | same (via FromEB `H` (125) + field-route `j=αs`) | DGREMConstitutive (124)/(125) + DGREMSparling (136)/(137) |
| (89) | inherited (`=div(78)`) | as (78) |
| (83) | inherited (`(77)+(78)`) | as above |
| **Not** E/F/G/H | — | formulas verbatim & O22≡O25 (§5); residuals exact (not verification artifacts) |

**The constraints are correct (close with the geometric route); the field-route source quantities are orientation-inconsistent with them.**

---

## 9. Phase-3 Stability Assessment

The orientation inconsistency in the field route lives in **frozen** modules: `DGREMFieldStrength` (Hodge orientation), `DGREMConstitutive` (the `ϵ`-relations (122)/(124)), `DGREMSparling` (the `ϵ`-bilinears (135)/(136)), and `DGREMFields` (route default `FromEB`).

Scope/impact of reconciliation (assessment only — **no fix proposed**):

- **Minimal, frozen-formula-preserving (routing).** The constraint-satisfying **geometric quantities already exist** in the frozen modules: FromU `D,H` (`DGREMNesterWitten`) and the ω-quadratic `ρ,s` (`DGREMSparlingForm`). The four failing equations close exactly with them (§8). Consuming these for the source/constraint sector is a **consumption/wiring choice in the Phase-4 assembly**, not a change to any frozen formula. It does not disturb the already-passing `(116)`,`(120)`,`(117a–c)`,`(119)` (which use `E,B,A`, not the source route), so the Phase-2/Phase-3 baselines and the Phase-4 `(117c)`/`(120)` fixes remain intact. **Local; minimal; keeps Phase 1–3 consistent.**
- **Drastic, formula-level (re-orientation).** Making the field route orientation-consistent (flipping `ϵ_{0123}` / the signs in `B`,`D^{0̂}`,`H^{0̂}` and the bilinears) touches **frozen Phase-2/3 foundational modules**, ripples through every field, and **conflicts with the Phase-4 `(117c)`/`(120)` fixes** (which were derived under `ϵ_{0123}=+1`). **Global; high-impact; not minimal; would re-open already-closed equations.**

Therefore: a **minimal** reconciliation that keeps the frozen modules consistent is available (use the existing geometric/u-route source quantities); the frozen *formulas* need no change. No drastic rewrite of Phase 3 is required. (Decision/implementation deferred — outside this audit.)

---

## 10. Conclusions

1. The remaining failures `(77)`,`(78)`,`(89)`,`(83)` are **genuine**, in the source/charge sector, and reduce to one root via `(89)=div(78)` and `(83)=(77)+(78)`.
2. **PROVEN:** the constraints close **exactly** with the **geometric** (Nester–Witten u-route `D,H` + ω-quadratic Sparling `ρ,s`) quantities. The GR/constraint specification is consistent.
3. The pipeline uses the **field route** (FromEB constitutive `D,H` + field-bilinear `ρ,s`), which differs from the geometric route by a **sign** in `D^{0̂}` and a factor **`α²`** in `ρ_{0̂}`.
4. The earliest source is the **Levi-Civita orientation `ϵ_{0123}=+1`** in the field route (`B=★F·n=−curl` → constitutive `ϵ`-relations (122)/(124) → bilinears) — the **same root cause** as the already-fixed `(117c)`/`(120)`, now in the **frozen** source sector.
5. All source-sector **formulas are transcribed verbatim** from O22; **O22 and O25 are mutually consistent**; the residuals are **not** verification artifacts.
6. A **minimal**, frozen-formula-preserving reconciliation exists (consume the existing geometric/u-route source quantities); the formula-level re-orientation alternative is drastic and conflicts with the Phase-4 fixes.

## FINAL VERDICT

# SPECIFICATION CONSISTENT / IMPLEMENTATION INCONSISTENT

The mathematical specification (the constraints `(77)`,`(78)`,`(89)`,`(83)`, the Sparling equation, and the Nester–Witten u-route) is **self-consistent**: I proved that `(77)` and `(78)` vanish exactly for Schwarzschild when evaluated with the geometric (u-route `D,H` + ω-quadratic `ρ,s`) quantities, and `(89)`/`(83)` follow. O22 and O25 are mutually consistent, and every source-sector formula is implemented verbatim.

The **implementation is inconsistent**: the Phase-4 assembly consumes the **field route** (FromEB constitutive `D,H` and field-bilinear `ρ,s`), which carries the DGREM **Levi-Civita orientation `ϵ_{0123}=+1`** and therefore disagrees with the geometric route (`D^{0̂}` by a sign, `ρ_{0̂}` by `α²`) — the same orientation inconsistency already identified for `(117c)`/`(120)`, now resident in the **frozen** Phase-2/Phase-3 source sector.

**Module-change assessment:** **no drastic Phase-3 change is required.** A minimal reconciliation that keeps Phase 1–3 consistent is available because the constraint-satisfying geometric quantities are already produced by the frozen modules (`DGREMNesterWitten`, `DGREMSparlingForm`); reconciling is a consumption/routing decision in the Phase-4 assembly, not a frozen-formula edit. The alternative formula-level re-orientation would be drastic and would conflict with the accepted Phase-4 `(117c)`/`(120)` corrections.

*No file was modified, no fix implemented, no patch generated. This audit is the deliverable.*
