# DGREM Geometric vs Constitutive Consistency Audit

**Type:** Investigation only. No code modified, no patch, no fix. Question: are the geometric (Nester–Witten/Sparling) route and the constitutive (`E,B→D,H`) route mathematically equivalent — in the papers and in the frozen implementation?
**Authorities:** O22, O25/B25 (read directly), v1.0 Definitions, Resolution Report, Paper Reconciliation, Specification Reconciliation, the Phase-4 audits; frozen modules `DGREMConstitutive.wl`, `DGREMSparling.wl`, `DGREMNesterWitten.wl`, `DGREMSpinConnection.wl`, `DGREMFieldStrength.wl`, `DGREMCharges.wl` (read, not modified).
**Method:** runtime-first; both routes replicated in an independent CAS for Schwarzschild, reproducing the kernel residuals exactly.

---

## 1. Executive Summary

**The papers intend the two routes to produce the SAME quantities** (answer **A**, not B/C): O22 and O25 define `D,H` (and `ρ,s`) **geometrically first** (from the Nester–Witten form `U`/`★u` and the Sparling form `t`), then introduce the constitutive relations as a **re-expression/closure** of those same objects in terms of `E,B` — not as an independent or approximate theory. Equivalence is therefore **required**, not optional.

**The frozen implementation violates that equivalence, and the first divergence is exact and isolated.** Tracing both chains for Schwarzschild:

> `E^{α̂}{}_{î}` is **identical** in both routes; the spatial `D^{k̂}{}_{î}` (constitutive (123), no `ϵ`) **agrees** (both zero); but **`D^{0̂}{}_{î}` is exactly sign-flipped**: `D^{0̂}_{FromEB} = −D^{0̂}_{FromU}`. CAS: FromU `= [−2√(r−2M)/r^{3/2}, −cosθ/(r sinθ), 0]`, FromEB `= [+2√(r−2M)/r^{3/2}, +cosθ/(r sinθ), 0]`.

The earliest divergence is the **ε-dependent constitutive relation `D^{0̂}=−ϵ_{îĵk̂}B^{ĵk̂}` (O22 (122))**, which inherits the orientation of `B=★F·n` (computed with the Hodge dual at `ϵ_{0123}=+1`, giving `B=−curl(A)`), whereas the geometric `D^{0̂}=−(★u)·n` is built from the spin connection `ω` and uses **no `ϵ`** (orientation-clean). Downstream, `ρ_{0̂}` differs by a factor `α²` (`−1/r²` vs geometric `−α²/r²`), which is the propagation of the `D^{0̂}` sign through the bilinear `(134)`.

**Typo check:** O22, O25/B25, and the v1.0 specification all state the **same** constitutive formula `D^{0̂}=−ϵB` (122) — there is **no inter-source disagreement in the constitutive relations themselves**. The divergence is therefore **not** a constitutive-formula typo; it is the **Levi-Civita / Hodge orientation** (`ϵ_{0123}`) entering through `B`, the **same root cause** already identified for `(117c)`/`(120)`.

**Evidence-based conclusion:** the papers are internally consistent and intend route equivalence; the **implementation's field route deviates** because `B=★F·n` carries the `ϵ_{0123}=+1` orientation, which the geometric `★u` route does not. This is an **implementation/convention (orientation) issue in the translation from the papers**, *not* an intended route difference, and *not* (on present evidence) a typo in the papers' constitutive equations.

**FINAL CONCLUSION: YES — proven.** The geometric and constitutive routes are intended to produce the same physical quantities.

---

## 2. Paper Logic Reconstruction

**O22 ordering (geometric first):** (64) Nester–Witten form `u_a`; (66)–(67) Sparling form `t_a`; (68) Sparling equation `du_a=t_a+κT_a` (≡ Einstein); (73) **define** `H_a^μ=u_a^{μν}n_ν`, `D_a^μ=−(★u_a)^{μν}n_ν`; (76) projections `ρ_a=n_μt^μ_a`, `s^i_a=γ^i_μt^μ_a`; (77),(78),(83),(89) **derived** from these. The constitutive relations (122)–(129) appear **afterward** (§VI C, "the system is **closed** by the constitutive relations"), as the algebraic relationship between `(E,B)` and `(D,H)` for the torsion-free connection.

**O25/B25 ordering (same):** (7)–(9) `F`, `E`, `B` from the tetrad `A`; (11) Nester–Witten `U`; (16) Einstein equations in Maxwell form; (17)–(18) **define** `H=n·U`, `D=n·★U`; (19)–(20) constitutive relations stated **after**.

So in both papers `D,H` (and `ρ,s`) are **primary geometric objects**; the constitutive machinery is a later **re-expression**. The Maxwell-like equations `(77),(78),(83),(89)` are derived from the geometric definitions and are therefore **u-route identities**. This is the basis for answer **A** (§6,§7).

---

## 3. Geometric Route (chain, with sources)

`A → F=dA → ω → ★u/U → D,H → ρ,s`

| Stage | Paper | Specification | Implementation | Value (Schw., CAS) |
|---|---|---|---|---|
| `A` | (98)–(106) | §5 | DGREMTetrad `SpatialBlock`/`ADown` | `diag(α,1/α,r,r sinθ)` |
| `F=dA` | (108) | §7 | DGREMFieldStrength `FDown` | `∂A` |
| `ω` | (109)+(110) | §6 | DGREMSpinConnection `Omega` (commutation→Ricci) | from `F` |
| `★u_a` | (93) — **from `ω` only, no `ϵ`** | §8 | DGREMNesterWitten `DualU` = `ω^{[bc]}_a+δ V−…` | from `ω` |
| `D=−★u·n`, `H=u·n` | (73) | §8 | DGREMNesterWitten `"D","H"` (FromU) | `D^{0̂}=[−2√(r−2M)/r^{3/2},−cosθ/(r sinθ),0]` |
| `ρ=−t^{0̂}`, `s=t^{î}` | (76)+(133) | §9 | DGREMSparlingForm (ω-quadratic) | `ρ_{0̂}=−α²/r²` |

Closes `(77),(78),(89),(83)` **exactly** (CAS-proven; `(89)=div(78)`, `(83)=(77)+(78)`).

---

## 4. Constitutive Route (chain, with sources)

`A → F=dA → E,B → D,H → ρ,s`

| Stage | Paper | Specification | Implementation | Value (Schw., CAS) |
|---|---|---|---|---|
| `A`,`F` | as above | as above | as above | same |
| `E=F·n` | (114) | §7 | DGREMFieldStrength `"E"` | `E^{0̂}_{r̂}=M/(r^{3/2}√(r−2M))` |
| `B=★F·n` | (8)/(114) — **Hodge dual, `ϵ_{0123}=+1`** | §7/§2.4 | DGREMFieldStrength `"B"` (`★F·n`) | `B=−curl(A)` (orientation) |
| `D^{0̂}=−ϵB` (122), `D^{k̂}` (123) | (122)–(123) | §10/§12.5 | DGREMConstitutive `"D"` (FromEB) | `D^{0̂}=[+2√(r−2M)/r^{3/2},+cosθ/(r sinθ),0]` |
| `H` (124)–(125) | (124)–(125) | §10 | DGREMConstitutive `"H"` | per (125) |
| `ρ,s` (134)–(137) | (134)–(137) | §9 | DGREMSparling bilinears | `ρ_{0̂}=−1/r²` |

Fails `(77),(78),(89),(83)` (kernel + CAS).

---

## 5. First Point of Divergence

Stage-by-stage agreement (CAS, Schwarzschild, `0<θ<π`):

| Quantity | FromU (geometric) | FromEB (constitutive) | Agree? |
|---|---|---|---|
| `E^{α̂}{}_{î}` | (shared) `E^{0̂}_{r̂}=M/(r^{3/2}√(r−2M))` | identical | **YES** |
| `D^{k̂}{}_{î}` (field labels 1,2,3; rel. (123), no `ϵ`) | `0` | `0` | **YES** |
| **`D^{0̂}{}_{î}`** (rel. (122), `−ϵB`) | `[−2√(r−2M)/r^{3/2}, −cosθ/(r sinθ), 0]` | `[+2√(r−2M)/r^{3/2}, +cosθ/(r sinθ), 0]` | **NO — exact sign flip** |
| `ρ_{0̂}` (downstream) | `−α²/r²` | `−1/r²` | **NO — factor `α²`** |

**Earliest divergence:**
- **Object:** `D^{0̂}{}_{î}` (and equally `H` via the `ϵ`-terms (124)/(125)); `D^{0̂}_{FromEB}=−D^{0̂}_{FromU}`.
- **Equation:** O22 **(122)** `D^{0̂}=−ϵ_{îĵk̂}B^{ĵk̂}` vs O22 **(73)** `D=−(★u)·n`.
- **Paper source:** O22 §VI C (122) / §V (73); the orientation enters via `B=★F·n` (O22 (114)/(8)) computed at `ϵ_{0123}=+1`.
- **Specification source:** v1.0 §10/§12.5 (122); §2.4/§4.1 Hodge.
- **Implementation source:** `DGREMConstitutive.wl` `dBlock` `a==1` branch (`−Σ ϵ B`) consuming `DGREMFieldStrength.wl` `B=★F·n`; the geometric side is `DGREMNesterWitten.wl` `DualU` (from `ω`, no `ϵ`).

**Why here:** the geometric `★u` is built from `ω` with **no Levi-Civita object**, so it is orientation-clean and correct. The constitutive `D^{0̂}=−ϵB` carries the `ϵ_{0123}=+1` orientation through `B`, producing the opposite sign. `D^{k̂}` (123, no `ϵ`) agrees, and `E` agrees — confirming the divergence is exactly at the `ϵ`-dependent step. This is the **same Levi-Civita/Hodge orientation** root as `(117c)`/`(120)`.

---

## 6. Equivalence Claims in O22

| Quantity | Geometric claim | Constitutive claim | Relationship claimed |
|---|---|---|---|
| `D,H` | (73) `H=u·n`, `D=−★u·n` | (122)–(125) | **Identical** — (122)–(129) derived by inverting (93)/(95)/(110)/(113); "the system is closed by the constitutive relations" (§VI C) |
| `ρ,s` | (76)+(133) `ρ=n·t`, `s=γ·t` | (134)–(137) | **Identical on the constraint surface** — O22 §V D: "(134),(135) are constraints among independently evolved variables" |
| `j` | (79) `j^k=αs^k−β^kρ` | same operator | identical (uses `s,ρ`) |
| `q` | — | (B25 (25)) `q=√γρ` (diagnostic) | `√γ×` core `ρ` |

O22 thus claims **(A) exact equivalence** for `D,H`; **on-shell equivalence** for `ρ,s` (→ exact for Schwarzschild). No "approximate/auxiliary" status is assigned to the constitutive route — it is a re-expression of the geometric objects.

---

## 7. Equivalence Claims in O25 / B25

(7)–(9) define `F,E,B`; (11) defines `U`; (17)–(18) **define** `H=n·U`, `D=n·★U` (geometric); (19)–(20) state the constitutive relations as identities relating those same `D,H` to `E,B`. B25 presents no independent/approximate constitutive theory; `D,H` are the geometric `U`-projections, with (19)–(20) the closure. So O25 also asserts **(A) exact equivalence**, consistent with O22.

---

## 8. Specification Consistency (typo check)

| Relation | O22 | O25/B25 | v1.0 spec | Implementation | Same? |
|---|---|---|---|---|---|
| `D^{0̂}=−ϵ_{îĵk̂}B^{ĵk̂}` (122) | (122) | (not restated; uses (19)/(20)) | §10/§12.5 (122) | DGREMConstitutive verbatim | **YES (no disagreement)** |
| `D^{k̂}=−½(E+E^T)+δ trE` (123) | (123) | — | §10 | verbatim | YES |
| `H^{0̂}=½ϵE` (124), `H^{k̂}` (125) | (124)/(125) | (19) | §10 (125 frozen `−ϵE^{0̂}`) | verbatim | YES |
| `E^{ĵ}{}_{k̂}` (127) | (127) `−½` (typo) | (20) `−½` (same typo) | §10 **corrected `+½`** | corrected | spec corrects a *known shared* O22→B25 typo (Resolution Report C2) |
| `ρ,s` (134)–(137) | (134)–(137) | (25)–(28) | §9 | verbatim | YES |

**The constitutive relations themselves are stated identically across O22, O25, and the spec** (the only documented prior typo is the `(127)` trace coefficient, already corrected, and unrelated to the `D^{0̂}` sign). Therefore the route divergence is **not** explained by a constitutive-equation typo. (The previously documented orientation discrepancy is in the **Hodge/Levi-Civita** convention feeding `B`, per `DGREM_Paper_Reconciliation_Report.md`, not in the constitutive formulas.)

---

## 9. Runtime Reconciliation

How can the geometric route satisfy `(77),(78),(89),(83)` while the constitutive route does not, if the papers intend equivalence? The four logically possible causes and the evidence:

1. **Papers inconsistent / routes not intended equivalent** — **refuted.** §6,§7 show both papers define `D,H,ρ,s` geometrically and present the constitutive relations as a re-expression; equivalence is required.
2. **Specification differs from papers** — **partially, but not here.** The spec carries the documented Levi-Civita orientation issue (`ϵ_{0123}=+1` Hodge with copied paper forms), already identified for `(117c)`/`(120)`; the **constitutive formulas** match the papers exactly (§8).
3. **Implementation differs from papers** — **SUPPORTED.** The implementation computes `B=★F·n` with `ϵ_{0123}=+1` (`B=−curl`), and `D^{0̂}=−ϵB` (122) then yields `D^{0̂}_{FromEB}=−D^{0̂}_{FromU}`. The geometric `★u` route (no `ϵ`) is orientation-clean and satisfies the constraints. So the **field route deviates from the geometric route by the Levi-Civita/Hodge orientation** — the cause is the orientation in the translation `A→F→B`, propagated into the `ϵ`-dependent constitutive relations.
4. **Routes not equivalent by design** — **refuted** (same as 1).

**Supported conclusion:** the divergence is an **implementation/convention (Levi-Civita/Hodge orientation) issue** in the field route's `D^{0̂}` (and `H`), inherited from `B=★F·n` at `ϵ_{0123}=+1`. The geometric route is correct; the field route does not reproduce it. This is the same single root cause as `(117c)`/`(120)`. It is **not** a paper inconsistency and **not** (on present evidence) a constitutive-formula typo — exactly the narrow, defensible conclusion the evidence supports.

---

## 10. Evidence-Based Conclusion

- The papers (O22, O25) **define the geometric `D,H,ρ,s` first** and present the constitutive `(E,B→D,H)` machinery as a **re-expression** of the same objects → **equivalence is intended** (A), proven by citation (§6,§7).
- The implementation's two routes **first diverge at `D^{0̂}`** (O22 (122)), where `D^{0̂}_{FromEB}=−D^{0̂}_{FromU}` exactly (CAS), with `E` and `D^{k̂}` agreeing — isolating the cause to the **`ϵ`-dependent step** and the orientation of `B=★F·n` (`ϵ_{0123}=+1`).
- The constitutive **formulas are identical** across O22/O25/spec (§8); the divergence is **not** a constitutive typo but the **Levi-Civita/Hodge orientation** (same root as `(117c)`/`(120)`).
- Therefore the geometric route satisfying the constraints while the field route does not is explained by **the implementation's field route differing from the papers via the orientation** — not by any intended route inequivalence.

## FINAL CONCLUSION

# YES — proven

The geometric and constitutive routes are **intended to produce the same physical quantities**. O22 (73)/(76)/(122)–(137) and O25 (17)–(20) define `D,H,ρ,s` geometrically and present the constitutive relations as a re-expression (exact for `D,H`; on-shell for `ρ,s`, hence exact for Schwarzschild). The observed runtime divergence is therefore a **genuine inconsistency in the implementation's field route**, localized to the first point of disagreement — `D^{0̂}` via the `ϵ`-dependent relation (122) — and traced to the **Levi-Civita/Hodge orientation** (`ϵ_{0123}=+1`) carried by `B=★F·n`, the same root cause as `(117c)`/`(120)`. It is **not** an intended route difference and **not**, on present evidence, a typo in the papers' constitutive equations.

*No file was modified, no fix implemented, no patch proposed. This audit is the deliverable.*
