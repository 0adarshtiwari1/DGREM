# DGREM Phase 4 — Route-Equivalence Decision Audit

**Type:** Mathematical + architectural decision audit. **No code modified, no patch, no fix implemented.** Continues the completed Source-Sector Consistency Audit. Stops after: route-equivalence verdict, divergence localization, candidate remediations, recommended remediation, and USER DECISION REQUIRED.
**Carried (not re-derived):** the geometric (Nester–Witten u-route `D,H` + ω-quadratic Sparling `ρ,s`) closes `(77)` and `(78)` exactly for Schwarzschild (CAS-proven); `(89)=div(78)`; `(83)=(77)+(78)`; the field route (FromEB constitutive `D,H` + field-bilinear `ρ,s`) does not; O22≡O25 on the formulas.

---

## Phase A — Route Equivalence Investigation

### QUESTION 1 — Should the geometric and field/constitutive routes be mathematically identical?

**Answer: YES — equivalence IS claimed.** For `D,H` it is **exact (off-shell) equality** (the constitutive relations are the algebraic re-expression of the same geometric projections via the torsion-free connection); for `ρ,s` it is **on-shell / constraint-surface equivalence** (the field bilinears equal the ω-quadratic Sparling projection on the constraint surface). For Schwarzschild (a vacuum solution, on the constraint surface) **both reduce to exact equality.** Therefore the observed divergence is **not** an expected or acceptable route difference — it is **evidence of an inconsistency**.

| Quantity | Owning eqs | Geometric definition | Field definition | Claimed relationship | Source proving the claim |
|---|---|---|---|---|---|
| `D^{α̂}{}_{î}` | (73),(122)–(123) | `D_a^μ=−(★u_a)^{μν}n_ν` (O22 (73); from `ω`/`★u`, eq (93)) | `D^{0̂}=−ϵB` (122), `D^{k̂}=−½(E+E^T)+δ trE` (123) | **A. Exact equality** (constitutive = u-projection, eliminated via the connection) | O22: (93)+(95)+(110)+(113); v1.0 §10 ("close the system… from O22 (95),(110)"); Arch §5.10 ("the primary 'Python route' for obtaining D,H") |
| `H^{α̂}{}_{î}` | (73),(124)–(125) | `H_a^μ=u_a^{μν}n_ν` (O22 (73)) | `H^{0̂}=½ϵE` (124), `H^{k̂}=−B^T+½δ trB−ϵE^{0̂}` (125) | **A. Exact equality** | same as `D` |
| `ρ_{α̂}` | (76),(133),(134)–(135) | `ρ_a=n_μ t^μ_a=−t^{0̂}_a`, `t` from (132)–(133) (ω-quadratic) | `ρ_{0̂}=−½(E·D+B·H)` (134), `ρ_{î}=−ϵBD` (135) | **B. On-shell equivalence** (→ exact on the constraint surface) | O22 §V D: "(134),(135) are constraints among independently evolved variables"; DGREMSparlingInvariantCheck note (frozen) |
| `s^{î}{}_{α̂}` | (76),(133),(136)–(137) | `s^i_a=γ^i_μ t^μ_a=t^{î}_a` | `s^{î}{}_{0̂}=−ϵEH` (136), `s^{î}{}_{ĵ}` (137) | **B. On-shell equivalence** | O22 §V D; frozen InvariantCheck |
| `j^k_{α̂}` | (79) | `αs^k−β^kρ` on geometric `s,ρ` | `αs^k−β^kρ` on field `s,ρ` | **identical operator**; equals iff `s,ρ` equal | O22 (79); DGREMCharges |
| `q_{α̂}` | (25)/O25 | — | `q_{α̂}=√γρ_{α̂}` | diagnostic `√γ×`core `ρ` | O25/B25 (25); v1.0 §11.2 |
| `t^{γ̂}{}_{α̂}` | (132)–(133) | ω-quadratic pseudotensor (the geometric source) | field-bilinear (134)–(137) is its claimed field form | **B. on-shell projection equality** | O22 (132)–(137) |

**Demonstration (not inference):** the constitutive relations (122)–(129) are obtained in O22 by inverting the connection relations (93)/(95)/(110)/(113) — i.e. they *are* the geometric `D,H` rewritten in terms of `E,B`. Hence exact equality is the claim, and the CAS-proven divergence (`D^{0̂}_{FromEB}=−D^{0̂}_{FromU}`; `ρ_{0̂}^{bil}=−1/r²` vs `−α²/r²`) is a genuine inconsistency, not an expected route difference.

---

## Phase B — Route Divergence Localization

Both routes share `A → F=dA → E=F·n`. They split at the Hodge/connection step:

- **Geometric (u-route):** `A → F → ω` (commutation (109)+Ricci (110)) `→ ★u` (eq (93), **built from `ω` only; no `ϵ`, no Hodge**) `→ D=−★u·n, H=u·n`.
- **Field route:** `A → F → B=★F·n` (**4D Hodge dual with `ϵ_{0123}=+1`** ⇒ `B=−curl(A)`) `→ D,H` via constitutive (122)–(125), where `D^{0̂}=−ϵB` and `H^{0̂}=½ϵE` carry the 3D `ϵ`.

### Divergence table (Schwarzschild, CAS)

| Step | Geometric (u-route) | Field route | First difference |
|---|---|---|---|
| `E=F·n` | (n/a; `E` shared) | `E^{0̂}_{r̂}=M/(r^{3/2}√(r−2M))` | none (E identical) |
| Hodge | `★u` from `ω` (no `ϵ`) | `B=★F·n`, `ϵ_{0123}=+1` ⇒ `B=−curl(A)` | **Hodge / Levi-Civita orientation** |
| `D^{0̂}` | `D^{0̂}_{r̂}=−2√(r−2M)/r^{3/2}` | `D^{0̂}_{r̂}=−ϵB=+2√(r−2M)/r^{3/2}` | **SIGN** (122 inherits B orientation) |
| `D^{k̂}` (123) | (zero for Schw.) | (zero) | none (123 has no `ϵ`) |
| `H^{0̂}` (124) | from `u` | `½ϵE` | sign (same orientation root) |
| `ρ_{0̂}` | `−t^{0̂}_{0̂}=−α²/r²` | `−½(E·D+B·H)=−1/r²` | **factor `α²`** (downstream of `D^{0̂}` sign: flipping `D^{0̂}` gives `−½(−2M/r³+B·H)=−α²/r²`, CAS-verified) |
| Constraint `(77)` | residual `0` | residual `2(r−M)sinθ/√(r(r−2M))` | **fails** |

**Earliest divergence:** the **Levi-Civita / Hodge orientation `ϵ_{0123}=+1`** at `B=★F·n` (O22 (114)/(8)), propagating through `D^{0̂}=−ϵB` (122) and `H^{0̂}=½ϵE` (124) [and the `ϵ`-bilinears (135),(136), and the `−ϵE^{0̂}` term in (125)]. Divergence type: **sign / Hodge convention / Levi-Civita orientation** — the **same root cause** as the already-fixed `(117c)`/`(120)`. The u-route is orientation-clean (no `ϵ`) and therefore correct; the field route carries the orientation and is wrong.

---

## Phase C — Fix Candidates

| # | Description | Files affected | Eqs affected | Architecture | Ph1 | Ph2 | Ph3 | Ph4 | Risk |
|---|---|---|---|---|---|---|---|---|---|
| **C0** | **No change**; document that the field-bilinear/FromEB route is diagnostic-only and the constraints are validated via the geometric route separately | docs only | none | none | — | — | — | — | **LOW** (but kernel `(77)/(78)/(89)/(83)` stay red) |
| **C1** | **Routing**: have the Phase-4 source/constraint assembly consume the **geometric** quantities (FromU `D,H` from `DGREMNesterWitten`; ω-quadratic `ρ,s` from `DGREMSparlingForm`) for `(77),(78),(89),(83)` | `DGREMMaxwellSystem.wl`, `DGREMConstraints.wl` (consumption only) | (77),(78),(89),(83) | consumes different (already-frozen) objects; introduces dual-route in the source sector | none | none | none | re-wire inputs | **LOW–MED** (proven to close all four; no frozen formula touched; preserves `(117c)/(120)` fixes) |
| **C2** | **Global orientation fix**: adopt `ϵ_{0123}=−1` (papers' orientation) in the frozen Hodge ⇒ `B=+curl`, `D^{0̂}` matches u-route; **revert** the Phase-4 `(117c)` sign patch (now native) | `DGREMFieldStrength.wl` (Hodge), + revert `(117c)` in `DGREMConstraints.wl`; keep `(120)` tensor fix | (117c),(77),(78),(89),(83) | foundational orientation change | none | **Hodge change** | ripples to all fields | revert `(117c)` patch | **HIGH** (unfreezes Phase 2; reopens already-closed `(117c)`; broad ripple) |
| **C3** | **Localized frozen sign fix**: flip the `ϵ`-term signs in the constitutive `D^{0̂}` (122), `H^{0̂}` (124), the `−ϵE^{0̂}` term in (125), and the `ϵ`-bilinears (135),(136), so the field route matches the geometric | `DGREMConstitutive.wl`, `DGREMSparling.wl` (frozen) | (77),(78),(89),(83) | field route corrected in place | none | none | **frozen formula edits** | none | **MED–HIGH** (frozen Phase-3 edits; multiple `ϵ`-terms; completeness for spatial `(78)` labels not fully proven) |

---

## Phase D — Recommended Fix

**Recommended: C1 (routing — consume the geometric/u-route source quantities in the Phase-4 source/constraint sector).**

**Why preferred:**
- It is the **only candidate proven to close all four equations** (`(77)`,`(78)` exact by CAS; `(89)=div(78)`; `(83)=(77)+(78)`).
- It **touches no frozen formula** — the geometric quantities are already produced by frozen `DGREMNesterWitten` (FromU `D,H`) and `DGREMSparlingForm` (ω-quadratic `ρ,s`); only the Phase-4 *consumption wiring* changes.
- It **does not disturb** the already-passing `(116)`,`(120)`,`(117a–c)`,`(119)` (which use `E,B,A`, not the source route) **nor the accepted Phase-4 `(117c)`/`(120)` fixes**.
- Lowest risk that still turns the kernel green for the source sector.

**Why alternatives are rejected:**
- **C0** leaves `(77)/(78)/(89)/(83)` failing — does not resolve the verification.
- **C2** is the most "root-correct" (unifies the single Levi-Civita orientation), but **unfreezes Phase 2** (the Hodge dual), **reopens `(117c)`** (the patch must be reverted), and ripples through every field — HIGH risk; reserved for a deliberate global re-orientation decision.
- **C3** edits frozen Phase-3 formulas across several `ϵ`-terms; the spatial-`(78)` completeness is not fully proven, and it duplicates the `(117c)`-style patch in a frozen module — higher risk than C1 for no proven advantage.

**Expected effect on equations (under C1):**
- `(77)` → `0` (proven), `(78)` → `0` (proven, all labels), `(89)` → `0` (`=div(78)`), `(83)` → `{0,0,0,0}` (`=(77)+(78)`).

**Expected effect on spacetimes:**
- **Schwarzschild** (true vacuum): all four close (proven).
- **Kerr** (true vacuum, non-diagonal tetrad): expected to close — the u-route is geometric and the frame conversion already handles non-diagonal tetrads (CAS-confirmed `AUpSpatial·SpatialBlock=I` for Kerr); **unverified** pending a Kerr run.
- **FLRW** (`T=0`, **off-shell** / not a vacuum solution): residuals remain the Einstein/Friedmann content — **expected nonzero**, a verification-harness artifact, not a target; a genuine `tr D≠0` *vacuum* slicing is the proper exerciser.

**Expected effect on verification baselines:**
- **Phase 2 verification:** unchanged (C1 touches no Phase-2 module).
- **Phase 3 verification:** unchanged (C1 touches no Phase-3 formula; the geometric quantities consumed are existing frozen outputs).

---

## USER DECISION REQUIRED

The following must be decided before any implementation:

1. **Routing-only (C1) vs formula-level orientation fix (C2/C3)?** C1 closes the source sector with no frozen change; C2/C3 address the root Levi-Civita orientation but require unfreezing Phase 2/3.
2. **Unfreeze Phase 1–3?** C1 needs no unfreeze. C2 (Hodge, Phase 2) and C3 (constitutive/Sparling, Phase 3) do.
3. **Global orientation unification?** The single root cause (`ϵ_{0123}=+1`) underlies both the Bianchi sector (`(117c)/(120)`, patched in Phase 4) and the source sector (`(77)/(78)/(89)/(83)`). Do you want a one-time global re-orientation (C2) — which would let the `(117c)` patch be removed — accepting the broad ripple and the reopening of already-closed equations? Or keep the localized-patch strategy (C1)?
4. **Dual-route support / API exposure?** C1 introduces a dual representation in the source sector (constraints consume the u-route; the FromEB field route remains exposed as diagnostics). Keep both routes exposed, or consolidate on one? Should the FromEB/field-bilinear route be re-labeled "diagnostic, not constraint-satisfying under `ϵ_{0123}=+1`"?
5. **Reconcile with the Phase-4 `(117c)`/`(120)` fixes.** If C2 is chosen, those Phase-4 corrections must be reverted/re-derived under `ϵ_{0123}=−1`. Confirm whether unifying the orientation (and thus reworking the accepted Phase-4 patches) is desired.
6. **Goal: symbolic verification only, or numerical-evolution preparation?** D is the *primary evolved variable*; the "correct route for D" differs between a symbolic constraint check (where the u-route is the geometric truth) and a numerical scheme (where D is evolved and the constitutive closes E,H). This affects whether C1's source-sector reroute is the end state or a verification-only measure.
7. **Acceptance gate.** Confirm that a kernel re-run on Schwarzschild **and** a genuine vacuum `tr D≠0` case (not FLRW) is the required acceptance gate before the source sector is declared closed.

*No file was modified, no fix implemented, no patch generated. Awaiting your decision on the above before any code change.*
