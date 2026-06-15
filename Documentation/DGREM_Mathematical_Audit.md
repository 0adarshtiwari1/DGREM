# DGREM Specification Audit

Audit of `DGREM_Mathematical_Definitions.md`. Findings only; no rewrite, no summary, no new mathematics. Internal-consistency findings are derived from the document itself. Items marked **(Requires verification)** depend on the original papers (O22 PRD 105 124038; B25 PRL 135 101401), which were not accessible in this environment (network disabled).

---

## §2.4 Hodge dual
- **Severity:** Major
- **Description:** The Hodge-dual component formula `(★A) = ε A^{a1…ap}` omits the customary `1/p!` factor.
- **Justification:** §2.1 (wedge) and §2.3 (d) explicitly flag the GR factorial-absorbing shorthand, but §2.4 does not, so the missing factor reads as an error rather than a convention.
- **Action:** Verify against O22 (A25) whether `1/p!` is absorbed; if not, restore it.

## §2.5 Covariant exterior derivative
- **Severity:** Minor
- **Description:** The summation dummy `i` in `ω^a_i ∧ T^{i…}` is a generic contraction index, but §1.1 reserves `i` for spatial coordinate indices (1–3).
- **Justification:** Reusing a reserved family letter as a 0–3 generic dummy violates the document's own master index table.
- **Action:** Re-letter the dummy to an early-Latin generic index.

## §2.9 Field-collection products
- **Severity:** Major
- **Description:** The colon product `(A:B)_î = A^k̂_α̂ B^α̂_î` has an unbalanced free index (RHS leaves both `k̂` and `î` free; LHS has only `î`), and its "see §17 for the index-balance caveat" points to no actual §17 entry.
- **Justification:** A definition that does not balance indices is unusable as written, and the promised reconciliation is absent.
- **Action:** Add the missing §17 entry resolving the colon-product index balance (or mark the definition as schematic and defer to the explicit currents).

- **Severity:** Major
- **Description:** The cross-product prose says "per field label `α̂`" but the formula sums over `α̂`.
- **Justification:** Prose and formula disagree on whether the field label is free or contracted; usage in §11.2 (26) sums it, so the prose is wrong.
- **Action:** Correct the prose to match the summed-label formula actually used downstream.

## §3.4 Eulerian projection template
- **Severity:** Major
- **Description:** The "implement once, reuse" 2-form→(electric,magnetic) template does not match the §8 projections for `u_a` in sign or index placement.
- **Justification:** §8 defines `D_a = −(★u_a)n` (extra minus) and reconstructs with `+ε` on the dual term, whereas the §3.4 template has no minus and `−ε`; the F-projections match but the u-projections do not.
- **Action:** Verify both projection sets against O22 (73)–(75)/(114)–(115) and annotate the template with the sign/placement differences before reuse.

## §7 / §7.2 / §12 — √γ and ε/ε weighting
- **Severity:** Major
- **Description:** The first Cartan evolution (116) carries `√γ ε_{ilk} β^l B` in §7.2 but only `ε_{ilk} β^l B` in §12.1.
- **Justification:** The two statements of the same equation differ by a `√γ` factor, so at least one is wrong.
- **Action:** Reconcile against O22 (116); fix whichever instance is mis-weighted.

- **Severity:** Major
- **Description:** Constraint (117c) is written `√γ B^îk = …` in §7.2 but `B^îk = …` (no √γ) in §12.2, while §17.2(4) sides with the √γ form.
- **Justification:** Internal disagreement on a constraint's density weight, with the reconciliation section contradicting §12.2.
- **Action:** Restore `√γ` in §12.2 (117c) consistent with §7.2 and §17.2(4), pending O22 check.

- **Severity:** Major
- **Description:** The document switches between the Levi-Civita symbol `ε` and the volume tensor `ε` in the evolution/constraint equations (e.g. §7.1, §7.2, §8.2, §12) without consistent tagging.
- **Justification:** §4.1 mandates the two never be conflated, yet the 3+1 equations mix them, which is exactly the `√γ`-bookkeeping error §17.3 warns is most common.
- **Action:** Audit every `ε`/`ε` in §§7,8,12 and tag each as symbol or tensor.

## §7 magnetic-field formula
- **Severity:** Minor
- **Description:** `B^α̂_μ = ε_{μνκ} ∂^ν A^α̂κ` uses a three-index `ε` with spacetime (Greek, 0–3) slots.
- **Justification:** A three-index Levi-Civita object is spatial (1–3) per §4.2; pairing it with 0–3 Greek indices is an index-family mismatch.
- **Action:** Restate with hatted spatial indices and explicit `√γ` weight (cf. §17.2(4)).

## §7.2 / §12.2 — curl index clash
- **Severity:** Major
- **Description:** In `B^îk = ε^{ijk} ∂_i A^î_j`, the field label `î` and the summed coordinate index `i` are nearly the same glyph, and the curl should be label-by-label.
- **Justification:** Using a free field label that is the hatted twin of a summed coordinate index is ambiguous and invites silent cross-family contraction.
- **Action:** Replace the free field label with a distinct letter (e.g. generic field label) so the curl is unambiguous per field.

## §9 Sparling stress (137)
- **Severity:** Critical
- **Description:** In `s^î_ĵ = E^α̂_ĵ D_α̂^î + B^α̂_î H_α̂^ĵ − …`, the magnetic term carries `î` down and `ĵ` up, opposite to the LHS `s^î_ĵ`.
- **Justification:** The free indices on the second term do not match the LHS (and are transposed relative to the electric term), so the equation is not index-balanced.
- **Action:** Verify against O22 (137); correct the magnetic term to the orientation matching the electric term and LHS.

## §9 undefined index `d̂`
- **Severity:** Major
- **Description:** The trace term `F^δ̂_{β̂d̂} (★u)^{δ̂β̂d̂}` uses a hatted early-Latin index `d̂` that is not among the five families in §1.1.
- **Justification:** The B25 counterpart uses a 0–3 tetrad index (`λ̂`), so `d̂` is meant to be a spacetime-tetrad dummy that the master table never defines.
- **Action:** Re-letter `d̂` to a defined hatted-early-Greek (0–3) index.

## §10 / §12 constitutive relations (122)–(127)
- **Severity:** Critical
- **Description:** Relations (123) and (127) give mutually contradictory spatial traces (`E^l_l = ½D^l_l` from (123) vs `E^l_l = −5⁄2 D^l_l` from (127)), forcing both traces to zero.
- **Justification:** Taking the trace of each stated relation yields incompatible coefficients, which would also nullify the `√γ` evolution (121) that depends on `D^k̂_k̂`.
- **Action:** Re-derive/verify (122)–(127) and (121) against O22; reconcile the trace coefficients.

- **Severity:** Major (Requires verification)
- **Description:** The non-standard numerical coefficients `3⁄2` in (126) and `5⁄2` in (121) are unverified.
- **Justification:** These coefficients drive the `√γ` and `E^0̂` reconstructions and are tied to the trace inconsistency above.
- **Action:** Confirm both coefficients against O22 (121),(126).

## §10 vs §12.5 equation numbering
- **Severity:** Major
- **Description:** The relation `D^0̂_î = −ε_{îĵk̂} B^ĵk̂` is labeled (122) in §10 but cited as (123) in §12.5.
- **Justification:** The same formula carries two different equation numbers, breaking the cross-reference scheme.
- **Action:** Standardize the label (almost certainly (122)) throughout.

- **Severity:** Minor (Requires verification)
- **Description:** The symmetry `D^î_ĵ = D^ĵ_î` is attributed to "O22 (128)-summary," but (128) in §10 is the `B^0̂_î` relation.
- **Justification:** The cited equation does not state a symmetry, so the attribution is suspect.
- **Action:** Locate the correct O22 equation for the D-symmetry and fix the citation.

## §11.2 undefined `I_î`
- **Severity:** Major
- **Description:** The current (28) `j_î = √γ(E:D_î + B:H_î + q_0̂ I_î)` uses `I_î`, which is never defined.
- **Justification:** No symbol `I_î` appears in the glossary or any prior section, so the term is unusable.
- **Action:** Define `I_î` (or cite its O22/B25 origin) in §11.2 / the glossary.

## §11.3 effective Lorentz force (31)
- **Severity:** Major
- **Description:** The index form has `+(j×B)_î` but the adjacent vector form reads `F = ρE − J×B`, and `E_î · j_0̂` uses `·` as a non-scalar-producing contraction inconsistent with §2.9.
- **Justification:** The component and vector expressions disagree in sign, and the dot here cannot be the full contraction defined in §2.9 since the result retains a free `î`.
- **Action:** Verify sign against B25 (31) and disambiguate the `·` operator for the free-index case.

## §12 spatial-slot frame on D/E/B/H
- **Severity:** Major
- **Description:** The state vector and tables write `D^α̂_i`, `A^k̂_i`, `B^îk`, `E^î_i` with unhatted (coordinate) spatial slots, whereas §§7–10 use hatted (tetrad) spatial slots `D^α̂_î`, etc.
- **Justification:** The spatial-index frame on the same fields flips between sections without a stated conversion, an unresolved variance/frame inconsistency.
- **Action:** Fix one frame for each field's spatial slot and convert explicitly at the boundary.

## §13 vs §14 covariant derivative on the collection index
- **Severity:** Major
- **Description:** §14 writes `DT_a = 0`, applying the exterior-covariant derivative to the collection index `a`, which §8.4 forbids and §13 instead writes as `dT_a = ω^b_a ∧ T_b`.
- **Justification:** §8.4 states `D` must never act on the non-tensorial collection index, so `DT_a` is ill-defined under the document's own rules.
- **Action:** Restate §14 conservation in the `d`+`ω∧` form (§13) consistent with §8.4.

## §8.2 / §12 label notation
- **Severity:** Minor
- **Description:** Generic label `a` and internal `α̂` are used interchangeably for the field-collection index across §§8,9,13,14 vs §12.
- **Justification:** §17.1 fixes `α̂` as the internal convention, so residual `a` usage is a notation mismatch.
- **Action:** Normalize to `α̂` throughout per §17.1.

## §1.2 / §15.4 missing definitions
- **Severity:** Minor
- **Description:** `δ^a_b` is listed as "defined in §1.1" but is not defined there, and the gauge generators `λ_α̂` in §15.4 (158) are undefined.
- **Justification:** Both symbols are referenced as if defined but have no defining statement.
- **Action:** Add brief definitions (Kronecker delta in §1.1; generator basis in §15.4).

## §17.1 / §17.3 current-weight mapping
- **Severity:** Major (Requires verification)
- **Description:** The mapping `j^{B25}_α̂ = √γ s_α̂` is stated for the whole current, but §17.3 only justifies the `0̂` (Poynting) component, and B25 (28) for `j_î` is structurally more complex.
- **Justification:** A blanket density-weight relation may not hold for the spatial current, which is the document's self-identified most error-prone area.
- **Action:** Verify component-by-component against B25 (27)–(28) and O22 (136)–(137); restrict the relation if it only holds for `0̂`.

---

## Statements requiring verification against the original papers
(Internal logic is consistent or untestable here; correctness depends on O22/B25.)

- **§3.2 / §17.2(5):** Claim that O22 prints `α = −1/g^tt` as a typo and that `α = (−g^tt)^{−1/2}` is intended — verify it is a typesetting artifact, not a convention.
- **§6 / §17.2(1):** Claim that O22 (111) "minus" and B25 (4) "plus" spin-connection covariant-derivative signs reconcile via `ω` antisymmetry — verify the reconciliation.
- **§9 / §17 (t-form):** O22 form `t^γ̂_α̂ = F^δ̂_{β̂α̂}(★u)^{δ̂β̂γ̂}` vs B25 `t^β̂_α̂ = F^γ̂_{κ̂α̂}★U^{κ̂β̂}_γ̂` place the collection label differently — verify the two are the same object.
- **§10 (125)/(127) ↔ B25 (19)/(20):** Verify the transpose/index-order reconciliations claimed in §17.2(2)–(3).
- **§11.1 (22):** The extra `+β q^α̂` term and `α` (vs `√γ`) weighting relative to O22 (78) — verify equivalence.
- **§16.1–16.3 / §15.3:** Analytic targets `E^t̂_R = M/R²`, `B ≃ M/R³`, GEM `E^{r̂r̂}_0 ∼ −2M/r³`, and the numerical-setup parameters — verify against B25.
- **§12.6 / §12.1:** The "minimum of 21 evolved variables" and the `√γ` evolution coefficient `5⁄2` (121) — verify against O22 §VII / (121).
