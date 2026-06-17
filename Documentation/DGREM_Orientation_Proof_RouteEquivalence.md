# DGREM — Where the Implementation Leaves the Paper Derivation, and Proof of the Orientation Convention

**Type:** Physics/derivation proof. No file changed, no architecture changed, no patch. Answers two questions:
1. **Exactly where** in `A → F → ★F → B → D` does the implementation cease to match the paper derivation?
2. **Proof** that the papers use a different Levi-Civita **orientation** convention (so this is a real physical convention difference, not a cosmetic sign flip).

**Bottom line:** the two routes (geometric `★u`-route and constitutive `★F→B`-route) **are** physically equivalent — and they coincide **exactly** once the Hodge dual uses O22's orientation. The implementation diverges at **one step only: the orientation of the 4D Levi-Civita volume tensor `ε_{abcd}` used in `★F`.** O22 fixes `ϵ_{0123} = −1`; the implementation uses `ϵ_{0123} = +1` (Mathematica default). This is proven below twice: (i) algebraically from O22's appendix, and (ii) by direct computation that O22's orientation restores route equivalence on Schwarzschild.

---

## 1. The exact divergence point in `A → F → ★F → B → D`

| Step | Paper definition | Implementation | Match? |
|---|---|---|---|
| `A → F` | `F^{α̂}{}_{μν}=∂_μA^{α̂}{}_ν−∂_νA^{α̂}{}_μ` (O22 (108)) | `DGREMFieldStrength` `fieldStrengthDown` | ✅ identical |
| `F → ★F` | `(★F)_{λσ}=½ ε_{μνλσ}F^{μν}` (O22 (A25)), `ε_{abcd}=√(−g) ϵ_{abcd}` | `DGREMHodgeDual` = `(1/2!)·DGREMVolumeTensor·F^{..}`, `DGREMVolumeTensor=√(−g)·LeviCivitaTensor` | **form ✅, but ORIENTATION of `ϵ` differs** ← **divergence here** |
| `★F → B` | `B^{α̂}{}_μ=(★F)_{μν}n^ν` (O22 (114)/(620)) | `dualF . nUp` | ✅ identical form |
| `B → D^{0̂}` | `D^{0̂}{}_{î}=−ϵ_{îĵk̂}B^{ĵk̂}` (O22 (122)) | `DGREMConstitutive` `a==1` branch | ✅ identical form |

**Every step matches in form. The single non-matching ingredient is the orientation of the 4D Levi-Civita symbol `ϵ_{abcd}` inside `★F`** (the second step). It is invisible in `A→F` (no `ϵ`), in `★F→B` (just a contraction with `n`), and in `B→D` (the 3D `ϵ_{îĵk̂}` there is correct — see §4). It is also invisible to the frozen field-strength self-tests (`★★F=−F`, reconstruction (115)) because those contain `ϵ` an **even** number of times and are therefore orientation-insensitive — which is exactly why it was never caught.

The geometric route never touches `ϵ` at all: `★u_a` is built from the spin connection `ω` via O22 (93) (`★u_a^{bc}=ω^{[bc]}_a+δ^b_aω^{[cd]}_d−δ^c_aω^{[bd]}_d`), with **no Levi-Civita tensor**. Hence the geometric `D^{0̂}=−(★u)·n` is orientation-clean and carries O22's intended sign; the field `D^{0̂}=−ϵB` inherits whatever orientation `★F` used. The two can only disagree at the `★F` orientation — and they do.

---

## 2. Proof that O22 uses `ϵ_{0123} = −1` (opposite to the implementation)

This is a **derivation from O22's own appendix**, not an assumption.

O22 states (Appendix A, verbatim):
- **Definition:** `ε_{abcd} = √(−g) ϵ_{abcd}` (volume tensor = `√(−g)` × symbol).
- **(A20):** `ε_{0ijk} = −α ε_{ijk}`  *(O22: "properties … restricted to purely spatial … hypersurfaces")*
- **(A22):** `ε_{ijk} = √γ ϵ_{ijk}` (spatial volume tensor = `√γ` × spatial symbol, with `ϵ_{123}=+1`).
- **Identity:** `√(−g) = α √γ` (O22 §II).

Evaluate `ε_{0123}` two ways:

1. From the **definition**: `ε_{0123} = √(−g) · ϵ_{0123}`.
2. From **(A20)+(A22)**: `ε_{0123} = −α · ε_{123} = −α · √γ · ϵ_{123} = −α√γ · (+1) = −√(−g)`.

Equate: `√(−g) · ϵ_{0123} = −√(−g)` ⟹ **`ϵ_{0123} = −1`** (O22's 4D Levi-Civita *symbol*). Equivalently `ε^{0123}=+1/√(−g)` (O22 (A19): `ε^{abcd}=−(1/√(−g))ϵ^{abcd}` with `ϵ^{0123}=+1`). This is the standard "mostly-plus / time-index-first-is-negative" orientation used throughout O22.

**The implementation** (`DGREMCore`): `DGREMLeviCivitaSymbol[rank] = Normal[LeviCivitaTensor[rank]]`, and Mathematica's `LeviCivitaTensor[4][[1,2,3,4]] = +1`, i.e. **`ϵ_{0123} = +1`**; `DGREMVolumeTensor = √(−g)·` that, so `ε_{0123} = +√(−g)`.

> **O22: `ϵ_{0123} = −1` (`ε_{0123}=−√(−g)`).  Implementation: `ϵ_{0123} = +1` (`ε_{0123}=+√(−g)`).  Opposite orientation. QED.**

The implementation silently inherited Mathematica's default `LeviCivitaTensor` orientation, which is the opposite of the convention O22 fixes in (A20).

---

## 3. Proof that this orientation — and nothing else — is the divergence (physics restored)

A sign convention is only the culprit if **changing it to O22's value makes the two physically-distinct routes agree exactly**. It does. CAS, Schwarzschild, `0<θ<π`, computing `D^{0̂}{}_{î}` three ways:

| `D^{0̂}{}_{î}` | value | vs geometric |
|---|---|---|
| **Geometric** `−(★u)·n` (from `ω`, no `ϵ`) | `[−2√(r−2M)/r^{3/2}, −cosθ/(r sinθ), 0]` | — (reference) |
| **Field route, O22 orientation** `ϵ_{0123}=−1` | `[−2√(r−2M)/r^{3/2}, −cosθ/(r sinθ), 0]` | **`[0,0,0]` — EXACT MATCH** |
| **Field route, implementation** `ϵ_{0123}=+1` | `[+2√(r−2M)/r^{3/2}, +cosθ/(r sinθ), 0]` | `= −(geometric)` (sign-flipped) |

So under O22's orientation the constitutive (field) route **reproduces the geometric route identically** — which is precisely the equivalence the papers require (O22 (73)/(122); B25 (17)–(20)). Under the implementation's orientation it is the exact negative. Because the constraints `(77),(78),(89),(83)` are u-route identities (derived from `du_a=t_a`), they hold for the geometric `D^{0̂}` and therefore for the O22-orientation field `D^{0̂}` — and fail for the sign-flipped implementation one. This is the physical resolution: **the routes are equivalent; the implementation breaks the equivalence solely through the `★F` orientation.**

(Downstream: the `ρ_{0̂}` factor-`α²` discrepancy noted earlier is the *consequence* of this `D^{0̂}` sign entering the bilinear `ρ_{0̂}=−½(E·D+B·H)` — flipping `D^{0̂}` flips `E·D` from `+2M/r³` to `−2M/r³`, turning the bilinear `−1/r²` into the geometric `−α²/r²`. One orientation fixes both.)

---

## 4. Why it is `★F` (4D), not `(122)` (3D)

Two distinct Levi-Civita objects appear in the field route:
- the **4D** `ε_{abcd}` inside `★F` (`B=★F·n`), and
- the **3D** `ϵ_{îĵk̂}` inside the constitutive `D^{0̂}=−ϵB` (122).

O22's 3D spatial symbol is `ϵ_{123}=+1` (A22), and the implementation's `DGREMLeviCivitaSymbol[3]` is also `ϵ_{123}=+1` — **these agree.** The mismatch is only in the **4D** orientation (`ϵ_{0123}`: O22 `−1`, implementation `+1`), which lives in the Hodge dual `★F`. This is consistent with the runtime fingerprint: equations that never pass through `★F`'s single-`ϵ` (e.g. `(116)`,`(119)` divergence, `(117a)`) behave correctly, while every quantity built from `B=★F·n` with an *odd* number of `ε`'s carries the flipped sign.

---

## 5. Direct answer to the question

- **Where does the implementation cease to match the paper?** At exactly one step: the **Hodge dual `★F`** (`A→F→★F`), in the **orientation of the 4D Levi-Civita volume tensor `ε_{abcd}`**. The implementation uses `ϵ_{0123}=+1` (Mathematica `LeviCivitaTensor`); O22 uses `ϵ_{0123}=−1` (its (A20)). Every other step (`A→F`, `★F→B`, `B→D` via (122)) matches the paper in form, and the 3D `ϵ` in (122) matches O22.
- **Is this a real, physical convention difference?** Yes — **proven** from O22's appendix ((A20) `ε_{0ijk}=−αε_{ijk}` + (A22) `ε_{ijk}=√γϵ_{ijk}` + def `ε_{abcd}=√(−g)ϵ_{abcd}` ⟹ `ϵ_{0123}=−1`), and **confirmed physically** by the computation that O22's orientation makes the constitutive route reproduce the geometric route exactly (`D^{0̂}_field = D^{0̂}_geometric`, residual `0`), restoring the equivalence the papers intend.
- **Therefore the route inequivalence is not a physics violation to be patched over** — it is a definite, localized orientation-convention mismatch in `★F`. The papers' geometric and constitutive routes are genuinely the same physics; the implementation's `★F` simply carries the opposite global orientation to the one O22 declares.

*No file, formula, or architecture was modified. This document is an analysis/proof only; no remediation is proposed or applied.*
