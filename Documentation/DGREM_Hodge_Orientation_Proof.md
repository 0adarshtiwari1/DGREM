# DGREM — Where `A→F→★F→B→D` Ceases to Match the Paper, and Proof of the Orientation Convention

**Question answered:** if O22/O25 intend the geometric and constitutive routes to be equivalent, *exactly where* in `A → F → ★F → B → D` does the implementation stop matching the paper derivation — and *prove*, from the papers, that the paper uses a different Levi-Civita orientation than the implementation.
**No code, architecture, or file was changed.** This is a derivation + proof only.

---

## 1. The exact divergence point: the Hodge dual `★F`

The two routes share `A` and `F=dA` **identically**. They first differ at the **Hodge dual `★F`**, specifically in the **orientation of the 4D Levi-Civita / volume tensor** used to build it. The chain:

| Step | Implementation | Paper (O22) | Agree? |
|---|---|---|---|
| `A^{α̂}{}_μ` | tetrad | tetrad | **yes** |
| `F^{α̂}{}_{μν}=∂_μA_ν−∂_νA_μ` | DGREMFieldStrength | O22 (108) | **yes** |
| `(★F)_{μν}=½ ε_{μναβ}F^{αβ}` | `ε_{μναβ}=√(−g)·[μναβ]` with **`[0123]=+1`** | O22 (A19)–(A24) fix **`[0123]=−1`** (proven §2) | **NO — orientation** |
| `B^{α̂}{}_μ=(★F)_{μν}n^ν` | inherits `[0123]=+1` | inherits `[0123]=−1` | sign-flipped |
| `D^{0̂}{}_{î}=−ϵ_{îĵk̂}B^{ĵk̂}` (122) | `=+2√(r−2M)/r^{3/2}` (Schw.) | `=−2√(r−2M)/r^{3/2}` (= geometric) | **NO — sign** |

So the divergence is **the orientation of the volume tensor inside `★F`** (DGREM module: `DGREMFieldStrength.DGREMHodgeDual` via `DGREMVolumeTensor`/`DGREMLeviCivitaSymbol[4]`). Everything upstream (`A`, `F`) matches; `B` and then `D^{0̂}=−ϵB` carry the wrong sign.

The geometric route never uses `★F` or any Levi-Civita symbol: `★u` is built from the spin connection `ω` alone (O22 (93)), so it is **orientation-free** and gives the convention-independent, correct `D^{0̂}`. That is why the geometric `D^{0̂}` and the constitutive `D^{0̂}` differ by exactly a sign.

---

## 2. Proof that O22 uses `[0123]=−1` (opposite to the implementation)

This is not asserted — it is forced by O22's **own appendix**, which fixes the relationship between the 4D and 3D Levi-Civita objects. (All four equations are in O22 Appendix A; `ϵ` is the symbol, `ε` the volume tensor.)

- **O22 (A22):** `ε_{ijk} = √γ ϵ_{ijk}` (3D volume tensor; the 3D symbol has `ϵ_{123}=+1`).
- **O22 (A20):** `ε_{0ijk} = −α ε_{ijk}` (the 4D↔3D orientation relation — note the **minus**).
- **Definition of the 4D volume tensor:** `ε_{0ijk} = √(−g) · [0ijk]`, where `[·]` is the 4D symbol.
- **Foliation identity (CAS-confirmed):** `α√γ = √(−g)` (for Schwarzschild, both `= r² sinθ`).

Combine: `√(−g)·[0ijk]  =  ε_{0ijk}  =  −α·ε_{ijk}  =  −α·√γ·ϵ_{ijk}  =  −√(−g)·ϵ_{ijk}`.

Cancel `√(−g)`:  **`[0ijk] = −ϵ_{ijk}`**, i.e. for `ijk=123`:  **`[0123] = −ϵ_{123} = −1`.**

**Therefore O22's 4D Levi-Civita symbol has `[0123] = −1`.**

The implementation uses Mathematica's `LeviCivita`/`LeviCivitaTensor[4]`, for which `[0,1,2,3] = +1` (confirmed empirically: the CAS replication with `LeviCivita(0,1,2,3)=+1` reproduces the kernel residuals exactly). **Implementation `[0123] = +1` ≠ O22 `[0123] = −1`.** ∎

### 2.1 Independent cross-check from O25/B25 (8)

B25 (8) writes the magnetic field two ways and **sets them equal**: `B^{α̂}{}_μ = n_λ ★F^{α̂μλ} = ϵ_{μνκ} ∂^ν A^{α̂κ}` — i.e. `★F·n = +curl(A)`. A clean flat-Minkowski derivation (no `√(−g)`):
`B_i = (★F)_{i0} = ½ ε_{i0jk}F^{jk} = ½[i0jk]F^{jk}`; with `[0123]=+1`, `[i0jk]=−[ijk]`, giving `B_i = −(curl A)_i`; with `[0123]=−1`, `B_i = +(curl A)_i`.

So B25 (8)'s assertion `★F·n = +curl` holds **only** for `[0123]=−1` — the same orientation O22 (A20) fixes, and the opposite of the implementation's `[0123]=+1`. The two papers agree; the implementation is the outlier. ∎

### 2.2 Consequence on `D^{0̂}` (CAS, Schwarzschild)

| 4D orientation | `D^{0̂}{}_{r̂}` (constitutive, `−ϵB`) | matches geometric `D^{0̂}{}_{r̂}=−2√(r−2M)/r^{3/2}`? |
|---|---|---|
| `[0123]=+1` (implementation) | `+2√(r−2M)/r^{3/2}` | **no (sign)** |
| `[0123]=−1` (O22, A20) | `−2√(r−2M)/r^{3/2}` | **yes** |

So the single orientation correction (`[0123]: +1 → −1`, O22's convention) **makes the constitutive `D` reproduce the geometric `D` exactly.** This is the physical resolution of the `A→F→★F→B→D` divergence — not a sign chosen to fit the answer, but the orientation O22 (A20) and B25 (8) both require.

---

## 3. Honest scope: orientation closes the `D` route, but `ρ` has a *separate* issue

The question was about `A→F→★F→B→D`, and for `D` the answer is complete (§1–§2). But correctness of the constraint `(77)` `∂_i(√γ D^{0̂i}) = √γ ρ_{0̂}` needs **both** `D` and `ρ`, and a CAS check shows the orientation does **not** by itself fix `ρ`:

- Geometric charge (ω-quadratic, O22 (133)): `ρ_{0̂} = −t^{0̂}{}_{0̂} = (2M−r)/r³ = −α²/r²`. With the geometric `D`, `(77)` closes **exactly** (independently proven).
- Field-bilinear charge (O22 (134)) `ρ_{0̂} = −½(E·D + B·H)`, evaluated **with the corrected orientation and consistent field-route `D,H`**: `ρ_{0̂} = (4M−r)/r³` — and even with the geometric `D,H` fed into (134): `ρ_{0̂} = +1/r²`. **Neither equals the geometric `(2M−r)/r³`** (off by `2M/r³`).

So:
- **`D` divergence** = the Hodge **orientation** at `★F` (proven, O22 (A20)). Correcting it makes `D` match the geometric route.
- **`ρ` divergence** is **not** orientation: the field-bilinear `(134)` does not reproduce the ω-quadratic Sparling projection `(133)` for Schwarzschild **even after the orientation is corrected**. This is a **separate** open question about the `(133)↔(134)` equivalence (O22 §V D calls (134),(135) "constraints among independently evolved variables"), and it must be investigated on its own before `(77)`/`(78)` can be declared closed via the field route.

This distinction matters physically: the orientation issue is a *proven convention mismatch* (the implementation contradicts O22 (A20)); the `ρ`-bilinear issue is a *not-yet-resolved equivalence question* between two of O22's own expressions. Conflating them — or patching a sign because it "works" — would indeed be unjustified, exactly as you cautioned.

---

## 4. Direct answers

**Where does the implementation cease matching the paper in `A→F→★F→B→D`?**
At the **Hodge dual `★F`** — the orientation of the 4D volume tensor. `A` and `F` match; `★F` uses `[0123]=+1` whereas O22 fixes `[0123]=−1`; this flips `B=★F·n`, and hence `D^{0̂}=−ϵB`, relative to the orientation-free geometric `D^{0̂}=−★u·n`.

**Proof the paper uses a different orientation convention:**
From O22's own appendix, (A20) `ε_{0ijk}=−α ε_{ijk}` together with (A22) `ε_{ijk}=√γ ϵ_{ijk}` and the identity `α√γ=√(−g)` force `[0123]=−1` for O22's 4D symbol. The implementation uses `[0123]=+1` (Mathematica `LeviCivita`, confirmed by exact CAS reproduction of the kernel). B25 (8)'s `★F·n=+curl` independently requires `[0123]=−1`. Hence the papers use `[0123]=−1`; the implementation uses `[0123]=+1`. The two are opposite. ∎

**Caveat (do not over-read):** correcting the orientation makes the constitutive `D` reproduce the geometric `D`, but the `ρ`-bilinear `(134)` still does not reproduce the geometric `ρ` `(133)` — a distinct, unresolved equivalence question. The orientation result is proven; the `ρ` question is not, and no fix is warranted until it is settled.

*No file was modified, no patch proposed, no architecture changed.*
