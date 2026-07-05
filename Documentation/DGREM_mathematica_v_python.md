# DGREM Mathematica vs. Python — Field-Sign Audit (B, D, H)

**Scope.** Confirm whether the sign differences seen between the Mathematica DGREM
engine and `PythonReference/DGREM.py` for the macroscopic fields **B, D, H** (Schwarzschild,
static spherical slicing) are due to convention or signal a real error.
**Status: minor audit — no fatal error.** The expectation of a convention mismatch is
confirmed for **B** and **D**; for **H** the situation is refined below — it differs by *more*
than a sign, but the difference is a traced, non-fatal consequence of the same convention.

**Method.** `DGREM.py` was executed directly (SymPy) to obtain the authoritative Python
values; these reproduce the screenshotted paper equations (3)–(11) exactly. The Mathematica
values are taken from the Phase-4.5 Verbose dump. All comparisons were made symbolically and
checked numerically at a sample point `(M=1, r=5, θ=0.7)`.

---

## 1. The two engines store different index variances

| Field | Mathematica symbol | lower index | Python `*_hat` | lower index |
|-------|--------------------|-------------|----------------|-------------|
| E, B  | `E^{α̂}{}_i`, `B^{α̂}{}_i` | **coordinate** μ (4 cols) | `E_hat[α̂,î]`, `B_hat[α̂,î]` | **orthonormal** î |
| D, H  | `D^{α̂}{}_î`, `H^{α̂}{}_î` | orthonormal î (3 cols) | `D_hat[α̂,î]`, `H_hat[α̂,î]` | orthonormal î |

To compare B component-by-component, the Mathematica coordinate index is hatted with the
inverse tetrad `e^{r}{}_{1̂}=√(1−2M/r)`, `e^{θ}{}_{2̂}=1/r`, `e^{φ}{}_{3̂}=1/(r sinθ)`.
After hatting, every field is compared in the common fully-orthonormal frame.

---

## 2. Field-by-field result (fully-hatted frame)

`α = √(1−2M/r)`. Python column = paper eqs (3)–(11), verified identical.

### E — identical (no difference)
| component | Mathematica | Python / paper (3) | relation |
|-----------|-------------|---------------------|----------|
| `E^{0̂1̂}` | `M/(r²α)` | `M/(r²α)` | **equal** |

### B — exact global sign flip (convention)
| component | Mathematica (hatted) | Python / paper | relation |
|-----------|----------------------|----------------|----------|
| `B^{2̂3̂}` | `+α/r` | `−α/r` (4) | **−** |
| `B^{3̂1̂}` | `+cotθ/r` | `−cotθ/r` (5) | **−** |
| `B^{3̂2̂}` | `−α/r` | `+α/r` (6) | **−** |

→ `B_MMA = − B_paper`, magnitudes identical.

### D — exact global sign flip (convention)
| component | Mathematica | Python / paper | relation |
|-----------|-------------|----------------|----------|
| `D^{0̂1̂}` | `−2α/r` | `+2α/r` (7) | **−** |
| `D^{0̂2̂}` | `−cotθ/r` | `+cotθ/r` (8) | **−** |

→ `D_MMA = − D_paper`, magnitudes identical.

### H — NOT a global sign (structural, but convention-traced)
| component | Mathematica | Python / paper | relation |
|-----------|-------------|----------------|----------|
| `H^{1̂3̂}` | `−cotθ/r` | `+cotθ/r` (9) | **−** (pure-B term) |
| `H^{2̂3̂}` | `(r−M)/√(r³(r−2M))` | `(3M−r)/√(r³(r−2M))` (10) | **not ±** |
| `H^{3̂2̂}` | `(M−r)/√(r³(r−2M))` | `(r−3M)/√(r³(r−2M))` (11) | **not ±** |

The `H^{1̂3̂}` entry is built purely from B, so it flips sign cleanly. The `H^{2̂3̂}` /
`H^{3̂2̂}` entries are built from **both** B and E and therefore do *not* differ by a simple sign.

---

## 3. Root cause

The constitutive law for the magnetic-sector field is (paper eq. 127, frozen Phase-4 form)

```
H^{k}{}_{i} = − B^{i}{}_{k} + ½ δ_{ki} tr B + ε_{kij} E^{0̂}{}_{j}
```

Two convention choices distinguish the engines:

1. **4-D orientation `ε_{0̂1̂2̂3̂}`.** Mathematica was set to `ε_{0̂1̂2̂3̂} = −1` (the Phase-4
   orientation patch, justified from O22 Appendix A: (A18)+(A20)+(A22) with `α√γ = √(−g)`).
   `DGREM.py` uses `sp.LeviCivita` (`ε_{0̂1̂2̂3̂}=+1`) with an explicit `−eps` in the Hodge
   sum (`DGREM.py:733`), i.e. the **opposite** effective 4-D orientation. Because
   `B = n·★F`, this flips **B → −B**. This is the entire B difference.

2. **Time-leg raising `η^{0̂0̂} = −1`.** D is carried on the time leg (`D^{0̂}{}_î`). The two
   engines differ by whether the leg index is raised with the Minkowski `η^{0̂0̂}=−1`. This
   flips **D → −D** on the time leg. This is the entire D difference.

3. **H mixes the two.** The 3-D Levi-Civita stays `ε_{1̂2̂3̂}=+1` in **both** engines, so the
   `ε E^{0̂}` term in H does **not** flip, while the `−B` term **does** (via choice 1). Writing
   `B_MMA = −B_paper`, `E_MMA = +E_paper`:

   ```
   H_MMA^{2̂3̂} = +B_paper^{3̂2̂} + ε E_paper^{0̂1̂}      (B term reversed, E term unchanged)
   H_paper^{2̂3̂} = −B_paper^{3̂2̂} + ε E_paper^{0̂1̂}
   ⇒ H_MMA^{2̂3̂} − H_paper^{2̂3̂} = +2 B_paper^{3̂2̂} = +2α/r
   ```

   which converts `(3M−r) → (r−M)` exactly. So H's structural difference is **entirely
   determined** by the B-orientation choice; it is not an independent discrepancy.

---

## 4. Invariants — what matches and what is convention-dependent

Computed from each engine's own stored fields (orthonormal contraction):

| invariant | Mathematica | Python | match? | note |
|-----------|-------------|--------|--------|------|
| `E·E` | `−M²/((2M−r)r³)` | same | ✅ | square — sign-flip-immune |
| `B·B` | `(−4M+2r+r cot²θ)/r³` | same | ✅ | square |
| `D·D` | `(−8M+4r+r cot²θ)/r³` | same | ✅ | square |
| `H·H` | `(r cot²θ − 2(M−r)²/(2M−r))/r³` | `…(3M−r)…` form | ❌ | H itself differs (§3) |
| `E·D` | `−2M/r³` | `+2M/r³` | ❌ (−) | D sign flip |
| `B·H` | `−2(M−r)/r³` | `2(r−3M)/r³` | ❌ | B & H differ |
| **`E·D + B·H`** | `2(r−2M)/r³` | `2(r−2M)/r³` | ✅ | **physical combination** |

The squares `E²,B²,D²` are immune to the B/D sign flips and match. The cross terms
`E·D` and `B·H` are individually convention-dependent (they carry the orientation and the
`η^{0̂0̂}` factor), but their **physical combination `E·D + B·H` is identical** — this is the
quantity that enters the charge density. `H·H` differs because H itself is convention-dependent.

---

## 5. Physical observables agree (the decisive test)

The DGREM scalar charges, which are the observer-fixed physical outputs, are **identical**
across both engines and match the paper:

| quantity | Mathematica | Python (`DGREM.py`) | paper |
|----------|-------------|---------------------|-------|
| `ρ_{0̂}` | `(2M−r)/r³` | `(2M−r)/r³` | (1) ✅ |
| `q_{0̂}` | `−α sinθ` | `−α sinθ` | (2) ✅ |

`ρ_{0̂} = −½(E·D + B·H)` is reproduced by both because, as shown in §4, the `E·D+B·H`
combination is convention-invariant even though its split is not. The spatial currents
`s`, `j` differ between engines by exactly the same `4M/r³` redistribution seen in the cross
terms — the documented, off-shell, convention-dependent part of the spatial stress — not in
the physical (time-leg) charge.

---

## 6. Verdict

**Convention mismatch — no fatal error**, consistent with the expectation, with one refinement:

- **B**: exact global sign flip, from the 4-D orientation `ε_{0̂1̂2̂3̂}` (Mathematica `−1` per
  O22 App A; `DGREM.py` effectively `+1`). Magnitudes identical. Pure convention.
- **D**: exact global sign flip, from the `η^{0̂0̂}=−1` time-leg raising convention.
  Magnitudes identical. Pure convention.
- **H**: differs by **more than a sign**, but the difference is *fully accounted for* by the
  B-orientation choice propagating through only the `−B` term of the constitutive relation
  (the `εE` term keeps `ε_{1̂2̂3̂}=+1` in both engines). It is a derived consequence of the
  B convention, not an independent error.
- **Physics is preserved**: E is identical; the scalar charges `ρ`, `q` are identical and
  match the paper; the field squares `E²,B²,D²` match; and the physical combination
  `E·D+B·H` matches. Each engine is internally self-consistent (the Mathematica side already
  passed full Phase-4 closure: all evolution equations, constraints and charges).

**Practical caution.** Because H (and the H-dependent invariants `H·H`, `B·H`) are
convention-dependent, do **not** compare them component-by-component against the paper and
expect a match even up to sign. Compare the convention-invariant outputs — the charges and
the `E·D+B·H` combination — which agree exactly.

**No code change is recommended.** The two engines sit in two internally-consistent
orientation conventions. If exact paper-matching of B, D, H components is ever desired from
the Mathematica engine, it would require reverting the `ε_{0̂1̂2̂3̂}` orientation to `+1`
(undoing the Phase-4 patch) — which would re-open the source-sector closure and is **not**
advised. The current state is correct physics in the O22 App-A orientation.

---

*Generated for the Mathematica-vs-Python sign audit. Authoritative Python values produced by
running `PythonReference/DGREM.py` (SymPy); Mathematica values from the Phase-4.5 Verbose dump.
Schwarzschild, static spherical slicing.*
