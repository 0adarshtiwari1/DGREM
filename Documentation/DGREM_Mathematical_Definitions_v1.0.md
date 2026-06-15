# DGREM Implementation Specification — v1.0 (FROZEN)

**Differential forms, General Relativity, and Electromagnetism (DGREM): a mathematically complete reference for symbolic implementation**

> Target environment: Wolfram Mathematica 14.3, research-grade symbolic GR framework.
> This document is a *mathematical implementation specification*, not a paper summary and not source code.
> **Status: FROZEN v1.0.** All Critical findings and all Major findings affecting mathematical correctness from `DGREM_Mathematical_Audit.md` have been resolved against O22, B25, and the reference implementation. See `DGREM_Resolution_Report.md` for the per-issue resolution table. Corrections are marked inline with `【v1.0】`.

## v1.0 changelog (substantive corrections)

- **(127)** trace coefficient corrected `−1/2 → +1/2` (shared O22→B25 typo; restores consistency with (123); re-derived from first principles and corroborated by DGREM.py). `【C2】`
- **(121)** `√γ`-evolution coefficient corrected `5/2 → −1/2` (same typo propagated through O22 (C5)). `【C2】`
- **(137)** retained verbatim from O22; magnetic-term index placement clarified as notational (orthonormal-frame `δ` raising; on-shell symmetric). `【C1】`
- **(2.4)** Hodge dual: explicit `1/p!` restored to match the all-index-sum convention used in DGREM.py.
- **(116), (117c)** `√γ` density weight restored with the Levi-Civita **symbol** `ϵ`.
- **α** lapse: `α=(−g^{tt})^{−1/2}` frozen (O22 prints `−1/g^{tt}`, a typo).
- **(122)** equation number standardised; D-symmetry stated as derived; `I_î` and colon product resolved to the explicit Sparling current; frame of every spatial slot made explicit; `DT_a=0` clarified.
- **(126)** retained verbatim (diagnostic-only, off evolution path); flagged as the single non-blocking residual.

---

## 0. Source material and authority hierarchy

Synthesized from two papers:

- **[O22]** H. Olivares, I. M. Peshkov, E. R. Most, F. M. Guercilena, L. J. Papenfort, *New first-order formulation of the Einstein equations exploiting analogies with electrodynamics*, Phys. Rev. D **105**, 124038 (2022). Primary derivation.
- **[B25]** S. Boyeneni, J. Wu, E. R. Most, *Unveiling the Electrodynamic Nature of Spacetime Collisions*, Phys. Rev. Lett. **135**, 101401 (2025). Application/visualisation; "promote the tetrad to a vector potential" viewpoint; analytic black-hole fields.

**Authority hierarchy when sources conflict:**

1. **O22** — authoritative.
2. **B25** — used where it adds detail O22 omits. **Note:** B25 derives its constitutive/stress relations from O22 and cites it; where O22 carries a typo, B25 carries the same typo. Such cases are arbitrated by first-principles re-derivation and by the Python reference.
3. **Reference Python implementation (DGREM.py)** — reproduces Schwarzschild and Kerr; used to break ties where the papers are ambiguous or share a typo.

All discrepancies are collected in **§17 Notation Reconciliation**.

## 1. Global conventions

| Convention | Value | Source |
|---|---|---|
| Units | $G = c = 1$ | O22, B25 |
| Einstein coupling | $\kappa = 8\pi$ (so $G_{\mu\nu} = \kappa T_{\mu\nu}$) | O22, B25 |
| Metric signature | mostly-plus $(-,+,+,+)$ | O22 §II |
| Spacetime dimension | 4 (Lorentzian $\mathcal{M}$, $\ge C^2$) | O22 §II |
| Foliation | globally hyperbolic; spatial slices $\Sigma_t$ labeled by scalar $t$ | O22 §II |
| Frame | orthonormal **tetrad** adapted to Eulerian observers | O22 §V C 1 |
| Torsion | zero in GR ($\Xi^a = 0$); torsionful generalization optional | O22 §IV, §VI F |

### 1.1 Index families (MASTER TABLE — fix this first in code)

| Symbol class | Letters | Range | Frame / meaning |
|---|---|---|---|
| Generic (coordinate or tetrad) | $a,b,c,d,e,\dots$ (early Latin) | 0–3 | any basis |
| Generic, **orthonormal** | $\hat a,\hat b,\hat c,\hat d,\dots$ (hatted early Latin) — alias $\hat\lambda,\hat\sigma$ | 0–3 | orthonormal frame, generic dummy `【v1.0: added — covers the (133) trace dummy formerly written d̂】` |
| Coordinate (spacetime) | $\alpha,\beta,\gamma,\dots$ (early Greek), also $\mu,\nu,\lambda,\sigma$ | 0–3 | coordinate basis |
| Coordinate (spatial) | $i,j,k,l,\dots$ (late Latin) | 1–3 | coordinate basis, spatial |
| Tetrad (spacetime) | $\hat\alpha,\hat\beta,\hat\gamma,\dots$ (hatted early Greek) | 0–3 | orthonormal frame |
| Tetrad (spatial) | $\hat i,\hat j,\hat k,\dots$ (hatted late Latin) | 1–3 | orthonormal frame, spatial |

Notes:
- Orthonormal frame: $\eta_{\hat\alpha\hat\beta}=\mathrm{diag}(-1,1,1,1)$, constant; raise/lower hatted indices with $\eta$. **Spatial hatted indices raise/lower with $\delta_{\hat i\hat j}$ (identity) — up/down placement on a spatial tetrad slot is numerically vacuous.** `【v1.0: emphasised — basis of the C1 resolution】`
- Coordinate frame: raise/lower with $g_{\mu\nu}$ (4D) or $\gamma_{ij}$ (spatial 3D).
- The hatted index $\hat\alpha$ labelling the four "electromagnetic-like fields" is **non-tensorial as a collection** (see §8.4); each fixed value selects a genuine 2-form/vector.

### 1.2 Symbol glossary

| Symbol | Object | Defined in |
|---|---|---|
| $g_{\mu\nu},\ g$ | 4-metric, determinant | §1 |
| $\gamma_{ij},\ \gamma$ | spatial 3-metric, determinant | §3 |
| $\alpha,\ \beta^i$ | lapse, shift | §3 |
| $n^\mu,\ n_\mu$ | future-directed unit normal | §3 |
| $\eta_{\hat\alpha\hat\beta}$ | Minkowski metric (tetrad) | §1.1 |
| $\delta^a_b$ | **Kronecker delta** ($1$ if $a=b$, else $0$) `【v1.0: definition supplied (O22 §II)】` | §1.1 |
| $\epsilon_{abcd}$ | Levi-Civita **symbol** ($\pm1,0$) | §4.1 |
| $\varepsilon_{abcd}=\sqrt{-g}\,\epsilon_{abcd}$ | volume **form** components | §4.1 |
| $\varepsilon^{abcd}=-\tfrac{1}{\sqrt{-g}}\epsilon_{abcd}$ | Levi-Civita **tensor** (raised) | §4.1 |
| $e_a$ / $\theta^a$ | vector / dual 1-form basis | §5 |
| $A^{\hat\alpha}{}_\mu,\ A^\mu{}_{\hat\alpha}$ | tetrad and inverse | §5 |
| $\omega^{\hat\alpha}{}_{\hat\beta},\ \omega_{\hat\alpha\hat\beta\hat\gamma}$ | spin connection | §6 |
| $c^{\hat\alpha}{}_{\hat\mu\hat\nu}$ | commutation coefficients | §6 |
| $F^{\hat\alpha}$ / $F^{\hat\alpha}{}_{\mu\nu}$ | tetrad field strength | §7 |
| $E^{\hat\alpha}{}_\mu,\ B^{\hat\alpha}{}_\mu$ | gravitational electric / magnetic fields | §7 |
| $u_a$ / $u_{a\mu\nu}$, alias $U_{\hat\alpha}$ | Nester–Witten form | §8 |
| $D^{\hat\alpha}{}_\mu,\ H^{\hat\alpha}{}_\mu$ | gravitational displacement / magnetizing fields | §8 |
| $t_a$ / $t^b{}_a$ | Sparling form / components (pseudotensor) | §9 |
| $\rho_{\hat\alpha},\ s^i_{\hat\alpha}$ | gravitational charge / current | §9 |
| $T_a$ / $T^\mu{}_a$ | matter energy-momentum 3-form / tensor | §14 |
| $P_{\hat\alpha},\ S^i_{\hat\alpha}$ | matter energy density / momentum flux | §14 |
| $Q_{\hat\alpha}$ | gravity↔matter exchange term | §13 |
| $\lambda_{\hat\alpha}$ | **Lie-algebra (gauge) generators** (Yang-Mills basis, O22 (158)) `【v1.0: definition supplied】` | §15.4 |
| $\Sigma_{a_1\dots a_r}$ | hypersurface forms | §15.1 |
| $\Omega^a{}_b,\ \Xi^a$ | curvature / torsion 2-forms | §15.2 |
| $\star$ | Hodge dual | §4.2 |
| $d,\ D,\ \mathcal{L}$ | exterior / exterior-covariant / Lie derivative | §4 |

---

## 2. Operations specification (full index forms)

**Implementation rule:** never store an operation in shorthand if the index form is known. Forms below authoritative (O22 Appendix A).

### 2.1 Wedge product $\wedge$
$p$-form $A$, $q$-form $B$ → $(p+q)$-form:
$$(A\wedge B)_{a_1\dots a_{p+q}} = \frac{(p+q)!}{p!\,q!}\,A_{[a_1\dots a_p}B_{a_{p+1}\dots a_{p+q}]} \equiv A_{[a_1\dots a_p}B_{a_{p+1}\dots a_{p+q}]}\ \text{(GR-shorthand, O22 A4)}$$
$A\wedge B = (-1)^{pq}B\wedge A$ (A5). Associative.

### 2.2 Interior product $\iota_X$
$$(\iota_X A)_{a_2\dots a_p} = X^{a_1} A_{a_1 a_2\dots a_p}\quad\text{(O22 A9)}$$

### 2.3 Exterior derivative $d$
$$(dA)_{b a_1\dots a_p} = (p+1)\,\partial_{[b}A_{a_1\dots a_p]} \equiv \partial_{[b}A_{a_1\dots a_p]}\ \text{(GR-shorthand, O22 A11)}$$
Metric-independent. Leibniz (A12): $d(A\wedge B)=dA\wedge B + (-1)^p A\wedge dB$. **Nilpotency $ddA=0$ (A13).**

### 2.4 Hodge dual $\star$  `【v1.0: 1/p! restored】`
$p$-form → $(4-p)$-form, using the volume tensor:
$$(\star A)_{a_{p+1}\dots a_4} = \frac{1}{p!}\,\varepsilon_{a_1\dots a_p\,a_{p+1}\dots a_4}\,A^{a_1\dots a_p}\quad\text{(O22 A25, all-index-sum form)}$$
The explicit $1/p!$ is required when summing over **all** index values (the implementation convention used in DGREM.py, which divides by $2$ for a 2-form). O22 (A25) prints the same expression under a strict-ordered sum where the factorial is absorbed; the two are numerically identical. **Implementation must include $1/p!$** to avoid $p!$-fold over-counting.
Double dual (A26): $\star\star A = (-1)^{1+p(4-p)}A$; inverse (A27): $\star^{-1}A = (-1)^{1+p(4-p)}\star A$. For a 0-form, $\star 1 = \varepsilon$. **$\varepsilon$ here is the volume *tensor* (with $\sqrt{-g}$), not the symbol $\epsilon$.**

### 2.5 Covariant exterior derivative $D$  `【v1.0: dummy re-lettered off reserved family】`
For a *strictly tensor-valued* $p$-form (genuine tensorial indices only):
$$DT^{a\dots d}{}_{e\dots h} = dT^{a\dots d}{}_{e\dots h} + \omega^a{}_{m}\wedge T^{m\dots d}{}_{e\dots h}+\dots+\omega^d{}_{m}\wedge T^{a\dots m}{}_{e\dots h} -\omega^m{}_e\wedge T^{a\dots d}{}_{m\dots h}-\dots-\omega^m{}_h\wedge T^{a\dots d}{}_{e\dots m}\quad\text{(O22 A16)}$$
(generic early-Latin dummy $m$, not the reserved spatial $i$).
**Caveat (critical):** $D$ is only defined on forms whose labelling indices are genuinely tensorial. It does **not** apply to the non-tensorial collection index of the Nester–Witten/Sparling forms. See §8.4.

### 2.6 Lie derivative — Cartan's magic formula
$$\mathcal{L}_X A = d\,\iota_X A + \iota_X\,dA\quad\text{(O22 A14)}$$
Engine for 4D→3+1 conversion (take $X=e_t=\partial_t$).

### 2.7 Connection 1-forms
$$\nabla_{e_a}e_b = \omega^c{}_b(e_a)\,e_c,\qquad \omega^a{}_b = \omega^a{}_{b c}\,\theta^c\quad\text{(O22 A15)}$$
Non-tensorial connection (collection of 1-forms), not a (1,1) tensor.

### 2.8 Vector-calculus operators (3D)
$$\nabla f = \widetilde{df}\ \text{(A31)},\quad \nabla\cdot \vec u = -\star^{-1}d\star\tilde u\ \text{(A32)},\quad \nabla\times \vec u = \widetilde{\star d\tilde u}\ \text{(A33)}$$
$\sqrt{\gamma}$ factors follow O22 Appendix A conventions.

### 2.9 Dot, colon, cross products on field collections (B25)  `【v1.0: colon resolved to schematic; implement via (137)】`
- **Dot** (full contraction → scalar): $A\cdot B = A_{\hat\alpha\hat j}\,B^{\hat\alpha\hat j}$ (sum field label $\hat\alpha$ and spatial $\hat j$). (B25: $A\cdot B = A_{\hat\alpha\hat j}B^{\hat\alpha\hat j}$.)
- **Colon (SCHEMATIC).** B25 writes $(A\!:\!B)_{\hat i} = A^{\hat k}{}_{\hat\alpha}\,B^{\hat\alpha}{}_{\hat i}$; as printed this leaves a free $\hat k$ on the RHS and is **index-unbalanced in B25 itself**. It is shorthand only. **Do not implement the colon product as a standalone operator.** The spatial current it packages is implemented via the explicit O22 Sparling stress (136)–(137); see §11.2.
- **Cross** (spatial 3D cross over the spatial vector index, per field label $\hat\alpha$): $(A\times B)_{\hat i} = \epsilon_{\hat i\hat j\hat k}A^{\hat\alpha\hat j}B_{\hat\alpha}{}^{\hat k}$ style; $\beta\times B^{\hat\alpha}$ means $\epsilon_{\hat i\hat j\hat k}\beta^{\hat j}B^{\hat\alpha\hat k}$.

**Mathematica note:** named contraction routines over the index families, *not* `Dot`/`Cross` built-ins; carry the field label $\hat\alpha$ separately.

---

## 3. 3+1 foliation primitives

### 3.1 Unit normal $n^\mu$
**Definition.** $n_\mu = -\alpha\,\nabla_\mu t$, future-directed timelike unit normal.
**Components (O22 §II).** $n_\mu = (-\alpha,0,0,0)$, $n^\mu = \tfrac1\alpha(1,-\beta^i)^{\mathsf T}$; $n^\mu n_\mu=-1$.
**Interpretation.** Eulerian observer 4-velocity; the frame against which all fields are projected. Choice of $n^\mu$ is a DGREM gauge freedom.
**Mathematica.** Length-4 list from $\alpha,\beta^i$; both up/down; assert normalization.

### 3.2 Lapse $\alpha$ and shift $\beta^i$  `【v1.0: α typo frozen as corrected】`
**Definition.** $t^\mu = e_t = \partial_t = \alpha n^\mu + \beta^\mu$, $\beta^\mu$ spatial.
**Equation.** $\boxed{\alpha = (-g^{tt})^{-1/2}}$ (equivalently $\alpha^2=-1/g^{tt}$). **O22 prints "$\alpha=-1/g^{tt}$", which yields $\alpha^2$, not $\alpha$ — a typo.** DGREM.py uses the corrected form throughout. Shift raised/lowered with $\gamma_{ij}$.
**Interpretation (DGREM).** $\ln\alpha$ and $-\beta^{\hat i}$ are the analog scalar potentials (O22 §VI F). **Gauge variables**, not fixed by any evolution equation.
**Mathematica.** Free functions; allow algebraic gauge or supplementary gauge-evolution (e.g. Z4c/moving-puncture as in B25).

### 3.3 Spatial metric $\gamma_{\mu\nu}$ and $\sqrt{\gamma}$
**Definition.** $\gamma_{\mu\nu} = g_{\mu\nu} + n_\mu n_\nu$.
**Line element.** $ds^2 = -(\alpha^2+\beta_i\beta^i)dt^2 + 2\beta_i\,dt\,dx^i + \gamma_{ij}dx^i dx^j$.
**Identities.** $\sqrt{-g} = \alpha\sqrt{\gamma}$; $\sqrt{\gamma}=\det(A^{\hat i}{}_k)$ (spatial-tetrad determinant, O22 §VI F).
**Mathematica.** $\sqrt{\gamma}$ is an *evolved* DGREM variable (eq (121)); allow it to be carried independently to avoid determinant noise (O22 §V D).

### 3.4 Eulerian field projection template  `【v1.0: F and u projections distinguished — signs annotated】`
For a 2-form $\Phi$ with components $\Phi_{\mu\nu}$:
- **Field-strength sector ($F^{\hat\alpha}$ → $E,B$), O22 (114)–(115):**
$$E^{\hat\alpha}{}_\mu = F^{\hat\alpha}{}_{\mu\nu}n^\nu,\qquad B^{\hat\alpha}{}_\mu = (\star F^{\hat\alpha})_{\mu\nu}n^\nu,$$
$$F^{\hat\alpha}{}_{\mu\nu}=n_\mu E^{\hat\alpha}{}_\nu - n_\nu E^{\hat\alpha}{}_\mu - \varepsilon_{\mu\nu\lambda\sigma}n^\lambda B^{\hat\alpha\sigma}.$$
- **Excitation sector ($u_a$ → $H,D$), O22 (73)–(75) — DIFFERENT SIGNS; NOTE THE MINUS ON $D$:**
$$H_a{}^\mu = u_a{}^{\mu\nu}n_\nu,\qquad D_a{}^\mu = -(\star u_a)^{\mu\nu}n_\nu,$$
$$u_a{}^{\mu\nu}=n^\mu H_a{}^\nu-n^\nu H_a{}^\mu+\varepsilon^{\mu\nu\alpha\beta}n_\alpha D_{a\beta},\qquad (\star u_a)^{\mu\nu}=-n^\mu D_a{}^\nu+n^\nu D_a{}^\mu+\varepsilon^{\mu\nu\alpha\beta}n_\alpha H_{a\beta}.$$
**The "implement once, reuse" template is valid for the $F$ sector only.** The $u$ sector carries an extra minus in the $D$ projection and $+\varepsilon$ in the reconstruction. DGREM.py never projects $u$ directly; it obtains $(D,H)$ algebraically from $(E,B)$ via the constitutive relations §10. **Implementation: provide the $F$-projector, and obtain $(D,H)$ via §10 (Python route) — or, if projecting $u$, use the exact signs above.**

---

## 4. Volume element and Levi-Civita objects

### 4.1 Three distinct Levi-Civita objects (DO NOT CONFLATE)
| Object | Symbol | Definition | Weight |
|---|---|---|---|
| Levi-Civita **symbol** | $\epsilon_{abcd}$ | $\pm1$ for even/odd perms of $(0,1,2,3)$, else $0$ | not a tensor |
| Volume **form** comps | $\varepsilon_{abcd}=\sqrt{-g}\,\epsilon_{abcd}$ | — | tensor |
| Levi-Civita **tensor** (raised) | $\varepsilon^{abcd}=-\tfrac{1}{\sqrt{-g}}\,\epsilon_{abcd}$ | — | tensor |

Volume form $\varepsilon = \sqrt{-g}\,\theta^0\wedge\theta^1\wedge\theta^2\wedge\theta^3$ (O22 A17).

### 4.2 Spatial / orthonormal restrictions
- $\varepsilon_{0ijk} = -\alpha\,\varepsilon_{ijk}$ (A20), $\varepsilon^{0ijk} = \tfrac1\alpha \varepsilon^{ijk}$ (A21)
- $\varepsilon_{ijk} = \sqrt{\gamma}\,\epsilon_{ijk}$ (A22), $\varepsilon^{ijk} = \tfrac{1}{\sqrt{\gamma}}\epsilon_{ijk}$ (A23)
- **Orthonormal frame ($g=-1$):** $\varepsilon_{\hat\alpha\hat\beta\hat\gamma\hat\delta}=\epsilon_{\hat\alpha\hat\beta\hat\gamma\hat\delta}$, $\varepsilon_{\hat i\hat j\hat k}=\epsilon_{\hat i\hat j\hat k}$ (A24). Symbol and tensor coincide on hatted indices only.

**Global $\epsilon$/$\varepsilon$ convention `【v1.0】`.** Throughout §§7,8,12 the **Levi-Civita symbol $\epsilon$** (numeric $\pm1,0$) is used with **$\sqrt\gamma$/$\alpha$ factors shown explicitly** (matching DGREM.py: `LeviCivita` symbol + explicit $\sqrt{-g}$). Where the volume **tensor** $\varepsilon$ appears, the $\sqrt\gamma$ is absorbed. Every occurrence is tagged. Never silently mix the two (O22's self-identified most error-prone area, §17.3).

---

## 5. Tetrad / frame field $A^{\hat\alpha}{}_\mu$

**Name.** Tetrad (vierbein). The DGREM "vector potential."
**Definition.**
$$A^\mu{}_{\hat\alpha}A^\nu{}_{\hat\beta}\,g_{\mu\nu} = \eta_{\hat\alpha\hat\beta}\ \text{(B25 (3))},\qquad \eta_{\hat\mu\hat\nu}A^{\hat\mu}{}_\mu A^{\hat\nu}{}_\nu = g_{\mu\nu}\ \text{(O22 (100))}.$$
B25's move: promote $A^{\hat\alpha}{}_\mu$ to a Maxwell-like vector potential (one per tetrad label).
**Eulerian-adapted components (O22 (98)–(106)):**
$$A^{\hat 0}{}_\mu = (\alpha,0_i) = -n_\mu,\quad A^{\hat i}{}_\mu = (\beta^{\hat i},A^{\hat i}{}_i),\quad A^\mu{}_{\hat 0} = (1/\alpha,-\beta^i/\alpha) = n^\mu,\quad A^\mu{}_{\hat i} = (0_{\hat i},A^i{}_{\hat i}),$$
with $\beta^{\hat i}=A^{\hat i}{}_i\beta^i$ (101), $\delta_{\hat i\hat j}A^{\hat i}{}_i A^{\hat j}{}_j=\gamma_{ij}$ (102), $\delta^{\hat i\hat j}A^i{}_{\hat i}A^j{}_{\hat j}=\gamma^{ij}$ (106). Inverse: $A^{\hat\alpha}{}_\mu A^\mu{}_{\hat\beta}=\delta^{\hat\alpha}_{\hat\beta}$, $A^{\hat\alpha}{}_\mu A^\nu{}_{\hat\alpha}=\delta^\nu_\mu$.
**Index structure.** Tetrad index $\hat\alpha$ (0–3) + coordinate index $\mu$ (0–3). The spatial sub-block $A^{\hat i}{}_i$ ($3\times3$) is the DGREM "vector-potential three-field" ($\hat i$ = field label, $i$ = **coordinate** spatial component — see §12 frame note).
**Interpretation.** Local orthonormal basis; the "square root" of the spatial metric (DGREM evolves the tetrad, not $\gamma_{ij}$). Spatial $A^{\hat i}{}_i$ = vector potential; $\alpha,\beta^{\hat i}$ = scalar potentials.
**Gauge.** $\sqrt{-g}=\alpha\det(A^{\hat i}{}_i)$ removes the usual additive EM gauge $A_\mu\to A_\mu+\partial_\mu\psi$ (O22 §VI F). Tetrad triad rotation between slices is an extra gauge freedom, generated by $H^{\hat 0}{}_{\hat k}$ (§8.3).
**Mathematica.** Primary evolved variable; $4\times4$ tagged array; isolate spatial $3\times3$ block. Not diagonal except in test cases.

---

## 6. Spin connection $\omega^{\hat\alpha}{}_{\hat\beta}$

**Definition.** $\partial_{\hat\nu}e_{\hat\mu} = \omega^{\hat\alpha}{}_{\hat\mu\hat\nu}\,e_{\hat\alpha}$, $\omega^{\hat\alpha}{}_{\hat\beta}=\omega^{\hat\alpha}{}_{\hat\beta\hat\mu}\theta^{\hat\mu}$ (O22 (96)).
**Closed form (O22 (110)):**
$$\boxed{\;\omega_{\hat\alpha\hat\mu\hat\nu} = \tfrac12\big(c_{\hat\mu\hat\alpha\hat\nu} + c_{\hat\nu\hat\alpha\hat\mu} - c_{\hat\alpha\hat\mu\hat\nu}\big)\;}$$
**Christoffel-like form (B25 (10)):** $\omega^{\hat\alpha\hat\beta\hat\gamma} = -\tfrac12(F^{\hat\beta\hat\alpha\hat\gamma} + F^{\hat\gamma\hat\alpha\hat\beta} - F^{\hat\alpha\hat\beta\hat\gamma})$ — $\omega$ determined by $F^{\hat\alpha}$.
**Antisymmetry.** Metricity (O22 (97)) $\Rightarrow$ $\omega_{\hat\alpha\hat\beta\hat\mu}=-\omega_{\hat\beta\hat\alpha\hat\mu}$ (first two indices). This makes the Nester–Witten/Sparling forms expressible via $\omega$ alone.
**Generalized covariant derivative (AUTHORITATIVE = O22 (111)):**
$$D_\mu V^\nu{}_{\hat\alpha} = \partial_\mu V^\nu{}_{\hat\alpha} + \Gamma^\nu{}_{\mu\beta}V^\beta{}_{\hat\alpha} - \omega^{\hat\gamma}{}_{\hat\alpha\mu}V^\nu{}_{\hat\gamma}.$$
B25 (4) writes the tetrad term with opposite sign ($+\omega^{\hat\beta}{}_{\hat\alpha\mu}V^\nu{}_{\hat\beta}$); these reconcile through the antisymmetry of $\omega$ and an index-ordering convention — **adopt O22's minus** (§17.2(1)).
**Variance.** Non-tensorial connection (collection of 1-forms); antisymmetric in $[\hat\alpha\hat\beta]$ after lowering.
**Mathematica.** Build from $c^{\hat\alpha}{}_{\hat\mu\hat\nu}$ via the boxed formula; enforce first-two-index antisymmetry as an invariant; rank-3 hatted array.

### 6.1 Commutation coefficients $c^{\hat\alpha}{}_{\hat\mu\hat\nu}$
**Definition (2-form route, O22 (107)–(109)):**
$$F^{\hat\alpha}=d\theta^{\hat\alpha},\qquad F^{\hat\alpha}{}_{\mu\nu}=\partial_\mu A^{\hat\alpha}{}_\nu-\partial_\nu A^{\hat\alpha}{}_\mu,\qquad c^{\hat\alpha}{}_{\hat\mu\hat\nu}=F^{\hat\alpha}{}_{\hat\mu\hat\nu}=A^\mu{}_{\hat\mu}A^\nu{}_{\hat\nu}F^{\hat\alpha}{}_{\mu\nu}.$$
**Inverse (O22 (113)):** $F^{\hat\alpha}{}_{\hat\mu\hat\nu}=\omega^{\hat\alpha}{}_{\hat\nu\hat\mu}-\omega^{\hat\alpha}{}_{\hat\mu\hat\nu}$ — $F^{\hat\alpha}$ collects the part of $\omega$ antisymmetric in its **last** two indices.
**Subtlety.** Commutation coefficients via commutators (vector) vs exterior derivatives (2-form) coincide numerically in the orthonormal frame but transform differently; **DGREM uses the 2-form route** to preserve the EM analogy.

---

## 7. Field strength $F^{\hat\alpha}$ and the fields $E^{\hat\alpha}, B^{\hat\alpha}$

**Definition.** $F^{\hat\alpha} = dA^{\hat\alpha}$, components $F^{\hat\alpha}{}_{\mu\nu} = \partial_\mu A^{\hat\alpha}{}_\nu - \partial_\nu A^{\hat\alpha}{}_\mu$ (O22 (108) / B25 (7)).
**Electric/magnetic fields (O22 (114) / B25 (8)–(9)):**
$$E^{\hat\alpha}{}_\mu \equiv F^{\hat\alpha}{}_{\mu\nu}n^\nu,\qquad B^{\hat\alpha}{}_\mu \equiv (\star F^{\hat\alpha})_{\mu\nu}n^\nu = \epsilon_{\mu\nu\kappa}\partial^\nu A^{\hat\alpha\kappa}\ \text{(B25 (8))}.$$
`【v1.0】` In B25 (8) the three-index $\epsilon_{\mu\nu\kappa}$ is the **spatial** curl (the index range is spatial 1–3); $\sqrt\gamma$ is absorbed into the orthonormal $\epsilon$ (cf. (117c) and §4.2). Restated with explicit weight in (117c).
Reconstruction (O22 (115)):
$$F^{\hat\alpha}{}_{\mu\nu}=n_\mu E^{\hat\alpha}{}_\nu - n_\nu E^{\hat\alpha}{}_\mu - \varepsilon_{\mu\nu\lambda\sigma}n^\lambda B^{\hat\alpha\sigma},\qquad (\star F^{\hat\alpha})_{\mu\nu}=n_\mu B^{\hat\alpha}{}_\nu - n_\nu B^{\hat\alpha}{}_\mu + \varepsilon_{\mu\nu\lambda\sigma}n^\lambda E^{\hat\alpha\sigma}.$$
**Index structure.** $E^{\hat\alpha}{}_{\hat i}$, $B^{\hat\alpha}{}_{\hat i}$: field label $\hat\alpha$ (0–3) × spatial slot $\hat i$ (1–3); each a $4\times3$ block; purely spatial in the vector slot.
**Physical interpretation (B25):** Coulomb-like (not tidal). Schwarzschild: only nonzero electric component $E^{\hat t}{}_R = M/R^2$ (B25 (30)); magnetic $B\simeq M/R^3$ (dipole-like, partly toroidal).
**Mathematica.** $F^{\hat\alpha}{}_{\mu\nu}$ as antisymmetrized $\partial A$; derive $E,B$ via §3.4 ($F$-projector). DGREM.py builds $B$ as $\star(dA)\!\cdot\!n$ (carries the $\sqrt{-g}$ weight) — equivalent to the curl (117c).

### 7.1 First Bianchi identity (homogeneous Maxwell analog)
From $dF^{\hat\alpha}=ddA^{\hat\alpha}=0$ (O22 (118)):
$$\partial_i\big(\sqrt{\gamma}\,B^{\hat\alpha i}\big)=0\quad\text{(Gauss-magnetism, O22 (119))},$$
$$\partial_t\big(\sqrt{\gamma}\,B^{\hat\alpha k}\big)+\partial_i\Big[\sqrt{\gamma}\big(\alpha\,\epsilon^{ijk}E^{\hat\alpha}{}_j-\beta^i B^{\hat\alpha k}+\beta^k B^{\hat\alpha i}\big)\Big]=0\quad\text{(Faraday, O22 (120))}.$$
For $\hat\alpha=\hat0$: trivially satisfied ($B^{\hat0 i}=0$).

### 7.2 First Cartan structure equation (tetrad / "vector potential")  `【v1.0: √γ weight on (116) restored; ε/ε tagged; field label de-clashed in (117c)】`
O22 (116):
$$\partial_t A^{\hat i}{}_i - \partial_i\beta^{\hat i} = -\alpha E^{\hat i}{}_i - \varepsilon_{ilk}\beta^l B^{\hat i k} = -\alpha E^{\hat i}{}_i - \sqrt{\gamma}\,\epsilon_{ilk}\beta^l B^{\hat i k}.$$
(volume tensor $\varepsilon_{ilk}=\sqrt\gamma\,\epsilon_{ilk}$; with the **symbol** $\epsilon$ the $\sqrt\gamma$ is explicit.)
Constraints (O22 (117)):
$$E^{\hat 0}{}_i = \partial_i\ln\alpha,\qquad \sqrt{\gamma}\,B^{\hat 0 i}=0,\qquad \sqrt{\gamma}\,B^{\hat a k}=\epsilon^{ijk}\partial_i A^{\hat a}{}_j.$$
`【v1.0】` (117c) carries the $\sqrt\gamma$ with the symbol $\epsilon$ (O22 derivation eq (117); the O22 summary §VI B dropped it). The free field label is written $\hat a$ to keep it distinct from the summed coordinate index $i$; the curl runs per field label.

---

## 8. Nester–Witten form $u_{\hat\alpha}$ and the fields $D^{\hat\alpha}, H^{\hat\alpha}$

**Name.** Nester–Witten form (O22 $u_a$; B25 $U_{\hat\alpha}$ — same object). The field excitation ("$F$ in a medium").
**Definition (O22 (64)):** $u_a \equiv -\tfrac12\,\omega_{bc}\wedge\Sigma_a{}^{bc}$; component form (O22 (B1)) $u_a=-\tfrac12\omega_{bcd}\,\theta^d\wedge\Sigma_a{}^{bc}$.
**Hodge dual in terms of the connection (O22 (93); B25 (11)):**
$$(\star u_a)^{bc} = \omega^{[bc]}{}_a + \delta^b_a\,\omega^{[cd]}{}_d - \delta^c_a\,\omega^{[bd]}{}_d.$$
Contraction (O22 (94)): $(\star u_c)^{bc} = -2\,\omega^{[bc]}{}_c$; inversion (O22 (95)):
$$\omega^{[bc]}{}_a = (\star u_a)^{bc} - \tfrac12\delta^b_a(\star u_d)^{cd} + \tfrac12\delta^c_a(\star u_d)^{bd}.$$
**Heart of the formulation:** the antisymmetric part of $\omega$ is completely determined by $u_a$.
**Auxiliary fields (Eulerian, O22 (73); B25 (17)–(18)):** $H_a{}^\mu \equiv u_a{}^{\mu\nu}n_\nu$, $D_a{}^\mu \equiv -(\star u_a)^{\mu\nu}n_\nu$ (note the minus on $D$ — see §3.4). Reconstruction (O22 (74)–(75)) as in §3.4.
**Index structure.** $u_{a\mu\nu}$: non-tensorial collection $a$ (0–3) + antisymmetric $[\mu\nu]$. $D^{\hat\alpha}{}_{\hat i}, H^{\hat\alpha}{}_{\hat i}$ are $4\times3$ blocks, purely spatial. $D^{\hat\alpha}{}_{\hat i}$ are the **primary evolved gravitational variables** (alongside the tetrad).
**Mathematica.** Store $u_{a\mu\nu}$ as list of antisymmetric matrices; `★u_a` per-$a$; derive $D,H$ either from the §3.4 $u$-projector (documented signs) or, as DGREM.py does, algebraically from $E,B$ via §10. **Never apply the covariant exterior derivative $D$ to the $a$ index** (§8.4).

### 8.1 Sparling equation = Einstein equations
O22 (68): $du_a = t_a + \kappa T_a$. Component form (O22 (72)): $\partial_b[\sqrt{-g}\,(-\star u_a{}^{bc})] = \sqrt{-g}\,(t^c{}_a + \kappa T^c{}_a)$.
EFE equivalence (O22 (70)–(71)): $G^c{}_a = \tfrac{1}{\sqrt{-g}}\partial_b[\sqrt{-g}(-\star u_a)^{bc}] - t^c{}_a$. B25 (12),(16) with $U$ and $8\pi$.

### 8.2 Constraints and evolution (3+1 split)
Constraints (O22 (77)): $C_a \equiv \partial_i(\sqrt{\gamma}\,D_a{}^i) - \sqrt{\gamma}(\rho_a + \kappa P_a) = 0.$
Evolution (Ampère–Maxwell, O22 (78)):
$$F^k{}_a \equiv \partial_t(\sqrt{\gamma}\,D_a{}^k) - \partial_i[\sqrt{\gamma}(\alpha\,\epsilon^{kij}H_{aj}+\beta^i D_a{}^k-\beta^k D_a{}^i)] + \sqrt{\gamma}(j^k_a+\kappa J^k_a) = 0,$$
with $j^k_a=\alpha s^k_a-\beta^k\rho_a$ (O22 (79)), $J^k_a=\alpha S^k_a-\beta^k P_a$ (O22 (80)).
Constraint↔Einstein map (O22 (82)); constraint propagation (O22 (83)): $\partial_t(\sqrt{-g}\,C_a)+\partial_i(\sqrt{-g}\,F^i_a)=0$.

### 8.3 The free field $H^{\hat 0}{}_{\hat i}$ (tetrad-rotation gauge)
$H^{\hat 0}{}_{\hat i}$ not determined by any constitutive relation (O22 §V D); encodes spatial-tetrad rotation between slices. Geodesic gauge (O22 (130)–(131)): $\partial_t A^{\hat i}{}_i = -E^{\hat i}{}_i = -A^{\hat j}{}_i\,\epsilon^{\hat i}{}_{\hat j\hat k}H^{\hat 0\hat k}$ — infinitesimal rotation about $H^{\hat 0}$. **Treat $H^{\hat 0}{}_{\hat i}$ as a gauge input** alongside $\alpha,\beta^i$.

### 8.4 Non-tensorial collection index (CRITICAL implementation warning)
The index $a$ on $u_a$, $t_a$, $T_a$, $\rho_a$, … **labels a collection of four objects**, not a tensor slot. For each fixed $a$, $(u_a)_{bc}$ is a $(0,2)$ tensor; the collection is not a 3-index tensor. Consequences:
- The covariant exterior derivative $D$ (§2.5) applies only to genuinely tensorial indices — **never to $a$**.
- $u_a, t_a$ are non-unique (basis-dependent); (68) still holds.
- Non-tensoriality is physical (can be gauged away locally, like energy-momentum pseudotensors).
**Mathematica:** tag $a$ as `CollectionLabel`; forbid covariant-derivative routines from touching it.

---

## 9. Sparling form $t_{\hat\alpha}$ and gravitational charge/current $\rho_{\hat\alpha}, s^i_{\hat\alpha}$

**Definition (O22 (66)):** $t_a \equiv -\tfrac12(\omega^b{}_d\wedge\omega^d{}_c\wedge\Sigma_a{}^{bc} + \omega^d{}_a\wedge\omega_{bc}\wedge\Sigma_d{}^{bc})$, $t_a = t^b{}_a\,\Sigma_b$ (O22 (67)).

**Quadratic-in-connection component form (O22 (132)–(133); B25 (14)):**  `【v1.0: trace dummy d̂→λ̂ (defined 0–3 orthonormal generic)】`
$$t^{\hat\gamma}{}_{\hat\alpha} = F^{\hat\delta}{}_{\hat\beta\hat\alpha}\,(\star u)^{\hat\delta\hat\beta\hat\gamma} - \tfrac14\delta^{\hat\gamma}_{\hat\alpha}\,F^{\hat\delta}{}_{\hat\beta\hat\lambda}\,(\star u)^{\hat\delta\hat\beta\hat\lambda}$$
(B25 form: $t^{\hat\beta}{}_{\hat\alpha}=F^{\hat\gamma}{}_{\hat\kappa\hat\alpha}\star U^{\hat\kappa\hat\beta}{}_{\hat\gamma}-\tfrac14\delta^{\hat\beta}_{\hat\alpha}F^{\hat\gamma}{}_{\hat\kappa\hat\lambda}\star U^{\hat\kappa\hat\lambda}{}_{\hat\gamma}$ — same object, relabelled). $\hat\lambda$ is a 0–3 orthonormal trace dummy (O22 wrote $\hat d$; B25 wrote $\hat\lambda$).

**Projections — gravitational charge & current (O22 (76)):** $\rho_a \equiv n_\mu t^\mu{}_a$, $s^i_a \equiv \gamma^i{}_\mu t^\mu{}_a$.

**Explicit field expressions (O22 (134)–(137)):**
$$\rho_{\hat 0} = -\tfrac12(E^{\hat\alpha}{}_{\hat k}D_{\hat\alpha}{}^{\hat k} + B^{\hat\alpha}{}_{\hat k}H_{\hat\alpha}{}^{\hat k})\quad(134),$$
$$\rho_{\hat i} = -\epsilon_{\hat i\hat j\hat k}\,B^{\hat\alpha\hat j}D_{\hat\alpha}{}^{\hat k}\quad(135),$$
$$s^{\hat i}{}_{\hat 0} = -\epsilon^{\hat i\hat j\hat k}\,E^{\hat\alpha}{}_{\hat j}H_{\hat\alpha\hat k}\quad(136)\ \text{(gravitational Poynting flux)},$$
$$s^{\hat i}{}_{\hat j} = E^{\hat\alpha}{}_{\hat j}D_{\hat\alpha}{}^{\hat i} + B^{\hat\alpha}{}_{\hat i}H_{\hat\alpha}{}^{\hat j} - \tfrac12\delta^{\hat i}_{\hat j}(E^{\hat\alpha}{}_{\hat k}D_{\hat\alpha}{}^{\hat k} + B^{\hat\alpha}{}_{\hat k}H_{\hat\alpha}{}^{\hat k})\quad(137).$$

**`【v1.0 — C1 resolution】` Index placement of (137).** O22 (137) is reproduced **verbatim**: the magnetic term is $B^{\hat\alpha}{}_{\hat i}H_{\hat\alpha}{}^{\hat j}$, whose free indices ($\hat i$ down, $\hat j$ up) are written transposed relative to the LHS $s^{\hat i}{}_{\hat j}$ and the electric term. This is **notational, not a mathematical error**: (i) in the orthonormal frame spatial tetrad indices raise/lower with $\delta$, so up/down placement is numerically vacuous; (ii) on-shell the spatial stress is symmetric (it equals the symmetric Einstein projection $E_{ij}$ via O22 (82)), so the transpose changes nothing physical. DGREM.py implements exactly this contraction and reproduces Schwarzschild/Kerr. **Implementation:** electric part $\sum_{\hat\alpha}E^{\hat\alpha}{}_{\hat j}D_{\hat\alpha}{}^{\hat i}$, magnetic part $\sum_{\hat\alpha}B^{\hat\alpha}{}_{\hat i}H_{\hat\alpha}{}^{\hat j}$, trace $-\tfrac12\delta^{\hat i}_{\hat j}(E\!\cdot\!D+B\!\cdot\!H)$; no metric factors on spatial slots; assert $s^{\hat i}{}_{\hat j}=s^{\hat j}{}_{\hat i}$ on constraint-satisfying data only.

**Mathematica.** Provide both the $\omega$-quadratic form (133) and the field-bilinear forms (134)–(137); use the latter for diagnostics. (134),(135) are algebraic constraints among independently evolved variables (hold up to volume-averaging error in a finite-volume scheme, O22 §V D).

---

## 10. Constitutive relations ("spacetime as a medium")  `【v1.0 — C2 resolution: (127) corrected】`

Close the system by relating evolved $(D^{\hat\alpha}{}_{\hat i}, B^{\hat i}{}_{\hat k})$ to needed $(E^{\hat k}{}_{\hat i}, H^{\hat\alpha}{}_{\hat i})$. From O22 (95),(110). Full set (O22 (122)–(129)):

$$D^{\hat 0}{}_{\hat i} = -\epsilon_{\hat i\hat j\hat k}B^{\hat j\hat k}\quad(122)$$
$$D^{\hat k}{}_{\hat i} = -\tfrac12(E^{\hat k}{}_{\hat i}+E_{\hat i}{}^{\hat k})+\delta^{\hat k}_{\hat i}E^{\hat l}{}_{\hat l}\quad(123)$$
$$H^{\hat 0}{}_{\hat i} = \tfrac12\epsilon_{\hat i\hat j\hat k}E^{\hat j\hat k}\quad(124)$$
$$\boxed{H^{\hat k}{}_{\hat i} = -B_{\hat i}{}^{\hat k}+\tfrac12\delta^{\hat k}_{\hat i}B^{\hat l}{}_{\hat l}-\epsilon^{\hat k}{}_{\hat i\hat l}E^{\hat 0}{}_{\hat l}}\quad(125)\ \text{[O22 (125) / B25 (19)]}$$
$$E^{\hat 0}{}_{\hat i} = \tfrac32 D^{\hat 0}{}_{\hat i}-\tfrac12\epsilon_{\hat i\hat j\hat k}H^{\hat j\hat k}\quad(126)\ \text{[diagnostic only — see note]}$$
$$\boxed{E^{\hat j}{}_{\hat k} = -D^{\hat k}{}_{\hat j}+\tfrac12\delta^{\hat j}_{\hat k}D^{\hat l}{}_{\hat l}+\epsilon^{\hat j}{}_{\hat k\hat l}H^{\hat 0}{}_{\hat l}}\quad(127)\ \text{【v1.0: trace coefficient corrected −1/2 → +1/2】}$$
$$B^{\hat 0}{}_{\hat i} = -\epsilon_{\hat i\hat j\hat k}D^{\hat j\hat k}\quad(128)$$
$$B^{\hat i}{}_{\hat j} = \delta^{\hat i}_{\hat j}H^{\hat l}{}_{\hat l}-H^{\hat i}{}_{\hat j}+\tfrac12(H^{\hat j}{}_{\hat i}-H^{\hat i}{}_{\hat j}+\epsilon^{\hat i}{}_{\hat j\hat k}D^{\hat 0\hat k})\quad(129)$$

**`【v1.0 — C2 derivation summary】`** O22 (123) gives $\mathrm{tr}\,D = 2\,\mathrm{tr}\,E$. The inverse must therefore give $\mathrm{tr}\,E = \tfrac12\mathrm{tr}\,D$. O22 (127) and B25 (20) both print $-\tfrac12\delta^{\hat j}_{\hat k}D^{\hat l}{}_{\hat l}$, which gives $\mathrm{tr}\,E = -\tfrac52\mathrm{tr}\,D$ — **a contradiction forcing $\mathrm{tr}\,D=\mathrm{tr}\,E=0$** (the audit's Critical finding). First-principles re-derivation from O22 (93)+(113) ($D_{\hat k}{}^{\hat i}=-\omega_{\hat i\hat 0\hat k}+\delta_{\hat i\hat k}\,\omega_{\hat j\hat 0\hat j}$, $E_{\hat k\hat i}=\omega_{\hat k\hat 0\hat i}-\omega_{\hat k\hat i\hat 0}$) gives $\mathrm{tr}\,D=2\,\mathrm{tr}\,E$ unconditionally, confirming (123). DGREM.py implements (123) with the $+1$ trace coefficient and never uses (127). **Resolution:** (123) is correct; the $-\tfrac12$ in (127) is a typo shared O22→B25; corrected to $+\tfrac12$ (boxed above), giving $\mathrm{tr}\,E=\tfrac12\mathrm{tr}\,D$ — a consistent inverse. The dependent $\sqrt\gamma$-evolution coefficient in (121) is corrected accordingly (§12.1).

**`【v1.0】` Note on (126).** Diagnostic-only and **off the evolution path**: $E^{\hat 0}{}_{\hat i}$ is fixed operationally by the gauge constraint (117a) $E^{\hat 0}{}_{\hat i}=\partial_{\hat i}\ln\alpha$, and (126) is never used by DGREM.py. Its $\tfrac32$ coefficient belongs to the $\hat 0$-block inverse relations and was **not** independently re-derived; retained verbatim from O22. Re-derive only if (126) is later used as an independent diagnostic. This does not gate the build.

**Evolution-critical pair:** only (125),(127) are needed for evolution (O22 §V D); $E^{\hat 0}, B^{\hat 0}$ are gauge-fixed by (117). B25 lists exactly (125),(127) as its constitutive pair (19),(20).

**Embedded algebraic constraints.** (122)+(123) imply $D_{\hat i\hat j}$ is **symmetric** ($D^{\hat i}{}_{\hat j}=D^{\hat j}{}_{\hat i}$) — a **derived** consequence, not a standalone axiom `【v1.0: was mis-cited "(128)-summary"; O22's own summary/derivation numbering for it is inconsistent】`. $D^{\hat 0}{}_{\hat k}$ relates to the antisymmetric part of $B_{\hat i\hat j}$.

**Frame note `【v1.0】`.** These relations hold in the **tetrad** frame (hatted spatial slots). Evolved/flux variables carry **coordinate** spatial slots; convert at this boundary via $A^{\hat i}{}_\mu$/$A^\mu{}_{\hat i}$ (see §12). DGREM.py performs exactly this projection before applying the constitutive relations.

**Mathematica.** Forward substitution rules; enforce $D_{\hat i\hat j}=D_{\hat j\hat i}$ as invariant. Note O22 (127) uses $-D^{\hat k}{}_{\hat j}$ (transposed) vs B25 (20) $-D^{\hat j}{}_{\hat k}$ — equal by D-symmetry (§17.2(2)).

---

## 11. Charges, currents, and Lorentz force (B25 packaging)

Diagnostic repackagings of the O22 Sparling projections (§9).

### 11.1 Maxwell equations, vector-calculus form (B25 (21)–(24))
$$\partial_t(\sqrt{\gamma}\,B^{\hat\alpha}) + \nabla\times[E^{\hat\alpha}-\beta\times B^{\hat\alpha}] = 0\quad(21)$$
$$\partial_t(\sqrt{\gamma}\,D^{\hat\alpha}) - \nabla\times[H^{\hat\alpha}-\beta\times D^{\hat\alpha}] = -\alpha[j^{\hat\alpha}+8\pi J^{\hat\alpha}] + \beta\,q^{\hat\alpha}\quad(22)$$
$$\nabla\cdot B^{\hat\alpha} = 0\quad(23),\qquad \nabla\cdot D^{\hat\alpha} = q^{\hat\alpha}+8\pi Q^{\hat\alpha}\quad(24)$$
with $\sqrt{\gamma}=\sqrt{-g}/\alpha$.

### 11.2 Spacetime charge density and current (B25 (25)–(28))  `【v1.0: I_î resolved; implement via (137)】`
$$q_{\hat 0} = -\tfrac{\sqrt{\gamma}}{2}[E\cdot D + B\cdot H]\quad(25)\quad[=\sqrt\gamma\,\rho_{\hat0}]$$
$$q_{\hat i} = -\sqrt{\gamma}\,(B\times D)_{\hat i}\quad(26)\quad[=\sqrt\gamma\,\rho_{\hat i}]$$
$$j_{\hat 0} = -\sqrt{\gamma}\,E\times H\quad(27)\quad[=\sqrt\gamma\,s^{\hat i}_{\hat0}]$$
$$j_{\hat i} = \sqrt{\gamma}\,(E\!:\!D_{\hat i} + B\!:\!H_{\hat i} + q_{\hat 0}I_{\hat i})\quad(28)$$
**`【v1.0 — I_î resolution】`** B25 (28) is **schematic**. The spatial current equals $\sqrt\gamma\times$ the explicit O22 Sparling stress (137): $j_{\hat i}=\sqrt\gamma\,s^{\hat i}{}_{\hat j}$-current. Since $q_{\hat0}=-\tfrac{\sqrt\gamma}{2}(E\cdot D+B\cdot H)$, the term $q_{\hat0}I_{\hat i}$ reproduces exactly the $-\tfrac12\delta(E\cdot D+B\cdot H)$ **trace term** of (137); i.e. $I_{\hat i}$ is the Kronecker/identity structure, **not an independent field**. **Implement the spatial current via (136)/(137) directly** (as DGREM.py does); do not introduce a free-floating $I_{\hat i}$. The colon products are subsumed.
$Q^{\hat\alpha},J^{\hat\alpha}$ are external (matter) density/current; zero in B25's vacuum BBH study.

### 11.3 Effective Lorentz force (B25 (31)) — diagnostic, off evolution path  `【v1.0: operators annotated】`
$$F_{\hat i} = E_{\hat i}\cdot j_{\hat 0} + E^{\hat 0}{}_{\hat i}\,q_{\hat 0} + (j\times B)_{\hat i}\quad\Longleftrightarrow\quad \mathbf F = \rho\mathbf E - \mathbf J\times\mathbf B.$$
Presented verbatim from B25 (31). The index form $+(j\times B)_{\hat i}$ and the vector form $-\mathbf J\times\mathbf B$ reconcile through cross-product ordering ($j\times B=-B\times j$). The $\cdot$ here contracts the field label $\hat\alpha$ while retaining the free spatial index. Not on the evolution path; not implemented in the active DGREM.py path. Schwarzschild check: $F^{\hat R}\simeq E^{\hat 0}{}_R\,q_{\hat 0}=q_{\hat 0}M/R^2$ (exact Coulomb).

---

## 12. The complete DGREM system (consolidated, O22 §VI)

**State vector (evolved):** $\vec U = \{A^{\hat k}{}_i,\ D^{\hat\alpha}{}_i,\ \rho_{\hat\alpha},\ P_{\hat\alpha}\}$ — 25 gravitational (9 tetrad $A^{\hat k}{}_i$ + 12 $D^{\hat\alpha}{}_i$ + 4 $\rho_{\hat\alpha}$) + 4 matter $P_{\hat\alpha}$.
**Auxiliary:** $\vec Q=\{\sqrt\gamma,\ E^{\hat\alpha}{}_i,\ B^{\hat k}{}_i,\ H^{\hat\alpha}{}_i,\ s^i_{\hat\alpha},\ S^i_{\hat\alpha},\ Q_{\hat\alpha}\}$.
**Free/gauge:** $\{\alpha,\ \beta^i,\ H^{\hat 0}{}_{\hat k}\}$; matter fluxes $S^k_{\hat\alpha}$.

**`【v1.0】` Frame of spatial slots (intentional, O22).** Evolved/flux variables carry **coordinate** spatial slots ($A^{\hat k}{}_i$, $D^{\hat\alpha}{}_i$, etc.) for flux-conservative form; the constitutive/algebraic relations §10 hold in the **tetrad** frame (hatted slots). Convert only at the constitutive boundary via the tetrad $A^{\hat i}{}_\mu$ (DGREM.py does exactly this). Tag each field's spatial-slot frame in the type system.

### 12.1 Evolution equations  `【v1.0: (116) √γ; (121) coefficient corrected】`
| # | Name | Equation |
|---|---|---|
| (116) | First Cartan structure | $\partial_t A^{\hat i}{}_i - \partial_i\beta^{\hat i} = -\alpha E^{\hat i}{}_i - \sqrt\gamma\,\epsilon_{ilk}\beta^l B^{\hat i k}$ |
| (120) | First Bianchi (Faraday) | $\partial_t\sqrt\gamma B^{\hat\alpha k} + \partial_i\sqrt\gamma(\alpha\epsilon^{ijk}E^{\hat\alpha}{}_j-\beta^i B^{\hat\alpha k}+\beta^k B^{\hat\alpha i})=0$ |
| (78) | Einstein/Sparling (Ampère) | $\partial_t\sqrt\gamma D^{\hat\alpha k}-\partial_i\sqrt\gamma(\alpha\epsilon^{kij}H^{\hat\alpha}{}_j+\beta^i D^{\hat\alpha k}-\beta^k D^{\hat\alpha i})=-\sqrt\gamma(j^k_{\hat\alpha}+\kappa J^k_{\hat\alpha})$ |
| (89) | Grav. energy-momentum conservation | $\partial_t\sqrt\gamma\rho_{\hat\alpha}+\partial_i\sqrt\gamma j^i_{\hat\alpha}=-\kappa\sqrt\gamma Q_{\hat\alpha}$ |
| (90) | Matter energy-momentum conservation | $\partial_t\sqrt\gamma P_{\hat\alpha}+\partial_i\sqrt\gamma J^i_{\hat\alpha}=\sqrt\gamma Q_{\hat\alpha}$ |
| (121) | Auxiliary $\sqrt\gamma$ evolution | $\partial_t\sqrt\gamma-\partial_i(\sqrt\gamma\beta^i)=-\tfrac12\alpha\sqrt\gamma D^{\hat k}{}_{\hat k}$ `【v1.0: 5/2 → −1/2】` |

**`【v1.0】` (121) derivation.** From O22 (C5) $d\Sigma_{\hat0}=-E^{\hat i}{}_{\hat i}\Sigma$ with the corrected trace $E^{\hat i}{}_{\hat i}=\tfrac12 D^{\hat i}{}_{\hat i}$ (from corrected (127)), giving coefficient $-\tfrac12$. Confirmed independently by the determinant evolution of $\sqrt\gamma=\det(A^{\hat i}{}_i)$ via (116): $\partial_t\ln\sqrt\gamma\supset -\alpha\,\mathrm{tr}\,E=-\tfrac12\alpha\,\mathrm{tr}\,D$.

### 12.2 Differential constraints  `【v1.0: (117c) √γ restored】`
| # | Name | Equation |
|---|---|---|
| (117a) | Cartan (scalar potential) | $E^{\hat 0}{}_i=\partial_i\ln\alpha$ |
| (117b) | Cartan | $\sqrt\gamma\,B^{\hat 0 i}=0$ |
| (117c) | Cartan (curl of vector potential) | $\sqrt\gamma\,B^{\hat a k}=\epsilon^{ijk}\partial_i A^{\hat a}{}_j$ |
| (119) | First Bianchi (Gauss-magnetism) | $\partial_i\sqrt\gamma B^{\hat\alpha i}=0$ |
| (77) | Hamiltonian + momentum (Gauss-electric) | $\partial_i\sqrt\gamma D^{\hat\alpha i}=\sqrt\gamma(\rho_{\hat\alpha}+\kappa P_{\hat\alpha})$ |

### 12.3 Constitutive relations (evolution-critical pair)  `【v1.0: (127) corrected】`
$$H^{\hat k}{}_{\hat i}=-B_{\hat i}{}^{\hat k}+\tfrac12\delta^{\hat k}_{\hat i}B^{\hat l}{}_{\hat l}-\epsilon^{\hat k}{}_{\hat i\hat l}E^{\hat 0}{}_{\hat l}\ (125),\qquad E^{\hat j}{}_{\hat k}=-D^{\hat k}{}_{\hat j}+\tfrac12\delta^{\hat j}_{\hat k}D^{\hat l}{}_{\hat l}+\epsilon^{\hat j}{}_{\hat k\hat l}H^{\hat 0}{}_{\hat l}\ (127).$$

### 12.4 Gravitational currents and force (closing)
$$j^k_{\hat\alpha}=\alpha s^k_{\hat\alpha}-\beta^k\rho_{\hat\alpha}\ (79),\quad J^k_{\hat\alpha}=\alpha S^k_{\hat\alpha}-\beta^k P_{\hat\alpha}\ (80),$$
$$s^{\hat i}{}_{\hat 0}=-\epsilon^{\hat i\hat j\hat k}E^{\hat\alpha}{}_{\hat j}H_{\hat\alpha\hat k}\ (136),\quad s^{\hat i}{}_{\hat j}\ \text{as (137)},$$
$$Q_{\hat 0}=E^{\hat i}{}_{\hat j}S_{\hat i}{}^{\hat j}-E^{\hat 0}{}_{\hat j}P^{\hat j}\ (138),\quad Q_{\hat i}=E^{\hat k}{}_{\hat i}S_{\hat k}{}^{\hat 0}+E^{\hat 0}{}_{\hat i}P_{\hat 0}+\epsilon_{\hat i\hat j\hat k}B^{\hat l\hat j}S^{\hat k}{}_{\hat l}\ (139).$$

### 12.5 Algebraic constraints  `【v1.0: D^0 relation re-labelled (122); D-symmetry stated as derived】`
$$D^{\hat 0}{}_{\hat i}=-\epsilon_{\hat i\hat j\hat k}B^{\hat j\hat k}\ (122),\quad D^{\hat i}{}_{\hat j}=D^{\hat j}{}_{\hat i}\ (\text{derived from (122)+(123)}),$$
$$\rho_{\hat 0}=-\tfrac12(E^{\hat\alpha}{}_{\hat k}D_{\hat\alpha}{}^{\hat k}+B^{\hat\alpha}{}_{\hat k}H_{\hat\alpha}{}^{\hat k})\ (134),\quad \rho_{\hat i}=-\epsilon_{\hat i\hat j\hat k}B^{\hat\alpha\hat j}D_{\hat\alpha}{}^{\hat k}\ (135).$$

### 12.6 Minimal evolved set
With constrained transport, **only (116) and (78) need be evolved**; others follow as exterior derivatives or constraints. A staggered scheme can reduce to a minimum of **21** variables (O22 §VII).

### 12.7 Key structural differences from Maxwell
1. **Four** EM-like fields $(E^{\hat\alpha}{}_i, B^{\hat\alpha}{}_i)$; $\hat\alpha=\hat0$ purely electric.
2. **Quadratic source terms** ($j^\mu_{\hat\alpha}$ sourced by the fields — gravity gravitates; nonlinear).
3. **No additive gauge freedom** $A\to A+d\psi$ (since $\sqrt\gamma=\det A^{\hat i}{}_k$); must evolve (116).
4. **Extra gauge freedoms:** $n^\mu$ (foliation/shift) and $H^{\hat 0}{}_{\hat i}$ (tetrad rotation).

---

## 13. Energy-momentum conservation and exchange

**Global conservation (O22 (84)):** $d(t_a+\kappa T_a)=0$ — total current $J_a=\star(t_a+\kappa T_a)$ globally conserved.
**Separate (non)conservation (O22 (85)–(88)):** $dT_a=\omega^b{}_a\wedge T_b$, $dt_a=-\kappa\,\omega^b{}_a\wedge T_b$; component form $\partial_\mu\sqrt{-g}\,T^\mu{}_a=\sqrt{-g}\,\omega^b{}_{a\mu}T^\mu{}_b$ (87), $\partial_\mu\sqrt{-g}\,t^\mu{}_a=-\kappa\sqrt{-g}\,\omega^b{}_{a\mu}T^\mu{}_b$ (88).
**3+1 exchange (O22 (89)–(90))** with $Q_a = -(\omega^b{}_{at}+\omega^b{}_{ai}\beta^i)P_b + \alpha\,\omega^b{}_{ai}S^i_b$ (O22 (91)).
**Source-free total (O22 (92)):** $\partial_t[\sqrt\gamma(\rho_a+\kappa P_a)]+\partial_i[\sqrt\gamma(\alpha(s^i_a+\kappa S^i_a)-\beta^i(\rho_a+\kappa P_a))]=0$. Geometric source terms eliminated — pure flux-conservative form in any spacetime.
**Mathematica.** $Q_a$ computable from $E,B$ and matter $P,S$ via (138)–(139).

---

## 14. Matter sector  `【v1.0: DT_a=0 clarified】`

**Energy-momentum 3-form (O22 (69)):** $T_a=T^\mu{}_a\Sigma_\mu$.
**Projections (O22 (76)):** $P_a\equiv n_\mu T^\mu{}_a$, $S^i_a\equiv\gamma^i{}_\mu T^\mu{}_a$.
**Local conservation.** O22 footnote 4 writes $DT_a=0$ as **formal/covariant shorthand** for $\nabla_\mu T^\mu{}_a=0$. **Operationally** (since $a$ is non-tensorial, §8.4) it is implemented via the $d+\omega\wedge$ form (O22 (85)/(87)): $dT_a=\omega^b{}_a\wedge T_b$, i.e. $\partial_\mu(\sqrt{-g}T^\mu{}_a)=\sqrt{-g}\,\omega^b{}_{a\mu}T^\mu{}_b$. **Never apply the exterior-covariant $D$ to the collection index $a$.**
**Closure.** Matter-model dependent (not supplied by DGREM). B25's BBH study is vacuum: $T_a=0$.
**Mathematica.** Pluggable matter module supplies $T^\mu{}_a$ (or $P_{\hat\alpha},S^k_{\hat\alpha}$); vacuum default reproduces B25.

---

## 15. Geometric scaffolding

### 15.1 Hypersurface forms $\Sigma_{a_1\dots a_r}$
**Definition (O22 (50)):** $\Sigma_{a_1\dots a_r}=\tfrac{1}{(4-r)!}\varepsilon_{a_1\dots a_r a_{r+1}\dots a_4}\theta^{a_{r+1}}\wedge\dots\wedge\theta^{a_4}$.
**Identity (O22 (51)):** $\theta^b\wedge\Sigma_{a_1\dots a_r}=(-1)^{r+1}r\,\delta^b_{[a_1}\Sigma_{a_2\dots a_r]}$.
**Role.** Building blocks of $u_a,t_a,T_a$. Generate from $\varepsilon$ and the coframe.

### 15.2 Curvature/torsion forms and Bianchi identities
**Cartan structure (O22 (52)–(53)):** $\Xi^a=d\theta^a+\omega^a{}_b\wedge\theta^b$, $\Omega^a{}_b=d\omega^a{}_b+\omega^a{}_c\wedge\omega^c{}_b$.
**Metric compatibility (O22 (54)):** $dg_{ab}=\omega_{ab}+\omega_{ba}$.
**Curvature↔tensor (O22 (55),(57)–(59)):** $\Omega^a{}_b\wedge\Sigma_{cd}=R^a{}_{bcd}\Sigma$; $\Omega_{ab}\wedge\Sigma^{ac}=R_b{}^c\Sigma$; $\Omega_{ab}\wedge\Sigma^{ab}=R\Sigma$; $-\tfrac12\Omega_{ab}\wedge\Sigma^{dab}=G^c{}_d\Sigma_c$.
**Bianchi (O22 (60)–(63)).** **GR uses $\Xi^a=0$.** Torsionful generalization optional (O22 §VI F footnote).

### 15.3 Two inequivalent "electromagnetic-like" field definitions (DISTINGUISH)
- **Curvature route (GEM, NOT used):** $F^{\hat\alpha\hat\beta}{}_{\mu\nu}\equiv R^{\hat\alpha\hat\beta}{}_{\mu\nu}$ (B25 (6); O22 (162)–(164)); $E^{\hat\alpha\hat\beta}{}_\mu=n^\nu F^{\hat\alpha\hat\beta}{}_{\mu\nu}$, etc. **Tidal** (Schwarzschild $E^{\hat r\hat r}_0\sim-2M/r^3$); Einstein eqs not Maxwell-like (one order too high).
- **Tetrad route (DGREM, USED):** $F^{\hat\alpha}=dA^{\hat\alpha}$ (one order lower). **Coulomb-like**; exact Maxwell structure.
**Mathematica:** keep GEM in a separate, clearly-named module; never feed it into DGREM evolution.

### 15.4 Gauge-theory structure (O22 §VI H — context)  `【v1.0: λ_α̂ defined】`
Yang-Mills template: $A=A_\alpha dx^\alpha=A^{\hat\alpha}{}_\alpha\lambda_{\hat\alpha}dx^\alpha$ (158), where **$\lambda_{\hat\alpha}$ are the generators of the Lie algebra** (the gauge-group generator basis); $D_\alpha=\partial_\alpha+A_\alpha$ (159); $F_{\alpha\beta}=\partial_\alpha A_\beta-\partial_\beta A_\alpha+[A_\alpha,A_\beta]$ (160); $S_{YM}=\tfrac14\int d^4x\,\mathrm{tr}(F_{\alpha\beta}F^{\alpha\beta})$ (161). For DGREM the basis 1-forms are the gauge potential; the action equivalent to Einstein–Hilbert up to a boundary term is (O22 (170)): $S=\int d^4x\,\tfrac{\sqrt{-g}}{4\kappa}F^{\hat\alpha}{}_{\mu\nu}\star u_{\hat\alpha}{}^{\mu\nu}$; the canonical momentum conjugate to the coframe is the Nester–Witten form.

---

## 16. Analytic test solutions (validation targets, B25)

### 16.1 Schwarzschild (nonrotating)
Metric (B25 (29)): $ds^2=-(1-r_s/R)dt^2+(1-r_s/R)^{-1}dR^2+R^2d\Omega^2$, $r_s=2M$.
Diagonal tetrad (B25): $A^{\hat 0}{}_\nu=(1-r_s/R)^{1/2}\delta^0_\nu$, $A^{\hat r}{}_\nu=(1-r_s/R)^{-1/2}\delta^1_\nu$, $A^{\hat\theta}{}_\nu=R\,\delta^2_\nu$, $A^{\hat\phi}{}_\nu=R\sin\theta\,\delta^3_\nu$.
**Validation:** only nonzero electric component $E^{\hat t}{}_R=M/R^2$ (B25 (30)) — Coulomb field of charge $M$. Magnetic $B\simeq M/R^3$. Electrostatic Lorentz force $F^{\hat R}\simeq q_{\hat 0}M/R^2$. (DGREM.py reproduces this.)

### 16.2 Kerr (rotating)
Spin $\chi=0.9$; quasi-isotropic coordinates; numerical tetrad; Z4c/moving-puncture. Far-field $E^{\hat tR}\simeq M/R^2+\mathcal O(R^{-4})$; Wald-like toroidal magnetic geometry; field penetrates horizon for rapid spin. (B25 Appendix C; DGREM.py Boyer-Lindquist/quasi-isotropic/Kerr-Schild reproduce far-field scaling.)

### 16.3 Binary black hole (B25)
Equal-mass nonspinning, $a=11M$; Bowen–York/TwoPunctures; Z4c/moving-puncture. Diagnostics: two-point-charge electric field; toroidal→bar-deformed ($m=2$) magnetic field; quadrupolar striped-wind Poynting flux $j_{\hat 0}$; ringdown via $v\simeq E^{\hat r\hat\phi}/|B^{\hat r}|$.

**Mathematica.** §16.1 is the primary closed-form unit test: tetrad → $F$ → projection → confirm $E^{\hat t}{}_R=M/R^2$, $B^{\hat0i}=0$. **`【v1.0】` Add a `tr D ≠ 0` test** (non-static slicing or constructed field) to exercise the corrected (121)/(127) coefficients — static cases pass for either sign.

---

## 17. Notation reconciliation (O22 ↔ B25)

Resolve in favour of **O22** unless stated; provide adapters for either paper.

### 17.1 Symbol mapping
| Concept | O22 | B25 | Internal |
|---|---|---|---|
| Nester–Witten form | $u_a$, $\star u_a$ | $U_{\hat\alpha}$, $\star U$ | use $u_{\hat\alpha}$, accept $U$ as alias |
| Einstein coupling | $\kappa$ ($=8\pi$) | $8\pi$ | symbol $\kappa$, value $8\pi$ |
| Field-label index | $a$ (0–3) | $\hat\alpha$ (0–3) | $\hat\alpha$ |
| Tetrad field strength | $F^{\hat\alpha}{}_{\mu\nu}$ (108) | (7) | identical |
| Curvature field strength (GEM) | $R^{\hat\alpha\hat\beta}{}_{\mu\nu}$ (162) | (6) | identical — keep separate (§15.3) |
| Sparling tensor | $t^b{}_a$ (133) | $t^{\hat\beta}{}_{\hat\alpha}$ (14) | identical object |
| Grav. charge density | $\rho_{\hat\alpha}$ (76),(134) | $q_{\hat\alpha}$ (25)–(26) | $q_{\hat\alpha}=\sqrt\gamma\,\rho_{\hat\alpha}$ |
| Grav. current / Poynting | $s^i_{\hat\alpha}$, $j^k_{\hat\alpha}$ | $j_{\hat\alpha}$ (27)–(28) | $j^{\rm B25}_{\hat\alpha}=\sqrt\gamma\,s_{\hat\alpha}$ (all components, §17.3) |

### 17.2 Sign / index-ordering reconciliations
1. **Spin-connection covariant derivative.** O22 (111) minus vs B25 (4) plus; reconcile via $\omega$ first-two-index antisymmetry + ordering. **Adopt O22 minus.**
2. **(127)/(20) transpose of $D$.** O22 (127) $-D^{\hat k}{}_{\hat j}$ vs B25 (20) $-D^{\hat j}{}_{\hat k}$ — equal by $D^{\hat i}{}_{\hat j}=D^{\hat j}{}_{\hat i}$. `【v1.0】` The **trace coefficient** in both is corrected $-\tfrac12\to+\tfrac12$ (§10, C2); the transpose itself is harmless.
3. **(125)/(19) index order on $B,E$.** Notational ($\delta$-raising in tetrad frame); $E^{\hat0}{}_{\hat l}=E^{\hat l}{}_{\hat0}$ up to ordering. Implement O22 ordering.
4. **Magnetic field from vector potential.** B25 (8) $B^{\hat\alpha}{}_\mu=\epsilon_{\mu\nu\kappa}\partial^\nu A^{\hat\alpha\kappa}$ vs O22 (117c) $\sqrt\gamma B^{\hat ik}=\epsilon^{ijk}\partial_i A^{\hat i}{}_j$. Same curl; B25 absorbs $\sqrt\gamma$ into the orthonormal $\epsilon$. **Track $\sqrt\gamma$ explicitly** (v1.0 (117c)).
5. **Lapse typo.** O22 prints $\alpha=-1/g^{tt}$; correct $\alpha=(-g^{tt})^{-1/2}$. **Use corrected** (§3.2). `【v1.0: frozen】`

### 17.3 Density-weight bookkeeping  `【v1.0: blanket √γ confirmed component-by-component】`
B25 (25)–(28) carry explicit $\sqrt\gamma$; O22 (134)–(137) do not. The relation $j^{\rm B25}_{\hat\alpha}=\sqrt\gamma\,s^{\rm O22}_{\hat\alpha}$ (and $q=\sqrt\gamma\rho$) holds **component-by-component, including the spatial current** $j_{\hat i}=\sqrt\gamma\times$(137) — confirmed by DGREM.py, which multiplies every component by $\sqrt\gamma$. **Pick O22-unweighted core + a thin $\sqrt\gamma$-weighted diagnostic layer; convert uniformly at the boundary.**

### 17.4 Two field families summary
| Family | Field strength | Fields | Character | Use |
|---|---|---|---|---|
| Tetrad (DGREM) | $F^{\hat\alpha}=dA^{\hat\alpha}$ | $E^{\hat\alpha}{}_i,B^{\hat\alpha}{}_i$ Coulomb-like | one order lower | **evolved** |
| Curvature (GEM) | $R^{\hat\alpha\hat\beta}{}_{\mu\nu}$ | tidal | one order higher | comparison only |

---

## 18. Mathematica 14.3 representation summary

**Index infrastructure (build first).** Define the index families (§1.1) as tagged symbol heads incl. the hatted 0–3 orthonormal generic ($\hat\lambda$); explicit tetrad↔coordinate conversion via $A^{\hat\alpha}{}_\mu$, $A^\mu{}_{\hat\alpha}$. Add a `CollectionLabel` tag for the non-tensorial $\hat\alpha$ on $u,t,T,\rho,P,E,B,D,H$ (§8.4); forbid covariant derivatives on it. Represent the volume **tensor** $\varepsilon$ separately from the **symbol** $\epsilon$ with explicit $\sqrt{-g}$ handling (§4); use the symbol + explicit $\sqrt\gamma$ throughout the 3+1 equations.

**Core objects.** Tetrad $A^{\hat\alpha}{}_\mu$ $4\times4$ tagged array, spatial block isolated (coordinate spatial slot). Spin connection $\omega_{\hat\alpha\hat\mu\hat\nu}$ rank-3 hatted, antisymmetric first two. $F^{\hat\alpha}{}_{\mu\nu}$ as antisymmetrized $\partial A$. Eulerian $F$-projector implemented once (§3.4); $(D,H)$ obtained via §10 (Python route). $(E,B,D,H)^{\hat\alpha}{}_{\hat i}$ $4\times3$ tagged arrays. Hodge dual with explicit $1/p!$ (§2.4).

**System assembly.** (i) Evolve (116),(78); (ii) constraints (77),(119),(117) with $\sqrt\gamma$; (iii) constitutive substitutions (125),(127) **[corrected (127)]**; (iv) algebraic/diagnostic (122)–(124),(126 diagnostic),(128),(129),(134)–(139). Carry $\sqrt\gamma$ as an independently evolvable variable **[corrected (121), coefficient $-\tfrac12$]**.

**Gauge inputs.** $\alpha,\beta^i,H^{\hat0}{}_{\hat i}$ free. **Matter.** Pluggable $T^\mu{}_{\hat\alpha}$ or $P_{\hat\alpha},S^k_{\hat\alpha}$; vacuum default.

**Validation.** Symbolic Schwarzschild (§16.1): $E^{\hat t}{}_R=M/R^2$, $B^{\hat\alpha\hat0i}=0$. Check constraint propagation (83) and source-free total conservation (92). **Add a $\mathrm{tr}\,D\neq0$ test** to exercise the corrected (121)/(127) coefficients (static cases are insensitive to them).

**Numerical-only items (out of symbolic scope).** Constrained-transport/Yee staggering, divergence/curl cleaning, finite-volume flux limiting — discretization concerns; the symbolic layer outputs the flux-balance form they consume.

---

## Appendix: equation-number cross-index

- **O22 (PRD 105, 124038):** Sparling/GR forms (50)–(71); Maxwell analogy & constraints (72)–(92); connection (93)–(115); evolution/constraints/constitutive (116)–(139); DGREM summary (140)–(157); gauge theory (158)–(170); differential-forms primer (A1)–(A33); Hodge-dual derivation (B1)–(B4); $\sqrt\gamma$ derivation (C1)–(C5).
- **B25 (PRL 135, 101401):** action & field strength (1)–(7); fields & spin connection (8)–(14); Maxwell eqs & constitutive (15)–(20); vector-calculus Maxwell (21)–(24); charges/currents (25)–(28); Schwarzschild & Lorentz force (29)–(31); tetrads & analytic fields (A1)–(C4).

> **Specification status: READY FOR ARCHITECTURE.** Both Critical findings resolved (C1 notational; C2 a shared O22→B25 typo, corrected by first-principles derivation + Python + user confirmation). All Major findings affecting mathematical correctness resolved with explicit implementation directives. One residual ((126) $\tfrac32$) is diagnostic-only and off the evolution path. See `DGREM_Resolution_Report.md`. Attached freeze condition: the Mathematica verification suite must include a $\mathrm{tr}\,D\neq0$ configuration to exercise the corrected (121)/(127) coefficients.
