# DGREM Implementation Specification

**Differential forms, General Relativity, and Electromagnetism (DGREM): a mathematically complete reference for symbolic implementation**

> Target environment: Wolfram Mathematica 14.3, research-grade symbolic GR framework.
> This document is a *mathematical implementation specification*, not a paper summary and not source code. Every object is given with full index structure, variance, frame dependence, dependencies, and symbolic-representation guidance, so that DGREM can be reconstructed without access to the original papers.

## 0. Source material and authority hierarchy

This specification is synthesized from two papers:

- **[O22]** H. Olivares, I. M. Peshkov, E. R. Most, F. M. Guercilena, L. J. Papenfort, *New first-order formulation of the Einstein equations exploiting analogies with electrodynamics*, Phys. Rev. D **105**, 124038 (2022). This is the primary derivation of the DGREM formulation.
- **[B25]** S. Boyeneni, J. Wu, E. R. Most, *Unveiling the Electrodynamic Nature of Spacetime Collisions*, Phys. Rev. Lett. **135**, 101401 (2025). This applies and visualizes the formulation for black-hole spacetimes and contributes the "promote the tetrad to a vector potential" viewpoint and several explicit analytic results.

**Authority hierarchy when papers conflict (notation, sign, or convention):**

1. **O22 (Olivares et al. 2022)** — authoritative.
2. **B25 (Boyeneni et al. 2025)** — used where it adds detail O22 omits (analytic black-hole fields, Lorentz-force form, charge/current vector-calculus packaging).
3. Reference Python implementation (not supplied here) — lowest priority; defer to it only for purely numerical-bookkeeping choices.

All discrepancies are collected in **§17 Notation Reconciliation**; individual entries cross-reference it.

## 1. Global conventions

These hold throughout unless explicitly overridden.

| Convention | Value | Source |
|---|---|---|
| Units | $G = c = 1$ | O22, B25 |
| Einstein coupling | $\kappa = 8\pi$ (so EFE read $G_{\mu\nu} = \kappa T_{\mu\nu}$) | O22 (κ), B25 (8π) |
| Metric signature | mostly-plus $(-,+,+,+)$ | O22 §II |
| Spacetime dimension | 4 (Lorentzian manifold $\mathcal{M}$, at least $C^2$) | O22 §II |
| Foliation | global hyperbolic; spatial slices $\Sigma_t$ labeled by scalar $t$ | O22 §II |
| Frame | orthonormal **tetrad** adapted to Eulerian observers | O22 §V C 1 |
| Torsion | zero in GR ($\Xi^a = 0$); torsionful generalization is optional | O22 §IV, §VI F |

### 1.1 Index families (MASTER TABLE — fix this first in code)

Index variance, range, and frame must be tracked per family. DGREM uses *five* distinct families and they must never be silently merged.

| Symbol class | Letters | Range | Frame / meaning |
|---|---|---|---|
| Generic | $a,b,c,d,e,\dots$ (early Latin) | 0–3 | any basis (coordinate **or** tetrad) |
| Coordinate (spacetime) | $\alpha,\beta,\gamma,\dots$ (early Greek), also $\mu,\nu,\lambda,\sigma$ | 0–3 | coordinate basis $\{e_\alpha\}$, $\{\theta^\alpha=dx^\alpha\}$ |
| Coordinate (spatial) | $i,j,k,l,\dots$ (late Latin) | 1–3 | coordinate basis, spatial part |
| Tetrad (spacetime) | $\hat\alpha,\hat\beta,\hat\gamma,\dots$ (hatted early Greek) | 0–3 | orthonormal frame $\{e_{\hat\alpha}\}$, $\{\theta^{\hat\alpha}\}$ |
| Tetrad (spatial) | $\hat i,\hat j,\hat k,\dots$ (hatted late Latin) | 1–3 | orthonormal frame, spatial part |

Notes:
- In an **orthonormal** frame the metric is Minkowski $\eta_{\hat\alpha\hat\beta}=\mathrm{diag}(-1,1,1,1)$ and is constant; raising/lowering hatted indices uses $\eta$.
- In a **coordinate** frame, raising/lowering uses $g_{\mu\nu}$ (4D) or $\gamma_{ij}$ (spatial 3D).
- The hatted index $\hat\alpha$ that labels the four "electromagnetic-like fields" (e.g. on $E^{\hat\alpha}{}_i$, $u_{\hat\alpha}$) is **non-tensorial as a collection** but each fixed value of $\hat\alpha$ selects a genuine 2-form / vector. See §8.4 and §17.

### 1.2 Symbol glossary

| Symbol | Object | Defined in |
|---|---|---|
| $g_{\mu\nu},\ g$ | 4-metric, its determinant | §1 |
| $\gamma_{ij},\ \gamma$ | spatial 3-metric, its determinant | §3 |
| $\alpha$ | lapse function | §3 |
| $\beta^i$ | shift vector | §3 |
| $n^\mu,\ n_\mu$ | future-directed unit normal to $\Sigma_t$ | §3 |
| $\eta_{\hat\alpha\hat\beta}$ | Minkowski metric (tetrad frame) | §1.1 |
| $\delta^a_b$ | Kronecker delta | §1.1 |
| $\epsilon_{abcd}$ | Levi-Civita **symbol** (±1, 0) | §4.1 |
| $\varepsilon_{abcd}=\sqrt{-g}\,\epsilon_{abcd}$ | volume **form** components | §4.1 |
| $\varepsilon^{abcd}=-\tfrac{1}{\sqrt{-g}}\epsilon_{abcd}$ | Levi-Civita **tensor** (raised) | §4.1 |
| $e_a$ / $\theta^a$ | vector basis / dual 1-form basis | §5 |
| $A^{\hat\alpha}{}_\mu,\ A^\mu{}_{\hat\alpha}$ | tetrad (frame field) and inverse | §5 |
| $\omega^{\hat\alpha}{}_{\hat\beta},\ \omega_{\hat\alpha\hat\beta\hat\gamma}$ | spin connection (1-form / coefficients) | §6 |
| $c^{\hat\alpha}{}_{\hat\mu\hat\nu}$ | commutation coefficients | §6 |
| $F^{\hat\alpha}$ / $F^{\hat\alpha}{}_{\mu\nu}$ | tetrad field strength (2-form / components) | §7 |
| $E^{\hat\alpha}{}_\mu,\ B^{\hat\alpha}{}_\mu$ | gravitational electric / magnetic fields | §7 |
| $u_a$ / $u_{a\mu\nu}$, also $U_{\hat\alpha}$ | Nester–Witten form (2-form / components) | §8 |
| $D^{\hat\alpha}{}_\mu,\ H^{\hat\alpha}{}_\mu$ | gravitational displacement / magnetizing fields | §8 |
| $t_a$ / $t^b{}_a$ | Sparling form / its components (energy-momentum pseudotensor) | §9 |
| $\rho_{\hat\alpha},\ s^i_{\hat\alpha}$ | gravitational charge density / current (Sparling projections) | §9 |
| $T_a$ / $T^\mu{}_a$ | matter energy-momentum 3-form / tensor | §14 |
| $P_{\hat\alpha},\ S^i_{\hat\alpha}$ | matter energy density / momentum flux (projections) | §14 |
| $Q_{\hat\alpha}$ | gravity↔matter "force"/exchange term | §13 |
| $\Sigma_{a_1\dots a_r}$ | hypersurface forms | §15.1 |
| $\Omega^a{}_b,\ \Xi^a$ | curvature 2-form / torsion 2-form | §15.2 |
| $\star$ | Hodge dual | §4.2 |
| $d,\ D,\ \mathcal{L}$ | exterior / exterior-covariant / Lie derivative | §4 |

---

## 2. Operations specification (full index forms)

Every shorthand operation in the papers is reconstructed here in explicit index notation. **Implementation rule: never store an operation in shorthand if the index form is known.** All forms below are authoritative (O22 Appendix A).

### 2.1 Wedge (exterior) product $\wedge$
For a $p$-form $A$ and $q$-form $B$, result is a $(p+q)$-form:
$$(A\wedge B)_{a_1\dots a_{p+q}} = \frac{(p+q)!}{p!\,q!}\,A_{[a_1\dots a_p}B_{a_{p+1}\dots a_{p+q}]} \equiv A_{[a_1\dots a_p}B_{a_{p+1}\dots a_{p+q}]}\ \text{(GR-shorthand, O22 A4)}$$
Graded commutativity: $A\wedge B = (-1)^{pq}B\wedge A$ (O22 A5). For two 1-forms this is antisymmetric. Associative.

### 2.2 Interior product $\iota_X$
$p$-form $A$, vector $X$ → $(p-1)$-form:
$$(\iota_X A)_{a_2\dots a_p} = X^{a_1} A_{a_1 a_2\dots a_p} \quad\text{(O22 A9)}$$
For a 1-form, $\iota_X F = \langle X,F\rangle = F(X) = F_a X^a$.

### 2.3 Exterior derivative $d$
$p$-form → $(p+1)$-form:
$$(dA)_{b a_1\dots a_p} = (p+1)\,\partial_{[b}A_{a_1\dots a_p]} \equiv \partial_{[b}A_{a_1\dots a_p]}\ \text{(GR-shorthand, O22 A11)}$$
Metric-independent. Modified Leibniz (A12): $d(A\wedge B)=dA\wedge B + (-1)^p A\wedge dB$. **Nilpotency (A13): $ddA=0$** — used repeatedly (Bianchi identities, charge conservation).

### 2.4 Hodge dual $\star$
$p$-form → $(4-p)$-form, using the volume tensor:
$$(\star A)_{a_{p+1}\dots a_4} = \varepsilon_{a_1\dots a_p\,a_{p+1}\dots a_4}\,A^{a_1\dots a_p} \quad\text{(O22 A25)}$$
Double dual (A26): $\star\star A = (-1)^{1+p(4-p)}A$; inverse (A27): $\star^{-1}A = (-1)^{1+p(4-p)}\star A$.
For a 0-form, $\star 1 = \varepsilon$ (the volume form). **Note $\varepsilon$ here is the volume *tensor* (with $\sqrt{-g}$), not the symbol $\epsilon$.**

### 2.5 Covariant exterior derivative $D$
For a *strictly tensor-valued* $p$-form $T^{a\dots d}{}_{e\dots h}$ (genuine tensorial indices only):
$$DT^{a\dots d}{}_{e\dots h} = dT^{a\dots d}{}_{e\dots h} + \omega^a{}_i\wedge T^{i\dots d}{}_{e\dots h}+\dots+\omega^d{}_i\wedge T^{a\dots i}{}_{e\dots h} -\omega^i{}_e\wedge T^{a\dots d}{}_{i\dots h}-\dots-\omega^i{}_h\wedge T^{a\dots d}{}_{e\dots i}\quad\text{(O22 A16)}$$
**Caveat (critical):** $D$ is only defined on forms whose labeling indices are genuinely tensorial. The Nester–Witten and Sparling forms carry a *non-tensorial* collection index and $D$ does **not** apply to that index. See §8.4.

### 2.6 Lie derivative — Cartan's magic formula
$$\mathcal{L}_X A = d\,\iota_X A + \iota_X\,dA \quad\text{(O22 A14)}$$
This is the engine for converting 4D exterior-calculus equations into 3+1 evolution equations on $\Sigma_t$ (take $X=e_t=\partial_t$).

### 2.7 Connection 1-forms
$$\nabla_{e_a}e_b = \omega^c{}_b(e_a)\,e_c, \qquad \omega^a{}_b = \omega^a{}_{b c}\,\theta^c \quad\text{(O22 A15)}$$
For Levi-Civita in a coordinate basis $\omega^\mu{}_\nu = \Gamma^\mu{}_{\lambda\nu}\theta^\lambda$. $\omega^a{}_b$ is a **collection of 1-forms (non-tensorial connection)**, not a (1,1) tensor.

### 2.8 Vector-calculus operators (3D, on $\Sigma_t$)
With $\vec{\,}$ = "raise a 1-form to its dual vector", $\tilde{\,}$ = inverse:
$$\nabla f = \widetilde{df}\ \text{(A31)},\qquad \nabla\cdot \vec u = -\star^{-1}d\star\tilde u\ \text{(A32)},\qquad \nabla\times \vec u = \widetilde{\star d\tilde u}\ \text{(A33)}$$
$\sqrt{\gamma}$ factors in the 3+1 equations depend on the $\nabla$ convention; O22 Appendix A conventions are assumed.

### 2.9 Dot, colon, and cross products on field collections (B25)
B25 packages the four-field collections with these shorthands (full forms authoritative via O22 (134)–(137)):
- **Dot** (full contraction → scalar): $\;A\cdot B = A_{\hat\alpha\hat j}\,B^{\hat\alpha\hat j}$  (sum over field label $\hat\alpha$ and spatial $\hat j$).
- **Colon** (contract field label + one spatial slot → spatial vector): $\;(A\!:\!B)_{\hat i} = A^{\hat k}{}_{\hat\alpha}\,B^{\hat\alpha}{}_{\hat i}$ (sum over $\hat\alpha$; see §17 for the index-balance caveat — implement via the explicit Sparling current (136)–(137)).
- **Cross** (spatial 3D cross over the spatial vector index, per field label $\hat\alpha$): $\;(A\times B)_{\hat i} = \epsilon_{\hat i\hat j\hat k}A^{\hat\alpha\hat j}B_{\hat\alpha}{}^{\hat k}$ style; in the lapse/shift packaging $\beta\times B^{\hat\alpha}$ means $\epsilon_{\hat i\hat j\hat k}\beta^{\hat j}B^{\hat\alpha\hat k}$.

**Mathematica note:** define these as named contraction routines over the 5 index families, *not* as `Dot`/`Cross` built-ins, because the field label index $\hat\alpha$ must be carried separately from the spatial vector index.

---

## 3. 3+1 foliation primitives

### 3.1 Unit normal $n^\mu$

**Definition.** $n_\mu = -\alpha\,\nabla_\mu t$, future-directed timelike unit normal to $\Sigma_t$.
**Equation (components, O22 §II).** $\;n_\mu = (-\alpha,\,0,0,0)$, $\;n^\mu = \tfrac{1}{\alpha}(1,\,-\beta^i)^{\mathsf T}$.
**Index structure.** One coordinate index; $n^\mu n_\mu = -1$.
**Variance.** $n_\mu$ covariant; $n^\mu$ contravariant.
**Geometric interpretation.** Normal to spatial slices; the Eulerian observer's 4-velocity.
**Physical interpretation.** Defines the local rest frame against which all "Eulerian" electric/magnetic-like fields are projected.
**Dependencies.** $\alpha$, $\beta^i$, foliation scalar $t$.
**Transformation properties.** Genuine 4-vector; **observer/foliation-dependent** (choice of $t$). Choosing $n^\mu$ is a *gauge freedom* of DGREM (foliation + spatial translation freedom, O22 §VI F).
**Mathematica notes.** Store as length-4 component list built from $\alpha,\beta^i$; provide both up/down versions; assert normalization symbolically.

### 3.2 Lapse $\alpha$ and shift $\beta^i$

**Definition.** From the decomposition $t^\mu = e_t = \partial_t = \alpha n^\mu + \beta^\mu$, with $\beta^\mu$ purely spatial ($n_\mu\beta^\mu=0$).
**Equation.** $\alpha = (-g^{tt})^{-1/2}$ (standard form; O22 prints "$\alpha=-1/g^{tt}$" which is an OCR/typo — use $(-g^{tt})^{-1/2}$, see §17). Shift raised/lowered with $\gamma_{ij}$.
**Index structure.** $\alpha$ scalar (0-form); $\beta^i$ spatial coordinate vector (3 components).
**Variance.** $\beta^i$ contravariant spatial.
**Geometric interpretation.** $\alpha$ = proper-time lapse between slices along $n^\mu$; $\beta^i$ = coordinate drift of spatial points between slices.
**Physical interpretation (DGREM-specific).** $\alpha$ and $\beta^{\hat i}$ play the role of the **scalar/vector electric potential** of electrodynamics; more precisely $\ln\alpha$ and $-\beta^{\hat i}$ are the analog scalar potentials (O22 §VI F). They are **gauge variables** — *not* fixed by any evolution equation in the system.
**Dependencies.** $g_{\mu\nu}$.
**Transformation properties.** Gauge quantities.
**Mathematica notes.** Treat as free functions; allow either algebraic gauge prescription or a supplementary gauge-evolution equation (e.g. moving-puncture / Z4c gauges used in B25).

### 3.3 Spatial metric $\gamma_{\mu\nu}$ and $\sqrt{\gamma}$

**Definition.** $\gamma_{\mu\nu} = g_{\mu\nu} + n_\mu n_\nu$ (projector onto $\Sigma_t$).
**Equation.** Line element $ds^2 = -(\alpha^2+\beta_i\beta^i)dt^2 + 2\beta_i\,dt\,dx^i + \gamma_{ij}dx^i dx^j$.
**Key identities.** $\sqrt{-g} = \alpha\sqrt{\gamma}$;  $\;\sqrt{\gamma}=\det(A^{\hat i}{}_k)$ (in DGREM the volume element is the determinant of the spatial tetrad — O22 §VI F).
**Index structure / variance.** Symmetric spatial (0,2) tensor; $\gamma^{ij}$ its spatial inverse.
**Geometric interpretation.** Induced 3-metric.
**Transformation properties.** Spatial tensor; $\sqrt{\gamma}$ is a scalar **density** (weight 1).
**Dependencies.** $g_{\mu\nu}$, $n_\mu$, or equivalently the spatial tetrad $A^{\hat i}{}_k$.
**Mathematica notes.** $\sqrt{\gamma}$ is itself an *evolved* DGREM variable (eq (121)) — do **not** always recompute it from $\det$; allow it to be carried independently to avoid determinant noise (O22 §V D).

### 3.4 Eulerian field projection template
For any 2-form $\Phi$ with components $\Phi_{\mu\nu}$, the Eulerian electric-type and magnetic-type projections are
$$\Phi^{E}_\mu = \Phi_{\mu\nu}n^\nu,\qquad \Phi^{B}_\mu = (\star\Phi)_{\mu\nu}n^\nu,$$
both **purely spatial** (orthogonal to $n^\mu$, by antisymmetry). Reconstruction:
$$\Phi_{\mu\nu} = n_\mu\Phi^E_\nu - n_\nu\Phi^E_\mu - \varepsilon_{\mu\nu\lambda\sigma}n^\lambda \Phi^{B\sigma}.$$
This single template generates $(E,B)$ from $F^{\hat\alpha}$ (§7) and $(H,D)$ from $u_{\hat\alpha}$ (§8). **Implement once, reuse.**

---

## 4. Volume element and Levi-Civita objects

### 4.1 Three distinct Levi-Civita objects (DO NOT CONFLATE)
| Object | Symbol | Definition | Weight |
|---|---|---|---|
| Levi-Civita **symbol** | $\epsilon_{abcd}$ | $\pm1$ for even/odd perms of $(0,1,2,3)$, else $0$ | not a tensor (symbol) |
| Volume **form** comps | $\varepsilon_{abcd}$ | $\varepsilon_{abcd}=\sqrt{-g}\,\epsilon_{abcd}$ | tensor |
| Levi-Civita **tensor** (raised) | $\varepsilon^{abcd}$ | $\varepsilon^{abcd}=-\tfrac{1}{\sqrt{-g}}\,\epsilon_{abcd}$ | tensor |

Volume form: $\varepsilon = \sqrt{-g}\,\theta^0\wedge\theta^1\wedge\theta^2\wedge\theta^3$ (O22 A17).

### 4.2 Spatial / orthonormal restrictions (used pervasively in 3+1)
- $\varepsilon_{0ijk} = -\alpha\,\varepsilon_{ijk}$ (A20),  $\varepsilon^{0ijk} = \tfrac1\alpha \varepsilon^{ijk}$ (A21)
- $\varepsilon_{ijk} = \sqrt{\gamma}\,\epsilon_{ijk}$ (A22),  $\varepsilon^{ijk} = \tfrac{1}{\sqrt{\gamma}}\epsilon_{ijk}$ (A23)
- **In an orthonormal frame $g=-1$**, so $\varepsilon_{\hat\alpha\hat\beta\hat\gamma\hat\delta}=\epsilon_{\hat\alpha\hat\beta\hat\gamma\hat\delta}$ and $\varepsilon_{\hat i\hat j\hat k}=\epsilon_{\hat i\hat j\hat k}$ (A24). Symbol and tensor coincide on hatted indices only.

**Mathematica notes.** Keep `LeviCivitaSymbol` (numeric ±1,0) strictly separate from the metric volume tensor; multiply by `Sqrt[-g]` / divide as per weight. On hatted spatial indices, the $\sqrt\gamma$ factors are absorbed because $\sqrt\gamma$ is built into the tetrad — track carefully which frame an $\epsilon$/$\varepsilon$ sits in.

---

## 5. Tetrad / frame field $A^{\hat\alpha}{}_\mu$

**Name.** Tetrad (vierbein, frame field). The DGREM "vector potential."

**Definition.** Orthonormal coframe relating coordinate and orthonormal bases:
$$A^\mu{}_{\hat\alpha}A^\nu{}_{\hat\beta}\,g_{\mu\nu} = \eta_{\hat\alpha\hat\beta}\quad\text{(B25 eq 3)},\qquad \eta_{\hat\mu\hat\nu}A^{\hat\mu}{}_\mu A^{\hat\nu}{}_\nu = g_{\mu\nu}\quad\text{(O22 eq 100)}.$$
B25's conceptual move: **promote $A^{\hat\alpha}{}_\mu$ to a Maxwell-like vector potential** (one $\mathrm{U}(1)$-like potential per tetrad label $\hat\alpha$).

**Equation (Eulerian-adapted components, O22 (98)–(106)).** With $n^\mu$ chosen as a frame leg:
$$A^{\hat 0}{}_\mu = (\alpha,\,0_i) = -n_\mu,\qquad A^{\hat i}{}_\mu = (\beta^{\hat i},\,A^{\hat i}{}_i),$$
$$A^\mu{}_{\hat 0} = (1/\alpha,\,-\beta^i/\alpha) = n^\mu,\qquad A^\mu{}_{\hat i} = (0_{\hat i},\,A^i{}_{\hat i}),$$
with $\beta^{\hat i}=A^{\hat i}{}_i\beta^i$ (101), $\delta_{\hat i\hat j}A^{\hat i}{}_i A^{\hat j}{}_j=\gamma_{ij}$ (102), $\delta^{\hat i\hat j}A^i{}_{\hat i}A^j{}_{\hat j}=\gamma^{ij}$ (106).

**Index structure.** One tetrad index ($\hat\alpha$, 0–3) + one coordinate index ($\mu$, 0–3). Free: both. Inverse $A^\mu{}_{\hat\alpha}$ satisfies $A^{\hat\alpha}{}_\mu A^\mu{}_{\hat\beta}=\delta^{\hat\alpha}_{\hat\beta}$, $A^{\hat\alpha}{}_\mu A^\nu{}_{\hat\alpha}=\delta^\nu_\mu$.

**Variance.** Mixed: contravariant in $\hat\alpha$, covariant in $\mu$ (for $A^{\hat\alpha}{}_\mu$); the spatial sub-block $A^{\hat i}{}_i$ (25 quantities are the spatial coefficients $A^{\hat i}{}_i$ — actually $3\times3=9$ spatial, the count "25" in O22 refers to the full evolved gravitational set) is the **DGREM "vector-potential" three-field** ($\hat i$ = field label, $i$ = spatial component).

**Geometric interpretation.** Local orthonormal basis at each point; the "square root" of the spatial metric (DGREM evolves the tetrad, *not* $\gamma_{ij}$).

**Physical interpretation.** The spatial part $A^{\hat i}{}_i$ acts as the **vector potential**; $\alpha$, $\beta^{\hat i}$ act as the **scalar potentials**. Frame transformation from laboratory (coordinate) frame to the local frame where constitutive relations hold.

**Dependencies.** $g_{\mu\nu}$ (or equivalently $\alpha,\beta^i,\gamma_{ij}$); choice of $n^\mu$.

**Transformation properties.** Transforms as a vector in $\mu$ and under local Lorentz rotations in $\hat\alpha$. The freedom to **rotate the spatial triad between slices** is an extra DGREM gauge freedom, generated by $H^{\hat 0}{}_{\hat k}$ (see §8.3, §17). $\sqrt{-g}=\alpha\det(A^{\hat i}{}_i)$ means the usual EM potential gauge $A_\mu\to A_\mu+\partial_\mu\psi$ is **absent** (O22 §VI F).

**Mathematica notes.** Primary evolved variable. Represent as a $4\times4$ array with explicit tetrad/coordinate index tagging; isolate the spatial $3\times3$ block $A^{\hat i}{}_i$ as the dynamical "vector potential." Keep symbolic inverse relations as rewrite rules. Do **not** assume diagonal except in test cases (Schwarzschild §16).

---

## 6. Spin connection $\omega^{\hat\alpha}{}_{\hat\beta}$

**Name.** Spin connection / Ricci rotation coefficients (Levi-Civita connection in the orthonormal frame).

**Definition.** Metric-compatible, torsion-free connection of the orthonormal frame:
$$\partial_{\hat\nu}e_{\hat\mu} = \omega^{\hat\alpha}{}_{\hat\mu\hat\nu}\,e_{\hat\alpha},\qquad \omega^{\hat\alpha}{}_{\hat\beta}=\omega^{\hat\alpha}{}_{\hat\beta\hat\mu}\theta^{\hat\mu}\quad\text{(O22 (96))}.$$

**Equation — closed form from commutation coefficients (O22 (110)):**
$$\boxed{\;\omega_{\hat\alpha\hat\mu\hat\nu} = \tfrac12\big(c_{\hat\mu\hat\alpha\hat\nu} + c_{\hat\nu\hat\alpha\hat\mu} - c_{\hat\alpha\hat\mu\hat\nu}\big)\;}$$
**Equation — Christoffel-like form (B25 (10)), equivalent for the spin connection:**
$$\omega^{\hat\alpha\hat\beta\hat\gamma} = -\tfrac12\big(F^{\hat\beta\hat\alpha\hat\gamma} + F^{\hat\gamma\hat\alpha\hat\beta} - F^{\hat\alpha\hat\beta\hat\gamma}\big),$$
expressed in terms of the field strength components $F^{\hat\alpha}{}_{\hat\mu\hat\nu}$ rather than $\partial A$ alone (this is the key structural feature: $\omega$ is determined by $F^{\hat\alpha}$).

**Metricity / antisymmetry.** Metric compatibility $\nabla_{\hat\alpha}\eta_{\hat\mu\hat\nu}=0$ (O22 (97)) forces $\omega$ to be **antisymmetric in its first two indices**: $\omega_{\hat\alpha\hat\beta\hat\mu}=-\omega_{\hat\beta\hat\alpha\hat\mu}$. This antisymmetry is what makes the Nester–Witten/Sparling forms expressible purely via $\omega$ (and removes the need to evolve a symmetric part).

**Generalized covariant derivative (AUTHORITATIVE = O22 (111)):**
$$D_\mu V^\nu{}_{\hat\alpha} = \partial_\mu V^\nu{}_{\hat\alpha} + \Gamma^\nu{}_{\mu\beta}V^\beta{}_{\hat\alpha} - \omega^{\hat\gamma}{}_{\hat\alpha\mu}V^\nu{}_{\hat\gamma}.$$
B25 (4) writes the tetrad term with opposite sign ($+\omega^{\hat\beta}{}_{\hat\alpha\mu}V^\nu{}_{\hat\beta}$); these reconcile through the antisymmetry of $\omega$ and an index-ordering convention — **adopt O22's sign** (see §17).

**Index structure.** $\omega^{\hat\alpha}{}_{\hat\beta\hat\mu}$: tetrad indices $\hat\alpha,\hat\beta$ (0–3, antisymmetric pair when lowered) and frame 1-form slot $\hat\mu$. As a 1-form $\omega^{\hat\alpha}{}_{\hat\beta}$ carries the form index.

**Variance.** Non-tensorial **connection** (collection of 1-forms). Antisymmetric in $[\hat\alpha\hat\beta]$ after lowering with $\eta$.

**Geometric interpretation.** Encodes parallel transport / curvature of the frame; analog of the Christoffel symbols but for the orthonormal frame.

**Physical interpretation.** Carries all the "force" content: appears inside the Sparling form $t_a$ and the exchange term $Q_a$.

**Dependencies.** Commutation coefficients $c^{\hat\alpha}{}_{\hat\mu\hat\nu}$, hence the tetrad $A$ (via $F^{\hat\alpha}$).

**Transformation properties.** Connection (inhomogeneous transformation under local Lorentz rotations). NOT a tensor.

**Mathematica notes.** Build from $c^{\hat\alpha}{}_{\hat\mu\hat\nu}$ via the boxed formula; enforce antisymmetry $\omega_{[\hat\alpha\hat\beta]\hat\mu}$ symbolically as an invariant. Store as a rank-3 hatted array.

### 6.1 Commutation coefficients $c^{\hat\alpha}{}_{\hat\mu\hat\nu}$
**Definition (as 2-form components — chosen for the EM analogy, O22 (107)–(109)):**
$$F^{\hat\alpha}=d\theta^{\hat\alpha},\qquad F^{\hat\alpha}{}_{\mu\nu}=\partial_\mu A^{\hat\alpha}{}_\nu-\partial_\nu A^{\hat\alpha}{}_\mu,\qquad c^{\hat\alpha}{}_{\hat\mu\hat\nu}=F^{\hat\alpha}{}_{\hat\mu\hat\nu}=A^\mu{}_{\hat\mu}A^\nu{}_{\hat\nu}F^{\hat\alpha}{}_{\mu\nu}.$$
**Inverse relation (O22 (113)):** $F^{\hat\alpha}{}_{\hat\mu\hat\nu}=\omega^{\hat\alpha}{}_{\hat\nu\hat\mu}-\omega^{\hat\alpha}{}_{\hat\mu\hat\nu}$ — i.e. $F^{\hat\alpha}$ collects the part of $\omega$ antisymmetric in its **last** two indices.
**Important subtlety.** Commutation coefficients can be obtained either as commutators of basis vectors (transform as a vector) or as exterior derivatives of basis 1-forms (transform as a 2-form). They coincide numerically in the orthonormal frame but obey different transformation laws; **DGREM uses the 2-form route** to preserve the EM analogy.

---

## 7. Field strength $F^{\hat\alpha}$ and the fields $E^{\hat\alpha}, B^{\hat\alpha}$

**Name.** Tetrad field strength (the "Faraday-like" 2-form of DGREM). One 2-form per tetrad label $\hat\alpha$.

**Definition.** $F^{\hat\alpha} = dA^{\hat\alpha}$ (exterior derivative of the tetrad 1-form), components
$$F^{\hat\alpha}{}_{\mu\nu} = \partial_\mu A^{\hat\alpha}{}_\nu - \partial_\nu A^{\hat\alpha}{}_\mu \quad\text{(O22 (108) / B25 (7))}.$$

**Electric and magnetic fields (Eulerian projections, O22 (114) / B25 (8)–(9)):**
$$E^{\hat\alpha}{}_\mu \equiv F^{\hat\alpha}{}_{\mu\nu}n^\nu,\qquad B^{\hat\alpha}{}_\mu \equiv (\star F^{\hat\alpha})_{\mu\nu}n^\nu = \epsilon_{\mu\nu\kappa}\partial^\nu A^{\hat\alpha\kappa}\ \text{(B25 (8))}.$$
Reconstruction (O22 (115)):
$$F^{\hat\alpha}{}_{\mu\nu}=n_\mu E^{\hat\alpha}{}_\nu - n_\nu E^{\hat\alpha}{}_\mu - \varepsilon_{\mu\nu\lambda\sigma}n^\lambda B^{\hat\alpha\sigma},\qquad \star F^{\hat\alpha}{}_{\mu\nu}=n_\mu B^{\hat\alpha}{}_\nu - n_\nu B^{\hat\alpha}{}_\mu + \varepsilon_{\mu\nu\lambda\sigma}n^\lambda E^{\hat\alpha\sigma}.$$

**Index structure.** $E^{\hat\alpha}{}_{\hat i}$, $B^{\hat\alpha}{}_{\hat i}$: field label $\hat\alpha$ (0–3, four fields) × spatial vector slot $\hat i$ (1–3). So each is a $4\times3$ block. Both purely spatial in the vector slot ($E^{\hat\alpha}{}_\mu n^\mu=0$).

**Variance.** $E^{\hat\alpha}{}_\mu$, $B^{\hat\alpha}{}_\mu$ — contravariant field label, covariant spatial slot (raise/lower spatial with $\gamma$ or $\delta$ in tetrad frame).

**Geometric interpretation.** $F^{\hat\alpha}$ is identified (for torsion-free GR) with the second term of the would-be torsion field strength; it equals $d\theta^{\hat\alpha}$. The $\hat\alpha=\hat 0$ field is purely electric (frame choice).

**Physical interpretation (B25, central result).** Unlike gravitoelectromagnetism (§15.3), these are **Coulomb-like**, not tidal:
- Schwarzschild: only nonzero electric component $E^{\hat t}{}_R = M/R^2$ — a Coulomb field of "charge" $M$ (B25 (30)).
- Schwarzschild magnetic field $B\simeq M/R^3$ — dipole-like falloff, partly toroidal geometry.
- Binary: electric fields of the two holes repel like equal point charges; magnetic field is toroidal, merging into a bar-deformed ($m=2$) field.

**Dependencies.** Tetrad $A^{\hat\alpha}{}_\mu$; normal $n^\mu$; volume tensor $\varepsilon$.

**Transformation properties.** $F^{\hat\alpha}$ is a **tensor-valued 2-form** in $\mu\nu$ but the label $\hat\alpha$ transforms under local Lorentz rotations. **Gauge:** $\sqrt{-g}$ dependence removes the EM-style additive gauge freedom of $A$.

**Mathematica notes.** Implement $F^{\hat\alpha}{}_{\mu\nu}$ as antisymmetrized $\partial A$; derive $E,B$ via the §3.4 projection template (reused). Provide both coordinate-frame ($\mu\nu$) and tetrad-frame ($\hat\mu\hat\nu$) component access.

### 7.1 First Bianchi identity (homogeneous Maxwell analog)
From $dF^{\hat\alpha}=ddA^{\hat\alpha}=0$ (O22 (118)):
$$\partial_i\big(\sqrt{\gamma}\,B^{\hat\alpha i}\big)=0\quad\text{(Gauss-magnetism, O22 (119))},$$
$$\partial_t\big(\sqrt{\gamma}\,B^{\hat\alpha k}\big)+\partial_i\Big[\sqrt{\gamma}\big(\alpha\,\epsilon^{ijk}E^{\hat\alpha}{}_j-\beta^i B^{\hat\alpha k}+\beta^k B^{\hat\alpha i}\big)\Big]=0\quad\text{(Faraday, O22 (120))}.$$
For $\hat\alpha=\hat0$ these are trivially satisfied ($B^{\hat0 i}=0$; (120) reduces to commutativity of $\partial\alpha$).

### 7.2 First Cartan structure equation (evolution of the tetrad / "vector potential")
O22 (116) (the actual evolution equation that must be integrated):
$$\partial_t A^{\hat i}{}_i - \partial_i\beta^{\hat i} = -\alpha E^{\hat i}{}_i - \varepsilon_{ilk}\beta^l B^{\hat i k} = -\alpha E^{\hat i}{}_i - \sqrt{\gamma}\,\epsilon_{ilk}\beta^l B^{\hat i k}.$$
Constraints from the same structure equation (O22 (117)):
$$E^{\hat 0}{}_i = \partial_i\ln\alpha,\qquad \sqrt{\gamma}\,B^{\hat 0 i}=0,\qquad \sqrt{\gamma}\,B^{\hat i k}=\epsilon^{ijk}\partial_i A^{\hat i}{}_j.$$

---

## 8. Nester–Witten form $u_{\hat\alpha}$ and the fields $D^{\hat\alpha}, H^{\hat\alpha}$

**Name.** Nester–Witten form. (O22 symbol $u_a$; B25 symbol $U_{\hat\alpha}$ — same object, see §17.) Plays the role of the **field excitation** ("$F$ in a medium") of electrodynamics.

**Definition (O22 (64)):**
$$u_a \equiv -\tfrac12\,\omega_{bc}\wedge\Sigma_a{}^{bc},$$
a collection of four 2-forms labeled by $a$. Equivalent component form (O22 (B1)) $u_a=-\tfrac12\omega_{bc}{}_d\,\theta^d\wedge\Sigma_a{}^{bc}$.

**Hodge dual in terms of the connection (O22 (93); B25 (11)):**
$$(\star u_a)^{bc} = \omega^{[bc]}{}_a + \delta^b_a\,\omega^{[cd]}{}_d - \delta^c_a\,\omega^{[bd]}{}_d.$$
Contraction (O22 (94)): $(\star u_c)^{bc} = -2\,\omega^{[bc]}{}_c$, giving the inversion (O22 (95)):
$$\omega^{[bc]}{}_a = (\star u_a)^{bc} - \tfrac12\delta^b_a(\star u_d)^{cd} + \tfrac12\delta^c_a(\star u_d)^{bd}.$$
**This is the heart of the formulation: the antisymmetric part of $\omega$ is *completely determined* by $u_a$.** Choosing the spin connection (purely antisymmetric in first two indices) makes $u_a$ and $t_a$ depend on $\omega$ alone.

**Auxiliary fields (Eulerian projections, O22 (73); B25 (17)–(18)):**
$$H_a{}^\mu \equiv u_a{}^{\mu\nu}n_\nu,\qquad D_a{}^\mu \equiv -(\star u_a)^{\mu\nu}n_\nu.$$
Reconstruction (O22 (74)–(75)):
$$u_a{}^{\mu\nu}=n^\mu H_a{}^\nu-n^\nu H_a{}^\mu+\varepsilon^{\mu\nu\alpha\beta}n_\alpha D_{a\beta},\qquad \star u_a{}^{\mu\nu}=-n^\mu D_a{}^\nu+n^\nu D_a{}^\mu+\varepsilon^{\mu\nu\alpha\beta}n_\alpha H_{a\beta}.$$

**Index structure.** $u_{a\mu\nu}=(u_a)_{\mu\nu}$: a **non-tensorial collection index** $a$ (0–3) plus a genuine antisymmetric 2-form pair $[\mu\nu]$. Fields $D^{\hat\alpha}{}_{\hat i}, H^{\hat\alpha}{}_{\hat i}$ are $4\times3$ blocks (field label × spatial slot), purely spatial.

**Variance.** $u_{a\mu\nu}$ — for *fixed* $a$ it is a genuine $(0,2)$ antisymmetric tensor; the collection over $a$ does **not** form a single 3-index tensor (see §8.4). $D,H$ analogous to $E,B$.

**Geometric interpretation.** The Hodge dual $\star u_a$ collects the antisymmetric part of the connection. Mirrors the **field excitation** $u_{\mu\nu}$ (often $H_{\mu\nu}$) of macroscopic electrodynamics. $D_{\hat\alpha},H_{\hat\alpha}$ are the gravitational **displacement** and **magnetizing** fields.

**Physical interpretation.** Canonical momentum conjugate to the tetrad 1-form for the DGREM action (O22 §VI H). The "constitutive medium" linking $(E,B)\leftrightarrow(D,H)$ is the spacetime itself.

**Dependencies.** Spin connection $\omega$ (hence tetrad), hypersurface forms $\Sigma$, $n^\mu$.

**Transformation properties.** **Tensor-valued differential form with a non-tensorial collection index** — *not* a pseudotensor itself, but built from the non-tensorial $\omega$. $D^{\hat\alpha}{}_{\hat i}$ are the **primary evolved gravitational variables** (alongside the tetrad).

**Mathematica notes.** Store $u_{a\mu\nu}$ as `array[a][[μ,ν]]` (list of antisymmetric matrices). Implement $\star u_a$ as per-$a$ Hodge dual. Derive $D,H$ with the §3.4 template. **Never apply the covariant exterior derivative $D$ to the $a$ index** (§8.4).

### 8.1 Sparling equation = Einstein equations (the inhomogeneous Maxwell analog)
O22 (68): $\;du_a = t_a + \kappa T_a$. Component form (O22 (72)):
$$\partial_b\big[\sqrt{-g}\,(-\star u_a{}^{bc})\big] = \sqrt{-g}\,\big(t^c{}_a + \kappa T^c{}_a\big).$$
Equivalence to EFE (O22 (70)–(71)): $\;du_a - t_a = G^b{}_a\Sigma_b$, i.e.
$$G^c{}_a = \frac{1}{\sqrt{-g}}\,\partial_b\big[\sqrt{-g}\,(-\star u_a)^{bc}\big] - t^c{}_a.$$
B25 writes this with $U$ and $8\pi$ (B25 (12),(16)): $G^\mu{}_{\hat\alpha}=\tfrac{1}{\sqrt{-g}}\partial_\nu(\sqrt{-g}\,\star U^{\mu\nu}{}_{\hat\alpha})-t^\mu{}_{\hat\alpha}$.

### 8.2 Constraints and evolution (3+1 split of the Sparling eq)
Constraints (Gauss-electric analog = Hamiltonian + momentum constraints, O22 (77)):
$$C_a \equiv \partial_i\big(\sqrt{\gamma}\,D_a{}^i\big) - \sqrt{\gamma}\,(\rho_a + \kappa P_a) = 0.$$
Evolution (Ampère–Maxwell analog, 12 equations, O22 (78)):
$$F^k{}_a \equiv \partial_t\big(\sqrt{\gamma}\,D_a{}^k\big) - \partial_i\Big[\sqrt{\gamma}\big(\alpha\,\epsilon^{kij}H_{aj}+\beta^i D_a{}^k-\beta^k D_a{}^i\big)\Big] + \sqrt{\gamma}\,(j^k_a+\kappa J^k_a) = 0,$$
with currents $j^k_a=\alpha s^k_a-\beta^k\rho_a$ (O22 (79)) and $J^k_a=\alpha S^k_a-\beta^k P_a$ (O22 (80)).
Constraint↔Einstein map (O22 (82)): $C_0=-\mathcal{H}$, $C_i=-M_i/\alpha$, $F^i_0=\alpha M^i+\beta^i\mathcal H$, $F^i_j=E_{ij}+\beta^i M_j/\alpha$ where $\mathcal H,M_i,E_{ij}$ are the standard Hamiltonian/momentum/evolution projections (O22 (81)).
Constraint propagation (twice-contracted Bianchi, O22 (83)): $\;\partial_t(\sqrt{-g}\,C_a)+\partial_i(\sqrt{-g}\,F^i_a)=0.$

### 8.3 The free field $H^{\hat 0}{}_{\hat i}$ (tetrad-rotation gauge)
$H^{\hat 0}{}_{\hat i}$ is **not determined** by any constitutive relation (O22 §V D). It encodes the freedom to **rotate the spatial tetrad between slices**: in geodesic gauge (O22 (130)–(131))
$$\partial_t A^{\hat i}{}_i = -E^{\hat i}{}_i = -A^{\hat j}{}_i\,\epsilon^{\hat i}{}_{\hat j\hat k}H^{\hat 0\hat k}\ \Rightarrow\ A^{\hat i}{}_i(t+\delta t)\approx(\delta^{\hat i}_{\hat j}-\delta t\,\epsilon^{\hat i}{}_{\hat j\hat k}H^{\hat 0\hat k})A^{\hat j}{}_i,$$
an infinitesimal rotation about angular velocity $H^{\hat 0}$. **Treat $H^{\hat 0}{}_{\hat i}$ as a gauge input** alongside $\alpha,\beta^i$.

### 8.4 Non-tensorial collection index (CRITICAL implementation warning)
The index $a$ on $u_a$, $t_a$, $T_a$, $\rho_a$, $\dots$ **labels a collection of four objects**, not a tensor slot. For each fixed $a$ the components $(u_a)_{bc}$ transform as a $(0,2)$ tensor in $b,c$, but the four-member collection does **not** transform as a 3-index tensor. Consequences:
- The covariant exterior derivative $D$ (§2.5) applies only to genuinely tensorial indices — never to $a$.
- $u_a$ and $t_a$ are **non-unique** (basis-dependent) — different frames give different collections, yet (68) still holds, exactly as the Einstein equations are basis-independent though $\omega$ is not.
- This non-tensoriality is *physical*: like the metric's first derivatives or energy-momentum pseudotensors, these can be made to vanish in a local free-falling frame (O22 §IV).
**Mathematica:** tag $a$ as a `CollectionLabel`, distinct from tensor indices, and forbid covariant-derivative routines from touching it.

---

## 9. Sparling form $t_{\hat\alpha}$ and gravitational charge/current $\rho_{\hat\alpha}, s^i_{\hat\alpha}$

**Name.** Sparling form (gravitational energy-momentum 3-form / pseudotensor).

**Definition (O22 (66)):**
$$t_a \equiv -\tfrac12\big(\omega^b{}_d\wedge\omega^d{}_c\wedge\Sigma_a{}^{bc} + \omega^d{}_a\wedge\omega_{bc}\wedge\Sigma_d{}^{bc}\big),\qquad t_a = t^b{}_a\,\Sigma_b\ \text{(O22 (67))}.$$

**Quadratic-in-connection component form (O22 (132)–(133); B25 (14)):**
$$t^{\hat\gamma}{}_{\hat\alpha} = F^{\hat\delta}{}_{\hat\beta\hat\alpha}\,(\star u)^{\hat\delta\hat\beta\hat\gamma} - \tfrac14\delta^{\hat\gamma}_{\hat\alpha}F^{\hat\delta}{}_{\hat\beta\hat d}\,(\star u)^{\hat\delta\hat\beta\hat d}$$
(B25 form: $t^{\hat\beta}{}_{\hat\alpha}=F^{\hat\gamma}{}_{\hat\kappa\hat\alpha}\star U^{\hat\kappa\hat\beta}{}_{\hat\gamma}-\tfrac14\delta^{\hat\beta}_{\hat\alpha}F^{\hat\gamma}{}_{\hat\kappa\hat\lambda}\star U^{\hat\kappa\hat\lambda}{}_{\hat\gamma}$). This is the **gravitational analog of the (Minkowski) electromagnetic stress-energy tensor in a medium.**

**Projections — gravitational charge & current (O22 (76)):**
$$\rho_a \equiv n_\mu t^\mu{}_a,\qquad s^i_a \equiv \gamma^i{}_\mu t^\mu{}_a.$$

**Explicit field expressions (O22 (134)–(137)) — authoritative Poynting/stress forms:**
$$\rho_{\hat 0} = -\tfrac12\big(E^{\hat\alpha}{}_{\hat k}D_{\hat\alpha}{}^{\hat k} + B^{\hat\alpha}{}_{\hat k}H_{\hat\alpha}{}^{\hat k}\big)\quad(134),$$
$$\rho_{\hat i} = -\epsilon_{\hat i\hat j\hat k}\,B^{\hat\alpha\hat j}D_{\hat\alpha}{}^{\hat k}\quad(135),$$
$$s^{\hat i}{}_{\hat 0} = -\epsilon^{\hat i\hat j\hat k}\,E^{\hat\alpha}{}_{\hat j}H_{\hat\alpha\hat k}\quad(136)\ \text{(gravitational Poynting flux)},$$
$$s^{\hat i}{}_{\hat j} = E^{\hat\alpha}{}_{\hat j}D_{\hat\alpha}{}^{\hat i} + B^{\hat\alpha}{}_{\hat i}H_{\hat\alpha}{}^{\hat j} - \tfrac12\delta^{\hat i}_{\hat j}\big(E^{\hat\alpha}{}_{\hat k}D_{\hat\alpha}{}^{\hat k} + B^{\hat\alpha}{}_{\hat k}H_{\hat\alpha}{}^{\hat k}\big)\quad(137).$$

**Index structure.** $t^b{}_a$: tensorial $b$ (genuine), non-tensorial collection $a$. $\rho_{\hat\alpha}$ = 4 charge densities (one per field label); $s^i_{\hat\alpha}$ = current ($4\times3$).

**Variance.** $t^b{}_a$ mixed; $\rho_{\hat\alpha}$ scalar-density per label; $s^i_{\hat\alpha}$ spatial vector per label.

**Geometric interpretation.** Pullbacks of $t_a$ in different bases give different gravitational energy-momentum pseudotensors; in a coordinate basis it is the **Einstein pseudotensor** (analog of the Landau–Lifshitz pseudotensor).

**Physical interpretation.** $\rho_{\hat 0}$ = gravitational energy density (B25's $q_{\hat 0}$, see §11); $s^{\hat i}{}_{\hat 0}$ = gravitational Poynting (energy) flux — the quantity B25 visualizes as the gravitational-wave flux. The current $j^k_{\hat\alpha}=\alpha s^k_{\hat\alpha}-\beta^k\rho_{\hat\alpha}$ is B25's $j^k_{\hat\mu}$ on the RHS of "Ampère's law."

**Dependencies.** $\omega$ (quadratically) or equivalently $E,B,D,H$; $\Sigma$; $n^\mu$.

**Transformation properties.** **Pseudotensor** (non-tensorial collection index; basis-dependent; can be locally gauged away).

**Mathematica notes.** Provide both the $\omega$-quadratic form (132) and the field-bilinear forms (134)–(137); use the latter for the Poynting/stress diagnostics. Note (134),(135) are **algebraic constraints** among independently evolved variables — under a finite-volume scheme they hold only up to volume-averaging error (O22 §V D).

---

## 10. Constitutive relations ("spacetime as a medium")

These close the system by relating evolved $(D^{\hat\alpha}{}_{\hat i}, B^{\hat i}{}_{\hat k})$ to the needed $(E^{\hat k}{}_{\hat i}, H^{\hat\alpha}{}_{\hat i})$. Derived from O22 (95) and (110). **Full set (O22 (122)–(129)):**

$$D^{\hat 0}{}_{\hat i} = -\epsilon_{\hat i\hat j\hat k}B^{\hat j\hat k}\quad(122)$$
$$D^{\hat k}{}_{\hat i} = -\tfrac12\big(E^{\hat k}{}_{\hat i}+E_{\hat i}{}^{\hat k}\big)+\delta^{\hat k}_{\hat i}E^{\hat l}{}_{\hat l}\quad(123)$$
$$H^{\hat 0}{}_{\hat i} = \tfrac12\epsilon_{\hat i\hat j\hat k}E^{\hat j\hat k}\quad(124)$$
$$\boxed{H^{\hat k}{}_{\hat i} = -B_{\hat i}{}^{\hat k}+\tfrac12\delta^{\hat k}_{\hat i}B^{\hat l}{}_{\hat l}-\epsilon^{\hat k}{}_{\hat i\hat l}E^{\hat 0}{}_{\hat l}}\quad(125)\ \text{[B25 (19)]}$$
$$E^{\hat 0}{}_{\hat i} = \tfrac32 D^{\hat 0}{}_{\hat i}-\tfrac12\epsilon_{\hat i\hat j\hat k}H^{\hat j\hat k}\quad(126)$$
$$\boxed{E^{\hat j}{}_{\hat k} = -D^{\hat k}{}_{\hat j}-\tfrac12\delta^{\hat j}_{\hat k}D^{\hat l}{}_{\hat l}+\epsilon^{\hat j}{}_{\hat k\hat l}H^{\hat 0}{}_{\hat l}}\quad(127)\ \text{[B25 (20)]}$$
$$B^{\hat 0}{}_{\hat i} = -\epsilon_{\hat i\hat j\hat k}D^{\hat j\hat k}\quad(128)$$
$$B^{\hat i}{}_{\hat j} = \delta^{\hat i}_{\hat j}H^{\hat l}{}_{\hat l}-H^{\hat i}{}_{\hat j}+\tfrac12\big(H^{\hat j}{}_{\hat i}-H^{\hat i}{}_{\hat j}+\epsilon^{\hat i}{}_{\hat j\hat k}D^{\hat 0\hat k}\big)\quad(129)$$

**The two boxed relations (125),(127) are the ones actually required for evolution** (O22 §V D): from evolved $(D^{\hat\alpha}{}_{\hat i},B^{\hat k}{}_{\hat i})$ plus gauge-fixed $(E^{\hat 0}{}_{\hat i},B^{\hat 0}{}_{\hat i})$ from (117), they yield the unknown $E^{\hat k}{}_{\hat i},H^{\hat\alpha}{}_{\hat i}$. B25 lists exactly (125),(127) as its constitutive pair (19),(20).

**Index structure.** All are $\hat i,\hat j,\hat k,\hat l\in\{1,2,3\}$ spatial-tetrad relations among the $4\times3$ field blocks; field label $\hat\alpha$ runs 0–3 but the relations are stated per label.

**Algebraic constraints embedded.** (122)–(123) imply $D_{\hat i\hat j}$ is **symmetric** ($D^{\hat i}{}_{\hat j}=D^{\hat j}{}_{\hat i}$, O22 (128)-summary) and $D^{\hat 0}{}_{\hat k}$ relates to the antisymmetric part of $B_{\hat i\hat j}$ — reflecting the symmetry of the Einstein tensor.

**Geometric/physical interpretation.** These are the analog of $u=u(F)$ medium constitutive equations; here the "medium" is the spacetime geometry, fixed by the spin connection.

**Dependencies.** Connection structure (95),(110); the gauge constraints (117).

**Transformation properties.** Algebraic tensor relations within the tetrad frame.

**Mathematica notes.** Implement as forward substitution rules; exploit $\delta,\epsilon$ contractions symbolically. Track that $D_{\hat i\hat j}=D_{\hat j\hat i}$ as an invariant. **Note (127) shows O22 uses $-D^{\hat k}{}_{\hat j}$ (transposed) vs B25 $-D^{\hat j}{}_{\hat k}$ — equal by symmetry of $D$, see §17.**

---

## 11. Charges, currents, and Lorentz force (B25 vector-calculus packaging)

B25 packages the gravitational source terms in manifestly Maxwell-like vector form. These are diagnostic repackagings of the O22 Sparling projections (§9).

### 11.1 Maxwell equations, vector-calculus form (B25 (21)–(24))
$$\partial_t\big(\sqrt{\gamma}\,B^{\hat\alpha}\big) + \nabla\times\big[E^{\hat\alpha}-\beta\times B^{\hat\alpha}\big] = 0\quad(21)$$
$$\partial_t\big(\sqrt{\gamma}\,D^{\hat\alpha}\big) - \nabla\times\big[H^{\hat\alpha}-\beta\times D^{\hat\alpha}\big] = -\alpha\big[j^{\hat\alpha}+8\pi J^{\hat\alpha}\big] + \beta\,q^{\hat\alpha}\quad(22)$$
$$\nabla\cdot B^{\hat\alpha} = 0\quad(23),\qquad \nabla\cdot D^{\hat\alpha} = q^{\hat\alpha}+8\pi Q^{\hat\alpha}\quad(24)$$
with $\sqrt{\gamma}=\sqrt{-g}/\alpha$. (These are O22 (120),(78),(119),(77) rewritten; O22 §VI G gives the same as (153)–(156).)

### 11.2 Spacetime charge density and current (B25 (25)–(28))
$$q_{\hat 0} = -\tfrac{\sqrt{\gamma}}{2}\big[E\cdot D + B\cdot H\big]\quad(25)\quad[=\sqrt\gamma\,\rho_{\hat0},\ \text{cf. O22 (134)}]$$
$$q_{\hat i} = -\sqrt{\gamma}\,(B\times D)_{\hat i}\quad(26)\quad[=\sqrt\gamma\,\rho_{\hat i},\ \text{cf. O22 (135)}]$$
$$j_{\hat 0} = -\sqrt{\gamma}\,E\times H\quad(27)\quad[\text{Poynting flux},\ \sqrt\gamma\,s_{\hat0}^{\hat i},\ \text{cf. O22 (136)}]$$
$$j_{\hat i} = \sqrt{\gamma}\,\big(E\!:\!D_{\hat i} + B\!:\!H_{\hat i} + q_{\hat 0}I_{\hat i}\big)\quad(28)\quad[\text{cf. O22 (137)}]$$
using the dot/colon/cross products of §2.9. $Q^{\hat\alpha},J^{\hat\alpha}$ are external (matter) energy density / current, set to zero in B25's vacuum BBH study.

### 11.3 Effective Lorentz force (B25 (31))
$$F_{\hat i} = E_{\hat i}\cdot j_{\hat 0} + E^{\hat 0}{}_{\hat i}\,q_{\hat 0} + (j\times B)_{\hat i}\quad\Longleftrightarrow\quad \mathbf F = \rho\mathbf E - \mathbf J\times\mathbf B.$$
**Verified analytic result (B25):** for Schwarzschild the electrostatic piece $F^{\hat R}\simeq E^{\hat 0}{}_R\,q_{\hat 0} = q_{\hat 0}M/R^2$ — exactly Coulomb's law with gravitational "charge" $M$.

**Mathematica notes.** Provide (25)–(28) as named diagnostics computed from $E,B,D,H$; assert their equality to $\sqrt\gamma\times$(O22 Sparling projections). The $j$-current here is the RHS source of "Ampère's law" and equals B25's visualized gravitational-wave flux.

---

## 12. The complete DGREM system (consolidated, O22 §VI)

**State vector (evolved):** $\vec U = \{A^{\hat k}{}_i,\ D^{\hat\alpha}{}_i,\ \rho_{\hat\alpha},\ P_{\hat\alpha}\}$ — first 25 gravitational (9 tetrad $A^{\hat k}{}_i$ + 12 $D^{\hat\alpha}{}_i$ + 4 $\rho_{\hat\alpha}$), plus 4 matter $P_{\hat\alpha}$.
**Auxiliary (reconstructed):** $\vec Q=\{\sqrt\gamma,\ E^{\hat\alpha}{}_i,\ B^{\hat k}{}_i,\ H^{\hat\alpha}{}_i,\ s^i_{\hat\alpha},\ S^i_{\hat\alpha},\ Q_{\hat\alpha}\}$.
**Free/gauge:** $\{\alpha,\ \beta^i,\ H^{\hat 0}{}_{\hat k}\}$ and matter fluxes $S^k_{\hat\alpha}$ (determined by matter model).

### 12.1 Evolution equations
| # | Name | Equation |
|---|---|---|
| (116) | First Cartan structure (tetrad/vector potential) | $\partial_t A^{\hat i}{}_i - \partial_i\beta^{\hat i} = -\alpha E^{\hat i}{}_i - \epsilon_{ilk}\beta^l B^{\hat i k}$ |
| (120) | First Bianchi (Faraday) | $\partial_t\sqrt\gamma B^{\hat\alpha k} + \partial_i\sqrt\gamma(\alpha\epsilon^{ijk}E^{\hat\alpha}{}_j-\beta^i B^{\hat\alpha k}+\beta^k B^{\hat\alpha i})=0$ |
| (78) | Einstein/Sparling (Ampère–Maxwell) | $\partial_t\sqrt\gamma D^{\hat\alpha k}-\partial_i\sqrt\gamma(\alpha\epsilon^{kij}H^{\hat\alpha}{}_j+\beta^i D^{\hat\alpha k}-\beta^k D^{\hat\alpha i})=-\sqrt\gamma(j^k_{\hat\alpha}+\kappa J^k_{\hat\alpha})$ |
| (89) | Gravitational energy-momentum conservation | $\partial_t\sqrt\gamma\rho_{\hat\alpha}+\partial_i\sqrt\gamma j^i_{\hat\alpha}=-\kappa\sqrt\gamma Q_{\hat\alpha}$ |
| (90) | Matter energy-momentum conservation | $\partial_t\sqrt\gamma P_{\hat\alpha}+\partial_i\sqrt\gamma J^i_{\hat\alpha}=\sqrt\gamma Q_{\hat\alpha}$ |
| (121) | Auxiliary $\sqrt\gamma$ evolution | $\partial_t\sqrt\gamma-\partial_i\sqrt\gamma\beta^i=\tfrac52\alpha\sqrt\gamma D^{\hat k}{}_{\hat k}$ |

### 12.2 Differential constraints
| # | Name | Equation |
|---|---|---|
| (117a) | Cartan (lapse/scalar potential) | $E^{\hat 0}{}_i=\partial_i\ln\alpha$ |
| (117b) | Cartan | $B^{\hat 0 i}=0$ |
| (117c) | Cartan (curl of vector potential) | $B^{\hat i k}=\epsilon^{ijk}\partial_i A^{\hat i}{}_j$ |
| (119) | First Bianchi (Gauss-magnetism) | $\partial_i\sqrt\gamma B^{\hat\alpha i}=0$ |
| (77) | Hamiltonian + momentum (Gauss-electric) | $\partial_i\sqrt\gamma D^{\hat\alpha i}=\sqrt\gamma(\rho_{\hat\alpha}+\kappa P_{\hat\alpha})$ |

### 12.3 Constitutive relations (evolution-critical pair)
$$H^{\hat k}{}_{\hat i}=-B_{\hat i}{}^{\hat k}+\tfrac12\delta^{\hat k}_{\hat i}B^{\hat l}{}_{\hat l}-\epsilon^{\hat k}{}_{\hat i\hat l}E^{\hat 0}{}_{\hat l}\ (125),\qquad E^{\hat j}{}_{\hat k}=-D^{\hat k}{}_{\hat j}-\tfrac12\delta^{\hat j}_{\hat k}D^{\hat l}{}_{\hat l}+\epsilon^{\hat j}{}_{\hat k\hat l}H^{\hat 0}{}_{\hat l}\ (127).$$

### 12.4 Gravitational currents and force (closing)
$$j^k_{\hat\alpha}=\alpha s^k_{\hat\alpha}-\beta^k\rho_{\hat\alpha}\ (79),\quad J^k_{\hat\alpha}=\alpha S^k_{\hat\alpha}-\beta^k P_{\hat\alpha}\ (80),$$
$$s^{\hat i}{}_{\hat 0}=-\epsilon^{\hat i\hat j\hat k}E^{\hat\alpha}{}_{\hat j}H_{\hat\alpha\hat k}\ (136),\quad s^{\hat i}{}_{\hat j}\ \text{as (137)},$$
$$Q_{\hat 0}=E^{\hat i}{}_{\hat j}S_{\hat i}{}^{\hat j}-E^{\hat 0}{}_{\hat j}P^{\hat j}\ (138),\quad Q_{\hat i}=E^{\hat k}{}_{\hat i}S_{\hat k}{}^{\hat 0}+E^{\hat 0}{}_{\hat i}P_{\hat 0}+\epsilon_{\hat i\hat j\hat k}B^{\hat l\hat j}S^{\hat k}{}_{\hat l}\ (139).$$

### 12.5 Algebraic constraints
$$D^{\hat 0}{}_{\hat i}=-\epsilon_{\hat i\hat j\hat k}B^{\hat j\hat k}\ (123),\quad D^{\hat i}{}_{\hat j}=D^{\hat j}{}_{\hat i}\ (\text{symmetric}),\quad \rho_{\hat 0}=-\tfrac12(E^{\hat\alpha}{}_{\hat k}D_{\hat\alpha}{}^{\hat k}+B^{\hat\alpha}{}_{\hat k}H_{\hat\alpha}{}^{\hat k})\ (134),\quad \rho_{\hat i}=-\epsilon_{\hat i\hat j\hat k}B^{\hat\alpha\hat j}D_{\hat\alpha}{}^{\hat k}\ (135).$$

### 12.6 Minimal evolved set
With a constrained-transport discretization, **only (116) and (78) need be evolved**; all other equations follow as exterior derivatives or constraints. A staggered scheme can reduce the evolved variables to a minimum of **21** (O22 §VII).

### 12.7 Key structural differences from Maxwell (must be respected)
1. **Four** electromagnetic-like fields $(E^{\hat\alpha}{}_i, B^{\hat\alpha}{}_i)$, not one — labeled by tetrad index $\hat\alpha$; the $\hat\alpha=\hat0$ field is purely electric.
2. **Quadratic source terms:** the gravitational current $j^\mu_{\hat\alpha}$ is itself sourced by the fields (gravity gravitates) — the inhomogeneous equation is nonlinear (O22 §VI F; B25 abstract "nonlinear Maxwell equations").
3. **No additive gauge freedom** $A\to A+d\psi$, because $\sqrt\gamma=\det(A^{\hat i}{}_k)$ enters. Must evolve (116) for the potential, cannot trade it for (120).
4. **Extra gauge freedoms instead:** choice of $n^\mu$ (foliation/shift) and $H^{\hat 0}{}_{\hat i}$ (tetrad rotation between slices).

---

## 13. Energy-momentum conservation and exchange

**Global conservation (O22 (84)):** $\;d(t_a+\kappa T_a)=0$ — the total (gravity+matter) current $J_a=\star(t_a+\kappa T_a)$ is globally conserved.

**Separate (non)conservation with exchange (O22 (85)–(88)):**
$$dT_a=\omega^b{}_a\wedge T_b,\qquad dt_a=-\kappa\,\omega^b{}_a\wedge T_b,$$
component form: $\partial_\mu\sqrt{-g}\,T^\mu{}_a=\sqrt{-g}\,\omega^b{}_{a\mu}T^\mu{}_b$ (87), $\partial_\mu\sqrt{-g}\,t^\mu{}_a=-\kappa\sqrt{-g}\,\omega^b{}_{a\mu}T^\mu{}_b$ (88).

**3+1 exchange equations (O22 (89)–(90)):** see §12.1, with the **"force"/exchange term** (O22 (91)):
$$Q_a = -\big(\omega^b{}_{at}+\omega^b{}_{ai}\beta^i\big)P_b + \alpha\,\omega^b{}_{ai}S^i_b.$$

**Source-free total (O22 (92)):**
$$\partial_t\big[\sqrt\gamma(\rho_a+\kappa P_a)\big]+\partial_i\big[\sqrt\gamma\big(\alpha(s^i_a+\kappa S^i_a)-\beta^i(\rho_a+\kappa P_a)\big)\big]=0.$$
**Significance:** the geometric source terms of the usual $\nabla_\mu T^\mu{}_a=0$ have been **eliminated** — total energy-momentum is in pure flux-conservative form in *any* (dynamical or static) spacetime, enabling positivity-preserving flux limiting.

**Interpretation.** $Q_a$ is the analog of the work done by the electric field on charges (138) and the Lorentz force (139). It transfers energy-momentum between the gravitational ($\star t_a$) and matter ($\star\kappa T_a$) currents.

**Mathematica notes.** $Q_a$ requires the full (not just antisymmetric) connection in general; for the spin-connection choice it is computable from $E,B$ and matter $P,S$ via (138)–(139).

---

## 14. Matter sector

**Energy-momentum 3-form (O22 (69)):** $T_a=T^\mu{}_a\Sigma_\mu$, with $T^\mu{}_a$ the components of the matter stress-energy tensor (EFE: $G_{\mu\nu}=\kappa T_{\mu\nu}$, $\kappa=8\pi$).

**Projections (O22 (76)):** $\;P_a\equiv n_\mu T^\mu{}_a$ (energy density), $\;S^i_a\equiv\gamma^i{}_\mu T^\mu{}_a$ (momentum flux).

**Index/variance.** Non-tensorial collection $a$; $P_{\hat\alpha}$ four densities, $S^i_{\hat\alpha}$ four spatial fluxes.

**Local conservation.** $DT_a=0$ (exterior-covariant), equivalent to $\nabla_\mu T^\mu{}_\nu=0$.

**Closure.** The relations between $P_{\hat\alpha}$ and the fluxes $S^k_{\hat\alpha}$ are **not** supplied by DGREM — they depend on the matter model (ideal fluid, EM field, scalar field, dissipative MHD, …). B25's BBH study is **vacuum**: $T_a=0$, $P_{\hat\alpha}=S^k_{\hat\alpha}=0$.

**Mathematica notes.** Keep matter pluggable: a matter module supplies $T^\mu{}_a$ (or directly $P_{\hat\alpha},S^k_{\hat\alpha}$) and its own evolution/closure. The gravitational core only needs these projections.

---

## 15. Geometric scaffolding (forms, curvature, gauge structure)

### 15.1 Hypersurface forms $\Sigma_{a_1\dots a_r}$
**Definition (O22 (50)):** $\;\Sigma_{a_1\dots a_r}=\tfrac{1}{(4-r)!}\,\varepsilon_{a_1\dots a_r a_{r+1}\dots a_4}\,\theta^{a_{r+1}}\wedge\dots\wedge\theta^{a_4}.$
**Key identity (O22 (51)):** $\;\theta^b\wedge\Sigma_{a_1\dots a_r}=(-1)^{r+1}r\,\delta^b_{[a_1}\Sigma_{a_2\dots a_r]}.$
**Special cases.** $\Sigma$ (=$\Sigma$ with no indices) is the volume 4-form; $\Sigma_a$ is a 3-form; $\Sigma_{ab}$ a 2-form; $\Sigma_0=\varepsilon_{0123}\theta^1\wedge\theta^2\wedge\theta^3$ is orthogonal to the spatial hypersurface.
**Role.** Building blocks of $u_a$, $t_a$, $T_a$; enable integration over submanifolds (faces/edges/cells) for constraint-preserving discretization. **Mathematica:** generate from $\varepsilon$ and the coframe; precompute $\Sigma_a,\Sigma_{ab},\Sigma_{abc}$.

### 15.2 Curvature/torsion forms and Bianchi identities
**Cartan structure equations (O22 (52)–(53)):**
$$\Xi^a=d\theta^a+\omega^a{}_b\wedge\theta^b\ \text{(torsion 2-form)},\qquad \Omega^a{}_b=d\omega^a{}_b+\omega^a{}_c\wedge\omega^c{}_b\ \text{(curvature 2-form)}.$$
**Metric compatibility (O22 (54)):** $dg_{ab}=\omega_{ab}+\omega_{ba}$.
**Curvature↔tensor links (O22 (55),(57)–(59)):** $\Omega^a{}_b\wedge\Sigma_{cd}=R^a{}_{bcd}\Sigma$; $\;\Omega_{ab}\wedge\Sigma^{ac}=R_b{}^c\Sigma$; $\;\Omega_{ab}\wedge\Sigma^{ab}=R\Sigma$; $\;-\tfrac12\Omega_{ab}\wedge\Sigma^{dab}=G^c{}_d\Sigma_c$.
**Bianchi (O22 (60)–(63)):** $d\Xi^a=\Omega^a{}_e\wedge\theta^e-\omega^a{}_e\wedge\Xi^e$; $\;d\Omega^a{}_b=\Omega^{ae}\wedge\omega_{eb}-\omega^{ae}\wedge\Omega_{eb}$; torsion-free coordinate forms reduce to the familiar $R_{\mu[\alpha\beta\gamma]}=0$ and $\nabla_{[\alpha}R_{|\mu\nu|\beta\gamma]}=0$.
**GR uses $\Xi^a=0$.** Torsionful generalization (teleparallel limit) is an optional extension (O22 §VI F footnote): the action $L=\tfrac{\sqrt{-g}}{4\kappa}F^{\hat\alpha}{}_{\hat\mu\hat\nu}S^{\hat\mu\hat\nu}_{\hat\alpha}$ yields identical field equations for any $S$ with the same $F$-dependence as $\star u$.

### 15.3 Two inequivalent "electromagnetic-like" field definitions (DISTINGUISH)
B25 explicitly contrasts two routes; the DGREM route is the second.
- **Curvature route (gravitoelectromagnetism / GEM, NOT used for DGREM evolution):** treat the spin connection as gauge potential, Riemann/Weyl as field strength (B25 (6); O22 (162)–(164)):
$$F^{\hat\alpha\hat\beta}{}_{\mu\nu}\equiv R^{\hat\alpha\hat\beta}{}_{\mu\nu}=\partial_\mu\omega^{\hat\alpha\hat\beta}{}_\nu-\partial_\nu\omega^{\hat\alpha\hat\beta}{}_\mu+[\omega,\omega]^{\hat\alpha\hat\beta}{}_{\mu\nu},\quad E^{\hat\alpha\hat\beta}{}_\mu=n^\nu F^{\hat\alpha\hat\beta}{}_{\mu\nu},\ B^{\hat\alpha\hat\beta}{}_\mu=n^\nu\star F^{\hat\alpha\hat\beta}{}_{\mu\nu}.$$
These are **tidal** (e.g. Schwarzschild $E^{\hat r\hat r}_0\sim-2M/r^3$) — Owen/Nichols/Thorne "tendex/vortex" fields. Einstein eqs in these variables are **not** Maxwell-like (no first derivative of field strength); one order too high.
- **Tetrad route (DGREM, USED):** tetrad as gauge potential, $F^{\hat\alpha}=dA^{\hat\alpha}$ (one order lower). Yields **Coulomb-like** fields and exact Maxwell structure. This is the whole point of B25/O22.
**Mathematica note:** keep a separate (clearly named) module if GEM tidal fields are also wanted for comparison; never feed them into the DGREM evolution.

### 15.4 Gauge-theory structure (O22 §VI H — context, not evolved)
Yang-Mills template: gauge potential $A=A_\alpha dx^\alpha=A^{\hat\alpha}{}_\alpha\lambda_{\hat\alpha}dx^\alpha$ (158), covariant derivative $D_\alpha=\partial_\alpha+A_\alpha$ (159), field strength $F_{\alpha\beta}=\partial_\alpha A_\beta-\partial_\beta A_\alpha+[A_\alpha,A_\beta]$ (160), quadratic action $S_{YM}=\tfrac14\int d^4x\,\mathrm{tr}(F_{\alpha\beta}F^{\alpha\beta})$ (161). For DGREM the basis 1-forms are the gauge potential, commutation coefficients the field strength; the action equivalent to Einstein–Hilbert up to a boundary term is (O22 (170)):
$$S[A^{\hat\alpha}{}_\mu,\partial_\lambda A^{\hat\alpha}{}_\mu]=\int d^4x\,\frac{\sqrt{-g}}{4\kappa}\,F^{\hat\alpha}{}_{\mu\nu}\,\star u_{\hat\alpha}{}^{\mu\nu},$$
whose **canonical momentum conjugate to the coframe is precisely the Nester–Witten form**. This is why $u_{\hat\alpha}$ pairs with $F^{\hat\alpha}$ as excitation-to-field-strength.

---

## 16. Analytic test solutions (validation targets, B25)

### 16.1 Schwarzschild (nonrotating)
Metric (B25 (29)): $ds^2=-(1-r_s/R)dt^2+(1-r_s/R)^{-1}dR^2+R^2d\Omega^2$, $r_s=2M$, $R=\sqrt{x^2+y^2+z^2}$.
Diagonal tetrad choice (B25): $A^{\hat 0}{}_\nu=(1-r_s/R)^{1/2}\delta^0_\nu$, $A^{\hat r}{}_\nu=(1-r_s/R)^{-1/2}\delta^1_\nu$, $A^{\hat\theta}{}_\nu=R\,\delta^2_\nu$, $A^{\hat\phi}{}_\nu=R\sin\theta\,\delta^3_\nu$.
**Validation result:** the only nonvanishing electric component is $\;E^{\hat t}{}_R=M/R^2\;$ (B25 (30)) — Coulomb field of charge $M$. Magnetic field $B\simeq M/R^3$ (dipole-like falloff, partly toroidal). Electrostatic Lorentz force $F^{\hat R}\simeq q_{\hat 0}M/R^2$ — exact Coulomb's law.

### 16.2 Kerr (rotating)
Spin $\chi=0.9$; quasi-isotropic coordinates; numerical tetrad; evolved with **Z4c** in **moving-puncture gauge** (Frankfurt/IllinoisGRMHD on the Einstein Toolkit), fields reconstructed in post-processing.
**Validation features:** radial electric field with correct far-field Kerr falloff; **Wald-like** toroidal magnetic geometry (uniform-field-immersed BH); field penetrates the horizon (no Meissner expulsion) for rapid spin; charge density concentrated inside/near horizon; no dissipative region for the stationary solution.

### 16.3 Binary black hole (B25 numerical setup)
Equal-mass, nonspinning, initial separation $a=11M$; Bowen–York puncture initial data on a post-Newtonian trajectory (TwoPunctures); same Z4c/moving-puncture evolution. Diagnostics: electric field $\approx$ two equal point charges (mirror symmetry, repulsion across the dividing plane); toroidal magnetic field merging into a bar-deformed $m=2$ configuration; gravitational Poynting flux $j_{\hat 0}$ shows a quadrupolar striped-wind spiral; near-zone vs wave-zone separation visible for $r\gtrsim200M$; ringdown imprint via effective velocity $v\simeq E^{\hat r\hat\phi}/|B^{\hat r}|$.

**Mathematica notes.** Use §16.1 as the primary closed-form symbolic unit test: build the diagonal tetrad, compute $F^{\hat\alpha}$, project $E,B$, and confirm $E^{\hat t}{}_R=M/R^2$ symbolically. This exercises tetrad → $F$ → projection → field pipeline end-to-end.

---

## 17. Notation reconciliation (O22 ↔ B25)

Resolve every discrepancy in favor of **O22** unless the entry says otherwise. Implement a single internal convention and provide adapters for reading either paper.

### 17.1 Symbol mapping

| Concept | O22 (authoritative) | B25 | Internal convention |
|---|---|---|---|
| Nester–Witten form | $u_a$, $\star u_a$, comps $u_{a\mu\nu}$ | $U_{\hat\alpha}$, $\star U^{\hat\beta\hat\gamma}{}_{\hat\alpha}$ | use $u_{\hat\alpha}$ (O22 letter), accept $U$ as alias |
| Einstein coupling | $\kappa$ (with $\kappa=8\pi$) | $8\pi$ explicit | symbol $\kappa$, value $8\pi$ |
| Field-label index | $a$ (generic, 0–3) | $\hat\alpha$ (hatted, 0–3) | $\hat\alpha$ for clarity that it is a frame label |
| Tetrad field strength | $F^{\hat\alpha}{}_{\mu\nu}=\partial_\mu A^{\hat\alpha}{}_\nu-\partial_\nu A^{\hat\alpha}{}_\mu$ (108) | same (7) | identical |
| Curvature field strength (GEM) | $F^{\hat\alpha\hat\beta}{}_{\mu\nu}=R^{\hat\alpha\hat\beta}{}_{\mu\nu}$ (162) | same (6) | identical — keep strictly separate (§15.3) |
| Sparling/grav. EM tensor | $t^b{}_a$ (133) | $t^{\hat\beta}{}_{\hat\alpha}$ (14) | identical object |
| Grav. charge density | $\rho_{\hat\alpha}$ (76),(134) | $q_{\hat\alpha}$ (25)–(26) | $q_{\hat\alpha}=\sqrt\gamma\,\rho_{\hat\alpha}$ — **B25's $q$ carries an extra $\sqrt\gamma$** |
| Grav. current / Poynting | $s^i_{\hat\alpha}$, $j^k_{\hat\alpha}$ (76),(79) | $j_{\hat\alpha}$ (27)–(28) | $j^{\,\text{B25}}_{\hat\alpha}=\sqrt\gamma\,s_{\hat\alpha}$ analog — **density weighting differs** |

### 17.2 Sign / index-ordering reconciliations

1. **Spin-connection covariant derivative.** O22 (111): $D_\mu V^\nu{}_{\hat\alpha}=\partial_\mu V^\nu{}_{\hat\alpha}+\Gamma^\nu{}_{\mu\beta}V^\beta{}_{\hat\alpha}-\omega^{\hat\gamma}{}_{\hat\alpha\mu}V^\nu{}_{\hat\gamma}$ (**minus**). B25 (4): $D_\mu V^\nu{}_{\hat\alpha}=\partial_\mu V^\nu{}_{\hat\alpha}+\Gamma^\nu{}_{\mu\kappa}V^\kappa{}_{\hat\alpha}+\omega^{\hat\beta}{}_{\hat\alpha\mu}V^\nu{}_{\hat\beta}$ (**plus**). These agree once the antisymmetry $\omega_{\hat\alpha\hat\beta\mu}=-\omega_{\hat\beta\hat\alpha\mu}$ and the index-ordering on $\omega$ are fixed. **Adopt O22's minus-sign convention** and define $\omega$'s first-two-index antisymmetry as the canonical ordering.

2. **Constitutive relation (127) / (20) — transpose of $D$.** O22 (127): $E^{\hat j}{}_{\hat k}=-D^{\hat k}{}_{\hat j}-\dots$ (transposed $D$). B25 (20): $E^{\hat j}{}_{\hat k}=-D^{\hat j}{}_{\hat k}-\dots$ (untransposed). **Equal because $D^{\hat i}{}_{\hat j}=D^{\hat j}{}_{\hat i}$ is symmetric** (O22 algebraic constraint (123)/(128-summary)). Implement with the symmetry enforced; either ordering then works.

3. **Constitutive relation (125) / (19) — index order on $B$ and $E$.** O22 (125): $H^{\hat k}{}_{\hat i}=-B_{\hat i}{}^{\hat k}+\dots-\epsilon^{\hat k}{}_{\hat i\hat l}E^{\hat 0}{}_{\hat l}$. B25 (19): $H^{\hat k}{}_{\hat i}=-B^{\hat i}{}_{\hat k}+\dots-\epsilon^{\hat k}{}_{\hat i\hat l}E^{\hat l}{}_{\hat 0}$. Same equation; the apparent transpositions are notational (index raised/lowered with $\delta$ in the tetrad frame) and the last term uses $E^{\hat0}{}_{\hat l}=E^{\hat l}{}_{\hat0}$ up to ordering. Implement O22 ordering.

4. **Magnetic field from vector potential.** B25 (8): $B^{\hat\alpha}{}_\mu=\epsilon_{\mu\nu\kappa}\partial^\nu A^{\hat\alpha\kappa}$ vs O22 (117c): $\sqrt\gamma\,B^{\hat i k}=\epsilon^{ijk}\partial_i A^{\hat i}{}_j$. Same curl relation; B25 absorbs $\sqrt\gamma$ into the orthonormal $\epsilon$ (§4.2). Track the $\sqrt\gamma$ weight explicitly.

5. **Lapse typo.** O22 prints "$\alpha=-1/g^{tt}$"; the correct standard relation is $\alpha=(-g^{tt})^{-1/2}$. **Use the corrected form** (an OCR/typesetting artifact).

### 17.3 Density-weight bookkeeping (most error-prone area)
B25's vector-calculus charges/currents (25)–(28) carry explicit $\sqrt\gamma$; O22's Sparling projections (134)–(137) do **not**. Relations: $q_{\hat0}^{\rm B25}=\sqrt\gamma\,\rho_{\hat0}^{\rm O22}$, $q_{\hat i}^{\rm B25}=\sqrt\gamma\,\rho_{\hat i}^{\rm O22}$, $j_{\hat0}^{\rm B25}=\sqrt\gamma\,s_{\hat0}^{\rm O22}$. **Pick one weighting internally (recommend O22 unweighted core + a thin $\sqrt\gamma$-weighted diagnostic layer) and convert at the boundary.**

### 17.4 The two field families summary (do not confuse)
| Family | Field strength | "Electric/magnetic" | Character | Use in DGREM |
|---|---|---|---|---|
| Tetrad (DGREM) | $F^{\hat\alpha}=dA^{\hat\alpha}$ | $E^{\hat\alpha}{}_i,B^{\hat\alpha}{}_i$, Coulomb-like | one order lower in derivatives | **evolved** |
| Curvature (GEM) | $R^{\hat\alpha\hat\beta}{}_{\mu\nu}$ | $E^{\hat\alpha\hat\beta}{}_\mu,B^{\hat\alpha\hat\beta}{}_\mu$, tidal | one order higher | comparison only |

---

## 18. Mathematica 14.3 representation summary

Consolidated symbolic-implementation guidance (no code).

**Index infrastructure (build first).**
- Define **five disjoint index families** (§1.1) as tagged symbol heads; never let a routine silently contract across frames. Provide explicit tetrad↔coordinate conversion via $A^{\hat\alpha}{}_\mu$, $A^\mu{}_{\hat\alpha}$ as rewrite rules.
- Add a distinct **`CollectionLabel`** tag for the non-tensorial field-label index $\hat\alpha$ on $u,t,T,\rho,P,E,B,D,H$ (§8.4). Forbid `CovariantD` and the exterior-covariant derivative from acting on it.
- Represent the **metric volume tensor** $\varepsilon$ separately from the **Levi-Civita symbol** $\epsilon$ with explicit $\sqrt{-g}$ / weight handling (§4).

**Core objects as data structures.**
- Tetrad $A^{\hat\alpha}{}_\mu$: $4\times4$ tagged array; isolate spatial block $A^{\hat i}{}_i$ as the evolved "vector potential." Symbolic inverse maintained as a constraint.
- Spin connection $\omega_{\hat\alpha\hat\mu\hat\nu}$: rank-3 hatted array from commutation coefficients via O22 (110); enforce first-two-index antisymmetry as an invariant.
- $F^{\hat\alpha}{}_{\mu\nu}$, $u_{\hat\alpha\mu\nu}$: lists (indexed by $\hat\alpha$) of antisymmetric $4\times4$ matrices.
- Eulerian projection (§3.4) implemented **once** as a generic 2-form→(E,B)/(H,D) routine; reuse for $F$ and $u$.
- $(E,B,D,H)^{\hat\alpha}{}_{\hat i}$: $4\times3$ tagged arrays.

**Operations.** Implement $d$, $\star$, $\wedge$, $\iota_X$, $\mathcal L_X$ (Cartan magic formula), $D$ per §2 with explicit index forms; never leave shorthand. The dot/colon/cross of §2.9 are named routines carrying the field label separately.

**System assembly.** Encode §12 as: (i) two genuinely evolved equations (116),(78); (ii) constraints (77),(119),(117); (iii) constitutive substitutions (125),(127); (iv) algebraic/diagnostic (122)–(124),(126),(128),(129),(134)–(139). Keep $\sqrt\gamma$ as an independently evolvable variable (121).

**Gauge inputs.** $\alpha,\beta^i,H^{\hat0}{}_{\hat i}$ are free functions — pass as user-specified or via a gauge module (geodesic, harmonic, moving-puncture/Z4c-style for parity with B25).

**Matter.** Pluggable module supplying $T^\mu{}_{\hat\alpha}$ or directly $P_{\hat\alpha},S^k_{\hat\alpha}$; vacuum default ($T=0$) reproduces B25's BBH study.

**Validation.** Symbolic Schwarzschild unit test (§16.1) must return $E^{\hat t}{}_R=M/R^2$ and $B^{\hat\alpha\hat 0 i}=0$, confirming the tetrad→$F$→projection pipeline. Check constraint propagation (83) and source-free total conservation (92) symbolically on test data.

**Numerical-only items (out of scope for symbolic core, note for completeness).** Constrained-transport / Yee staggering, divergence/curl cleaning, finite-volume flux limiting — these are discretization concerns (O22 §III, §VI G) not symbolic-representation concerns; the symbolic layer should output the flux-balance form that those schemes consume.

---

## Appendix: equation-number cross-index

- **O22 (PRD 105, 124038):** wave eq (1)–(12); Maxwell forms (13)–(49); GR forms / Sparling (50)–(71); Maxwell analogy & constraints (72)–(92); connection (93)–(115); evolution/constraints/constitutive (116)–(139); DGREM summary (140)–(157); gauge theory (158)–(170); differential-forms primer (A1)–(A33); Hodge-dual derivation (B1)–(B4); $\sqrt\gamma$ derivation (C1)–(C5).
- **B25 (PRL 135, 101401):** action & field strength (1)–(7); fields & spin connection (8)–(14); Maxwell eqs & constitutive (15)–(20); vector-calculus Maxwell (21)–(24); charges/currents (25)–(28); Schwarzschild & Lorentz force (29)–(31).