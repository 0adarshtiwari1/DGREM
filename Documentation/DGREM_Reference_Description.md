# DGREM Reference Description

## Purpose of this Document

This document describes the conceptual structure of the current DGREM reference implementation.

The goal is not to describe software implementation details.

The goal is to describe the mathematical objects represented by the code and the relationships between them.

The Mathematica implementation should use this document to understand the architecture of the DGREM framework.

---

# Scientific Context

DGREM (Differential Forms, General Relativity and Electromagnetism) reformulates gravitational dynamics using quantities analogous to the electric and magnetic fields of electromagnetism and constitutive relations describing auxiliary fields and Evolution equations (Einstein Field Equations) which are first order equations analogous to Non linear Maxwell Equations.

The current implementation follows:

Olivares et al.
Phys. Rev. D 105, 124038 (2022)

and

Boyeneni, Wu and Most
Phys. Rev. Lett. 135, 101401 (2025)

The implementation is intended both as:

1. A symbolic research framework.

2. A future numerical relativity framework.

The symbolic implementation is primarily intended to investigate the geometric and physical meaning of DGREM quantities.

---

# Mathematical Hierarchy

The DGREM construction follows the hierarchy

Metric
→ Tetrad (Frames)
→ Field Strength 
→ Electric and Magnetic Fields
→ Constitutive Fields
→ Charges and Currents

Each layer depends on the previous layer.

---

# Metrics

The metric is the fundamental geometric input.

The implementation currently contains:

* Minkowski spacetime
* Schwarzschild spacetime
* Reissner–Nordström spacetime
* Kerr spacetime
* FLRW spacetime
* Bardeen spacetime
* Hayward spacetime
* Bronnikov–Ellis wormhole
* Additional wormhole geometries

Multiple coordinate systems are supported.

Examples include:

* Spherical coordinates
* Cartesian coordinates
* Isotropic coordinates
* Kerr–Schild coordinates
* Painlevé–Gullstrand coordinates
* Boyer–Lindquist coordinates

The metric layer should remain independent from DGREM field calculations.

---

# Tetrads

Tetrads are the central objects of the DGREM framework.

The tetrad defines the observer frame used to interpret gravitational fields.

Different tetrads correspond to different physical observers.

The current implementation includes:

* Static observer tetrads
* Eulerian tetrads
* Coordinate-adapted tetrads
* Kerr–Schild tetrads
* Painlevé–Gullstrand tetrads

The Mathematica implementation must treat tetrads as first-class objects.

A metric must not imply a unique tetrad.

Multiple tetrad choices may exist for the same spacetime.

---

# Field Strength

The tetrad is interpreted as a gauge-like potential.

The fundamental DGREM field strength is constructed from derivatives of the tetrad.

This field strength is analogous to the electromagnetic field tensor.

Field strength construction must preserve the conventions of the DGREM papers.

---

# Electric and Magnetic Fields

The DGREM electric and magnetic fields are constructed from the field strength and the chosen observer.

These fields are observer dependent.

Understanding their physical meaning is a primary scientific goal of this project.

The symbolic engine should expose these objects directly.

---

# Constitutive Fields

The constitutive fields D and H are constructed from E and B.

These fields play a role analogous to macroscopic electrodynamics.

Understanding their geometric meaning is a major objective of the project.

---

# Charges and Currents

The implementation currently supports:

rho-hat
s-hat

and

q-hat
j-hat

corresponding to the source quantities introduced in the DGREM literature.

These quantities should be treated as derived geometric objects.

---

# Observer Dependence

Observer dependence is a central research question.

The Mathematica framework should make observer choices explicit.

Every result should record:

* metric
* coordinates
* tetrad
* observer

used in its construction.

---

# Verification Status

The current reference implementation reproduces known DGREM results for:

* Schwarzschild
* Kerr

and is treated as the reference implementation unless a discrepancy with the published papers is discovered.

---

# Long-Term Objective

The ultimate purpose of the Mathematica implementation is not merely computation.

The goal is to understand:

* why DGREM fields emerge from tetrads,
* what physical information they encode,
* how they relate to curvature,
* how they depend on observers,
* and whether they reveal new geometric structures in General Relativity.
