# DGREM

A Mathematica package that computes the gravitational fields E, B, D, H and the gravitational charge and current densities of a
spacetime, exactly and in closed form.

In the formulation of Olivares, Peshkov, Most, Guercilena and Papenfort [1], Einstein's equations take the form of Maxwell's equations. The four
one-forms of an orthonormal tetrad play the part of the vector potential. Their exterior derivatives give E and B, the Nester–Witten
form gives D and H, and the Sparling form gives the charge and current of the gravitational field. Boyeneni, Wu and Most [2] used
these fields to follow a black hole merger. This package evaluates them for exact solutions: give it a metric, a slicing and a
tetrad, and it returns every component as a formula.

It is a tool for calculations on paper, not an evolution code.

## What it does

- **Spacetimes:** 32 combinations of metric and chart are built in, among them Schwarzschild, Reissner–Nordström and Kerr in static and in
  horizon-penetrating slicings, the regular black holes of Bardeen and Hayward, Morris–Thorne and other wormholes, de Sitter, anti-de Sitter and
  Friedmann universes. Any other metric can be entered by its components. The list is in [docs/metrics.md](docs/metrics.md).
- **Tetrads:** a natural tetrad for each built-in chart, one from the Cholesky factor of the spatial metric for any metric, or one of your own; rotations
  and boosts of a tetrad.
- **Fields and sources:** E, B, D, H, the densities ρ and s and their weighted forms q and j, matter terms, and the force.
- **Two routes to D and H:** from E and B through the constitutive relations, and from the spin connection through the Nester–Witten form. They share no step after the
  field strength and must agree.
- **Equations as residuals:** Gauss laws, Bianchi identities, evolution equations and the propagation of the constraints.
- **Curvature, 21 scalar invariants, plots** of fields, horizons and throats.

## First steps

You need Mathematica with `wolframscript`; the package was written and tested with version 14.3. Nothing is installed: load one file.

```mathematica
Get["/path/to/DGREM/Mathematica/DGREM.wl"];

met = DGREMMetric["Schwarzschild", "Spherical"];
fol = DGREMFoliation[met];                    (* lapse, shift, spatial metric, normal *)
tet = DGREMTetrad[met, fol];                  (* orthonormal tetrad adapted to the slicing *)
fs  = DGREMFieldStrength[met, fol, tet];
con = DGREMConstitutiveFields[fs, tet];
fld = DGREMFields[fs, con];                   (* fld["E"], fld["B"], fld["D"], fld["H"]: arrays [label, slot] *)

Simplify[fld["E"][[1, 1]], r > 2 M > 0]       (* label 0, slot r *)
```

The result is the acceleration of the observers who stay at fixed radius. Three worked examples, each with the output that it must give, are in
[examples](examples):

| File | Content |
|---|---|
| `01_schwarzschild.wls` | Schwarzschild in the static and in the Painlevé–Gullstrand slicing; the surface gravity from the electric field |
| `02_kerr_two_slicings.wls` | one Kerr black hole in two slicings: other components vanish, and the two routes to D and H agree |
| `03_own_metric.wls` | a metric entered by its components: a wormhole without tidal force |

```bash
wolframscript -file examples/01_schwarzschild.wls
```

## What the fields depend on

E, B, D and H are components in a tetrad. They change when the slicing or the tetrad changes, also for one and the same spacetime, and a
component alone is not an observable. State the slicing and the tetrad with every formula. The conventions for signs, indices and orientation are in
[docs/conventions.md](docs/conventions.md); compare them before you compare a formula with another text.

## Tests

```bash
bash tests/run_all.sh
```

runs 13 suites, each in its own kernel, in about a minute and a half. On 27 December 2026 all 202 checks passed (Mathematica on macOS). The fourteenth suite repeats the
identities for Kerr with symbolic mass and spin and takes far longer; run it with `bash tests/run_all.sh long`. What the package does not do,
and what is not verified, is listed in [docs/limits.md](docs/limits.md).

## Author, licence, citation

Adarsh Tiwari, Indian Institute of Technology Kharagpur. The package belongs to a project with Sayan Kar (IIT Kharagpur).

MIT licence. If you use the package, please cite it as given in [CITATION.cff](CITATION.cff), and cite the papers whose formulation it
implements:

1. H. Olivares, I. M. Peshkov, E. R. Most, F. M. Guercilena and L. J. Papenfort, *New first-order formulation of the Einstein equations exploiting
   analogies with electrodynamics*, Phys. Rev. D **105**, 124038 (2022), arXiv:2111.05282.
2. S. Boyeneni, J. Wu and E. R. Most, *Unveiling the electrodynamic nature of spacetime collisions*, Phys. Rev. Lett. **135**, 101401 (2025),
   arXiv:2504.15978.
