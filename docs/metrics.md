# Built-in metrics

`DGREMMetricList[]` returns all pairs of name and chart. A metric is called as `DGREMMetric["Kerr", "Doran"]`. Coordinates are `t, r, theta, phi` unless
the table says otherwise; parameters are plain symbols, such as `M` and `a`.

| Name | Charts | Parameters | Spacetime |
|---|---|---|---|
| `Minkowski` | `Cartesian` (t, x, y, z), `Spherical` | none | flat space |
| `Schwarzschild` | `Spherical`, `Isotropic` (t, x, y, z), `PainleveGullstrand`, `EFTime` | `M` | black hole; the last two charts go through the horizon |
| `ReissnerNordstrom` | `Spherical`, `Isotropic` (t, x, y, z), `PainleveGullstrand`, `EFTime` | `M`, `Q` | charged black hole |
| `Kerr` | `BoyerLindquist`, `Doran`, `IngoingKerrTime`, `QuasiIsotropic` (t, rb, theta, phi), `KerrSchildCartesian` (t, x, y, z) | `M`, `a` | rotating black hole; `Doran`, `IngoingKerrTime` and `KerrSchildCartesian` go through the horizon |
| `Bardeen` | `Spherical`, `Cartesian`, `PainleveGullstrand`, `EFTime` | `M`, `Qm` | regular black hole |
| `Hayward` | `Spherical`, `PainleveGullstrand`, `EFTime` | `M`, `l` | regular black hole |
| `BronnikovEllis` | `Spherical`, `ProperRadial` (t, ell, theta, phi) | `b0` | wormhole without mass |
| `ZeroTidalSchwarzschild` | `Spherical` | `M` | wormhole with the spatial metric of Schwarzschild and constant lapse |
| `KappaLambdaWormhole` | `Spherical` | `M`, `kappa`, `lambda` | wormholes of Dadhich, Kar, Mukherjee and Visser, Phys. Rev. D **65**, 064004 (2002) |
| `MorrisThorne` | `Spherical` | functions `\[CapitalPhi][r]`, `b[r]` | any static wormhole or black hole in the form of Morris and Thorne |
| `DeSitter` | `Static`, `PainleveGullstrand` | `L` | de Sitter space |
| `AntiDeSitter` | `Static` | `L` | anti-de Sitter space |
| `FLRW` | `Cartesian`, `ProperCartesian` (t, x, y, z) | function `a[t]` | spatially flat Friedmann universe |

`EFTime` uses the time coordinate of ingoing Eddington–Finkelstein coordinates, whose slices are the ingoing Kerr–Schild slices.

## A metric of your own

```mathematica
met = DGREMMetricFromComponents[g, {t, r, theta, phi},
        "Parameters" -> {b0}, "Assumptions" -> b0 > 0 && r > b0 && 0 < theta < Pi];
tet = DGREMTetrad[met, DGREMFoliation[met], "ADMAdapted"];
```

`g` is the 4 × 4 matrix of the lower components, time first. `"ADMAdapted"` builds the triad from the Cholesky factor of the spatial metric. With
`DGREMTetrad[met, fol, "Custom", "Components" -> A]` you give the four one-forms yourself, as the rows of a 4 × 4 matrix. The example
[03_own_metric.wls](../examples/03_own_metric.wls) shows the whole way.
