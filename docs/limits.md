# What the package does not do, and what is not verified

- **Matter.** The terms with matter are tested on a homogeneous cosmological fluid, and on matter that moves against the slicing, with stress, lapse and shift
  (`tests/moving_matter.wl`). The exchange term is given per unit of proper time of the observers and does not contain the lapse; the balance laws of
  `DGREMEvolutionSystem` multiply by it. The package has no built-in models of matter besides vacuum: the user supplies T.
- **Observers.** Only observers at rest with respect to the slicing. A tetrad that is boosted against the slicing can be built
  with `DGREMBoostedTetrad`, but the relations between (E, B) and (D, H) hold for an adapted tetrad.
- **Domains.** The natural tetrad of a static chart holds outside its horizon or throat. Use a horizon-penetrating chart to go through a horizon.
- **Evolution equations** are written out and checked as residuals on known solutions. The package does not evolve data.
- **Symbolic Kerr.** Checks with symbolic mass and spin at a general latitude can take very long. The suites check Kerr at exact points instead.
- **Plots.** Horizons and throats are found only if the metric has no free functions, and the ergosurface is not drawn in Cartesian charts.
