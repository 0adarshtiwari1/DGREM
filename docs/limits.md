# What the package does not do, and what is not verified

- **Matter with momentum density.** When the matter has momentum in the frame of the observers, the first term of the spatial part of the exchange
  term (`DGREMExchangeTerm`) has not been verified. No built-in spacetime needs it; do not use it for accreting or tilted fluids.
- **Other matter terms** are tested on one case only, a homogeneous cosmological fluid, with and without shift. The spatial part of the exchange term is zero there, so
  its sign has no test of its own.
- **Observers.** Only observers at rest with respect to the slicing. A tetrad that is boosted against the slicing can be built
  with `DGREMBoostedTetrad`, but the relations between (E, B) and (D, H) hold for an adapted tetrad.
- **Domains.** The natural tetrad of a static chart holds outside its horizon or throat. Use a horizon-penetrating chart to go through a horizon.
- **Evolution equations** are written out and checked as residuals on known solutions. The package does not evolve data.
- **Symbolic Kerr.** Checks with symbolic mass and spin at a general latitude can take very long. The suites check Kerr at exact points instead.
- **Plots.** Horizons and throats are found only if the metric has no free functions, and the ergosurface is not drawn in Cartesian charts.
