# The modules

`Mathematica/DGREM.wl` loads all of them. Each function explains itself: `?DGREMFoliation`.

| Module | Computes | Main functions |
|---|---|---|
| `DGREMCore` | orientation, index operations, the common form of all results | `DGREMLeviCivitaSymbol`, `DGREMRaise`, `DGREMLower` |
| `DGREMMetric` | metrics, inverse, determinant, charts | `DGREMMetric`, `DGREMMetricList`, `DGREMMetricFromComponents` |
| `DGREMFoliation` | lapse, shift, spatial metric, normal | `DGREMFoliation` |
| `DGREMTetrad` | tetrads adapted to the slicing | `DGREMTetrad`, `DGREMTetradList` |
| `DGREMBoostedTetrads` | rotations and boosts of a tetrad | `DGREMLorentzTransform`, `DGREMBoostedTetrad` |
| `DGREMFieldStrength` | field strengths, Hodge dual, E and B | `DGREMFieldStrength`, `DGREMHodgeDual` |
| `DGREMSpinConnection` | commutation coefficients, spin connection | `DGREMSpinConnection`, `DGREMRicciRotationCoefficients` |
| `DGREMGeometry` | curvature; electric and magnetic part of the curvature | `DGREMRiemannTensor`, `DGREMRicciTensor`, `DGREMGEMFields` |
| `DGREMConstitutive` | D and H from E and B, and back | `DGREMConstitutiveFields`, `DGREMConstitutivePair` |
| `DGREMNesterWitten` | D and H from the spin connection | `DGREMNesterWitten`, `DGREMExcitationFields` |
| `DGREMFields` | the four fields in one object, products of fields | `DGREMFields`, `DGREMDot`, `DGREMCross` |
| `DGREMSparling` | gravitational charge and current densities ρ, s | `DGREMSparling`, `DGREMChargeDensity`, `DGREMCurrent` |
| `DGREMMatter` | projections of a matter tensor | `DGREMMatter`, `DGREMMatterProjections` |
| `DGREMCharges` | weighted densities q, j; currents; force; exchange with matter | `DGREMCharges`, `DGREMLorentzForce`, `DGREMExchangeTerm` |
| `DGREMConstraints` | Gauss laws and structure equations as residuals | `DGREMConstraints`, `DGREMConstraintPropagation` |
| `DGREMMaxwellSystem` | evolution equations as fluxes and sources | `DGREMEvolutionSystem`, `DGREMFluxes` |
| `DGREMExplore` | everything for one metric in one call; scalar invariants; LaTeX | `DGREMExplore`, `DGREMInvariants`, `DGREMLatex` |
| `DGREMPlotKit` | horizons, throats, plots of fields | `DGREMCausalStructure`, `DGREMSliceMap`, `DGREMRadialProfile` |
