(* ::Package:: *)

(* DGREM.wl loads all modules of the package in the order in which they depend on each other.
   Usage:  Get["/path/to/DGREM/Mathematica/DGREM.wl"]                                         *)

Module[{here = DirectoryName[$InputFileName]},
  Scan[Get[FileNameJoin[{here, # <> ".wl"}]] &,
    {"DGREMCore", "DGREMMetric", "DGREMFoliation", "DGREMTetrad", "DGREMFieldStrength", "DGREMSpinConnection",
     "DGREMGeometry", "DGREMNesterWitten", "DGREMConstitutive", "DGREMFields", "DGREMSparling", "DGREMMatter",
     "DGREMCharges", "DGREMMaxwellSystem", "DGREMConstraints", "DGREMExplore", "DGREMBoostedTetrads", "DGREMPlotKit"}]];
