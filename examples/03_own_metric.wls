#!/usr/bin/env wolframscript
(* A metric of your own.  Here: a wormhole without tidal force, ds^2 = -dt^2 + dr^2/(1 - b0^2/r^2) + r^2 dOmega^2,
   entered by its components.  Its electric field vanishes, its magnetic field does not.
   Run from the repository root:  wolframscript -file examples/03_own_metric.wls *)

$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica", "DGREM.wl"}]];

domain = b0 > 0 && r > b0 && 0 < theta < Pi;
g = DiagonalMatrix[{-1, 1/(1 - b0^2/r^2), r^2, r^2 Sin[theta]^2}];

met = DGREMMetricFromComponents[g, {t, r, theta, phi}, "Parameters" -> {b0}, "Assumptions" -> domain];
fol = DGREMFoliation[met];
tet = DGREMTetrad[met, fol, "ADMAdapted"];      (* triad from the Cholesky factor of the spatial metric *)
fs = DGREMFieldStrength[met, fol, tet];
con = DGREMConstitutiveFields[fs, tet];
fld = DGREMFields[fs, con];
rho = DGREMSparling[fld]["Rho"];

show[label_, x_] := Print["  ", StringPadRight[label, 34], ToString[FullSimplify[x, domain], InputForm]];
Print["Wormhole without tidal force"];
show["all components of E", Union[Flatten[FullSimplify[fld["E"], domain]]]];
show["B, label theta, slot phi", fld["B"][[3, 3]]];
show["D, label 0, slot r", fld["D"][[1, 1]]];
show["H, label theta, slot phi", fld["H"][[3, 3]]];
show["rho, label 0", rho[[1]]];
