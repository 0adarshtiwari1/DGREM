#!/usr/bin/env wolframscript
(* Schwarzschild in two slicings: what the electric field with label 0 measures.
   Run from the repository root:  wolframscript -file examples/01_schwarzschild.wls *)

$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica", "DGREM.wl"}]];

fieldsOf[name_, chart_] := Module[{met, fol, tet, fs, con, fld},
   met = DGREMMetric[name, chart]; fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
   fs = DGREMFieldStrength[met, fol, tet]; con = DGREMConstitutiveFields[fs, tet]; fld = DGREMFields[fs, con];
   <|"Fields" -> fld, "Sparling" -> DGREMSparling[fld], "Lapse" -> fol["Lapse"]|>];

outside = M > 0 && r > 2 M && 0 < theta < Pi;
show[label_, x_] := Print["  ", StringPadRight[label, 44], ToString[FullSimplify[x, outside], InputForm]];

(* Arrays are [label, slot]: labels 0,1,2,3 are positions 1..4, spatial slots 1,2,3 are positions 1..3. *)
static = fieldsOf["Schwarzschild", "Spherical"];
Print["Static slicing"];
show["E, label 0, slot r", static["Fields"]["E"][[1, 1]]];
show["acceleration of the static observers", M/(r^2 Sqrt[1 - 2 M/r])];
show["lapse times E at r = 2M (surface gravity)", Limit[Simplify[static["Lapse"] static["Fields"]["E"][[1, 1]], outside], r -> 2 M]];
show["D, label 0, slot r", static["Fields"]["D"][[1, 1]]];
show["rho, label 0", static["Sparling"]["Rho"][[1]]];

pg = fieldsOf["Schwarzschild", "PainleveGullstrand"];
Print["Painleve-Gullstrand slicing (observers in free fall)"];
show["E, label 0, slot r", pg["Fields"]["E"][[1, 1]]];
show["E, label r, slot r", pg["Fields"]["E"][[2, 1]]];
show["E, label theta, slot theta", pg["Fields"]["E"][[3, 2]]];
show["rho, label 0", pg["Sparling"]["Rho"][[1]]];
