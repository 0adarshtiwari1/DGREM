(* Headless rendering for Schwarzschild in Painleve-Gullstrand coordinates: slice map, scalar pair,
   radial profile and PNG export.
   Run: wolframscript -file tests/plots.wl *)
SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMFieldStrength.wl", "DGREMSpinConnection.wl", "DGREMGeometry.wl",
        "DGREMNesterWitten.wl", "DGREMConstitutive.wl", "DGREMFields.wl",
        "DGREMSparling.wl", "DGREMMatter.wl", "DGREMCharges.wl",
        "DGREMMaxwellSystem.wl", "DGREMConstraints.wl", "DGREMPlotKit.wl"};
$pass = 0; $fail = 0;
$logf = FileNameJoin[{DirectoryName[$InputFileName], "logs", "plots.log"}]; Quiet[DeleteFile[$logf]];
log[s_] := (Print[s]; WriteString[$logf, s <> "\n"]);
rep[l_, ok_] := (If[TrueQ[ok], $pass++, $fail++];
  log["  " <> If[TrueQ[ok], "PASS", "FAIL"] <> "  " <> l]);

met = DGREMMetric["Schwarzschild", "PainleveGullstrand"];
fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
fs = DGREMFieldStrength[met, fol, tet];
con = DGREMConstitutiveFields[fs, tet];
pr = {Global`M -> 1};

g1 = DGREMSliceMap[con["Etetrad"], "E", met, tet, pr,
  "Resolution" -> 60, "Title" -> "field E"];
rep["SliceMap(E, PG) returns a Graphics-bearing object",
    MatchQ[Head[g1], Graphics | Legended | Column | Row]];
g2 = DGREMScalarPair[{-(1/Global`r^2), "test1"}, {2 Global`M/Global`r^3, "test2"},
  met, tet, pr, "Resolution" -> 50];
rep["ScalarPair returns GraphicsRow", Head[g2] === GraphicsRow || MatchQ[g2, _Row | _Legended | _Graphics | _GraphicsRow]];
g3 = DGREMRadialProfile[{fol["Lapse"], fol["SqrtGamma"]}, {"alpha", "sqg"}, met, pr];
rep["RadialProfile returns Column", Head[g3] === Column];
expfile = FileNameJoin[{DirectoryName[$InputFileName], "logs", "plots.png"}];
Quiet[DeleteFile[expfile]];
Export[expfile, g1];
rep["PNG export exists and is nonempty",
    FileExistsQ[expfile] && FileByteCount[expfile] > 10000];
log["\n===== Plot rendering: " <> ToString[$pass] <> " PASS / " <>
    ToString[$fail] <> " FAIL ====="];
