(* Two known values: the charge density rho0 of the Hayward black hole in closed form, and B^{0hat} = 0
   for de Sitter in Painleve-Gullstrand coordinates.
   Run: wolframscript -file tests/de_sitter.wl *)

SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMFieldStrength.wl", "DGREMSpinConnection.wl", "DGREMGeometry.wl",
        "DGREMNesterWitten.wl", "DGREMConstitutive.wl", "DGREMFields.wl",
        "DGREMSparling.wl", "DGREMMatter.wl", "DGREMCharges.wl",
        "DGREMMaxwellSystem.wl", "DGREMConstraints.wl"};

$pass = 0; $fail = 0;
$logf = FileNameJoin[{DirectoryName[$InputFileName], "logs", "de_sitter.log"}];
Quiet[DeleteFile[$logf]];
log[s_] := (Print[s]; WriteString[$logf, s <> "\n"]);
rep[l_, ok_] := (If[TrueQ[ok], $pass++, $fail++];
  log["  " <> If[TrueQ[ok], "PASS", "FAIL"] <> "  " <> l]);

pointOK[expr_, pt_, tol_ : 10^-15] :=
  Max[Abs[N[Flatten[{expr} /. pt], 25]]] < tol;

$fbPt[_] = {Global`M -> 2, Global`Q -> 1, Global`Qm -> 4/5, Global`l -> 1/2,
   Global`b0 -> 1, Global`kappa -> 1, Global`lambda -> 1, Global`L -> 10,
   Global`r -> 9, Global`ell -> 3, Global`theta -> Pi/3};

geom[name_, chart_] := Module[{met, fol, tet},
  met = DGREMMetric[name, chart]; fol = DGREMFoliation[met];
  tet = DGREMTetrad[met, fol]; {met, fol, tet}];

(* ---------------- known values ---------------------------------------- *)
log["===== Known values ====="];
Module[{met, fol, tet, fs, sc, nw, con, fld, spar, rho, assum},
  {met, fol, tet} = geom["Hayward", "Spherical"];
  fs = DGREMFieldStrength[met, fol, tet]; sc = DGREMSpinConnection[tet, fs];
  nw = DGREMNesterWitten[sc, fol]; con = DGREMConstitutiveFields[fs, tet];
  fld = DGREMFields[fs, con];
  spar = DGREMSparling[fld];
  rho = spar["Rho"][[1]];
  assum = met["Assumptions"];
  rep["Hayward/Spherical (library preset): rho0 = -(2l^2 M - 2M r^2 + r^3)/(2l^2 M r^2 + r^5)",
      Assuming[assum, TrueQ[FullSimplify[
        rho + (2 Global`l^2 Global`M - 2 Global`M Global`r^2 + Global`r^3)/
              (2 Global`l^2 Global`M Global`r^2 + Global`r^5) == 0]]]];
];
Module[{met, fol, tet, fs, dSpt},
  {met, fol, tet} = geom["DeSitter", "PainleveGullstrand"];
  fs = DGREMFieldStrength[met, fol, tet];
  dSpt = {Global`L -> 10, Global`r -> 3, Global`theta -> Pi/3};
  rep["dS-PG: B^{0hat} = 0 (unit lapse => no E0 curl source)",
      pointOK[fs["B"][[1]], dSpt]];
];

log["\n===== de Sitter and Hayward: " <> ToString[$pass] <> " PASS / " <> ToString[$fail] <> " FAIL ====="];
