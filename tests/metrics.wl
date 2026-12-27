(* Metric and tetrad identities for the library spacetimes (Painleve-Gullstrand, Eddington-Finkelstein
   time, regular black holes, wormholes, de Sitter, anti-de Sitter, further Kerr charts, Morris-Thorne)
   and full constraint and evolution closure on Schwarzschild/PainleveGullstrand.
   Run: wolframscript -file tests/metrics.wl *)

SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMFieldStrength.wl", "DGREMSpinConnection.wl", "DGREMGeometry.wl",
        "DGREMNesterWitten.wl", "DGREMConstitutive.wl", "DGREMFields.wl",
        "DGREMSparling.wl", "DGREMMatter.wl", "DGREMCharges.wl",
        "DGREMMaxwellSystem.wl", "DGREMConstraints.wl"};

$pass = 0; $fail = 0;
$logf = FileNameJoin[{DirectoryName[$InputFileName], "logs", "metrics.log"}];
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

(* ---------------- geometry identities per preset ---------------------- *)
log["===== Geometry identities for the presets ====="];
$symbolicCases = {
  {"Schwarzschild", "PainleveGullstrand"}, {"Schwarzschild", "EFTime"},
  {"ReissnerNordstrom", "PainleveGullstrand"}, {"ReissnerNordstrom", "EFTime"},
  {"Bardeen", "Spherical"}, {"Bardeen", "PainleveGullstrand"}, {"Bardeen", "EFTime"},
  {"Hayward", "Spherical"}, {"Hayward", "PainleveGullstrand"}, {"Hayward", "EFTime"},
  {"BronnikovEllis", "Spherical"}, {"BronnikovEllis", "ProperRadial"},
  {"ZeroTidalSchwarzschild", "Spherical"}, {"KappaLambdaWormhole", "Spherical"},
  {"DeSitter", "Static"}, {"DeSitter", "PainleveGullstrand"},
  {"AntiDeSitter", "Static"}};
Do[Module[{met, fol, tet, mc, tc},
   {met, fol, tet} = geom @@ c;
   mc = DGREMMetricInvariantCheck[met];
   tc = DGREMTetradInvariantCheck[tet, met, fol];
   rep[StringJoin[c[[1]], "/", c[[2]], ": metric InverseOK+SqrtDetGOK",
       If[TrueQ[mc["InverseOK"]] && TrueQ[mc["SqrtDetGOK"]], "",
          " [point-fallback: symbolic denesting limit]"]],
       (TrueQ[mc["InverseOK"]] || pointOK[mc["InverseResidual"], $fbPt[c[[1]]]]) &&
       (TrueQ[mc["SqrtDetGOK"]] || pointOK[mc["SqrtDetGResidual"], $fbPt[c[[1]]], 10^-20])];
   rep[StringJoin[c[[1]], "/", c[[2]], ": tetrad AllZeroOK"], TrueQ[tc["AllZeroOK"]]];
   log["    (done: " <> c[[1]] <> "/" <> c[[2]] <> ")"];
 ], {c, $symbolicCases}];

(* Kerr charts: exact-point residuals (symbolic FullSimplify too slow) *)
log["===== Kerr charts at exact point {M->1,a->1/2,r->5,theta->7/10} ====="];
$kerrPt = {Global`M -> 1, Global`a -> 1/2, Global`r -> 5, Global`theta -> 7/10,
           Global`rb -> 4, Global`x -> 3, Global`y -> 2, Global`z -> 4};
Do[Module[{met, fol, tet, gD, gU, aD, aU, S, eta},
   {met, fol, tet} = geom @@ c;
   gD = met["gDown"]; gU = met["gUp"];
   aD = tet["ADown"]; aU = tet["AUp"]; S = tet["SpatialBlock"];
   eta = DGREMEta[];
   rep[StringJoin[c[[1]], "/", c[[2]], ": g.gUp = I at point"],
       pointOK[gD . gU - IdentityMatrix[4], $kerrPt]];
   rep[StringJoin[c[[1]], "/", c[[2]], ": tetrad orthonormality at point"],
       pointOK[Transpose[aD] . eta . aD - gD, $kerrPt]];
   rep[StringJoin[c[[1]], "/", c[[2]], ": alpha Det[S] = Sqrt[-g] at point"],
       pointOK[fol["Lapse"] Det[S] - met["SqrtDetG"], $kerrPt]];
 ], {c, {{"Kerr", "Doran"}, {"Kerr", "IngoingKerrTime"},
         {"Kerr", "QuasiIsotropic"}, {"Kerr", "KerrSchildCartesian"}}}];

(* MorrisThorne template: g.gUp with symbolic Phi(r), b(r) *)
log["===== Morris-Thorne template ====="];
Module[{met = DGREMMetric["MorrisThorne", "Spherical"]},
  rep["MorrisThorne: g.gUp = I (symbolic, function-valued params)",
      Simplify[met["gDown"] . met["gUp"]] === IdentityMatrix[4]]];

(* ---------------- full closure with nonzero shift --------------------- *)
log["===== Closure: Schwarzschild/PainleveGullstrand ====="];
fullPipeline[name_, chart_] := Module[
  {met, fol, tet, fs, sc, nw, con, fld, spar, chg, matter, system, cons},
  met = DGREMMetric[name, chart]; fol = DGREMFoliation[met];
  tet = DGREMTetrad[met, fol];
  fs = DGREMFieldStrength[met, fol, tet];
  sc = DGREMSpinConnection[tet, fs];
  nw = DGREMNesterWitten[sc, fol];
  con = DGREMConstitutiveFields[fs, tet];
  fld = DGREMFields[fs, con];
  spar = DGREMSparling[fld, "Connection" -> sc, "NesterWitten" -> nw];
  chg = DGREMCharges[spar, fol];
  matter = DGREMMatterProjections[DGREMMatter["Vacuum"], fol];
  system = DGREMEvolutionSystem[fld, con, chg, fol, matter, "Tetrad" -> tet];
  cons = DGREMConstraints[fld, con, fol, chg, "Metric" -> met, "Tetrad" -> tet];
  <|"met" -> met, "system" -> system, "cons" -> cons|>];

Do[Module[{p, cc, ec, prop, assum},
   log["  -- " <> chart <> " --"];
   p = fullPipeline["Schwarzschild", chart];
   cc = DGREMConstraintsInvariantCheck[p["cons"]];
   ec = DGREMEvolutionInvariantCheck[p["system"], p["met"]];
   rep[chart <> ": constraints (77),(119),(117a-c) all True",
       TrueQ[cc["GaussElectricOK"]] && TrueQ[cc["GaussMagneticOK"]] &&
       TrueQ[cc["Cartan117aOK"]] && TrueQ[cc["Cartan117bOK"]] && TrueQ[cc["Cartan117cOK"]]];
   rep[chart <> ": evolution (116),(120),(78),(89),(90),(121) all True",
       And @@ (TrueQ[ec[#]] & /@ {"(116)OK", "(120)OK", "(78)OK", "(89)OK", "(90)OK", "(121)OK"})];
   assum = Lookup[p["met"], "Assumptions", True];
   prop = Simplify[DGREMConstraintPropagation[p["cons"], p["system"], p["met"]], assum];
   rep[chart <> ": propagation (83) = {0,0,0,0}",
       Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ prop)]];
 ], {chart, {"PainleveGullstrand"}}];

log["\n===== Metric library: " <> ToString[$pass] <> " PASS / " <> ToString[$fail] <> " FAIL ====="];
