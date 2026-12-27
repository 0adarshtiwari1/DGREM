(* Constraints, evolution equations and constraint propagation on Schwarzschild in Eddington-Finkelstein
   time slicing and on Kerr (Boyer-Lindquist), at exact points; known values for Hayward and de Sitter.
   Run: wolframscript -file tests/evolution_equations.wl *)

SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMFieldStrength.wl", "DGREMSpinConnection.wl", "DGREMGeometry.wl",
        "DGREMNesterWitten.wl", "DGREMConstitutive.wl", "DGREMFields.wl",
        "DGREMSparling.wl", "DGREMMatter.wl", "DGREMCharges.wl",
        "DGREMMaxwellSystem.wl", "DGREMConstraints.wl"};

$pass = 0; $fail = 0;
$logf = FileNameJoin[{DirectoryName[$InputFileName], "logs", "evolution_equations.log"}];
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

log["===== Closure: Schwarzschild/EFTime ====="];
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

Module[{p, met, sys, cons, coords, dt, di, rawres, prop, pt},
   log["  -- EFTime (checks at an exact point) --"];
   p = fullPipeline["Schwarzschild", "EFTime"];
   met = p["met"]; sys = p["system"]; cons = p["cons"];
   coords = met["Coords"];
   dt[e_] := D[e, coords[[1]]]; di[e_, i_] := D[e, coords[[i + 1]]];
   pt = {Global`M -> 2, Global`r -> 9, Global`theta -> Pi/3};
   rep["EFTime: constraints (77),(119),(117a-c) = 0 at point",
       pointOK[{cons["GaussElectric"], cons["GaussMagnetic"],
                cons["Cartan"]["117a"], cons["Cartan"]["117b"],
                cons["Cartan"]["117c"]}, pt, 10^-18]];
   rawres = Module[{eqs = sys["Equations"], r116, r120, r78, r89, r90, r121},
     r116 = With[{e = eqs["(116)"]},
       Table[dt[e["DensityVar"][[ih, i]]] - di[e["Gradient"][[ih]], i]
             - e["Source"][[ih, i]], {ih, 3}, {i, 3}]];
     r120 = With[{e = eqs["(120)"]},
       Table[dt[e["DensityVar"][[a, k]]] + e["FluxSign"] Sum[di[e["Flux"][[a, k, i]], i], {i, 3}]
             - e["Source"][[a, k]], {a, 4}, {k, 3}]];
     r78 = With[{e = eqs["(78)"]},
       Table[dt[e["DensityVar"][[a, k]]] + e["FluxSign"] Sum[di[e["Flux"][[a, k, i]], i], {i, 3}]
             - e["Source"][[a, k]], {a, 4}, {k, 3}]];
     r89 = With[{e = eqs["(89)"]},
       Table[dt[e["DensityVar"][[a]]] + e["FluxSign"] Sum[di[e["Flux"][[a, i]], i], {i, 3}]
             - e["Source"][[a]], {a, 4}]];
     r90 = With[{e = eqs["(90)"]},
       Table[dt[e["DensityVar"][[a]]] + e["FluxSign"] Sum[di[e["Flux"][[a, i]], i], {i, 3}]
             - e["Source"][[a]], {a, 4}]];
     r121 = With[{e = eqs["(121)"]},
       dt[e["DensityVar"]] + e["FluxSign"] Sum[di[e["Flux"][[i]], i], {i, 3}] - e["Source"]];
     {r116, r120, r78, r89, r90, r121}];
   rep["EFTime: evolution (116),(120),(78),(89),(90),(121) = 0 at point",
       pointOK[rawres, pt, 10^-18]];
   prop = DGREMConstraintPropagation[cons, sys, met];
   rep["EFTime: propagation (83) = 0 at point", pointOK[prop, pt, 10^-18]];
 ];

(* -- Kerr/BL (78)/(89) closure at exact point (beta^phi != 0) ---------- *)
log["===== Kerr/BL (78)/(89) residuals at exact point ====="];
Module[{p, sys, met, coords, dt, di, pt, mk},
  p = fullPipeline["Kerr", "BoyerLindquist"];
  sys = p["system"]; met = p["met"]; coords = met["Coords"];
  dt[e_] := D[e, coords[[1]]]; di[e_, i_] := D[e, coords[[i + 1]]];
  pt = {Global`M -> 1, Global`a -> 1/2, Global`r -> 5, Global`theta -> 7/10};
  mk[nm_] := With[{e = sys["Equations"][nm]},
    If[MatchQ[Dimensions[e["DensityVar"]], {4}],
      Table[dt[e["DensityVar"][[a]]] + e["FluxSign"] Sum[di[e["Flux"][[a, i]], i], {i, 3}]
            - e["Source"][[a]], {a, 4}],
      Table[dt[e["DensityVar"][[a, k]]] + e["FluxSign"] Sum[di[e["Flux"][[a, k, i]], i], {i, 3}]
            - e["Source"][[a, k]], {a, 4}, {k, 3}]]];
  rep["Kerr/BL: (78) residual = 0 at point (beta^phi sector)",
      pointOK[mk["(78)"], pt, 10^-12]];
  rep["Kerr/BL: (89) residual = 0 at point", pointOK[mk["(89)"], pt, 10^-12]];
  rep["Kerr/BL: (120) residual = 0 at point", pointOK[mk["(120)"], pt, 10^-12]];
];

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

log["\n===== Evolution equations: " <> ToString[$pass] <> " PASS / " <> ToString[$fail] <> " FAIL ====="];
