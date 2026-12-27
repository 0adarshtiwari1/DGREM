(* Local Lorentz transformations of the tetrad: rigid boost of Kerr (eta-contracted invariants) and
   local boost of Schwarzschild (inhomogeneous term dLambda /\ A).
   Run: wolframscript -file tests/change_of_tetrad.wl *)

SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMFieldStrength.wl", "DGREMSpinConnection.wl", "DGREMGeometry.wl",
        "DGREMNesterWitten.wl", "DGREMConstitutive.wl", "DGREMFields.wl",
        "DGREMSparling.wl", "DGREMMatter.wl", "DGREMCharges.wl",
        "DGREMMaxwellSystem.wl", "DGREMConstraints.wl", "DGREMExplore.wl",
        "DGREMBoostedTetrads.wl"};

$pass = 0; $fail = 0;
$logf = FileNameJoin[{DirectoryName[$InputFileName], "logs", "change_of_tetrad.log"}]; Quiet[DeleteFile[$logf]];
log[s_] := (Print[s]; WriteString[$logf, s <> "\n"]);
rep[l_, ok_] := (If[TrueQ[ok], $pass++, $fail++];
  log["  " <> If[TrueQ[ok], "PASS", "FAIL"] <> "  " <> l]);
pointOK[expr_, pt_, tol_ : 10^-12] :=
  Max[Abs[N[Flatten[{expr} /. pt], 25]]] < tol;

$obsInv = {"FF", "FdualF", "uu", "uDualu", "DualuDualu", "FU", "FdualU",
           "dualFU", "dualFdualU"};

lamBoost = DGREMLorentzTransform["Rapidity" -> {3/10, 0, 0}];
lamLocal = DGREMLorentzTransform["Rapidity" -> {Global`M/Global`r, 0, 0}];

log["===== Rigid boost at Kerr point: eta-invariants (point-first contraction) ====="];
Module[{met, fol, tetN, tetB, fsN, fsB, pt, sub, gUp, eta, FN, FB, dFN, dFB, ff, fdf, eeN, eeB},
  met = DGREMMetric["Kerr", "BoyerLindquist"]; fol = DGREMFoliation[met];
  tetN = DGREMTetrad[met, fol];
  tetB = DGREMBoostedTetrad[met, fol, tetN, lamBoost];
  pt = {Global`M -> 1, Global`a -> 1/2, Global`r -> 5, Global`theta -> 7/10};
  fsN = DGREMFieldStrength[met, fol, tetN];
  fsB = DGREMFieldStrength[met, fol, tetB];
  (* substitute the exact point FIRST (exact algebraic numbers), then contract *)
  sub[x_] := N[x /. pt, 40];
  gUp = sub[met["gUp"]]; eta = DGREMEta[];
  FN = sub[fsN["FDown"]]; FB = sub[fsB["FDown"]];
  dFN = sub[fsN["DualF"]]; dFB = sub[fsB["DualF"]];
  ff[F_] := Sum[eta[[a, b]] gUp[[mu, p]] gUp[[nu, q]] F[[a, mu, nu]] F[[b, p, q]],
     {a, 4}, {b, 4}, {mu, 4}, {nu, 4}, {p, 4}, {q, 4}];
  fdf[F_, dF_] := Sum[eta[[a, b]] gUp[[mu, p]] gUp[[nu, q]] F[[a, mu, nu]] dF[[b, p, q]],
     {a, 4}, {b, 4}, {mu, 4}, {nu, 4}, {p, 4}, {q, 4}];
  rep["boost: FF eta-invariant unchanged (40-digit point-first)",
      Abs[ff[FN] - ff[FB]] < 10^-25];
  rep["boost: FdualF eta-invariant unchanged (40-digit point-first)",
      Abs[fdf[FN, dFN] - fdf[FB, dFB]] < 10^-25];
  eeN = Sum[(fsN["E"] . tetN["AUp"] // sub)[[a, i + 1]]^2, {a, 4}, {i, 3}];
  eeB = Sum[(fsB["E"] . tetB["AUp"] // sub)[[a, i + 1]]^2, {a, 4}, {i, 3}];
  rep["boost: E.E projection CHANGES (expected observer dependence)",
      Abs[eeN - eeB] > 10^-6];
];

log["===== Local Lambda(r): inhomogeneity = dLambda /\\ A ====="];
Module[{met, fol, tetN, tetL, fsN, fsL, inh, mres, pt},
  met = DGREMMetric["Schwarzschild", "Spherical"]; fol = DGREMFoliation[met];
  tetN = DGREMTetrad[met, fol];
  tetL = DGREMBoostedTetrad[met, fol, tetN, lamLocal];
  pt = {Global`M -> 2, Global`r -> 9, Global`theta -> Pi/3};
  rep["local: LambdaLocalQ tag True", TrueQ[tetL["LambdaLocalQ"]]];
  fsN = DGREMFieldStrength[met, fol, tetN];
  fsL = DGREMFieldStrength[met, fol, tetL];
  mres = DGREMBoostFieldMultiplet[fsN, fsL, lamLocal];
  inh = DGREMGaugeInhomogeneity[met, tetN, lamLocal];
  rep["local: F' - Lambda F == dLambda /\\ A exactly (at point)",
      pointOK[Table[mres["F"][[a, mu, nu]] - inh[[a, mu, nu]],
        {a, 4}, {mu, 4}, {nu, 4}], pt]];
  rep["local: inhomogeneity nonzero (gauge-potential structure live)",
      ! pointOK[inh, pt]];
];

log["\n===== Change of tetrad: " <> ToString[$pass] <> " PASS / " <>
    ToString[$fail] <> " FAIL ====="];
