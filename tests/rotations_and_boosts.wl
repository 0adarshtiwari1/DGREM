(* Local Lorentz transformations: SO(1,3) membership; invariance of the 21 registered invariants under
   a rotation (Schwarzschild); transformation of F, *F, E, B under a rigid boost (Kerr).
   Run: wolframscript -file tests/rotations_and_boosts.wl *)

SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMFieldStrength.wl", "DGREMSpinConnection.wl", "DGREMGeometry.wl",
        "DGREMNesterWitten.wl", "DGREMConstitutive.wl", "DGREMFields.wl",
        "DGREMSparling.wl", "DGREMMatter.wl", "DGREMCharges.wl",
        "DGREMMaxwellSystem.wl", "DGREMConstraints.wl", "DGREMExplore.wl",
        "DGREMBoostedTetrads.wl"};

$pass = 0; $fail = 0;
$logf = FileNameJoin[{DirectoryName[$InputFileName], "logs", "rotations_and_boosts.log"}]; Quiet[DeleteFile[$logf]];
log[s_] := (Print[s]; WriteString[$logf, s <> "\n"]);
rep[l_, ok_] := (If[TrueQ[ok], $pass++, $fail++];
  log["  " <> If[TrueQ[ok], "PASS", "FAIL"] <> "  " <> l]);
pointOK[expr_, pt_, tol_ : 10^-12] :=
  Max[Abs[N[Flatten[{expr} /. pt], 25]]] < tol;

$obsInv = {"FF", "FdualF", "uu", "uDualu", "DualuDualu", "FU", "FdualU",
           "dualFU", "dualFdualU"};

log["===== SO(1,3) membership ====="];
lamRot = DGREMLorentzTransform["RotationAxis" -> {0, 0, 1}, "RotationAngle" -> Pi/4];
lamBoost = DGREMLorentzTransform["Rapidity" -> {3/10, 0, 0}];
lamLocal = DGREMLorentzTransform["Rapidity" -> {Global`M/Global`r, 0, 0}];
rep["rotation Lambda: Lambda^T eta Lambda = eta", DGREMLorentzTransformQ[lamRot]];
rep["rigid boost Lambda: Lambda^T eta Lambda = eta", DGREMLorentzTransformQ[lamBoost]];
rep["LOCAL boost Lambda(r): Lambda^T eta Lambda = eta",
    DGREMLorentzTransformQ[lamLocal, Global`M > 0 && Global`r > 2 Global`M]];

log["===== Pure rotation: invariance of the whole chain (Schwarzschild) ====="];
Module[{met, assum, cmp, fol, tetN, tetR},
  met = DGREMMetric["Schwarzschild", "Spherical"];
  assum = Global`M > 0 && Global`r > 2 Global`M && 0 < Global`theta < Pi;
  fol = DGREMFoliation[met]; tetN = DGREMTetrad[met, fol];
  tetR = DGREMBoostedTetrad[met, fol, tetN,
    DGREMLorentzTransform["RotationAxis" -> {1, 0, 0}, "RotationAngle" -> Pi/5]];
  rep["rotation: EulerianAdapted tag True", TrueQ[tetR["EulerianAdapted"]]];
  cmp = DGREMCompareTetrads[met, tetN, tetR, "Assumptions" -> assum];
  rep["rotation: ALL 21 registered invariants unchanged", cmp["Dependent"] === {}];
  rep["rotation: fields transform (Delta E != 0)",
      Simplify[cmp["Quantities"]["E"]["Delta"], assum] =!= ConstantArray[0, {4, 3}]];
];

log["===== Rigid boost at Kerr point ====="];
Module[{met, fol, tetN, tetB, fsN, fsB, mres, pt, e1, e2, dep, chg},
  met = DGREMMetric["Kerr", "BoyerLindquist"]; fol = DGREMFoliation[met];
  tetN = DGREMTetrad[met, fol];
  tetB = DGREMBoostedTetrad[met, fol, tetN, lamBoost];
  pt = {Global`M -> 1, Global`a -> 1/2, Global`r -> 5, Global`theta -> 7/10};
  rep["boost: EulerianAdapted tag False", ! TrueQ[tetB["EulerianAdapted"]]];
  fsN = DGREMFieldStrength[met, fol, tetN];
  fsB = DGREMFieldStrength[met, fol, tetB];
  mres = DGREMBoostFieldMultiplet[fsN, fsB, lamBoost];
  rep["boost: F multiplet law F' = Lambda F at point", pointOK[mres["F"], pt]];
  rep["boost: *F multiplet law at point", pointOK[mres["DualF"], pt]];
  rep["boost: E multiplet law at point", pointOK[mres["E"], pt]];
  rep["boost: B multiplet law at point", pointOK[mres["B"], pt]];
];

log["\n===== Rotations and boosts: " <> ToString[$pass] <> " PASS / " <> ToString[$fail] <> " FAIL ====="];
