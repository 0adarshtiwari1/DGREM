(* ::Package:: *)

(* :Title: DGREMBoostedTetrads *)
(* :Context: DGREMBoostedTetrads` *)
(* :Summary:
     Applies a local Lorentz transformation Lambda^{a-hat}{}_{b-hat}(x) in
     SO(1,3) (boosts and rotations) to a tetrad:  A'^{a-hat}{}_mu = Lambda . A.
     The tetrad is the vector potential A^{a-hat} (Sec. VI H of [O22]), so a local
     Lorentz transformation is its gauge transformation.
       - Pure spatial rotations preserve the Eulerian adaptation A^{0-hat} = -n:
         the 21 registered invariants are exactly invariant.
       - Boosts break the Eulerian adaptation: the boosted object is tagged
         "EulerianAdapted" -> False.  F, *F, E, B (along the foliation normal)
         and the 9 eta-contracted invariants (Observer -> True) still apply; the
         12 spatial-delta invariants are observer projections.
       - For local Lambda(x), F transforms inhomogeneously:
             F' = Lambda F + dLambda /\ A
         The inhomogeneous term is computed and exposed ("Inhomogeneity").
     Dependencies: DGREMCore, DGREMMetric, DGREMFoliation, DGREMTetrad,
     DGREMFieldStrength.
     [O22] = Olivares et al., Phys. Rev. D 105, 124038 (2022);
     [B25] = Boyeneni, Wu, Most, Phys. Rev. Lett. 135, 101401 (2025). *)

BeginPackage["DGREMBoostedTetrads`",
  {"DGREMCore`", "DGREMMetric`", "DGREMFoliation`", "DGREMTetrad`",
   "DGREMFieldStrength`"}];

DGREMLorentzTransform::usage =
  "DGREMLorentzTransform[opts] builds Lambda^{a-hat}{}_{b-hat} in SO(1,3). Options: "<>
  "\"Rapidity\"->{z1,z2,z3} (boost; entries may depend on coordinates for a LOCAL "<>
  "transformation), \"RotationAxis\"->{n1,n2,n3}, \"RotationAngle\"->phi.  Rotation "<>
  "and boost compose as Lambda = B . R.  Defaults: identity.";

DGREMLorentzTransformQ::usage =
  "DGREMLorentzTransformQ[Lambda, assum] returns True iff Transpose[Lambda].eta.Lambda "<>
  "- eta FullSimplifies to 0 under 'assum' (SO(1,3) membership).";

DGREMBoostedTetrad::usage =
  "DGREMBoostedTetrad[metric, foliation, tetrad, Lambda] returns a standard "<>
  "DGREMTetradObject with components Lambda . A (built via the \"Custom\" "<>
  "strategy), tagged with \"Lambda\", \"EulerianAdapted\" (True iff Lambda[[1,1]]==1 "<>
  "and the 0-hat row/column are unchanged, i.e. a pure spatial rotation), and "<>
  "\"LambdaLocalQ\" (True iff Lambda depends on the coordinates).";

DGREMGaugeInhomogeneity::usage =
  "DGREMGaugeInhomogeneity[metric, tetrad, Lambda] returns the inhomogeneous term "<>
  "(dLambda /\\ A)^{a-hat}{}_{mu nu} = d_mu Lambda^{a-hat}{}_{b-hat} A^{b-hat}{}_nu - "<>
  "(mu<->nu), i.e. F'^{a-hat} - Lambda^{a-hat}{}_{b-hat} F^{b-hat}.  Zero iff Lambda "<>
  "is rigid.  This is the local-Lorentz gauge-condition diagnostic.";

DGREMBoostFieldMultiplet::usage =
  "DGREMBoostFieldMultiplet[fsBase, fsBoosted, Lambda] returns the multiplet residuals "<>
  "E'^{a-hat}{}_mu - Lambda^{a-hat}{}_{b-hat} E^{b-hat}{}_mu (and the same for B, F, *F): "<>
  "zero for RIGID Lambda (the label-multiplet law).  For local Lambda the F residual "<>
  "equals the gauge inhomogeneity.";

Begin["`Private`"];

(* ---- Lambda builders ------------------------------------------------ *)
boostMatrix[{z1_, z2_, z3_}] :=
  Module[{z = Sqrt[z1^2 + z2^2 + z3^2], nb, ch, sh, B},
    If[TrueQ[Simplify[z == 0]], Return[IdentityMatrix[4]]];
    nb = {z1, z2, z3}/z; ch = Cosh[z]; sh = Sinh[z];
    B = ConstantArray[0, {4, 4}];
    B[[1, 1]] = ch;
    Do[B[[1, i + 1]] = B[[i + 1, 1]] = sh nb[[i]], {i, 3}];
    Do[B[[i + 1, j + 1]] = KroneckerDelta[i, j] + (ch - 1) nb[[i]] nb[[j]],
      {i, 3}, {j, 3}];
    B];

rotationMatrix[axis_, phi_] :=
  Module[{n = axis/Sqrt[axis . axis], K, R3},
    K = {{0, -n[[3]], n[[2]]}, {n[[3]], 0, -n[[1]]}, {-n[[2]], n[[1]], 0}};
    R3 = IdentityMatrix[3] + Sin[phi] K + (1 - Cos[phi]) K . K;
    ArrayFlatten[{{{{1}}, ConstantArray[0, {1, 3}]},
                  {ConstantArray[0, {3, 1}], R3}}]];

Options[DGREMLorentzTransform] = {
  "Rapidity" -> {0, 0, 0}, "RotationAxis" -> {0, 0, 1}, "RotationAngle" -> 0};

DGREMLorentzTransform[opts : OptionsPattern[]] :=
  boostMatrix[OptionValue["Rapidity"]] .
  rotationMatrix[OptionValue["RotationAxis"], OptionValue["RotationAngle"]];

DGREMLorentzTransformQ[lam_?MatrixQ, assum_ : True] :=
  Assuming[assum,
    ! TrueQ[FullSimplify[1 == 0]] &&
    (And @@ (TrueQ[FullSimplify[# == 0]] & /@
       Flatten[Transpose[lam] . DGREMEta[] . lam - DGREMEta[]]))];

(* ---- boosted tetrad via the "Custom" strategy ----------------------- *)
DGREMBoostedTetrad[metric_Association, foliation_Association,
                   tetrad_Association, lam_?MatrixQ] :=
  Module[{aNew, tet2, coords = metric["Coords"], adaptedQ, localQ},
    aNew = lam . tetrad["ADown"];
    tet2 = DGREMTetrad[metric, foliation, "Custom", "Components" -> aNew];
    If[FailureQ[tet2], Return[tet2]];
    adaptedQ = TrueQ[Simplify[
       lam[[1]] == UnitVector[4, 1] && lam[[All, 1]] == UnitVector[4, 1]]];
    localQ = ! FreeQ[lam, Alternatives @@ coords];
    Join[tet2, <|"Lambda" -> lam, "EulerianAdapted" -> adaptedQ,
                 "LambdaLocalQ" -> localQ,
                 "BaseTetradGauge" -> Lookup[tetrad, "Gauge", "unknown"]|>]
  ];

(* ---- gauge inhomogeneity dLambda /\ A -------------------------------- *)
DGREMGaugeInhomogeneity[metric_Association, tetrad_Association, lam_?MatrixQ] :=
  Module[{coords = metric["Coords"], aD = tetrad["ADown"]},
    Table[
      Sum[D[lam[[ah, bh]], coords[[mu]]] aD[[bh, nu]]
          - D[lam[[ah, bh]], coords[[nu]]] aD[[bh, mu]], {bh, 4}],
      {ah, 4}, {mu, 4}, {nu, 4}]
  ];

(* ---- multiplet-law residuals ----------------------------------------- *)
DGREMBoostFieldMultiplet[fsBase_Association, fsBoosted_Association, lam_?MatrixQ] :=
  <|"F" -> Table[fsBoosted["FDown"][[ah, mu, nu]]
        - Sum[lam[[ah, bh]] fsBase["FDown"][[bh, mu, nu]], {bh, 4}],
        {ah, 4}, {mu, 4}, {nu, 4}],
    "DualF" -> Table[fsBoosted["DualF"][[ah, mu, nu]]
        - Sum[lam[[ah, bh]] fsBase["DualF"][[bh, mu, nu]], {bh, 4}],
        {ah, 4}, {mu, 4}, {nu, 4}],
    "E" -> Table[fsBoosted["E"][[ah, mu]]
        - Sum[lam[[ah, bh]] fsBase["E"][[bh, mu]], {bh, 4}], {ah, 4}, {mu, 4}],
    "B" -> Table[fsBoosted["B"][[ah, mu]]
        - Sum[lam[[ah, bh]] fsBase["B"][[bh, mu]], {bh, 4}], {ah, 4}, {mu, 4}]|>;

End[];
EndPackage[];
