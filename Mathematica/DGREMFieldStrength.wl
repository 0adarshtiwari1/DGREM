(* ::Package:: *)

(* :Title: DGREMFieldStrength *)
(* :Context: DGREMFieldStrength` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 2 / Field Construction (arch ::5.6).  Builds the tetrad field
     strength and projects it onto the Eulerian observer:
       F^{\[Alpha]\:0302}        = d A^{\[Alpha]\:0302}                                   (O22 (108))
       F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]}  = \[PartialD]_\[Mu] A^{\[Alpha]\:0302}{}_\[Nu] - \[PartialD]_\[Nu] A^{\[Alpha]\:0302}{}_\[Mu]
       \[Star]F^{\[Alpha]\:0302}       = Hodge dual, EXPLICIT 1/p!, volume TENSOR (frozen ::2.4)  【HIGH RISK】
       E^{\[Alpha]\:0302}{}_\[Mu]    = F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]} n^\[Nu]                       (O22 (114))
       B^{\[Alpha]\:0302}{}_\[Mu]    = (\[Star]F^{\[Alpha]\:0302})_{\[Mu]\[Nu]} n^\[Nu]                   (O22 (8))
       reconstruction (O22 (115)).
     The hatted field label \[Alpha]\:0302 is the non-tensorial CollectionLabel (INV-3); the
     2-form slots \[Mu]\[Nu] are COORDINATE slots (frozen ::12 frame note).
   Authority for the Hodge 1/p! correction: Resolution Report (Major: ::2.4).
   Dependencies (package contexts): DGREMCore, DGREMFoliation, DGREMTetrad.
     The metric object is consumed as DATA (for the coordinate chart, g^{\[Mu]\[Nu]} and
     Sqrt[-g]); the DGREMMetric context is NOT imported, so the frozen package
     dependency graph (Core, Foliation, Tetrad) is preserved.
   Phase: 2. *)

BeginPackage["DGREMFieldStrength`", {"DGREMCore`", "DGREMFoliation`", "DGREMTetrad`"}];

DGREMFieldStrengthObject::usage =
  "DGREMFieldStrengthObject is the \"Type\" tag of a DGREM field-strength object "<>
  "(payload keys: \"FDown\" (F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]}), \"DualF\" (\[Star]F^{\[Alpha]\:0302}), \"E\" (E^{\[Alpha]\:0302}{}_\[Mu]), "<>
  "\"B\" (B^{\[Alpha]\:0302}{}_\[Mu]); each indexed [field-label \[Alpha]\:0302 (1..4), coordinate slot(s)]).";

DGREMFieldStrength::usage =
  "DGREMFieldStrength[metric, foliation, tetrad] returns the DGREMFieldStrengthObject: "<>
  "F^{\[Alpha]\:0302}=dA^{\[Alpha]\:0302}, its Hodge dual \[Star]F^{\[Alpha]\:0302} (explicit 1/p!), and the Eulerian "<>
  "projections E^{\[Alpha]\:0302}{}_\[Mu]=F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]} n^\[Nu], B^{\[Alpha]\:0302}{}_\[Mu]=(\[Star]F^{\[Alpha]\:0302})_{\[Mu]\[Nu]} n^\[Nu].  "<>
  "'metric' supplies the coordinate symbols, g^{\[Mu]\[Nu]} and Sqrt[-g]; 'foliation' supplies n^\[Mu].";

DGREMHodgeDual::usage =
  "DGREMHodgeDual[form, metric] returns the Hodge dual of a totally-antisymmetric "<>
  "p-form (a depth-p array, all dims 4) in 4D, per frozen ::2.4: "<>
  "(\[Star]A)_{a_{p+1}...a_4} = (1/p!) \[CurlyEpsilon]_{a_1...a_4} A^{a_1...a_p}, where \[CurlyEpsilon]=Sqrt[-g] \[Epsilon] is the "<>
  "volume TENSOR and the p form indices are raised with g^{\[Mu]\[Nu]}.  The explicit 1/p! is "<>
  "MANDATORY (omitting it over-counts by p!; matches DGREM.py's /2 for a 2-form).";

DGREMFProjector::usage =
  "DGREMFProjector[twoform, foliation] applies the single reusable F-sector projector "<>
  "\[CapitalPhi]_\[Mu] = \[CapitalPhi]_{\[Mu]\[Nu]} n^\[Nu] to a 2-form \[CapitalPhi]_{\[Mu]\[Nu]} (4x4).  NOTE: this is the F-sector "<>
  "projector ONLY; the u-sector (D,H) uses different signs (frozen ::3.4) and lives in "<>
  "DGREMNesterWitten.";

DGREMElectricField::usage =
  "DGREMElectricField[fieldStrength] returns E^{\[Alpha]\:0302}{}_\[Mu] (4x4, [field label, coordinate slot]).";
DGREMMagneticField::usage =
  "DGREMMagneticField[fieldStrength] returns B^{\[Alpha]\:0302}{}_\[Mu] (4x4, [field label, coordinate slot]).";

DGREMFieldStrengthInvariantCheck::usage =
  "DGREMFieldStrengthInvariantCheck[fieldStrength, metric, foliation] returns the "<>
  "(potentially expensive) identity residuals: F antisymmetry; Hodge double-dual sign "<>
  "\[Star]\[Star]F=(-1)^{1+p(4-p)}F (=-F for a 2-form, frozen A26); and the reconstruction (115) "<>
  "F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]}=n_\[Mu] E^{\[Alpha]\:0302}{}_\[Nu]-n_\[Nu] E^{\[Alpha]\:0302}{}_\[Mu]-\[CurlyEpsilon]_{\[Mu]\[Nu]\[Lambda]\[Sigma]} n^\[Lambda] B^{\[Alpha]\:0302\[Sigma]}.";

Begin["`Private`"];

(* ------------------------------------------------------------------ *)
(*  Hodge dual  (frozen ::2.4, explicit 1/p!, volume TENSOR)           *)
(* ------------------------------------------------------------------ *)
DGREMHodgeDual[form_?ArrayQ, metric_Association] :=
  Module[{p = ArrayDepth[form], gUp = metric["gUp"], sdg = metric["SqrtDetG"],
          formUp, vol, pairs},
    (* raise all p form indices with g^{\[Mu]\[Nu]} *)
    formUp = Fold[DGREMRaise[#1, #2, gUp] &, form, Range[p]];
    (* volume TENSOR \[CurlyEpsilon]_{a1..a4} = Sqrt[-g] \[Epsilon]_{a1..a4}  (distinct from the symbol) *)
    vol = DGREMVolumeTensor[sdg, 4];
    (* contract the first p slots of \[CurlyEpsilon] with the p slots of A^{...}; explicit 1/p! *)
    pairs = Table[{k, 4 + k}, {k, p}];
    (1/p!) TensorContract[TensorProduct[vol, formUp], pairs]
  ];

(* ------------------------------------------------------------------ *)
(*  F-sector Eulerian projector  \[CapitalPhi]_\[Mu] = \[CapitalPhi]_{\[Mu]\[Nu]} n^\[Nu]   (frozen ::3.4 F-sector)   *)
(* ------------------------------------------------------------------ *)
DGREMFProjector[twoform_?MatrixQ, foliation_Association] :=
  twoform . foliation["NUp"];

(* ------------------------------------------------------------------ *)
(*  Field strength F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]} = \[PartialD]_\[Mu] A^{\[Alpha]\:0302}{}_\[Nu] - \[PartialD]_\[Nu] A^{\[Alpha]\:0302}{}_\[Mu]      *)
(* ------------------------------------------------------------------ *)
fieldStrengthDown[aDown_, coords_] :=
  Table[
    Table[D[aDown[[ah, nu]], coords[[mu]]] - D[aDown[[ah, mu]], coords[[nu]]],
      {mu, 4}, {nu, 4}],
    {ah, 4}];                       (* result: 4x4x4 indexed [\[Alpha]\:0302, \[Mu], \[Nu]] *)

DGREMFieldStrength[metric_Association, foliation_Association, tetrad_Association] :=
  Module[{aDown = tetrad["ADown"], coords = metric["Coords"], nUp = foliation["NUp"],
          fDown, dualF, eField, bField, valid, prov},
    (* F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]} *)
    fDown = fieldStrengthDown[aDown, coords];
    (* \[Star]F^{\[Alpha]\:0302} per field label *)
    dualF = Table[DGREMHodgeDual[fDown[[ah]], metric], {ah, 4}];
    (* E^{\[Alpha]\:0302}{}_\[Mu] = F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]} n^\[Nu];  B^{\[Alpha]\:0302}{}_\[Mu] = (\[Star]F^{\[Alpha]\:0302})_{\[Mu]\[Nu]} n^\[Nu] *)
    eField = Table[fDown[[ah]] . nUp, {ah, 4}];
    bField = Table[dualF[[ah]] . nUp, {ah, 4}];
    valid = <|"Passed" -> (Dimensions[fDown] === {4, 4, 4}),
              "Residuals" -> <||>,
              "Checks" -> {"F shape 4x4x4",
                           "antisymmetry / double-dual / reconstruction deferred to InvariantCheck"}|>;
    prov = Join[DGREMProvenance[tetrad], <|"FieldStrength" -> "TetradRoute(F=dA)"|>];
    DGREMObject[DGREMFieldStrengthObject,
      <|"FDown" -> fDown, "DualF" -> dualF, "E" -> eField, "B" -> bField,
        "MetricAssumptions" -> Lookup[metric, "Assumptions", True],
        "TetradAssumptions" -> Lookup[tetrad, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)",
                     "FormSlots" -> "Coordinate", "ProjectionSlot" -> "Coordinate"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"E" -> "AuxiliaryVariable", "B" -> "AuxiliaryVariable",
                           "HodgeWeight" -> "1/p! with VolumeTensor Sqrt[-g]\[Epsilon]"|>|>]
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMElectricField[fs_Association] := fs["E"];
DGREMMagneticField[fs_Association] := fs["B"];

(* ------------------------------------------------------------------ *)
(*  Verification-gate helper (potentially expensive)                   *)
(* ------------------------------------------------------------------ *)
DGREMFieldStrengthInvariantCheck[fs_Association, metric_Association, foliation_Association] :=
  Module[{fDown = fs["FDown"], dualF = fs["DualF"], eF = fs["E"], bF = fs["B"],
          nDown = foliation["NDown"], nUp = foliation["NUp"], sdg = metric["SqrtDetG"],
          assum = And[Lookup[fs, "MetricAssumptions", True],
                      Lookup[fs, "TetradAssumptions", True]],
          antisymRes, ddRes, reconRes, volTensor, allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    volTensor = DGREMVolumeTensor[sdg, 4];   (* \[CurlyEpsilon]_{\[Mu]\[Nu]\[Lambda]\[Sigma]} lower *)
    (* antisymmetry F_{\[Mu]\[Nu]} = -F_{\[Nu]\[Mu]} per field label *)
    antisymRes = Simplify[Table[fDown[[ah]] + Transpose[fDown[[ah]]], {ah, 4}], assum];
    (* double dual \[Star]\[Star]F = -F for a 2-form (frozen A26: (-1)^{1+2*2}=-1) *)
    ddRes = Simplify[
       Table[DGREMHodgeDual[dualF[[ah]], metric] + fDown[[ah]], {ah, 4}], assum];
    (* reconstruction (115): F_{\[Mu]\[Nu]} = n_\[Mu] E_\[Nu] - n_\[Nu] E_\[Mu] - \[CurlyEpsilon]_{\[Mu]\[Nu]\[Lambda]\[Sigma]} n^\[Lambda] B^\[Sigma] *)
    reconRes = Simplify[
       Table[
         Module[{Bsig = metric["gUp"] . bF[[ah]]},   (* B^\[Sigma] = g^{\[Sigma]\[Mu]} B_\[Mu] *)
          fDown[[ah]]
            - Outer[Times, nDown, eF[[ah]]] + Outer[Times, eF[[ah]], nDown]
            + TensorContract[TensorProduct[volTensor, nUp, Bsig], {{3, 5}, {4, 6}}]],
         {ah, 4}], assum];
    <|"AntisymmetryResidual" -> antisymRes,
      "AntisymmetryOK" -> allZeroQ[antisymRes],
      "DoubleDualResidual" -> ddRes,
      "DoubleDualOK" -> allZeroQ[ddRes],
      "ReconstructionResidual" -> reconRes,
      "ReconstructionOK" -> allZeroQ[reconRes]|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMFieldStrength` *)
