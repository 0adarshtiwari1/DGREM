(* ::Package:: *)

(* :Title: DGREMMatter *)
(* :Context: DGREMMatter` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 3 / pluggable matter provider (arch ::5.13).  Supplies the matter
     energy-momentum to the gravitational system behind a stable interface, with
     a VACUUM default reproducing B25 (T_a = 0).  The gravitational core stays
     matter-agnostic; matter closure is model-dependent and not part of DGREM proper.
     Objects owned:
       T_a = T^\[Mu]{}_a \[CapitalSigma]_\[Mu]   (69);
       projections  P_a = n_\[Mu] T^\[Mu]{}_a ,  S^i_a = \[Gamma]^i{}_\[Mu] T^\[Mu]{}_a   (76);
       conservation  d T_a = \[Omega]^b{}_a \[Wedge] T_b   (85)/(87), OPERATIONAL component form
         \[PartialD]_\[Mu](Sqrt[-g] T^\[Mu]{}_a) = Sqrt[-g] \[Omega]^b{}_{a\[Mu]} T^\[Mu]{}_b.

     INV-3 (CRITICAL): the collection label a is non-tensorial.  The covariant
     exterior derivative is NEVER applied to it.  "D T_a = 0" is O22's formal
     shorthand for \[Del]_\[Mu] T^\[Mu]{}_a = 0; the OPERATIONAL implementation here uses the
     d + \[Omega]\[Wedge] form (87) with a carried as a plain label.

     The (87) connection is O22's spin connection (DGREMSpinConnection, the (110)
     convention) used AS-IS; the Phase-2 DGREMGeometry sign bridge (Patch 1, for
     the standard Cartan curvature/torsion) does NOT apply to this O22 equation.

   Dependencies: DGREMCore, DGREMFoliation, DGREMSpinConnection, DGREMGeometry (for \[CapitalSigma]).
   Phase: 3. *)

BeginPackage["DGREMMatter`",
  {"DGREMCore`", "DGREMFoliation`", "DGREMSpinConnection`", "DGREMGeometry`"}];

DGREMMatterObject::usage =
  "DGREMMatterObject is the \"Type\" tag of a DGREM matter object (payload keys: "<>
  "\"TUp\" (T^\[Mu]{}_a, 4x4 [coordinate \[Mu], field label a]), \"Model\" (e.g. \"Vacuum\"); after "<>
  "DGREMMatterProjections, also \"P\" (P_a) and \"S\" (S^\[Mu]{}_a, spatially projected)).";

DGREMMatter::usage =
  "DGREMMatter[\"Vacuum\"] returns the vacuum matter object (T^\[Mu]{}_a = 0).  "<>
  "DGREMMatter[Tup] wraps an explicit 4x4 energy-momentum T^\[Mu]{}_a (coordinate \[Mu], field "<>
  "label a).  Options: \"Model\"->name.  Concrete matter models supply their own T^\[Mu]{}_a.";

DGREMVacuum::usage =
  "DGREMVacuum[] returns the vacuum DGREMMatterObject (T^\[Mu]{}_a = 0), the default matter "<>
  "closure reproducing the B25 vacuum study.";

DGREMMatterProjections::usage =
  "DGREMMatterProjections[matter, foliation] returns the matter object with the Eulerian "<>
  "projections attached: P_a = n_\[Mu] T^\[Mu]{}_a (energy density, length 4) and S^\[Mu]{}_a = "<>
  "\[Gamma]^\[Mu]{}_\[Nu] T^\[Nu]{}_a (momentum flux, spatially projected 4x4; spatial block = S^i_a) (O22 (76)).";

DGREMMatterForm::usage =
  "DGREMMatterForm[matter, tetrad] returns the energy-momentum 3-form T_a = T^\[Mu]{}_a \[CapitalSigma]_\[Mu] "<>
  "(O22 (69)) in the orthonormal frame, as a 4x4x4x4 array [field label a, \[CapitalSigma]-form indices]: "<>
  "(T_a)_{b\:0302 c\:0302 d\:0302} = \[Sum]_{\[Alpha]\:0302} (A^{\[Alpha]\:0302}{}_\[Mu] T^\[Mu]{}_a) \[CapitalSigma]_{\[Alpha]\:0302 b\:0302 c\:0302 d\:0302}, with \[CapitalSigma]_{\[Alpha]\:0302..} the rank-1 "<>
  "hypersurface form from DGREMHypersurfaceForm.";

DGREMMatterConservation::usage =
  "DGREMMatterConservation[matter, metric, tetrad, spinConnection] returns the OPERATIONAL "<>
  "conservation residual \[PartialD]_\[Mu](Sqrt[-g] T^\[Mu]{}_a) - Sqrt[-g] \[Omega]^b{}_{a\[Mu]} T^\[Mu]{}_b (O22 (87)).  Vanishes "<>
  "for the vacuum default.  INV-3: the covariant exterior derivative is never applied to a.";

Begin["`Private`"];

(* ---- constructors -------------------------------------------------- *)
Options[DGREMMatter] = {"Model" -> Automatic};

DGREMMatter["Vacuum", opts : OptionsPattern[]] :=
  matterObject[ConstantArray[0, {4, 4}], "Vacuum"];

DGREMMatter[tup_?MatrixQ, opts : OptionsPattern[]] :=
  matterObject[tup, Replace[OptionValue["Model"], Automatic -> "Custom"]];

DGREMVacuum[] := DGREMMatter["Vacuum"];

matterObject[tup_, model_] :=
  DGREMObject[DGREMMatterObject,
    <|"TUp" -> tup, "Model" -> model|>,
    <|"Provenance" -> <|"Matter" -> model|>,
      "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)", "Tensor" -> "Coordinate"|>,
      "Validation" -> <|"Passed" -> (Dimensions[tup] === {4, 4}),
                        "Residuals" -> <||>, "Checks" -> {"T^\[Mu]{}_a shape 4x4"}|>,
      "CodeGenMeta" -> <|"Model" -> model, "Default" -> "Vacuum (T=0)"|>|>];

(* ---- Eulerian projections P_a, S^i_a  (O22 (76)) ------------------- *)
DGREMMatterProjections[matter_Association, foliation_Association] :=
  Module[{tup = matter["TUp"], nDown = foliation["NDown"], nUp = foliation["NUp"],
          pVec, hMixed, sUp},
    (* P_a = n_\[Mu] T^\[Mu]{}_a *)
    pVec = Table[Sum[nDown[[mu]] tup[[mu, a]], {mu, 4}], {a, 4}];
    (* mixed spatial projector \[Gamma]^\[Mu]{}_\[Nu] = \[Delta]^\[Mu]_\[Nu] + n^\[Mu] n_\[Nu];  S^\[Mu]{}_a = \[Gamma]^\[Mu]{}_\[Nu] T^\[Nu]{}_a *)
    hMixed = IdentityMatrix[4] + Outer[Times, nUp, nDown];
    sUp = hMixed . tup;
    DGREMObject[DGREMMatterObject,
      Join[KeyDrop[matter, {"Type", "Provenance", "Frame", "Validation", "CodeGenMeta"}],
           <|"P" -> pVec, "S" -> sUp|>],
      <|"Provenance" -> Join[DGREMProvenance[matter], <|"Observer" -> foliation["ObserverClass"]|>],
        "Frame" -> matter["Frame"],
        "Validation" -> <|"Passed" -> True, "Residuals" -> <||>,
                          "Checks" -> {"P length 4", "S^\[Mu]{}_a spatial projection 4x4"}|>,
        "CodeGenMeta" -> <|"P" -> "MatterEnergyDensity", "S" -> "MatterMomentumFlux"|>|>]
  ];

(* ---- energy-momentum 3-form T_a = T^\[Mu]{}_a \[CapitalSigma]_\[Mu]  (O22 (69)) --------------------- *)
DGREMMatterForm[matter_Association, tetrad_Association] :=
  Module[{tup = matter["TUp"], aDown = tetrad["ADown"], sigma, tHat},
    sigma = DGREMHypersurfaceForm[tetrad, 1];        (* \[CapitalSigma]_{\[Mu]\:0302 ...} = \[Epsilon] in the orthonormal frame *)
    (* tetrad-frame matter T^{\[Alpha]\:0302}{}_a = A^{\[Alpha]\:0302}{}_\[Mu] T^\[Mu]{}_a *)
    tHat = aDown . tup;                              (* 4x4 [\[Alpha]\:0302, a] *)
    (* (T_a)_{b\:0302 c\:0302 d\:0302} = \[Sum]_{\[Alpha]\:0302} T^{\[Alpha]\:0302}{}_a \[CapitalSigma]_{\[Alpha]\:0302 b\:0302 c\:0302 d\:0302} *)
    Table[Sum[tHat[[al, a]] sigma[[al, bb, cc, dd]], {al, 4}], {a, 4}, {bb, 4}, {cc, 4}, {dd, 4}]
  ];

(* ---- operational conservation residual  (O22 (87)) ---------------- *)
(*   \[PartialD]_\[Mu](Sqrt[-g] T^\[Mu]{}_a) - Sqrt[-g] \[Omega]^b{}_{a\[Mu]} T^\[Mu]{}_b ;   \[Omega] is O22's (110) connection AS-IS *)
DGREMMatterConservation[matter_Association, metric_Association, tetrad_Association,
                        sc_Association] :=
  Module[{tup = matter["TUp"], coords = metric["Coords"], sdg = metric["SqrtDetG"],
          omegaMixed = sc["OmegaMixed"], aDown = tetrad["ADown"], wCoord, lhs, rhs},
    (* coordinate-form connection \[Omega]^b{}_{a\[Mu]} = \[Omega]^b{}_{a\[Gamma]\:0302} A^{\[Gamma]\:0302}{}_\[Mu]  (O22 convention, not the *)
    (* Geometry Patch-1 bridge) *)
    wCoord = Table[Sum[omegaMixed[[b, a, g]] aDown[[g, mu]], {g, 4}], {b, 4}, {a, 4}, {mu, 4}];
    lhs = Table[Sum[D[sdg tup[[mu, a]], coords[[mu]]], {mu, 4}], {a, 4}];
    rhs = Table[sdg Sum[wCoord[[b, a, mu]] tup[[mu, b]], {b, 4}, {mu, 4}], {a, 4}];
    lhs - rhs                                        (* residual; 0 for vacuum *)
  ];

End[];        (* `Private` *)
EndPackage[]; (* DGREMMatter` *)
