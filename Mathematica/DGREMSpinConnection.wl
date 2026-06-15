(* ::Package:: *)

(* :Title: DGREMSpinConnection *)
(* :Context: DGREMSpinConnection` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 2 / Field Construction (arch ::5.7).  Builds the spin connection
     from the tetrad via the 2-form (commutation-coefficient) route, preserving
     the electromagnetic analogy (frozen ::6, ::6.1):
       c^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302}  = F^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302} = A^\[Mu]{}_{\[Mu]\:0302} A^\[Nu]{}_{\[Nu]\:0302} F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]}   (O22 (107)-(109))
       \[Omega]_{\[Alpha]\:0302\[Mu]\:0302\[Nu]\:0302}  = 1/2 ( c_{\[Mu]\:0302\[Alpha]\:0302\[Nu]\:0302} + c_{\[Nu]\:0302\[Alpha]\:0302\[Mu]\:0302} - c_{\[Alpha]\:0302\[Mu]\:0302\[Nu]\:0302} )           (O22 (110))
       \[Omega]^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Gamma]\:0302}  (Ricci rotation coefficients, connection 1-form)         (O22 (96))
       Cartan route inverse: F^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302} = \[Omega]^{\[Alpha]\:0302}{}_{\[Nu]\:0302\[Mu]\:0302} - \[Omega]^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302}             (O22 (113))
     Metricity makes \[Omega] antisymmetric in its FIRST TWO indices (O22 (97)).
     NO curvature forms belong here (those live in DGREMGeometry).
   Dependencies: DGREMCore, DGREMTetrad, DGREMFieldStrength.
   Phase: 2. *)

BeginPackage["DGREMSpinConnection`", {"DGREMCore`", "DGREMTetrad`", "DGREMFieldStrength`"}];

DGREMSpinConnectionObject::usage =
  "DGREMSpinConnectionObject is the \"Type\" tag of a DGREM spin-connection object "<>
  "(payload keys: \"Commutation\" (c^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302}), \"Omega\" (\[Omega]_{\[Alpha]\:0302\[Mu]\:0302\[Nu]\:0302}, all lower, "<>
  "antisymmetric in the first two), \"OmegaMixed\" (\[Omega]^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Gamma]\:0302}), "<>
  "\"AntisymmetryResidual\"); all arrays 4x4x4 in the orthonormal frame.";

DGREMCommutationCoefficients::usage =
  "DGREMCommutationCoefficients[tetrad, fieldStrength] returns the commutation "<>
  "coefficients c^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302} = A^\[Mu]{}_{\[Mu]\:0302} A^\[Nu]{}_{\[Nu]\:0302} F^{\[Alpha]\:0302}{}_{\[Mu]\[Nu]} (the 2-form "<>
  "route, O22 (109)) as a 4x4x4 array [\[Alpha]\:0302, \[Mu]\:0302, \[Nu]\:0302], antisymmetric in \[Mu]\:0302\[Nu]\:0302.";

DGREMSpinConnection::usage =
  "DGREMSpinConnection[tetrad, fieldStrength] returns the DGREMSpinConnectionObject "<>
  "carrying c^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302}, the Ricci rotation coefficients \[Omega]_{\[Alpha]\:0302\[Mu]\:0302\[Nu]\:0302} (O22 (110)), "<>
  "and the mixed form \[Omega]^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Gamma]\:0302}.  The 2-form route (frozen ::6.1) is used to "<>
  "preserve the EM analogy.";

DGREMRicciRotationCoefficients::usage =
  "DGREMRicciRotationCoefficients[spinConnection] returns \[Omega]_{\[Alpha]\:0302\[Mu]\:0302\[Nu]\:0302} (all lower).";

DGREMConnectionOneForm::usage =
  "DGREMConnectionOneForm[spinConnection] returns \[Omega]^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Gamma]\:0302} (the connection 1-form "<>
  "components; the \[Gamma]\:0302 slot is the coframe \[Theta]^{\[Gamma]\:0302} index, O22 (96)).";

DGREMSpinConnectionInvariantCheck::usage =
  "DGREMSpinConnectionInvariantCheck[spinConnection, tetrad, fieldStrength] returns "<>
  "the (potentially expensive) residuals: metricity antisymmetry \[Omega]_{\[Alpha]\:0302\[Beta]\:0302\[Mu]\:0302}=-\[Omega]_{\[Beta]\:0302\[Alpha]\:0302\[Mu]\:0302} "<>
  "(O22 (97)); and the Cartan inverse route F^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302}=\[Omega]^{\[Alpha]\:0302}{}_{\[Nu]\:0302\[Mu]\:0302}-\[Omega]^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302} "<>
  "(O22 (113)) reproducing c.";

Begin["`Private`"];

(* commutation coefficients via the 2-form route (O22 (109)):                *)
(*   c^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302} = (A^T_inv . F^{\[Alpha]\:0302} . A_inv)_{\[Mu]\:0302\[Nu]\:0302},  A_inv = A^\[Mu]{}_{\[Alpha]\:0302}     *)
DGREMCommutationCoefficients[tetrad_Association, fieldStrength_Association] :=
  Module[{aUp = tetrad["AUp"], fDown = fieldStrength["FDown"]},
    Table[Transpose[aUp] . fDown[[ah]] . aUp, {ah, 4}]
  ];

(* Ricci rotation coefficients \[Omega]_{\[Alpha]\:0302\[Mu]\:0302\[Nu]\:0302} from O22 (110)                       *)
ricciRotation[c_] :=
  Module[{eta = DGREMEta[], cLow},
    (* lower the first (upper) index of c with \[Eta]:  c_{a b c} = \[Eta]_{a d} c^d{}_{b c} *)
    cLow = DGREMLower[c, 1, eta];
    Table[
      (1/2) (cLow[[muh, ah, nuh]] + cLow[[nuh, ah, muh]] - cLow[[ah, muh, nuh]]),
      {ah, 4}, {muh, 4}, {nuh, 4}]      (* \[Omega]_{\[Alpha]\:0302\[Mu]\:0302\[Nu]\:0302}, indices (ah=\[Alpha]\:0302, muh=\[Mu]\:0302, nuh=\[Nu]\:0302) *)
  ];

DGREMSpinConnection[tetrad_Association, fieldStrength_Association] :=
  Module[{c, omegaLow, omegaMixed, valid, prov},
    c = DGREMCommutationCoefficients[tetrad, fieldStrength];
    omegaLow = ricciRotation[c];
    (* mixed form \[Omega]^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Gamma]\:0302} = \[Eta]^{\[Alpha]\:0302\[Lambda]\:0302} \[Omega]_{\[Lambda]\:0302\[Beta]\:0302\[Gamma]\:0302} (\[Eta]^{..}=\[Eta] for diag(-1,1,1,1)) *)
    omegaMixed = DGREMRaise[omegaLow, 1, DGREMEta[]];
    valid = <|"Passed" -> (Dimensions[omegaLow] === {4, 4, 4}),
              "Residuals" -> <||>,
              "Checks" -> {"\[Omega] shape 4x4x4",
                           "metricity antisymmetry / (113) route deferred to InvariantCheck"}|>;
    prov = Join[DGREMProvenance[fieldStrength], <|"SpinConnection" -> "TwoFormRoute(110)"|>];
    DGREMObject[DGREMSpinConnectionObject,
      <|"Commutation" -> c, "Omega" -> omegaLow, "OmegaMixed" -> omegaMixed,
        "AntisymmetryResidual" -> "deferred",
        "MetricAssumptions" -> Lookup[fieldStrength, "MetricAssumptions", True],
        "TetradAssumptions" -> Lookup[fieldStrength, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"AllSlots" -> "Tetrad"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"Omega" -> "AntisymmetricFirstTwo(rank3 hatted)"|>|>]
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMRicciRotationCoefficients[sc_Association] := sc["Omega"];
DGREMConnectionOneForm[sc_Association]         := sc["OmegaMixed"];

(* ------------------------------------------------------------------ *)
(*  Verification-gate helper (potentially expensive)                   *)
(* ------------------------------------------------------------------ *)
DGREMSpinConnectionInvariantCheck[sc_Association, tetrad_Association, fieldStrength_Association] :=
  Module[{omegaLow = sc["Omega"], omegaMixed = sc["OmegaMixed"],
          c = sc["Commutation"],
          assum = And[Lookup[sc, "MetricAssumptions", True],
                      Lookup[sc, "TetradAssumptions", True]],
          antisymRes, cartanRes, allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    (* metricity (O22 (97)):  \[Omega]_{\[Alpha]\:0302\[Beta]\:0302\[Mu]\:0302} = -\[Omega]_{\[Beta]\:0302\[Alpha]\:0302\[Mu]\:0302}  (antisym in first two) *)
    antisymRes = Simplify[
       Table[omegaLow[[a, b, m]] + omegaLow[[b, a, m]], {a, 4}, {b, 4}, {m, 4}], assum];
    (* Cartan inverse route (O22 (113)):  c^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302} = \[Omega]^{\[Alpha]\:0302}{}_{\[Nu]\:0302\[Mu]\:0302} - \[Omega]^{\[Alpha]\:0302}{}_{\[Mu]\:0302\[Nu]\:0302} *)
    cartanRes = Simplify[
       Table[c[[a, m, n]] - (omegaMixed[[a, n, m]] - omegaMixed[[a, m, n]]),
         {a, 4}, {m, 4}, {n, 4}], assum];
    <|"MetricityAntisymmetryResidual" -> antisymRes,
      "MetricityAntisymmetryOK" -> allZeroQ[antisymRes],
      "CartanRouteResidual" -> cartanRes,
      "CartanRouteOK" -> allZeroQ[cartanRes]|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMSpinConnection` *)
