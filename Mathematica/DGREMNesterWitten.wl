(* ::Package:: *)

(* :Title: DGREMNesterWitten *)
(* :Context: DGREMNesterWitten` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 2 / Field Construction (arch ::5.8).  Builds the Nester-Witten form
     (the field "excitation" / medium response) and projects it to the
     gravitational displacement / magnetizing fields with the EXACT u-sector
     signs (frozen ::3.4, ::8; O22 (73)-(75)) -- NOT the F-sector signs.
       \[Star]u_a^{bc}   = \[Omega]^{[bc]}{}_a + \[Delta]^b_a \[Omega]^{[cd]}{}_d - \[Delta]^c_a \[Omega]^{[bd]}{}_d        (O22 (93))
       u_a       = -\[Star](\[Star]u_a)                                            (double dual, A26/A27)
       H_a^\[Mu]     =  u_a^{\[Mu]\[Nu]} n_\[Nu]                                       (O22 (73))
       D_a^\[Mu]     = -(\[Star]u_a)^{\[Mu]\[Nu]} n_\[Nu]   <-- MINUS on D            (O22 (73))
       reconstruction (O22 (74)-(75)); free rotation-gauge slot H^{0\:0302}{}_{i\:0302} (frozen ::8.3).
     The hatted field label a is the non-tensorial CollectionLabel (INV-3); the
     covariant exterior derivative is never applied to it.
   HIGH-RISK: u-sector sign audit (Resolution Report ::3.4).  See the dedicated
     sign audit in DGREM_Phase2_Report.md.  All projections are performed in the
     ORTHONORMAL (tetrad) frame, where the DGREM Eulerian-adapted tetrad gives
     n^{a\:0302} = (1,0,0,0) and n_{a\:0302} = (-1,0,0,0) (since A^{0\:0302}{}_\[Mu] = -n_\[Mu], frozen ::5).
   Dependencies: DGREMCore, DGREMFoliation, DGREMSpinConnection, DGREMGeometry.
     DGREMGeometry is carried as a declared dependency (frozen graph: NesterWitten
     <- Geometry, "for \[CapitalSigma]"), supplying the hypersurface forms \[CapitalSigma]_a of the ALTERNATIVE
     (64) route u_a = -1/2 \[Omega]_{bc} \[Wedge] \[CapitalSigma]_a^{bc}.  The OPERATIVE path here uses the
     equivalent connection route (93), giving \[Star]u_a directly from \[Omega].
   Phase: 2. *)

BeginPackage["DGREMNesterWitten`",
  {"DGREMCore`", "DGREMFoliation`", "DGREMSpinConnection`", "DGREMGeometry`"}];

DGREMNesterWittenObject::usage =
  "DGREMNesterWittenObject is the \"Type\" tag of a DGREM Nester-Witten object "<>
  "(payload keys: \"U\" (u_a^{b\:0302c\:0302}), \"DualU\" (\[Star]u_a^{b\:0302c\:0302}), \"D\" (D^{a\:0302}{}_{i\:0302}, 4x3), "<>
  "\"H\" (H^{a\:0302}{}_{i\:0302}, 4x3), \"H0Free\" (H^{0\:0302}{}_{i\:0302}, the rotation-gauge slot)).";

DGREMDualU::usage =
  "DGREMDualU[spinConnection] returns \[Star]u_a^{b\:0302c\:0302} (O22 (93)) as a 4x4x4 array "<>
  "[a, b\:0302, c\:0302], antisymmetric in (b\:0302,c\:0302).  Built purely from the spin connection.";

DGREMNesterWitten::usage =
  "DGREMNesterWitten[spinConnection, foliation] returns the DGREMNesterWittenObject: "<>
  "\[Star]u_a (O22 (93)), u_a = -\[Star](\[Star]u_a), and the u-sector projections D^{a\:0302}{}_{i\:0302} = "<>
  "-(\[Star]u_a)^{i\:0302\[Nu]\:0302}n_{\[Nu]\:0302}, H^{a\:0302}{}_{i\:0302} = u_a^{i\:0302\[Nu]\:0302}n_{\[Nu]\:0302} with the EXACT (73) signs.  "<>
  "Requires the Eulerian-adapted DGREM tetrad (n^{a\:0302}=(1,0,0,0)).";

DGREMExcitationFields::usage =
  "DGREMExcitationFields[nesterWitten] returns <|\"D\"->D^{a\:0302}{}_{i\:0302}, \"H\"->H^{a\:0302}{}_{i\:0302}|> "<>
  "(the gravitational displacement and magnetizing fields, u-route).";

DGREMRotationGauge::usage =
  "DGREMRotationGauge[nesterWitten] returns the free rotation-gauge slot H^{0\:0302}{}_{i\:0302} "<>
  "(frozen ::8.3); not determined by any constitutive relation -- a gauge input alongside "<>
  "\[Alpha], \[Beta]^i.  The u-route assigns it the geometric value reported here.";

DGREMNesterWittenInvariantCheck::usage =
  "DGREMNesterWittenInvariantCheck[nesterWitten, spinConnection] returns the "<>
  "(potentially expensive) residuals: the contraction identity (\[Star]u_c)^{b\:0302c\:0302}=-2\[Omega]^{[b\:0302c\:0302]}{}_{c\:0302} "<>
  "(O22 (94)); and the u-sector reconstruction (O22 (74)) u_a^{\[Mu]\:0302\[Nu]\:0302}=n^{\[Mu]\:0302}H_a^{\[Nu]\:0302}-n^{\[Nu]\:0302}H_a^{\[Mu]\:0302}"<>
  "+\[CurlyEpsilon]^{\[Mu]\:0302\[Nu]\:0302a\:0302b\:0302}n_{a\:0302}D_{a b\:0302} in the orthonormal frame (sign audit).";

Begin["`Private`"];

(* tetrad-frame unit normal for the Eulerian-adapted DGREM tetrad (frozen ::5): *)
(*   n^{a\:0302} = (1,0,0,0),  n_{a\:0302} = (-1,0,0,0)                                   *)
nUpTetrad   = {1, 0, 0, 0};
nDownTetrad = {-1, 0, 0, 0};

(* ---- \[Star]u_a via the spin connection (O22 (93)) ----------------------- *)
(*   raise the first two (metricity-antisymmetric) indices of \[Omega] with \[Eta]:        *)
(*   \[CapitalOmega]U[b,c,a] = \[Omega]^{[bc]}{}_a ;  V[k] = \[Sum]_d \[CapitalOmega]U[k,d,d] = \[Omega]^{[kd]}{}_d                 *)
dualUFromOmega[omegaLow_] :=
  Module[{eta = DGREMEta[], omegaU, vTrace},
    omegaU = DGREMRaise[DGREMRaise[omegaLow, 1, eta], 2, eta];   (* \[CapitalOmega]U[b,c,a] *)
    vTrace = Table[Sum[omegaU[[k, d, d]], {d, 4}], {k, 4}];      (* V[k] *)
    (* (\[Star]u_a)^{bc} = \[CapitalOmega]U[b,c,a] + \[Delta]^b_a V[c] - \[Delta]^c_a V[b]  -> array [a,b,c] *)
    Table[
      omegaU[[b, c, a]]
        + KroneckerDelta[a, b] vTrace[[c]]
        - KroneckerDelta[a, c] vTrace[[b]],
      {a, 4}, {b, 4}, {c, 4}]
  ];

DGREMDualU[sc_Association] := dualUFromOmega[sc["Omega"]];

(* ---- orthonormal Hodge of a single 2-form X^{bc} (upper) --------- *)
(*   (\[Star]X)_{cd} = 1/2 \[Epsilon]_{abcd} X^{ab}  (orthonormal: \[CurlyEpsilon]=\[Epsilon], A24); then raise both with \[Eta] *)
orthoHodge2Up[X_] :=
  Module[{eps = DGREMLeviCivitaSymbol[4], eta = DGREMEta[], low},
    low = (1/2) TensorContract[TensorProduct[eps, X], {{1, 5}, {2, 6}}];
    DGREMRaise[DGREMRaise[low, 1, eta], 2, eta]
  ];

DGREMNesterWitten[sc_Association, foliation_Association] :=
  Module[{dualU, uForm, dBlock, hBlock, h0Free, valid, prov},
    dualU = dualUFromOmega[sc["Omega"]];                  (* \[Star]u_a^{bc} (93) *)
    (* u_a = -\[Star](\[Star]u_a)  (double dual, A26: \[Star]\[Star]=-1 on a 2-form) *)
    uForm = Table[-orthoHodge2Up[dualU[[a]]], {a, 4}];
    (* u-sector projections in the tetrad frame, n_{\[Nu]\:0302}=(-1,0,0,0):                 *)
    (*   D^{a\:0302}{}_{i\:0302} = -(\[Star]u_a)^{i\:0302\[Nu]\:0302} n_{\[Nu]\:0302} = +(\[Star]u_a)^{i\:0302 0\:0302}   (MINUS on D, then n_{0\:0302}=-1) *)
    (*   H^{a\:0302}{}_{i\:0302} =  u_a^{i\:0302\[Nu]\:0302} n_{\[Nu]\:0302} = -u_a^{i\:0302 0\:0302}                              *)
    dBlock = Table[ dualU[[a, i + 1, 1]], {a, 4}, {i, 3}];   (* spatial i\:0302 -> array pos i+1; 0\:0302 -> pos 1 *)
    hBlock = Table[-uForm[[a, i + 1, 1]], {a, 4}, {i, 3}];
    h0Free = hBlock[[1]];                                    (* H^{0\:0302}{}_{i\:0302}, the rotation-gauge slot *)
    valid = <|"Passed" -> (Dimensions[dualU] === {4, 4, 4}),
              "Residuals" -> <||>,
              "Checks" -> {"\[Star]u shape 4x4x4",
                           "(94) contraction & (74) reconstruction deferred to InvariantCheck"}|>;
    prov = Join[DGREMProvenance[sc], DGREMProvenance[foliation],
                <|"NesterWitten" -> "uRoute(93)-(73)"|>];
    DGREMObject[DGREMNesterWittenObject,
      <|"U" -> uForm, "DualU" -> dualU, "D" -> dBlock, "H" -> hBlock, "H0Free" -> h0Free,
        "MetricAssumptions" -> Lookup[sc, "MetricAssumptions", True],
        "TetradAssumptions" -> Lookup[sc, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)", "Spatial" -> "Tetrad"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"D" -> "PrimaryEvolvedVariable",
                           "H0Free" -> "RotationGaugeInput",
                           "Signs" -> "u-sector (73)-(75); NOT F-sector"|>|>]
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMExcitationFields[nw_Association] := <|"D" -> nw["D"], "H" -> nw["H"]|>;
DGREMRotationGauge[nw_Association]    := nw["H0Free"];

(* ------------------------------------------------------------------ *)
(*  Verification-gate helper (potentially expensive) -- SIGN AUDIT      *)
(* ------------------------------------------------------------------ *)
DGREMNesterWittenInvariantCheck[nw_Association, sc_Association] :=
  Module[{dualU = nw["DualU"], uForm = nw["U"], dBlock = nw["D"], hBlock = nw["H"],
          omegaLow = sc["Omega"], eta = DGREMEta[],
          assum = And[Lookup[nw, "MetricAssumptions", True],
                      Lookup[nw, "TetradAssumptions", True]],
          omegaU, contractionRes, epsUp, dFull, hFull, reconRes, allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    (* (94): (\[Star]u_c)^{bc} = -2 \[Omega]^{[bc]}{}_c  *)
    omegaU = DGREMRaise[DGREMRaise[omegaLow, 1, eta], 2, eta];   (* \[CapitalOmega]U[b,c,a] *)
    contractionRes = Simplify[
       Table[Sum[dualU[[c, b, c]], {c, 4}] + 2 Sum[omegaU[[b, c, c]], {c, 4}], {b, 4}],
       assum];
    (* (74) reconstruction in the orthonormal frame:                              *)
    (*   u_a^{\[Mu]\[Nu]} = n^\[Mu] H_a^\[Nu] - n^\[Nu] H_a^\[Mu] + \[CurlyEpsilon]^{\[Mu]\[Nu]\[Alpha]\[Beta]} n_\[Alpha] D_{a\[Beta]}                       *)
    epsUp = Fold[DGREMRaise[#1, #2, eta] &, DGREMLeviCivitaSymbol[4], Range[4]];
    dFull = Table[Prepend[dBlock[[a]], 0], {a, 4}];   (* D^{a\:0302}{}_{\[Nu]\:0302}, 0\:0302 component = 0 *)
    hFull = Table[Prepend[hBlock[[a]], 0], {a, 4}];   (* H^{a\:0302}{}_{\[Nu]\:0302} *)
    reconRes = Simplify[
       Table[
         uForm[[a, mu, nu]]
           - (nUpTetrad[[mu]] hFull[[a, nu]] - nUpTetrad[[nu]] hFull[[a, mu]]
              + Sum[epsUp[[mu, nu, al, be]] nDownTetrad[[al]] dFull[[a, be]], {al, 4}, {be, 4}]),
         {a, 4}, {mu, 4}, {nu, 4}],
       assum];
    <|"ContractionResidual(94)" -> contractionRes,
      "ContractionOK" -> allZeroQ[contractionRes],
      "ReconstructionResidual(74)" -> reconRes,
      "ReconstructionOK" -> allZeroQ[reconRes]|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMNesterWitten` *)
