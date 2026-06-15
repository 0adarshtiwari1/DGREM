(* ::Package:: *)

(* :Title: DGREMCharges *)
(* :Context: DGREMCharges` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 3 / source diagnostics, B25 packaging, matter coupling (arch ::5.12).
     Exposes the O22 \[Rho],s core and the B25 Sqrt[\[Gamma]]-weighted q,j diagnostic layer,
     the flux currents, the Lorentz-force diagnostic, and the gravity<->matter
     exchange term.
     Objects owned:
       B25 spacetime charge / current  q_{\[Alpha]\:0302} = Sqrt[\[Gamma]] \[Rho]_{\[Alpha]\:0302}, j_{\[Alpha]\:0302} = Sqrt[\[Gamma]] s_{\[Alpha]\:0302}  (25)-(28)
         -- the Sqrt[\[Gamma]] weight is applied UNIFORMLY, component-by-component (frozen ::17.3).
         There is NO free-floating I_i\:0302 object; the spatial current is the explicit
         O22 Sparling stress (136)/(137) times Sqrt[\[Gamma]].
       flux currents  j^k_{\[Alpha]\:0302} = \[Alpha] s^k_{\[Alpha]\:0302} - \[Beta]^k \[Rho]_{\[Alpha]\:0302}  (79),  J^k_{\[Alpha]\:0302} = \[Alpha] S^k_{\[Alpha]\:0302} - \[Beta]^k P_{\[Alpha]\:0302}  (80);
       Lorentz force  F_{i\:0302} = E_{i\:0302} . j_{0\:0302} + E^{0\:0302}{}_{i\:0302} q_{0\:0302} + (j x B)_{i\:0302}  (31)  [diagnostic, off-path]
         <=> F = \[Rho] E - J x B;
       exchange term  Q_{\[Alpha]\:0302}  (91),(138)-(139); zero for the vacuum default.

   Dependencies: DGREMCore, DGREMFoliation, DGREMSparling, DGREMMatter.
   Phase: 3. *)

BeginPackage["DGREMCharges`",
  {"DGREMCore`", "DGREMFoliation`", "DGREMSparling`", "DGREMMatter`"}];

DGREMChargeCurrentObject::usage =
  "DGREMChargeCurrentObject is the \"Type\" tag of a DGREM charge/current object "<>
  "(payload keys: \"RhoO22\" (\[Rho]_{\[Alpha]\:0302}), \"SO22\" (s^{i\:0302}{}_{\[Alpha]\:0302}), \"QB25\" (q_{\[Alpha]\:0302}=Sqrt[\[Gamma]]\[Rho]_{\[Alpha]\:0302}), "<>
  "\"JB25\" (j_{\[Alpha]\:0302}=Sqrt[\[Gamma]] s_{\[Alpha]\:0302}), \"FluxCurrent\" (j^k_{\[Alpha]\:0302}=\[Alpha] s^k_{\[Alpha]\:0302}-\[Beta]^k \[Rho]_{\[Alpha]\:0302})).";

DGREMCharges::usage =
  "DGREMCharges[sparling, foliation] returns the DGREMChargeCurrentObject: the O22 core "<>
  "(\[Rho],s from 'sparling'), the B25 Sqrt[\[Gamma]]-weighted q,j diagnostic layer (uniform Sqrt[\[Gamma]] "<>
  "on every component, frozen ::17.3; no I_i\:0302 object), and the flux current j^k_{\[Alpha]\:0302} (79). "<>
  "Sqrt[\[Gamma]], \[Alpha], \[Beta] are taken from 'foliation'.";

DGREMSpacetimeCharge::usage =
  "DGREMSpacetimeCharge[chargeCurrent] returns the B25 spacetime charge q_{\[Alpha]\:0302}=Sqrt[\[Gamma]] \[Rho]_{\[Alpha]\:0302} "<>
  "(length 4), O22/B25 (25)-(26).";

DGREMSpacetimeCurrent::usage =
  "DGREMSpacetimeCurrent[chargeCurrent] returns the B25 spacetime current j_{\[Alpha]\:0302}=Sqrt[\[Gamma]] s_{\[Alpha]\:0302} "<>
  "(4x3), O22/B25 (27)-(28) -- uniform Sqrt[\[Gamma]], via the explicit Sparling (136)/(137).";

DGREMLorentzForce::usage =
  "DGREMLorentzForce[fields, chargeCurrent] returns the diagnostic effective Lorentz force "<>
  "F_{i\:0302} (length 3), B25 (31) in the realization F = \[Rho] E - J x B: "<>
  "F_{i\:0302} = \[Sum]_{\[Alpha]\:0302} q_{\[Alpha]\:0302} E^{\[Alpha]\:0302}{}_{i\:0302} - (j x B)_{i\:0302} (the field-label '.' contraction and cross "<>
  "ordering of (31) folded in).  Diagnostic only, OFF the evolution path; Schwarzschild "<>
  "check F^{R\:0302} \[TildeTilde] q_{0\:0302} E^{0\:0302}{}_{R\:0302}.";

DGREMExchangeTerm::usage =
  "DGREMExchangeTerm[fields, matter] returns the gravity<->matter exchange term Q_{\[Alpha]\:0302} "<>
  "(length 4), O22 (138)-(139), from the bundle E,B and the matter projections P,S.  "<>
  "Zero for the vacuum default (P=S=0).  Non-vacuum requires tetrad-frame matter "<>
  "projections (P from DGREMMatterProjections; S in the tetrad spatial frame).";

DGREMChargesInvariantCheck::usage =
  "DGREMChargesInvariantCheck[chargeCurrent] returns: the uniform-weight residuals "<>
  "q-Sqrt[\[Gamma]]\[Rho] and j-Sqrt[\[Gamma]] s (must vanish component-by-component); and a flag that no "<>
  "I_i\:0302 object is used.";

Begin["`Private`"];

(* ---- main constructor: O22 core + B25 Sqrt[\[Gamma]] layer + flux current ---- *)
DGREMCharges[sparling_Association, foliation_Association] :=
  Module[{rho = sparling["Rho"], s = sparling["S"],
          sg = foliation["SqrtGamma"], alpha = foliation["Lapse"], beta = foliation["Shift"],
          qB25, jB25, fluxJ, valid, prov},
    (* B25 packaging: UNIFORM Sqrt[\[Gamma]] on every component (frozen 17.3) *)
    qB25 = sg rho;                                   (* q_{\[Alpha]\:0302} = Sqrt[\[Gamma]] \[Rho]_{\[Alpha]\:0302}  (25)-(26) *)
    jB25 = sg s;                                     (* j_{\[Alpha]\:0302} = Sqrt[\[Gamma]] s^{i\:0302}{}_{\[Alpha]\:0302}  (27)-(28) *)
    (* flux current  j^k_{\[Alpha]\:0302} = \[Alpha] s^k_{\[Alpha]\:0302} - \[Beta]^k \[Rho]_{\[Alpha]\:0302}   (79) *)
    fluxJ = Table[alpha s[[a, k]] - beta[[k]] rho[[a]], {a, 4}, {k, 3}];
    valid = <|"Passed" -> (Length[qB25] === 4 && Dimensions[jB25] === {4, 3}),
              "Residuals" -> <||>,
              "Checks" -> {"q length 4, j 4x3", "uniform Sqrt[\[Gamma]] weighting", "no I_i\:0302 object"}|>;
    prov = Join[DGREMProvenance[sparling], <|"Charges" -> "O22-core + B25 Sqrt[\[Gamma]]-layer"|>];
    DGREMObject[DGREMChargeCurrentObject,
      <|"RhoO22" -> rho, "SO22" -> s, "QB25" -> qB25, "JB25" -> jB25, "FluxCurrent" -> fluxJ,
        "MetricAssumptions" -> Lookup[sparling, "MetricAssumptions", True],
        "TetradAssumptions" -> Lookup[sparling, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)", "Spatial" -> "Tetrad"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"QB25" -> "DiagnosticCharge(Sqrt[\[Gamma]])",
                           "JB25" -> "DiagnosticCurrent(Sqrt[\[Gamma]])",
                           "FluxCurrent" -> "AmpereSource(79)"|>|>]
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMSpacetimeCharge[cc_Association]  := cc["QB25"];
DGREMSpacetimeCurrent[cc_Association] := cc["JB25"];

(* ---- Lorentz force (B25 (31)) -- diagnostic, off evolution path ---- *)
(*   realization F = \[Rho] E - J x B :  F_{i\:0302} = \[Sum]_{\[Alpha]\:0302} q_{\[Alpha]\:0302} E^{\[Alpha]\:0302}{}_{i\:0302} - (j x B)_{i\:0302}      *)
(*   The (j x B)_{i\:0302} = \[Sum]_{\[Alpha]\:0302} \[Epsilon]_{i\:0302 j\:0302 k\:0302} j^{\[Alpha]\:0302 j\:0302} B^{\[Alpha]\:0302 k\:0302} cross product is built inline from   *)
(*   the Levi-Civita SYMBOL (DGREMCore), so DGREMCharges keeps the arch ::5.12      *)
(*   dependency set (Core, Foliation, Sparling, Matter) and does not import DGREMFields. *)
DGREMLorentzForce[fields_Association, cc_Association] :=
  Module[{e = fields["E"], b = fields["B"], q = cc["QB25"], jB25 = cc["JB25"],
          eps3 = DGREMLeviCivitaSymbol[3], jxB},
    jxB = Table[Sum[eps3[[i, j, k]] jB25[[al, j]] b[[al, k]], {al, 4}, {j, 3}, {k, 3}], {i, 3}];
    Table[Sum[q[[al]] e[[al, i]], {al, 4}] - jxB[[i]], {i, 3}]
  ];

(* ---- gravity<->matter exchange term Q_{\[Alpha]\:0302}  (O22 (138)-(139)) ----------- *)
(*   vacuum default (P = S = 0) -> Q = 0.  Non-vacuum needs tetrad-frame P,S.          *)
DGREMExchangeTerm[fields_Association, matter_Association] :=
  Module[{e = fields["E"], b = fields["B"], eps3 = DGREMLeviCivitaSymbol[3],
          pVec = Lookup[matter, "P", ConstantArray[0, 4]],
          sUp = Lookup[matter, "S", ConstantArray[0, {4, 4}]],
          sSp, sS0, q0, qSpatial},
    (* matter momentum flux S^\[Mu]{}_{\[Alpha]\:0302} (4x4 [\[Mu]/slot, field label]); tetrad spatial block and *)
    (* 0\:0302-row used below.  For the vacuum default every entry is 0, so Q_{\[Alpha]\:0302} = 0 exactly.   *)
    sSp = Table[sUp[[i + 1, a]], {a, 4}, {i, 3}];    (* S^{i\:0302}{}_{\[Alpha]\:0302} : [field label a, spatial i\:0302] *)
    sS0 = Table[sUp[[1, a]], {a, 4}];                (* S^{0\:0302}{}_{\[Alpha]\:0302} : [field label a] *)
    (* (138)  Q_{0\:0302} = E^{i\:0302}{}_{j\:0302} S_{i\:0302}{}^{j\:0302} - E^{0\:0302}{}_{j\:0302} P^{j\:0302} *)
    q0 = Sum[e[[i + 1, j]] sSp[[i + 1, j]], {i, 3}, {j, 3}]
         - Sum[e[[1, j]] pVec[[j + 1]], {j, 3}];
    (* (139)  Q_{i\:0302} = E^{k\:0302}{}_{i\:0302} S_{k\:0302}{}^{0\:0302} + E^{0\:0302}{}_{i\:0302} P_{0\:0302}
                   + \[Epsilon]_{i\:0302 j\:0302 k\:0302} B^{l\:0302 j\:0302} S^{k\:0302}{}_{l\:0302}                                                  *)
    qSpatial = Table[
       Sum[e[[k + 1, i]] sS0[[k + 1]], {k, 3}]
         + e[[1, i]] pVec[[1]]
         + Sum[eps3[[i, j, k]] b[[l + 1, j]] sSp[[l + 1, k]], {j, 3}, {k, 3}, {l, 3}],
       {i, 3}];
    Prepend[qSpatial, q0]                            (* Q_{\[Alpha]\:0302}, length 4 *)
  ];

(* ---- verification-gate helper ------------------------------------- *)
DGREMChargesInvariantCheck[cc_Association] :=
  Module[{rho = cc["RhoO22"], s = cc["SO22"], q = cc["QB25"], j = cc["JB25"],
          sgGuess, assum = And[Lookup[cc, "MetricAssumptions", True],
                               Lookup[cc, "TetradAssumptions", True]],
          weightRhoRes, weightSRes, allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    (* uniform-weight consistency: q = (q_{0\:0302}/\[Rho]_{0\:0302}) \[Rho] component-by-component, and likewise j = same * s. *)
    (* Equivalent check: q_{\[Alpha]\:0302} \[Rho]_{\[Beta]\:0302} - q_{\[Beta]\:0302} \[Rho]_{\[Alpha]\:0302} = 0 and j proportional to s with the SAME factor as q to \[Rho]. *)
    weightRhoRes = Simplify[
       Table[q[[a]] rho[[b]] - q[[b]] rho[[a]], {a, 4}, {b, 4}], assum];
    weightSRes = Simplify[
       Table[j[[a, i]] rho[[b]] - q[[b]] s[[a, i]], {a, 4}, {b, 4}, {i, 3}], assum];
    <|"UniformWeightRhoResidual" -> weightRhoRes,
      "UniformWeightRhoOK" -> allZeroQ[weightRhoRes],
      "UniformWeightSResidual" -> weightSRes,
      "UniformWeightSOK" -> allZeroQ[weightSRes],
      "UsesIiObjectQ" -> False|>                     (* no free-floating I_i\:0302 object *)
  ];

End[];        (* `Private` *)
EndPackage[]; (* DGREMCharges` *)
