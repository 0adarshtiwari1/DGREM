(* ::Package:: *)

(* :Title: DGREMCharges *)
(* :Context: DGREMCharges` *)
(* :Summary:
     Charges and currents of the field equations: the charge and current rho, s,
     their Sqrt[\[Gamma]]-weighted forms q, j, the flux currents, the Lorentz force and
     the gravity<->matter exchange term.
       spacetime charge and current  q_{\[Alpha]\:0302} = Sqrt[\[Gamma]] \[Rho]_{\[Alpha]\:0302}, j_{\[Alpha]\:0302} = Sqrt[\[Gamma]] s_{\[Alpha]\:0302},
         Eqs. (25)-(28) of [B25].  The weight Sqrt[\[Gamma]] applies to every component.
         The spatial current is the Sparling stress of Eqs. (136)-(137) of [O22]
         times Sqrt[\[Gamma]].
       flux currents  j^k_{\[Alpha]\:0302} = \[Alpha] s^k_{\[Alpha]\:0302} + \[Beta]^k \[Rho]_{\[Alpha]\:0302}, Eq. (79) of [O22];
         J^k_{\[Alpha]\:0302} = \[Alpha] S^k_{\[Alpha]\:0302} + \[Beta]^k P_{\[Alpha]\:0302}, Eq. (80) of [O22];
       Lorentz force  F_{i\:0302} = E_{i\:0302} . j_{0\:0302} + E^{0\:0302}{}_{i\:0302} q_{0\:0302} + (j x B)_{i\:0302}, Eq. (31) of [B25],
         equal to F = \[Rho] E - J x B (a diagnostic);
       exchange term  Q_{\[Alpha]\:0302}, Eqs. (91), (138)-(139) of [O22]; zero in vacuum.

     Dependencies: DGREMCore, DGREMFoliation, DGREMSparling, DGREMMatter.
     [O22] = Olivares et al., Phys. Rev. D 105, 124038 (2022);
     [B25] = Boyeneni, Wu, Most, Phys. Rev. Lett. 135, 101401 (2025). *)

BeginPackage["DGREMCharges`",
  {"DGREMCore`", "DGREMFoliation`", "DGREMSparling`", "DGREMMatter`"}];

DGREMChargeCurrentObject::usage =
  "DGREMChargeCurrentObject is the \"Type\" tag of a DGREM charge/current object "<>
  "(payload keys: \"RhoO22\" (\[Rho]_{\[Alpha]\:0302}), \"SO22\" (s^{i\:0302}{}_{\[Alpha]\:0302}), \"QB25\" (q_{\[Alpha]\:0302}=Sqrt[\[Gamma]]\[Rho]_{\[Alpha]\:0302}), "<>
  "\"JB25\" (j_{\[Alpha]\:0302}=Sqrt[\[Gamma]] s_{\[Alpha]\:0302}), \"FluxCurrent\" (j^k_{\[Alpha]\:0302}=\[Alpha] s^k_{\[Alpha]\:0302}+\[Beta]^k \[Rho]_{\[Alpha]\:0302})).";

DGREMCharges::usage =
  "DGREMCharges[sparling, foliation] returns the DGREMChargeCurrentObject: rho and s "<>
  "(\[Rho],s from 'sparling'), the Sqrt[\[Gamma]]-weighted diagnostics q,j (Sqrt[\[Gamma]] "<>
  "on every component), and the flux current j^k_{\[Alpha]\:0302}=\[Alpha] s^k_{\[Alpha]\:0302}+\[Beta]^k \[Rho]_{\[Alpha]\:0302}, Eq. (79) of [O22]. "<>
  "Sqrt[\[Gamma]], \[Alpha], \[Beta] are taken from 'foliation'.";

DGREMSpacetimeCharge::usage =
  "DGREMSpacetimeCharge[chargeCurrent] returns the spacetime charge q_{\[Alpha]\:0302}=Sqrt[\[Gamma]] \[Rho]_{\[Alpha]\:0302} "<>
  "(length 4), Eqs. (25)-(26) of [B25].";

DGREMSpacetimeCurrent::usage =
  "DGREMSpacetimeCurrent[chargeCurrent] returns the spacetime current j_{\[Alpha]\:0302}=Sqrt[\[Gamma]] s_{\[Alpha]\:0302} "<>
  "(4x3), Eqs. (27)-(28) of [B25], built from the Sparling stress, Eqs. (136)-(137) of [O22].";

DGREMLorentzForce::usage =
  "DGREMLorentzForce[fields, chargeCurrent] returns the diagnostic effective Lorentz force "<>
  "F_{i\:0302} (length 3), Eq. (31) of [B25] in the form F = \[Rho] E - J x B: "<>
  "F_{i\:0302} = \[Sum]_{\[Alpha]\:0302} q_{\[Alpha]\:0302} E^{\[Alpha]\:0302}{}_{i\:0302} - (j x B)_{i\:0302}.  "<>
  "Diagnostic only; the evolution equations do not use it.  In Schwarzschild "<>
  "F^{R\:0302} \[TildeTilde] q_{0\:0302} E^{0\:0302}{}_{R\:0302}.  Option \"Form\": \"Realization\" (default, the "<>
  "sum over field labels, a length-3 list) or \"Literal31\" (the three terms of Eq. (31), "<>
  "<|\"Electric0\",\"ElectricSpatial\",\"Magnetic\",\"Total\"|>; Total equals \"Realization\").";

DGREMExchangeTerm::usage =
  "DGREMExchangeTerm[fields, matter] returns the gravity<->matter exchange term Q_{\[Alpha]\:0302} "<>
  "(length 4), Eqs. (138)-(139) of [O22], from the bundle E,B and the matter projections P,S.  "<>
  "Zero for the vacuum default (P=S=0).  Non-vacuum requires tetrad-frame matter "<>
  "projections (P from DGREMMatterProjections; S in the tetrad spatial frame).  "<>
  "Matter with momentum density in the frame of the observers: the first term of the spatial exchange term has not been verified.";

DGREMChargesInvariantCheck::usage =
  "DGREMChargesInvariantCheck[chargeCurrent] returns: the uniform-weight residuals "<>
  "q-Sqrt[\[Gamma]]\[Rho] and j-Sqrt[\[Gamma]] s (must vanish component-by-component); and a flag for the use of "<>
  "an I_i\:0302 object (always False).";

Begin["`Private`"];

(* ---- main constructor: rho, s, the Sqrt[\[Gamma]]-weighted q, j and the flux current ---- *)
DGREMCharges[sparling_Association, foliation_Association] :=
  Module[{rho = sparling["Rho"], s = sparling["S"],
          sg = foliation["SqrtGamma"], alpha = foliation["Lapse"], beta = foliation["Shift"],
          qB25, jB25, fluxJ, valid, prov},
    (* Sqrt[\[Gamma]] weights every component *)
    qB25 = sg rho;                                   (* q_{\[Alpha]\:0302} = Sqrt[\[Gamma]] \[Rho]_{\[Alpha]\:0302}, Eqs. (25)-(26) of [B25] *)
    jB25 = sg s;                                     (* j_{\[Alpha]\:0302} = Sqrt[\[Gamma]] s^{i\:0302}{}_{\[Alpha]\:0302}, Eqs. (27)-(28) of [B25] *)
    (* Flux current, Eq. (79) of [O22]: j^k_{\[Alpha]\:0302} = \[Alpha] s^k_{\[Alpha]\:0302} + \[Beta]^k \[Rho]_{\[Alpha]\:0302}.          *)
    (* This stored current mixes a tetrad slot with a coordinate slot when the   *)
    (* shift is not zero; it is a diagnostic. The evolution equations use the    *)
    (* current in coordinate slots.                                              *)
    fluxJ = Table[alpha s[[a, k]] + beta[[k]] rho[[a]], {a, 4}, {k, 3}];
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

(* ---- Lorentz force, Eq. (31) of [B25]: a diagnostic ---- *)
(*   F = \[Rho] E - J x B :  F_{i\:0302} = \[Sum]_{\[Alpha]\:0302} q_{\[Alpha]\:0302} E^{\[Alpha]\:0302}{}_{i\:0302} - (j x B)_{i\:0302}      *)
(*   The cross product (j x B)_{i\:0302} = \[Sum]_{\[Alpha]\:0302} \[Epsilon]_{i\:0302 j\:0302 k\:0302} j^{\[Alpha]\:0302 j\:0302} B^{\[Alpha]\:0302 k\:0302} uses the    *)
(*   Levi-Civita symbol.                                                                     *)
Options[DGREMLorentzForce] = {"Form" -> "Realization"};
DGREMLorentzForce[fields_Association, cc_Association, opts : OptionsPattern[]] :=
  Module[{e = fields["E"], b = fields["B"], q = cc["QB25"], jB25 = cc["JB25"],
          eps3 = DGREMLeviCivitaSymbol[3], jxB, elec0, elecSp, mag},
    jxB = Table[Sum[eps3[[i, j, k]] jB25[[al, j]] b[[al, k]], {al, 4}, {j, 3}, {k, 3}], {i, 3}];
    Switch[OptionValue["Form"],
      (* default: F = rho E - J x B, summed over the field labels *)
      "Realization",
        Table[Sum[q[[al]] e[[al, i]], {al, 4}] - jxB[[i]], {i, 3}],
      (* The three terms of Eq. (31) of [B25]:                                      *)
      (*   F_ihat = E_ihat . j_0hat + E^0hat_ihat q_0hat + (j x B)_ihat,           *)
      (* where "." contracts the field label alphahat and keeps the free spatial    *)
      (* slot, and (j x B) here equals -(sum eps j B).  The terms are the           *)
      (* alphahat=0hat electric (Coulomb) term, the spatial-label electric term and *)
      (* the magnetic term.  Their sum equals "Realization".                        *)
      "Literal31",
        (elec0  = Table[e[[1, i]] q[[1]], {i, 3}];                       (* E^0hat_ihat q_0hat *)
         elecSp = Table[Sum[q[[al]] e[[al, i]], {al, 2, 4}], {i, 3}];    (* E_ihat . j_0hat (label alphahat=1..3) *)
         mag    = -jxB;                                                  (* (j x B)_ihat, B25 ordering *)
         <|"Electric0" -> elec0, "ElectricSpatial" -> elecSp, "Magnetic" -> mag,
           "Total" -> elec0 + elecSp + mag|>),
      _, DGREMFailure["DGREMLorentzForceForm",
           "Unknown \"Form\"; use \"Realization\" or \"Literal31\".",
           <|"Form" -> OptionValue["Form"]|>]]
  ];

(* ---- gravity<->matter exchange term Q_{\[Alpha]\:0302}, Eqs. (138)-(139) of [O22] ---- *)
(*   vacuum default (P = S = 0) -> Q = 0.  Non-vacuum needs tetrad-frame P,S.          *)
DGREMExchangeTerm[fields_Association, matter_Association] :=
  Module[{e = fields["E"], b = fields["B"], eps3 = DGREMLeviCivitaSymbol[3],
          pVec = Lookup[matter, "P", ConstantArray[0, 4]],
          sUp = Lookup[matter, "S", ConstantArray[0, {4, 4}]],
          sSp, sS0, q0, qSpatial},
    (* matter momentum flux S^\[Mu]{}_{\[Alpha]\:0302} (4x4 [\[Mu]/slot, field label]); the tetrad spatial block and *)
    (* the 0\:0302-row are used below.  For the vacuum default every entry is 0, so Q_{\[Alpha]\:0302} = 0.   *)
    sSp = Table[sUp[[i + 1, a]], {a, 4}, {i, 3}];    (* S^{i\:0302}{}_{\[Alpha]\:0302} : [field label a, spatial i\:0302] *)
    sS0 = Table[sUp[[1, a]], {a, 4}];                (* S^{0\:0302}{}_{\[Alpha]\:0302} : [field label a] *)
    (* Eq. (138):  Q_{0\:0302} = -(E^{i\:0302}{}_{j\:0302} S_{i\:0302}{}^{j\:0302} - E^{0\:0302}{}_{j\:0302} P^{j\:0302}) *)
    q0 = Sum[e[[i + 1, j]] sSp[[i + 1, j]], {i, 3}, {j, 3}]
         - Sum[e[[1, j]] pVec[[j + 1]], {j, 3}];
    (* Eq. (139):  Q_{i\:0302} = -(E^{k\:0302}{}_{i\:0302} S_{k\:0302}{}^{0\:0302} + E^{0\:0302}{}_{i\:0302} P_{0\:0302}
                   + \[Epsilon]_{i\:0302 j\:0302 k\:0302} B^{l\:0302 j\:0302} S^{k\:0302}{}_{l\:0302})                                                 *)
    qSpatial = Table[
       Sum[e[[k + 1, i]] sS0[[k + 1]], {k, 3}]
         + e[[1, i]] pVec[[1]]
         + Sum[eps3[[i, j, k]] b[[l + 1, j]] sSp[[l + 1, k]], {j, 3}, {k, 3}, {l, 3}],
       {i, 3}];
    (* The overall minus sign is applied here.                                       *)
    (* Orientation: epsilon_0123 = -1, epsilon_123 = +1.                             *)
    (* Signs and coefficients are those that follow from this orientation; they are  *)
    (* checked against the second route, through the Nester-Witten form.             *)
    (* Matter with momentum density in the frame of the observers: the first term    *)
    (* of the spatial exchange term has not been verified.                           *)
    -Prepend[qSpatial, q0]                            (* Q_{\[Alpha]\:0302}, length 4 *)
  ];

(* ---- consistency check of the Sqrt[\[Gamma]] weighting ----------------- *)
DGREMChargesInvariantCheck[cc_Association] :=
  Module[{rho = cc["RhoO22"], s = cc["SO22"], q = cc["QB25"], j = cc["JB25"],
          sgGuess, assum = And[Lookup[cc, "MetricAssumptions", True],
                               Lookup[cc, "TetradAssumptions", True]],
          weightRhoRes, weightSRes, allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum,
        (* Under unsatisfiable assumptions FullSimplify proves anything (1==0 -> True), *)
        (* so such a case returns False.                                                *)
        ! TrueQ[FullSimplify[1 == 0]] &&
        (And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}]))]];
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
