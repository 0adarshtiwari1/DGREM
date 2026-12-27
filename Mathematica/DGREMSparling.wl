(* ::Package:: *)

(* :Title: DGREMSparling *)
(* :Context: DGREMSparling` *)
(* :Summary:
     Sparling form and gravitational charge/current.
     du_a = t_a + \[Kappa] T_a  is the Einstein equation; \[Rho],s are the geometric sources.
       t_a (66), t^b{}_a (67);  the quadratic-in-connection form (132)-(133)
         (trace dummy \[Lambda]\:0302);  projections \[Rho]_a = n_\[Mu] t^\[Mu]{}_a, s^i_a = \[Gamma]^i{}_\[Mu] t^\[Mu]{}_a (76);
       field-bilinear forms (134)-(137).  Equation numbers are those of [O22].

     In the magnetic term of (137), B^{\[Alpha]\:0302}{}_{i\:0302} H_{\[Alpha]\:0302}{}^{j\:0302} (i\:0302 down, j\:0302 up), spatial tetrad
     indices raise/lower with \[Delta], so the placement is numerically vacuous; on-shell
     the spatial stress is symmetric.

       \[Rho]_{0\:0302} = -1/2 (E^{\[Alpha]\:0302}{}_{k\:0302} D_{\[Alpha]\:0302}{}^{k\:0302} + B^{\[Alpha]\:0302}{}_{k\:0302} H_{\[Alpha]\:0302}{}^{k\:0302})            (134)
       \[Rho]_{i\:0302} = -\[Epsilon]_{i\:0302 j\:0302 k\:0302} B^{\[Alpha]\:0302 j\:0302} D_{\[Alpha]\:0302}{}^{k\:0302}                             (135)
       s^{i\:0302}{}_{0\:0302} = +\[Epsilon]^{i\:0302 j\:0302 k\:0302} E^{\[Alpha]\:0302}{}_{j\:0302} H_{\[Alpha]\:0302 k\:0302}                          (136)  [grav. Poynting]
       s^{i\:0302}{}_{j\:0302} = E^{\[Alpha]\:0302}{}_{j\:0302} D_{\[Alpha]\:0302}{}^{i\:0302} + B^{\[Alpha]\:0302}{}_{i\:0302} H_{\[Alpha]\:0302}{}^{j\:0302}
                  - 1/2 \[Delta]^{i\:0302}_{j\:0302} (E . D + B . H)                                (137)

       \[Omega]-quadratic component form (133):
       t^{\[Gamma]\:0302}{}_{\[Alpha]\:0302} = F^{\[Delta]\:0302}{}_{\[Beta]\:0302 \[Alpha]\:0302} (\[Star]u)^{\[Delta]\:0302 \[Beta]\:0302 \[Gamma]\:0302}
                  - 1/4 \[Delta]^{\[Gamma]\:0302}_{\[Alpha]\:0302} F^{\[Delta]\:0302}{}_{\[Beta]\:0302 \[Lambda]\:0302} (\[Star]u)^{\[Delta]\:0302 \[Beta]\:0302 \[Lambda]\:0302}                  (133)
     where F^{\[Delta]\:0302}{}_{\[Beta]\:0302 \[Alpha]\:0302} is the tetrad-frame commutation coefficient (= DGREMSpinConnection
     "Commutation") and (\[Star]u)^{\[Delta]\:0302 \[Beta]\:0302 \[Gamma]\:0302} = DGREMNesterWitten "DualU".

     t_a is a PSEUDOTENSOR (basis-dependent); no metric factors on spatial tetrad
     slots (use \[Delta]); s^{i\:0302}{}_{j\:0302} symmetry is asserted only on constraint-satisfying data.
     Orientation: epsilon_0123 = -1, epsilon_123 = +1.
     Signs and coefficients are those that follow from this orientation; they are
     checked against the second route, through the Nester-Witten form.

     Dependencies: DGREMCore, DGREMFields, DGREMSpinConnection, DGREMNesterWitten.
     [O22] = Olivares et al., Phys. Rev. D 105, 124038 (2022);
     [B25] = Boyeneni, Wu, Most, Phys. Rev. Lett. 135, 101401 (2025). *)

BeginPackage["DGREMSparling`",
  {"DGREMCore`", "DGREMFields`", "DGREMSpinConnection`", "DGREMNesterWitten`"}];

DGREMSparlingObject::usage =
  "DGREMSparlingObject is the \"Type\" tag of a DGREM Sparling object (payload keys: "<>
  "\"Rho\" (\[Rho]_{\[Alpha]\:0302}, length 4, field-bilinear (134)-(135)), \"S\" (s^{i\:0302}{}_{\[Alpha]\:0302}, 4x3, "<>
  "field-bilinear (136)-(137)), and \"T\" (t^{\[Gamma]\:0302}{}_{\[Alpha]\:0302}, 4x4, \[Omega]-quadratic (133)) when a "<>
  "spin connection + Nester-Witten form are supplied).";

DGREMSparling::usage =
  "DGREMSparling[fields] returns the DGREMSparlingObject with the field-bilinear "<>
  "gravitational charge density \[Rho]_{\[Alpha]\:0302} (134)-(135) and current s^{i\:0302}{}_{\[Alpha]\:0302} (136)-(137).  "<>
  "Options \"Connection\"->spinConnection and \"NesterWitten\"->nesterWitten additionally "<>
  "attach the \[Omega]-quadratic Sparling pseudotensor t^{\[Gamma]\:0302}{}_{\[Alpha]\:0302} (133).  All contractions use \[Delta] "<>
  "on spatial tetrad slots; t_a is a pseudotensor.";

DGREMSparlingForm::usage =
  "DGREMSparlingForm[spinConnection, nesterWitten] returns the \[Omega]-quadratic Sparling "<>
  "pseudotensor t^{\[Gamma]\:0302}{}_{\[Alpha]\:0302}, Eq. (133) of [O22], as a 4x4 array, built from the tetrad-frame "<>
  "commutation coefficients (\"Commutation\") and the Nester-Witten dual (\"DualU\").";

DGREMChargeDensity::usage =
  "DGREMChargeDensity[fields] returns the gravitational charge density \[Rho]_{\[Alpha]\:0302} (length 4) "<>
  "from the field-bilinear forms, Eqs. (134)-(135) of [O22].";

DGREMCurrent::usage =
  "DGREMCurrent[fields] returns the gravitational current s^{i\:0302}{}_{\[Alpha]\:0302} (4x3, [field label "<>
  "\[Alpha]\:0302, spatial direction i\:0302]) from the field-bilinear forms, Eqs. (136)-(137) of [O22].";

DGREMSparlingInvariantCheck::usage =
  "DGREMSparlingInvariantCheck[sparling] returns: the spatial-stress symmetry residual "<>
  "s^{i\:0302}{}_{j\:0302}-s^{j\:0302}{}_{i\:0302} (vanishes ONLY on constraint-satisfying data -- reported, not "<>
  "asserted); and, when \"T\" is present, the agreement residual between the \[Omega]-quadratic "<>
  "projections (\[Rho]=-t^{0\:0302}{}_{\[Alpha]\:0302}, s^{i\:0302}{}_{\[Alpha]\:0302}=t^{i\:0302}{}_{\[Alpha]\:0302}) and the field-bilinear \[Rho],s.";

Begin["`Private`"];

(* spatial slot s (1..3) maps to orthonormal-frame array position s+1 *)

(* ---- field-bilinear charge density \[Rho]_{\[Alpha]\:0302}, Eqs. (134)-(135) of [O22] ------- *)
chargeDensity[e_, b_, d_, h_] :=
  Module[{eps3 = DGREMLeviCivitaSymbol[3], eDotD, bDotH},
    eDotD = DGREMDot[e, d];                       (* E^{\[Alpha]\:0302}{}_{k\:0302} D_{\[Alpha]\:0302}{}^{k\:0302} = E . D *)
    bDotH = DGREMDot[b, h];                        (* B^{\[Alpha]\:0302}{}_{k\:0302} H_{\[Alpha]\:0302}{}^{k\:0302} = B . H *)
    Prepend[
      (* \[Rho]_{i\:0302} = -\[Epsilon]_{i\:0302 j\:0302 k\:0302} B^{\[Alpha]\:0302 j\:0302} D_{\[Alpha]\:0302}{}^{k\:0302}   (135) *)
      Table[-Sum[eps3[[i, j, k]] b[[al, j]] d[[al, k]], {al, 4}, {j, 3}, {k, 3}], {i, 3}],
      (* \[Rho]_{0\:0302} = -1/2 (E . D + B . H)   (134) *)
      -(1/2) (eDotD + bDotH)]
  ];

(* ---- field-bilinear current s^{i\:0302}{}_{\[Alpha]\:0302}, Eqs. (136)-(137) of [O22] ------ *)
current[e_, b_, d_, h_] :=
  Module[{eps3 = DGREMLeviCivitaSymbol[3], eDotD, bDotH},
    eDotD = DGREMDot[e, d];
    bDotH = DGREMDot[b, h];
    Table[
      Which[
        a == 1,
          (* s^{i\:0302}{}_{0\:0302}  (136):                                        *)
          (* +\[Epsilon]^{i\:0302 j\:0302 k\:0302} E^{\[Alpha]\:0302}{}_{j\:0302} H_{\[Alpha]\:0302 k\:0302}                              *)
          Sum[eps3[[i, j, k]] e[[al, j]] h[[al, k]], {al, 4}, {j, 3}, {k, 3}],
        True,                                      (* s^{i\:0302}{}_{j\:0302}   (137) *)
          With[{j = a - 1},
            Sum[e[[al, j]] d[[al, i]], {al, 4}]     (* electric: E^{\[Alpha]\:0302}{}_{j\:0302} D_{\[Alpha]\:0302}{}^{i\:0302} *)
              + Sum[b[[al, i]] h[[al, j]], {al, 4}]  (* magnetic: B^{\[Alpha]\:0302}{}_{i\:0302} H_{\[Alpha]\:0302}{}^{j\:0302} *)
              - (1/2) KroneckerDelta[i, j] (eDotD + bDotH)]],
      {a, 4}, {i, 3}]                              (* result [field label \[Alpha]\:0302, spatial direction i\:0302] *)
  ];

(* ---- \[Omega]-quadratic Sparling pseudotensor t^{\[Gamma]\:0302}{}_{\[Alpha]\:0302}, Eq. (133) of [O22] ---- *)
DGREMSparlingForm[sc_Association, nw_Association] :=
  Module[{c = sc["Commutation"], du = nw["DualU"], traceTerm},
    (* trace  F^{\[Delta]\:0302}{}_{\[Beta]\:0302 \[Lambda]\:0302} (\[Star]u)^{\[Delta]\:0302 \[Beta]\:0302 \[Lambda]\:0302}  (\[Lambda]\:0302 = 0..3 orthonormal dummy) *)
    traceTerm = Sum[c[[d, b, l]] du[[d, b, l]], {d, 4}, {b, 4}, {l, 4}];
    Table[
      Sum[c[[d, b, a]] du[[d, b, g]], {d, 4}, {b, 4}]   (* F^{\[Delta]\:0302}{}_{\[Beta]\:0302 \[Alpha]\:0302} (\[Star]u)^{\[Delta]\:0302 \[Beta]\:0302 \[Gamma]\:0302} *)
        - (1/4) KroneckerDelta[g, a] traceTerm,
      {g, 4}, {a, 4}]                              (* t^{\[Gamma]\:0302}{}_{\[Alpha]\:0302} *)
  ];

(* ---- accessors operating on a field bundle ------------------------ *)
DGREMChargeDensity[fields_Association] :=
  chargeDensity[fields["E"], fields["B"], fields["D"], fields["H"]];
DGREMCurrent[fields_Association] :=
  current[fields["E"], fields["B"], fields["D"], fields["H"]];

(* ---- main constructor --------------------------------------------- *)
Options[DGREMSparling] = {"Connection" -> None, "NesterWitten" -> None};
DGREMSparling[fields_Association, opts : OptionsPattern[]] :=
  Module[{rho, s, tQuad, sc = OptionValue["Connection"], nw = OptionValue["NesterWitten"],
          payload, valid, prov},
    rho = DGREMChargeDensity[fields];
    s = DGREMCurrent[fields];
    payload = <|"Rho" -> rho, "S" -> s,
                "MetricAssumptions" -> Lookup[fields, "MetricAssumptions", True],
                "TetradAssumptions" -> Lookup[fields, "TetradAssumptions", True]|>;
    If[AssociationQ[sc] && AssociationQ[nw],
      tQuad = DGREMSparlingForm[sc, nw];
      payload = Append[payload, "T" -> tQuad]];
    valid = <|"Passed" -> (Length[rho] === 4 && Dimensions[s] === {4, 3}),
              "Residuals" -> <||>,
              "Checks" -> {"\[Rho] length 4, s 4x3",
                           "s-symmetry only on-shell; \[Omega]-quadratic vs bilinear deferred"}|>;
    prov = Join[DGREMProvenance[fields], <|"Sparling" -> "field-bilinear(134)-(137)"|>];
    DGREMObject[DGREMSparlingObject, payload,
      <|"Provenance" -> prov,
        "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)", "Spatial" -> "Tetrad"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"Rho" -> "Source", "S" -> "Source",
                           "T" -> "Pseudotensor(non-unique)",
                           "Preferred" -> "field-bilinear (algebraic in fields)"|>|>]
  ];

(* ---- consistency check (potentially expensive) -------------------- *)
DGREMSparlingInvariantCheck[sparling_Association] :=
  Module[{s = sparling["S"], rho = sparling["Rho"], tQuad = Lookup[sparling, "T", None],
          assum = And[Lookup[sparling, "MetricAssumptions", True],
                      Lookup[sparling, "TetradAssumptions", True]],
          symRes, quadRhoRes, quadSRes, allZeroQ, out, route, routeConsistent},
    allZeroQ = Function[expr,
      Assuming[assum,
        (* Under unsatisfiable assumptions FullSimplify proves anything (1==0 -> True), *)
        (* so such a case returns False.                                                *)
        ! TrueQ[FullSimplify[1 == 0]] &&
        (And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}]))]];
    (* spatial-stress symmetry s^{i\:0302}{}_{j\:0302} - s^{j\:0302}{}_{i\:0302}; field-label rows 2..4 (spatial), cols 1..3 *)
    symRes = Simplify[
       Table[s[[i + 1, j]] - s[[j + 1, i]], {i, 3}, {j, 3}], assum];
    out = <|"StressSymmetryResidual" -> symRes,
            "StressSymmetryNote" ->
              "vanishes ONLY on constraint-satisfying (on-shell) data; not asserted"|>;
    (* \[Omega]-quadratic vs field-bilinear agreement (when t is present):           *)
    (*   \[Rho]_{\[Alpha]\:0302} = n_{\[Gamma]\:0302} t^{\[Gamma]\:0302}{}_{\[Alpha]\:0302} = -t^{0\:0302}{}_{\[Alpha]\:0302};  s^{i\:0302}{}_{\[Alpha]\:0302} = \[Gamma]^{i\:0302}{}_{\[Gamma]\:0302} t^{\[Gamma]\:0302}{}_{\[Alpha]\:0302} = t^{i\:0302}{}_{\[Alpha]\:0302}  *)
    (*                                                                          *)
    (* Route consistency.  The \[Omega]-quadratic form (133) is built from the FromU     *)
    (* \[Star]u (Nester-Witten u-route).  Its projection equals the field-bilinear      *)
    (* (134)-(137) only when the bundle's D,H come from the same route (FromU)     *)
    (* and the data lie on the constraint surface: Sec. V D of [O22] states that   *)
    (* (134), (135) are CONSTRAINTS among independently evolved variables, not     *)
    (* off-shell identities.  Hence the boolean is asserted only when              *)
    (* DHRoute=FromU; otherwise it is "NotApplicable", with the residual retained. *)
    If[tQuad =!= None,
      route = Lookup[DGREMProvenance[sparling], "DHRoute", "Unknown"];
      routeConsistent = (route === "FromU");
      quadRhoRes = Simplify[Table[-tQuad[[1, a]] - rho[[a]], {a, 4}], assum];
      quadSRes = Simplify[Table[tQuad[[i + 1, a]] - s[[a, i]], {a, 4}, {i, 3}], assum];
      out = Join[out,
        <|"DHRoute" -> route,
          "QuadVsBilinearRhoResidual" -> quadRhoRes,
          "QuadVsBilinearSResidual" -> quadSRes,
          "QuadVsBilinearRhoOK" ->
            If[routeConsistent, allZeroQ[quadRhoRes],
              "NotApplicable: \[Omega]-quadratic (133) uses the FromU \[Star]u; equality with the "<>
              "field-bilinear (134)-(137) holds only with route-consistent (FromU) D,H on "<>
              "the constraint surface (Sec. V D of [O22])"],
          "QuadVsBilinearSOK" ->
            If[routeConsistent, allZeroQ[quadSRes],
              "NotApplicable: see QuadVsBilinearRhoOK"],
          "QuadVsBilinearNote" ->
            "(133)-projection = (134)-(137) is an on-shell constraint, not an off-shell "<>
            "identity; asserted (True/False) only when DHRoute=FromU, else NotApplicable"|>]];
    out
  ];

End[];        (* `Private` *)
EndPackage[]; (* DGREMSparling` *)
