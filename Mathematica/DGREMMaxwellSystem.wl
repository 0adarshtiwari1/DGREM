(* ::Package:: *)

(* :Title: DGREMMaxwellSystem *)
(* :Context: DGREMMaxwellSystem` *)
(* :Summary:
     Consolidated evolution system: assembles the DGREM evolution equations from
     the field, constitutive, charge, foliation and matter objects.  Every term is
     read from an existing object key; no quantity is reconstructed here.

     Equations of [O22]:
       (116) first Cartan / tetrad evolution
       (120) first Bianchi / Faraday
       (78)  Einstein-Sparling / Ampere
       (89)  gravitational energy-momentum conservation
       (90)  matter energy-momentum conservation
       (121) auxiliary Sqrt[\[Gamma]] evolution, coefficient -1/2
     State vector U = {A^{k\:0302}{}_i, D^{\[Alpha]\:0302}{}_i, \[Rho]_{\[Alpha]\:0302}, P_{\[Alpha]\:0302}}.

     Inputs:
       A^{i\:0302}{}_i  <- DGREMTetradObject "SpatialBlock"   (the vector potential)
       E,B,D,H        <- DGREMFieldsObject "E","B","D","H"  (tetrad frame)
       \[Rho], s         <- DGREMChargeCurrentObject "RhoO22","SO22"
       Q              <- DGREMExchangeTerm[fields, matter]   (balance of energy and momentum, without the lapse)
       P, S           <- DGREMMatterObject "P","S"
       \[Alpha], \[Beta]^i, Sqrt[\[Gamma]] <- DGREMFoliationObject "Lapse","Shift","SqrtGamma"
       \[Epsilon] (symbol)   <- DGREMCore DGREMLeviCivitaSymbol[3]  (weights shown explicitly)

     Orientation: epsilon_0123 = -1, epsilon_123 = +1.
     Signs and coefficients are those that follow from this orientation; they are
     checked against the second route, through the Nester-Witten form.
     The flux currents are j^k = alpha s^k + beta^k rho and J^k = alpha S^k + beta^k P;
     Ampere's law carries them on its right-hand side with a plus sign.
     The exchange term is taken per unit of proper time; (89) and (90) multiply it
     by the lapse.

     Dependencies: DGREMCore, DGREMFoliation, DGREMFields, DGREMConstitutive,
                   DGREMCharges, DGREMMatter.
     [O22] = Olivares et al., Phys. Rev. D 105, 124038 (2022);
     [B25] = Boyeneni, Wu, Most, Phys. Rev. Lett. 135, 101401 (2025). *)

BeginPackage["DGREMMaxwellSystem`",
  {"DGREMCore`", "DGREMFoliation`", "DGREMFields`", "DGREMConstitutive`",
   "DGREMCharges`", "DGREMMatter`"}];

DGREMEvolutionSystemObject::usage =
  "DGREMEvolutionSystemObject is the \"Type\" tag of a DGREM evolution-system object "<>
  "(payload keys: \"StateVector\", \"Auxiliary\", \"Gauge\", \"Fluxes\", \"Sources\", "<>
  "\"Equations\" -- each of (116),(120),(78),(89),(90),(121) packaged as flux integrand + "<>
  "source + density variable).";

DGREMEvolutionSystem::usage =
  "DGREMEvolutionSystem[fields, constitutive, charges, foliation, matter] ASSEMBLES the "<>
  "consolidated DGREM evolution system, Eqs. (116), (120), (78), (89), (90), (121) of [O22], from "<>
  "these objects (no quantity is reconstructed).  Required option "<>
  "\"Tetrad\"->t supplies A^{i\:0302}{}_i (= t[\"SpatialBlock\"]); option \"GaugeH0\"->vec sets "<>
  "H^{0\:0302}{}_{i\:0302} (default: the bundle's H^{0\:0302} row).";

DGREMStateVector::usage =
  "DGREMStateVector[system] returns the evolved state vector U = "<>
  "<|\"A\"->A^{k\:0302}{}_i (tetrad SpatialBlock), \"D\"->D^{\[Alpha]\:0302}{}_i, \"Rho\"->\[Rho]_{\[Alpha]\:0302}, \"P\"->P_{\[Alpha]\:0302}|>.";
DGREMFluxes::usage =
  "DGREMFluxes[system] returns the assembled spatial fluxes: Faraday (120), Ampere (78), "<>
  "and the flux currents j^k=alpha s^k+beta^k rho (79) and J^k=alpha S^k+beta^k P (80).";
DGREMGaugeInputs::usage =
  "DGREMGaugeInputs[system] returns <|\"Lapse\"->\[Alpha], \"Shift\"->\[Beta]^i, \"H0\"->H^{0\:0302}{}_{i\:0302}|>.";
DGREMMinimalEvolvedSet::usage =
  "DGREMMinimalEvolvedSet[system] returns the minimal evolved set: only (116) "<>
  "and (78) under constrained transport (21-variable minimum).";
DGREMEvolutionInvariantCheck::usage =
  "DGREMEvolutionInvariantCheck[system, metric] computes the flux-balance residuals of the "<>
  "six evolution equations using the metric's \"Coords\" for \[PartialD]_\[Mu] (metric consumed as data), and "<>
  "their assumption-aware on-shell vanishing flags.  Static-vacuum expects (116),(121),(90) "<>
  "-> 0 identically and (120),(78),(89) -> 0 on-shell.";

Begin["`Private`"];

$kappa = 8 Pi;   (* \[Kappa] = 8\[Pi] *)

Options[DGREMEvolutionSystem] = {"Tetrad" -> None, "GaugeH0" -> Automatic};

DGREMEvolutionSystem[fields_Association, constitutive_Association, charges_Association,
                     foliation_Association, matter_Association, opts : OptionsPattern[]] :=
  Module[{tet = OptionValue["Tetrad"], eps3 = DGREMLeviCivitaSymbol[3],
          alpha, beta, sg, eF, bF, dF, hF, aBlock, aUpSpatial, betaHat, trD,
          ec, bc, dc, hc, jc,
          rho, sCur, jCur, jMat, qExch, pVec, sMat, h0,
          flux120, flux78, src116, src78, fluxFar, fluxAmp,
          valid, prov},
    (* ---- consume foliation gauge/weights ---- *)
    alpha = foliation["Lapse"]; beta = foliation["Shift"]; sg = foliation["SqrtGamma"];
    (* ---- tetrad-frame fields ---- *)
    eF = fields["E"]; bF = fields["B"]; dF = fields["D"]; hF = fields["H"];
    (* ---- evolved tetrad block A^{i\:0302}{}_i = vector potential ---- *)
    aBlock = tet["SpatialBlock"];                    (* A^{i\:0302}{}_i  = [tetrad row i\:0302, coord col i] *)
    aUpSpatial = tet["AUp"][[2 ;; 4, 2 ;; 4]];       (* A^i{}_{i\:0302} = [coord row i, tetrad col i\:0302] *)
    (* ---- tetrad->coordinate spatial-slot conversion.                                          *)
    (*      The evolution equations (116),(120),(78),(89) carry COORDINATE spatial slots;        *)
    (*      the E,B,D,H,j read from the objects carry TETRAD spatial slots.  Only the spatial    *)
    (*      slot is converted, through the tetrad legs:                                          *)
    (*        lower slot  (E,H):  X^{a}{}_i = A^{i\:0302}{}_i X^{a}{}_{i\:0302}      ==  X . aBlock                   *)
    (*        upper slot  (B,D,j): X^{a i} = A^i{}_{i\:0302} X^{a i\:0302}        ==  X . Transpose[aUpSpatial]    *)
    ec = eF . aBlock;                                (* E^{\[Alpha]\:0302}{}_i  (coordinate, lower) *)
    hc = hF . aBlock;                                (* H^{\[Alpha]\:0302}{}_i  (coordinate, lower) *)
    bc = bF . Transpose[aUpSpatial];                 (* B^{\[Alpha]\:0302 i}   (coordinate, upper) *)
    dc = dF . Transpose[aUpSpatial];                 (* D^{\[Alpha]\:0302 i}   (coordinate, upper) *)
    betaHat = aBlock . beta;                         (* \[Beta]^{i\:0302} = A^{i\:0302}{}_i \[Beta]^i  (tetrad scalar potential) *)
    trD = Sum[dF[[k + 1, k]], {k, 3}];               (* D^{k\:0302}{}_{k\:0302} = tetrad trace (frame-invariant scalar; not converted) *)
    (* ---- charge/current and matter sources ---- *)
    rho = charges["RhoO22"];                          (* \[Rho]_{\[Alpha]\:0302}  (per-label scalar; frame-invariant) *)
    sCur = charges["SO22"];                           (* s^{i\:0302}{}_{\[Alpha]\:0302} *)
    (* The current is built here in coordinate slots:                             *)
    (*   j^i = alpha * (s . A^i_{ihat}) + beta^i * rho.                           *)
    (* The "FluxCurrent" stored by DGREMCharges mixes a tetrad slot with a        *)
    (* coordinate slot when the shift is not zero and is not used here.            *)
    jCur = charges["SO22"];                           (* s^{i\:0302}{}_{\[Alpha]\:0302} (tetrad slot) *)
    jc = alpha (jCur . Transpose[aUpSpatial])
         + Table[beta[[k]] rho[[a]], {a, 4}, {k, 3}]; (* j^k_{\[Alpha]\:0302} (coordinate, upper) *)
    pVec = Lookup[matter, "P", ConstantArray[0, 4]];
    sMat = Lookup[matter, "S", ConstantArray[0, {4, 4}]];
    (* Matter spatial current, Eq. (80) of [O22]:                                    *)
    (* J^k_{\[Alpha]\:0302} = \[Alpha] S^k_{\[Alpha]\:0302} + \[Beta]^k P_{\[Alpha]\:0302}.  S^k is already a coordinate spatial slot by (76) *)
    (* (\[Gamma]^i{}_\[Mu] T^\[Mu]{}_a), so unlike s^k it takes no A-conversion.  Vacuum gives 0.     *)
    jMat = Table[alpha sMat[[k + 1, a]] + beta[[k]] pVec[[a]], {a, 4}, {k, 3}];  (* J^k_{\[Alpha]\:0302} (80) *)
    (* DGREMExchangeTerm requires TETRAD-frame matter S, while DGREMMatterProjections *)
    (* gives COORDINATE-frame S^\[Mu]{}_a = \[Gamma]^\[Mu]{}_\[Nu] T^\[Nu]{}_a.  It is converted here with       *)
    (* A^{\[Alpha]\:0302}{}_\[Mu] (= ADown).                                                          *)
    qExch = DGREMExchangeTerm[fields,
              <|"P" -> pVec, "S" -> (tet["ADown"] . sMat)|>];  (* Q_{\[Alpha]\:0302} without the lapse; tetrad-frame S *)
    h0 = Replace[OptionValue["GaugeH0"], Automatic :> hF[[1]]];  (* H^{0\:0302}{}_{i\:0302} *)

    (* ===== flux integrands (algebraic; no \[PartialD]) from E,B,D,H, \[Alpha], \[Beta], Sqrt[\[Gamma]], \[Epsilon] ===== *)
    (* (120) Faraday flux^i = \[Alpha] \[Epsilon]^{ijk} E^{\[Alpha]\:0302}{}_j + Sqrt[\[Gamma]](-\[Beta]^i B^{\[Alpha]\:0302 k} + \[Beta]^k B^{\[Alpha]\:0302 i}) *)
    (* The curl term carries the UPPER volume tensor \[CurlyEpsilon]^{ijk}=\[Epsilon]^{ijk}/Sqrt[\[Gamma]], so the symbol *)
    (* curl term takes no extra Sqrt[\[Gamma]]; Sqrt[\[Gamma]] remains on the density and the \[Beta]-advective flux only. *)
    flux120 = Table[
       alpha Sum[eps3[[i, j, k]] ec[[a, j]], {j, 3}] + sg (-beta[[i]] bc[[a, k]] + beta[[k]] bc[[a, i]]),
       {a, 4}, {k, 3}, {i, 3}];
    (* (78) Ampere, 3+1 form of the covariant Sparling equation (72):             *)
    (*   dt(Sqrt[\[Gamma]] D^k) - di[ \[Alpha]\[Epsilon]^{kij} H_j + Sqrt[\[Gamma]](\[Beta]^i D^k - \[Beta]^k D^i) ]      *)
    (*     = Sqrt[\[Gamma]]( \[Alpha] s^k + \[Beta]^k \[Rho] )  (+ matter).                               *)
    (* The curl and the advective flux carry the same relative sign inside di.    *)
    (* No extra Sqrt[\[Gamma]] on the curl term.                                          *)
    flux78 = Table[
       alpha Sum[eps3[[k, i, j]] hc[[a, j]], {j, 3}] + sg (beta[[i]] dc[[a, k]] - beta[[k]] dc[[a, i]]),
       {a, 4}, {k, 3}, {i, 3}];
    (* (116) algebraic source (the non-derivative RHS):  -\[Alpha] E^{i\:0302}{}_i - Sqrt[\[Gamma]] \[Epsilon]_{ilk} \[Beta]^l B^{i\:0302 k} *)
    src116 = Table[
       -alpha ec[[ih + 1, i]] - sg Sum[eps3[[i, l, k]] beta[[l]] bc[[ih + 1, k]], {l, 3}, {k, 3}],
       {ih, 3}, {i, 3}];
    (* (78) algebraic source: +Sqrt[\[Gamma]](j^k + \[Kappa] J^k), with j from (79) and the matter  *)
    (* J^k = \[Alpha] S^k + \[Beta]^k P from (80) (zero in vacuum).                                *)
    src78 = Table[sg (jc[[a, k]] + $kappa jMat[[a, k]]), {a, 4}, {k, 3}];

    valid = <|"Passed" -> (Dimensions[flux78] === {4, 3, 3}),
              "Residuals" -> <||>,
              "Checks" -> {"fluxes/sources assembled from existing objects",
                           "flux-balance vanishing deferred to InvariantCheck (needs metric Coords)"}|>;
    prov = Join[DGREMProvenance[fields],
                <|"MaxwellSystem" -> "assembly(116),(120),(78),(89),(90),(121)",
                  "Coefficient121" -> "-1/2 (Eq. 121)"|>];
    DGREMObject[DGREMEvolutionSystemObject,
      <|"StateVector" -> <|"A" -> aBlock, "D" -> dc, "Rho" -> rho, "P" -> pVec|>,
        "Auxiliary" -> <|"SqrtGamma" -> sg, "E" -> ec, "B" -> bc, "H" -> hc,
                         "s" -> sCur, "S" -> sMat, "Q" -> qExch, "trD" -> trD|>,
        "Gauge" -> <|"Lapse" -> alpha, "Shift" -> beta, "H0" -> h0|>,
        "Fluxes" -> <|"Faraday(120)" -> flux120, "Ampere(78)" -> flux78,
                      "j(79)" -> jc, "J(80)" -> jMat|>,
        "Sources" -> <|"j" -> jc, "J" -> jMat, "Q" -> qExch|>,
        "Equations" -> <|
          "(116)" -> <|"Evolved" -> "A^{i\:0302}{}_i", "DensityVar" -> aBlock, "Gradient" -> betaHat,
                       "Source" -> src116,
                       "Form" -> "\[PartialD]_t A^{i\:0302}{}_i - \[PartialD]_i \[Beta]^{i\:0302} = Source"|>,
          "(120)" -> <|"Evolved" -> "B^{\[Alpha]\:0302 k}", "DensityVar" -> (sg bc), "Flux" -> flux120,
                       "Source" -> ConstantArray[0, {4, 3}], "FluxSign" -> +1,
                       "Form" -> "\[PartialD]_t(Sqrt[\[Gamma]] B^{\[Alpha]\:0302 k}) + \[PartialD]_i Flux = 0"|>,
          "(78)" -> <|"Evolved" -> "D^{\[Alpha]\:0302 k}", "DensityVar" -> (sg dc), "Flux" -> flux78,
                      "Source" -> src78, "FluxSign" -> -1,
                      "Form" -> "\[PartialD]_t(Sqrt[\[Gamma]] D^{\[Alpha]\:0302 k}) - \[PartialD]_i Flux = Source"|>,
          (* (89)/(90) layout: dt(dens) - di(flux) = source. *)
          "(89)" -> <|"Evolved" -> "\[Rho]_{\[Alpha]\:0302}", "DensityVar" -> (sg rho), "Flux" -> (sg jc),
                      "Source" -> ($kappa alpha sg qExch), "FluxSign" -> -1,
                      "Form" -> "\[PartialD]_t(Sqrt[\[Gamma]] \[Rho]) - \[PartialD]_i(Sqrt[\[Gamma]] j^i) = \[Kappa] \[Alpha] Sqrt[\[Gamma]] Q"|>,
          "(90)" -> <|"Evolved" -> "P_{\[Alpha]\:0302}", "DensityVar" -> (sg pVec), "Flux" -> (sg jMat),
                      "Source" -> (-alpha sg qExch), "FluxSign" -> -1,
                      "Form" -> "\[PartialD]_t(Sqrt[\[Gamma]] P) - \[PartialD]_i(Sqrt[\[Gamma]] J^i) = -\[Alpha] Sqrt[\[Gamma]] Q"|>,
          "(121)" -> <|"Evolved" -> "Sqrt[\[Gamma]]", "DensityVar" -> sg, "Flux" -> (sg beta),
                       "Source" -> (-(1/2) alpha sg trD), "FluxSign" -> -1,
                       "Form" -> "\[PartialD]_t Sqrt[\[Gamma]] - \[PartialD]_i(Sqrt[\[Gamma]] \[Beta]^i) = -1/2 \[Alpha] Sqrt[\[Gamma]] tr D"|>|>,
        "MetricAssumptions" -> Lookup[fields, "MetricAssumptions", True],
        "TetradAssumptions" -> Lookup[fields, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)",
                     "Fields" -> "coordinate spatial slots (tetrad-frame fields converted via A^{i\:0302}{}_\[Mu])"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"StateVector" -> "Evolved", "Auxiliary" -> "Auxiliary",
                           "Gauge" -> "GaugeInput", "Form" -> "FluxConservative",
                           "Coefficient121" -> "-1/2 (Eq. 121)", "MinimalSet" -> "(116)+(78)"|>|>]
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMStateVector[system_Association] := system["StateVector"];
DGREMFluxes[system_Association]      := system["Fluxes"];
DGREMGaugeInputs[system_Association] := system["Gauge"];
DGREMMinimalEvolvedSet[system_Association] :=
  <|"Evolved" -> {"A^{i\:0302}{}_i (116)", "D^{\[Alpha]\:0302}{}_i (78)"},
    "Equations" -> KeyTake[system["Equations"], {"(116)", "(78)"}],
    "Note" -> "constrained-transport minimal set; 21-variable minimum"|>;

(* ---- residuals of the six equations, with the metric's Coords ---- *)
DGREMEvolutionInvariantCheck[system_Association, metric_Association] :=
  Module[{coords = metric["Coords"], eqs = system["Equations"],
          assum = And[Lookup[system, "MetricAssumptions", True],
                      Lookup[system, "TetradAssumptions", True]],
          dt, di, res, allZeroQ},
    dt[e_] := D[e, coords[[1]]];
    di[e_, i_] := D[e, coords[[i + 1]]];
    allZeroQ = Function[expr,
      Assuming[assum,
        (* Under unsatisfiable assumptions FullSimplify proves anything (1==0 -> True), *)
        (* so such a case returns False.                                                *)
        ! TrueQ[FullSimplify[1 == 0]] &&
        (And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}]))]];
    (* per-equation flux-balance residual *)
    res["(116)"] = With[{e = eqs["(116)"]},
      Table[dt[e["DensityVar"][[ih, i]]] - di[e["Gradient"][[ih]], i] - e["Source"][[ih, i]],
        {ih, 3}, {i, 3}]];
    res["(120)"] = With[{e = eqs["(120)"]},
      Table[dt[e["DensityVar"][[a, k]]] + e["FluxSign"] Sum[di[e["Flux"][[a, k, i]], i], {i, 3}]
            - e["Source"][[a, k]], {a, 4}, {k, 3}]];
    res["(78)"] = With[{e = eqs["(78)"]},
      Table[dt[e["DensityVar"][[a, k]]] + e["FluxSign"] Sum[di[e["Flux"][[a, k, i]], i], {i, 3}]
            - e["Source"][[a, k]], {a, 4}, {k, 3}]];
    res["(89)"] = With[{e = eqs["(89)"]},
      Table[dt[e["DensityVar"][[a]]] + e["FluxSign"] Sum[di[e["Flux"][[a, i]], i], {i, 3}]
            - e["Source"][[a]], {a, 4}]];
    res["(90)"] = With[{e = eqs["(90)"]},
      Table[dt[e["DensityVar"][[a]]] + e["FluxSign"] Sum[di[e["Flux"][[a, i]], i], {i, 3}]
            - e["Source"][[a]], {a, 4}]];
    res["(121)"] = With[{e = eqs["(121)"]},
      dt[e["DensityVar"]] + e["FluxSign"] Sum[di[e["Flux"][[i]], i], {i, 3}] - e["Source"]];
    Association @@ Flatten[
      Function[name,
        {name <> "Residual" -> Simplify[res[name], assum], name <> "OK" -> allZeroQ[res[name]]}] /@
        {"(116)", "(120)", "(78)", "(89)", "(90)", "(121)"}]
  ];

End[];        (* `Private` *)
EndPackage[]; (* DGREMMaxwellSystem` *)
