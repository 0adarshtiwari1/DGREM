(* ::Package:: *)

(* :Title: DGREMMaxwellSystem *)
(* :Context: DGREMMaxwellSystem` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 4 / consolidated evolution system (arch ::5.14).  An ASSEMBLY layer:
     it packages the DGREM evolution equations from already-verified Phase 1-3
     objects.  It does NOT reconstruct E,B,D,H, Sparling currents, charges,
     constitutive relations, tetrad projections, or frame conversions, and it
     introduces NO coordinate<->tetrad conversion helper.  Every term is consumed
     from an existing object key (see DGREM_Phase4_Report.md, provenance table).

     Equations assembled (frozen ::12.1, ::12.4, ::13):
       (116) first Cartan / tetrad evolution
       (120) first Bianchi / Faraday
       (78)  Einstein-Sparling / Ampere
       (89)  gravitational energy-momentum conservation
       (90)  matter energy-momentum conservation
       (121) auxiliary Sqrt[\[Gamma]] evolution  [CORRECTED coefficient -1/2]
     State vector U = {A^{k\:0302}{}_i, D^{\[Alpha]\:0302}{}_i, \[Rho]_{\[Alpha]\:0302}, P_{\[Alpha]\:0302}}.

     Quantities consumed (NOT recreated):
       A^{i\:0302}{}_i  <- DGREMTetradObject "SpatialBlock"   (the vector potential, frozen ::5)
       E,B,D,H        <- DGREMFieldsObject "E","B","D","H"  (tetrad bundle)
       \[Rho], s         <- DGREMChargeCurrentObject "RhoO22","SO22"
       j^k (79)       <- DGREMChargeCurrentObject "FluxCurrent"   (consumed, not recomputed)
       Q (138)-(139)  <- DGREMExchangeTerm[fields, matter]        (consumed, not recomputed)
       P, S           <- DGREMMatterObject "P","S"
       \[Alpha], \[Beta]^i, Sqrt[\[Gamma]] <- DGREMFoliationObject "Lapse","Shift","SqrtGamma"
       \[Epsilon] (symbol)   <- DGREMCore DGREMLeviCivitaSymbol[3]  (INV-2; weights shown explicitly)
     The tetrad is consumed AS DATA (key "SpatialBlock") for the evolved A^{i\:0302}{}_i and
     \[Beta]^{i\:0302}=A^{i\:0302}{}_i \[Beta]^i (a contraction, not a conversion utility); the metric is consumed
     AS DATA (key "Coords") only in the verification helper, for \[PartialD]_\[Mu].  No DGREMMetric /
     DGREMTetrad context is imported -- the frozen dependency graph is preserved.

   Dependencies: DGREMCore, DGREMFoliation, DGREMFields, DGREMConstitutive,
                 DGREMCharges, DGREMMatter.
   Phase: 4. *)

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
  "consolidated DGREM evolution system (O22 (116),(120),(78),(89),(90),(121)) by consuming "<>
  "existing Phase 1-3 objects (no quantity is reconstructed).  Required option "<>
  "\"Tetrad\"->t supplies A^{i\:0302}{}_i (= t[\"SpatialBlock\"]); option \"GaugeH0\"->vec sets "<>
  "H^{0\:0302}{}_{i\:0302} (default: the bundle's H^{0\:0302} row).";

DGREMStateVector::usage =
  "DGREMStateVector[system] returns the evolved state vector U = "<>
  "<|\"A\"->A^{k\:0302}{}_i (tetrad SpatialBlock), \"D\"->D^{\[Alpha]\:0302}{}_i, \"Rho\"->\[Rho]_{\[Alpha]\:0302}, \"P\"->P_{\[Alpha]\:0302}|>.";
DGREMFluxes::usage =
  "DGREMFluxes[system] returns the assembled spatial fluxes: Faraday (120), Ampere (78), "<>
  "j^k (79, consumed from charges), J^k (80).";
DGREMGaugeInputs::usage =
  "DGREMGaugeInputs[system] returns <|\"Lapse\"->\[Alpha], \"Shift\"->\[Beta]^i, \"H0\"->H^{0\:0302}{}_{i\:0302}|>.";
DGREMMinimalEvolvedSet::usage =
  "DGREMMinimalEvolvedSet[system] returns the minimal evolved set (O22 ::12.6): only (116) "<>
  "and (78) under constrained transport (21-variable minimum).";
DGREMEvolutionInvariantCheck::usage =
  "DGREMEvolutionInvariantCheck[system, metric] computes the flux-balance residuals of the "<>
  "six evolution equations using the metric's \"Coords\" for \[PartialD]_\[Mu] (metric consumed as data), and "<>
  "their assumption-aware on-shell vanishing flags.  Static-vacuum expects (116),(121),(90) "<>
  "-> 0 identically and (120),(78),(89) -> 0 on-shell.";

Begin["`Private`"];

$kappa = 8 Pi;   (* \[Kappa] = 8\[Pi] (frozen ::1) *)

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
    (* ---- consume the tetrad-frame field bundle (frozen Phase-3 output, slot tag "Tetrad") ---- *)
    eF = fields["E"]; bF = fields["B"]; dF = fields["D"]; hF = fields["H"];
    (* ---- consume the evolved tetrad block A^{i\:0302}{}_i = vector potential (frozen ::5) ---- *)
    aBlock = tet["SpatialBlock"];                    (* A^{i\:0302}{}_i  = [tetrad row i\:0302, coord col i] *)
    aUpSpatial = tet["AUp"][[2 ;; 4, 2 ;; 4]];       (* A^i{}_{i\:0302} = [coord row i, tetrad col i\:0302] *)
    (* ---- tetrad->coordinate spatial-slot conversion (frozen \[Section]12 / \[Section]10 frame note).            *)
    (*      The evolution equations (116),(120),(78),(89) carry COORDINATE spatial slots;        *)
    (*      the consumed E,B,D,H,j carry TETRAD spatial slots.  Convert ONLY the spatial slot,   *)
    (*      through the tetrad legs consumed AS DATA (INV-1 mechanism; no field reconstructed,    *)
    (*      same category as betaHat = aBlock . beta and the frozen E . AUp forward conversion):  *)
    (*        lower slot  (E,H):  X^{a}{}_i = A^{i\:0302}{}_i X^{a}{}_{i\:0302}      ==  X . aBlock                   *)
    (*        upper slot  (B,D,j): X^{a i} = A^i{}_{i\:0302} X^{a i\:0302}        ==  X . Transpose[aUpSpatial]    *)
    ec = eF . aBlock;                                (* E^{\[Alpha]\:0302}{}_i  (coordinate, lower) *)
    hc = hF . aBlock;                                (* H^{\[Alpha]\:0302}{}_i  (coordinate, lower) *)
    bc = bF . Transpose[aUpSpatial];                 (* B^{\[Alpha]\:0302 i}   (coordinate, upper) *)
    dc = dF . Transpose[aUpSpatial];                 (* D^{\[Alpha]\:0302 i}   (coordinate, upper) *)
    betaHat = aBlock . beta;                         (* \[Beta]^{i\:0302} = A^{i\:0302}{}_i \[Beta]^i  (unchanged; tetrad scalar potential) *)
    trD = Sum[dF[[k + 1, k]], {k, 3}];               (* D^{k\:0302}{}_{k\:0302} = tetrad trace (frame-invariant scalar; not converted) *)
    (* ---- consume charge/current and matter sources (NOT recomputed) ---- *)
    rho = charges["RhoO22"];                          (* \[Rho]_{\[Alpha]\:0302}  (per-label scalar; frame-invariant) *)
    sCur = charges["SO22"];                           (* s^{i\:0302}{}_{\[Alpha]\:0302} *)
    jCur = charges["FluxCurrent"];                    (* j^k_{\[Alpha]\:0302}  (eq (79)) -- CONSUMED (tetrad upper) *)
    jc = jCur . Transpose[aUpSpatial];                (* j^k_{\[Alpha]\:0302}  (coordinate, upper) *)
    pVec = Lookup[matter, "P", ConstantArray[0, 4]];
    sMat = Lookup[matter, "S", ConstantArray[0, {4, 4}]];
    jMat = ConstantArray[0, {4, 3}];                  (* J^k_{\[Alpha]\:0302} (80): vacuum 0; see report Limitations *)
    qExch = DGREMExchangeTerm[fields, matter];        (* Q_{\[Alpha]\:0302} (138)-(139) -- CONSUMED; vacuum 0 *)
    h0 = Replace[OptionValue["GaugeH0"], Automatic :> hF[[1]]];  (* H^{0\:0302}{}_{i\:0302} *)

    (* ===== flux integrands (algebraic; no \[PartialD]); consume E,B,D,H, \[Alpha], \[Beta], Sqrt[\[Gamma]], \[Epsilon] ===== *)
    (* (120) Faraday flux^i = \[Alpha] \[Epsilon]^{ijk} E^{\[Alpha]\:0302}{}_j + Sqrt[\[Gamma]](-\[Beta]^i B^{\[Alpha]\:0302 k} + \[Beta]^k B^{\[Alpha]\:0302 i}) *)
    (* spec reconciliation: the curl term carries the UPPER volume tensor \[CurlyEpsilon]^{ijk}=\[Epsilon]^{ijk}/Sqrt[\[Gamma]] (frozen \[Section]4.2/A23), *)
    (* so the symbol curl term takes NO extra Sqrt[\[Gamma]]; Sqrt[\[Gamma]] remains on the density and the \[Beta]-advective flux only. *)
    flux120 = Table[
       alpha Sum[eps3[[i, j, k]] ec[[a, j]], {j, 3}] + sg (-beta[[i]] bc[[a, k]] + beta[[k]] bc[[a, i]]),
       {a, 4}, {k, 3}, {i, 3}];
    (* (78) Ampere flux^i = -\[Alpha] \[Epsilon]^{kij} H^{\[Alpha]\:0302}{}_j + Sqrt[\[Gamma]](\[Beta]^i D^{\[Alpha]\:0302 k} - \[Beta]^k D^{\[Alpha]\:0302 i}) *)
    (* same upper-tensor reconciliation as (120): no extra Sqrt[\[Gamma]] on the \[Alpha]\[Epsilon]H curl term. *)
    (* SIGN (Phase-4 closure): the \[Alpha]\[Epsilon]H curl term carries a MINUS, NOT the +printed in O22 (78).      *)
    (* This is the physically-correct 3+1 reduction of the covariant Einstein-Sparling equation                  *)
    (* B25 (16): \[PartialD]_\[Nu](Sqrt[-g] \[Star]U^{\[Mu]\[Nu]}{}_a) = Sqrt[-g](t^\[Mu]{}_a + \[Kappa]T^\[Mu]{}_a).  For any vacuum slicing the      *)
    (* covariant LHS-RHS vanishes identically (CAS-verified for Schwarzschild AND Painleve-Gullstrand);          *)
    (* only the -\[Alpha]\[Epsilon]H sign reproduces that zero (the +sign gives the residual 2 Sqrt[\[Gamma]] j).         *)
    (* Root: O22 (73) gives D=-(\[Star]u).n (a minus) but H=u.n (no minus); the Faraday pair B=\[Star]F.n,E=F.n has no   *)
    (* such asymmetry, so (120) needs no compensating sign while the (78) H-curl does.                           *)
    flux78 = Table[
       -alpha Sum[eps3[[k, i, j]] hc[[a, j]], {j, 3}] + sg (beta[[i]] dc[[a, k]] - beta[[k]] dc[[a, i]]),
       {a, 4}, {k, 3}, {i, 3}];
    (* (116) algebraic source (the non-derivative RHS):  -\[Alpha] E^{i\:0302}{}_i - Sqrt[\[Gamma]] \[Epsilon]_{ilk} \[Beta]^l B^{i\:0302 k} *)
    src116 = Table[
       -alpha ec[[ih + 1, i]] - sg Sum[eps3[[i, l, k]] beta[[l]] bc[[ih + 1, k]], {l, 3}, {k, 3}],
       {ih, 3}, {i, 3}];
    (* (78) algebraic source:  -Sqrt[\[Gamma]](j^k_{\[Alpha]\:0302} + \[Kappa] J^k_{\[Alpha]\:0302}) *)
    src78 = Table[-sg (jc[[a, k]] + $kappa jMat[[a, k]]), {a, 4}, {k, 3}];

    valid = <|"Passed" -> (Dimensions[flux78] === {4, 3, 3}),
              "Residuals" -> <||>,
              "Checks" -> {"fluxes/sources assembled from existing objects",
                           "flux-balance vanishing deferred to InvariantCheck (needs metric Coords)"}|>;
    prov = Join[DGREMProvenance[fields],
                <|"MaxwellSystem" -> "assembly(116),(120),(78),(89),(90),(121)",
                  "Coefficient121" -> "-1/2 (corrected)"|>];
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
          "(89)" -> <|"Evolved" -> "\[Rho]_{\[Alpha]\:0302}", "DensityVar" -> (sg rho), "Flux" -> (sg jc),
                      "Source" -> (-$kappa sg qExch), "FluxSign" -> +1,
                      "Form" -> "\[PartialD]_t(Sqrt[\[Gamma]] \[Rho]) + \[PartialD]_i(Sqrt[\[Gamma]] j^i) = -\[Kappa] Sqrt[\[Gamma]] Q"|>,
          "(90)" -> <|"Evolved" -> "P_{\[Alpha]\:0302}", "DensityVar" -> (sg pVec), "Flux" -> (sg jMat),
                      "Source" -> (sg qExch), "FluxSign" -> +1,
                      "Form" -> "\[PartialD]_t(Sqrt[\[Gamma]] P) + \[PartialD]_i(Sqrt[\[Gamma]] J^i) = Sqrt[\[Gamma]] Q"|>,
          "(121)" -> <|"Evolved" -> "Sqrt[\[Gamma]]", "DensityVar" -> sg, "Flux" -> (sg beta),
                       "Source" -> (-(1/2) alpha sg trD), "FluxSign" -> -1,
                       "Form" -> "\[PartialD]_t Sqrt[\[Gamma]] - \[PartialD]_i(Sqrt[\[Gamma]] \[Beta]^i) = -1/2 \[Alpha] Sqrt[\[Gamma]] tr D"|>|>,
        "MetricAssumptions" -> Lookup[fields, "MetricAssumptions", True],
        "TetradAssumptions" -> Lookup[fields, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)",
                     "Fields" -> "coordinate spatial slots (tetrad bundle converted via A^{i\:0302}{}_\[Mu] at consumption; frozen \[Section]12 frame note)"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"StateVector" -> "Evolved", "Auxiliary" -> "Auxiliary",
                           "Gauge" -> "GaugeInput", "Form" -> "FluxConservative",
                           "Coefficient121" -> "-1/2 (corrected)", "MinimalSet" -> "(116)+(78)"|>|>]
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMStateVector[system_Association] := system["StateVector"];
DGREMFluxes[system_Association]      := system["Fluxes"];
DGREMGaugeInputs[system_Association] := system["Gauge"];
DGREMMinimalEvolvedSet[system_Association] :=
  <|"Evolved" -> {"A^{i\:0302}{}_i (116)", "D^{\[Alpha]\:0302}{}_i (78)"},
    "Equations" -> KeyTake[system["Equations"], {"(116)", "(78)"}],
    "Note" -> "constrained-transport minimal set (O22 \[Section]12.6); 21-variable minimum"|>;

(* ---- verification helper: residuals via metric Coords (metric consumed as data) ---- *)
DGREMEvolutionInvariantCheck[system_Association, metric_Association] :=
  Module[{coords = metric["Coords"], eqs = system["Equations"],
          assum = And[Lookup[system, "MetricAssumptions", True],
                      Lookup[system, "TetradAssumptions", True]],
          dt, di, res, allZeroQ},
    dt[e_] := D[e, coords[[1]]];
    di[e_, i_] := D[e, coords[[i + 1]]];
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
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
