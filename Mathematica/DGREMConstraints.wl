(* ::Package:: *)

(* :Title: DGREMConstraints *)
(* :Context: DGREMConstraints` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 4 / constraint sector (arch ::5.15).  An ASSEMBLY layer (sibling of
     DGREMMaxwellSystem; neither imports the other).  It packages the differential
     constraints and the propagation diagnostic by CONSUMING existing Phase 1-3
     objects.  It does NOT reconstruct magnetic/electric/vector-potential fields or
     geometry, and introduces NO frame-conversion helper.
     Equations assembled (frozen ::12.2, ::8.2):
       (77)   Gauss-electric:  C_{\[Alpha]\:0302} = \[PartialD]_i(Sqrt[\[Gamma]] D^{\[Alpha]\:0302 i}) - Sqrt[\[Gamma]](\[Rho]_{\[Alpha]\:0302} + \[Kappa] P_{\[Alpha]\:0302})
       (119)  Gauss-magnetism:  \[PartialD]_i(Sqrt[\[Gamma]] B^{\[Alpha]\:0302 i}) = 0
       (117a) E^{0\:0302}{}_i = \[PartialD]_i ln \[Alpha]
       (117b) Sqrt[\[Gamma]] B^{0\:0302 i} = 0
       (117c) Sqrt[\[Gamma]] B^{a\:0302 k} = \[Epsilon]^{ijk} \[PartialD]_i A^{a\:0302}{}_j   (per field label a\:0302)
       (83)   constraint propagation:  \[PartialD]_t(Sqrt[-g] C_a) + \[PartialD]_i(Sqrt[-g] F^i_a) = 0
       (82)   constraint<->Einstein map (documented diagnostic)

     Quantities consumed (NOT recreated):
       D^{\[Alpha]\:0302}_i, B^{\[Alpha]\:0302}_i, E^{0\:0302}_i  <- DGREMFieldsObject "D","B","E"
       A^{a\:0302}{}_j (vector potential, frozen ::5) <- DGREMTetradObject "SpatialBlock"
       \[Rho]_{\[Alpha]\:0302}              <- DGREMChargeCurrentObject "RhoO22"
       \[Alpha], Sqrt[\[Gamma]]          <- DGREMFoliationObject "Lapse","SqrtGamma"
       coords (for \[PartialD]_i), Sqrt[-g] <- DGREMMetricObject "Coords","SqrtDetG"  (consumed AS DATA)
       \[Epsilon] (symbol)         <- DGREMCore DGREMLeviCivitaSymbol[3]  (INV-2; Sqrt[\[Gamma]] explicit)
     The (117c) symbol A^{a\:0302}{}_j is the tetrad spatial block (frozen ::5), consumed from
     "SpatialBlock" -- it is NOT an independent vector-potential reconstruction.
     No DGREMMetric/DGREMTetrad context is imported (data inputs only).

   Dependencies: DGREMCore, DGREMFoliation, DGREMFields, DGREMConstitutive, DGREMCharges.
   Phase: 4. *)

BeginPackage["DGREMConstraints`",
  {"DGREMCore`", "DGREMFoliation`", "DGREMFields`", "DGREMConstitutive`", "DGREMCharges`"}];

DGREMConstraintObject::usage =
  "DGREMConstraintObject is the \"Type\" tag of a DGREM constraint object (payload keys: "<>
  "\"GaussElectric\" (77), \"GaussMagnetic\" (119), \"Cartan\" (<|\"117a\",\"117b\",\"117c\"|>), "<>
  "\"PropagationNote\", \"EinsteinMapNote\" (82)).";

DGREMConstraints::usage =
  "DGREMConstraints[fields, constitutive, foliation, charges] ASSEMBLES the differential-"<>
  "constraint residuals (77),(119),(117a-c) by consuming existing Phase 1-3 objects.  "<>
  "Required options \"Metric\"->m (for \"Coords\"/\[PartialD]_i and \"SqrtDetG\") and \"Tetrad\"->t (for "<>
  "A^{a\:0302}{}_j = t[\"SpatialBlock\"]), consumed as data.  Option \"MatterP\"->vec supplies P_{\[Alpha]\:0302} "<>
  "in (77) (default 0, vacuum).";

DGREMGaussElectric::usage =
  "DGREMGaussElectric[constraints] returns the Gauss-electric residual C_{\[Alpha]\:0302} (77) (length 4).";
DGREMGaussMagnetic::usage =
  "DGREMGaussMagnetic[constraints] returns the Gauss-magnetism residual (119) (length 4).";
DGREMCartanConstraints::usage =
  "DGREMCartanConstraints[constraints] returns <|\"117a\",\"117b\",\"117c\"|>, the Cartan "<>
  "constraint residuals (O22 (117a-c)).";

DGREMConstraintPropagation::usage =
  "DGREMConstraintPropagation[constraints, system, metric] returns the constraint-"<>
  "propagation residual (O22 (83)): \[PartialD]_t(Sqrt[-g] C_a) + \[PartialD]_i(Sqrt[-g] F^i_a), where C_a is the "<>
  "Gauss-electric constraint (77) and F^i_a is the Ampere (78) operator reconstructed from "<>
  "the DGREMEvolutionSystemObject (consumed as data).  The propagation IDENTITY (expected 0) "<>
  "couples the constraint and evolution sectors without either importing the other.";

DGREMConstraintsInvariantCheck::usage =
  "DGREMConstraintsInvariantCheck[constraints] returns the constraint residuals and their "<>
  "assumption-aware on-shell vanishing flags.";

Begin["`Private`"];

$kappa = 8 Pi;

Options[DGREMConstraints] = {"Metric" -> None, "Tetrad" -> None, "MatterP" -> Automatic};

DGREMConstraints[fields_Association, constitutive_Association, foliation_Association,
                 charges_Association, opts : OptionsPattern[]] :=
  Module[{met = OptionValue["Metric"], tet = OptionValue["Tetrad"],
          coords, di, eps3, sg, alpha, dF, bF, eF, aBlock, aUpSpatial,
          ec, bc, dc, rho, pVec,
          gaussE, gaussM, c117a, c117b, c117c, valid, prov},
    coords = met["Coords"]; sg = foliation["SqrtGamma"]; alpha = foliation["Lapse"];
    eps3 = DGREMLeviCivitaSymbol[3];
    di[e_, i_] := D[e, coords[[i + 1]]];
    (* consume existing objects (frozen Phase-3 output, slot tag "Tetrad") *)
    dF = fields["D"]; bF = fields["B"]; eF = fields["E"];   (* tetrad bundle *)
    aBlock = tet["SpatialBlock"];                            (* A^{a\:0302}{}_j = [tetrad row a\:0302, coord col j] (vector potential, frozen ::5) *)
    aUpSpatial = tet["AUp"][[2 ;; 4, 2 ;; 4]];              (* A^i{}_{i\:0302} = [coord row i, tetrad col i\:0302] *)
    (* tetrad->coordinate spatial-slot conversion (frozen \[Section]12 / \[Section]10 frame note; via the tetrad   *)
    (* legs consumed AS DATA -- INV-1 mechanism; no field reconstructed).  The constraints      *)
    (* (77),(119),(117a-c) carry COORDINATE spatial slots:                                       *)
    (*   lower slot (E):   E^{a}{}_i = A^{i\:0302}{}_i E^{a}{}_{i\:0302}   ==  eF . aBlock                          *)
    (*   upper slot (B,D): X^{a i}  = A^i{}_{i\:0302} X^{a i\:0302}     ==  X . Transpose[aUpSpatial]            *)
    ec = eF . aBlock;                                       (* E^{\[Alpha]\:0302}{}_i  (coordinate, lower) *)
    bc = bF . Transpose[aUpSpatial];                        (* B^{\[Alpha]\:0302 i}   (coordinate, upper) *)
    dc = dF . Transpose[aUpSpatial];                        (* D^{\[Alpha]\:0302 i}   (coordinate, upper) *)
    rho = charges["RhoO22"];                                 (* \[Rho]_{\[Alpha]\:0302}  (per-label scalar; frame-invariant) *)
    pVec = Replace[OptionValue["MatterP"], Automatic :> ConstantArray[0, 4]];

    (* (77)  C_{\[Alpha]\:0302} = \[PartialD]_i(Sqrt[\[Gamma]] D^{\[Alpha]\:0302 i}) - Sqrt[\[Gamma]](\[Rho]_{\[Alpha]\:0302} + \[Kappa] P_{\[Alpha]\:0302}) *)
    gaussE = Table[
       Sum[di[sg dc[[a, i]], i], {i, 3}] - sg (rho[[a]] + $kappa pVec[[a]]), {a, 4}];
    (* (119)  \[PartialD]_i(Sqrt[\[Gamma]] B^{\[Alpha]\:0302 i}) *)
    gaussM = Table[Sum[di[sg bc[[a, i]], i], {i, 3}], {a, 4}];
    (* (117a)  E^{0\:0302}{}_i - \[PartialD]_i ln \[Alpha]   (field label 0\:0302 = row 1) *)
    c117a = Table[ec[[1, i]] - di[Log[alpha], i], {i, 3}];
    (* (117b)  Sqrt[\[Gamma]] B^{0\:0302 i} *)
    c117b = Table[sg bc[[1, i]], {i, 3}];
    (* (117c)  Sqrt[\[Gamma]] B^{a\:0302 k} = +\[Epsilon]^{ijk} \[PartialD]_i A^{a\:0302}{}_j   (per field label a\:0302 = 1..3) *)
    (* ORIENTATION (Phase-4 closure): under \[Epsilon]_{0123}=-1 (DGREMCore), B=\[Star]F.n = +curl(A) *)
    (* (O22 (117c) / B25 (8)).  The earlier +curl patch (a workaround for \[Epsilon]_{0123}=+1) is  *)
    (* REVERTED to -curl here, so the residual vanishes natively:                                   *)
    (* residual = Sqrt[\[Gamma]] B^{a\:0302 k} - \[Epsilon]^{ijk} \[PartialD]_i A^{a\:0302}{}_j = 0 (since Sqrt[\[Gamma]] B = +curl A). *)
    c117c = Table[
       sg bc[[ah + 1, k]] - Sum[eps3[[i, j, k]] di[aBlock[[ah, j]], i], {i, 3}, {j, 3}],
       {ah, 3}, {k, 3}];

    valid = <|"Passed" -> (Length[gaussE] === 4 && Dimensions[c117c] === {3, 3}),
              "Residuals" -> <||>,
              "Checks" -> {"constraints assembled from existing objects",
                           "vanishing deferred to InvariantCheck (constraint surface)"}|>;
    prov = Join[DGREMProvenance[fields], <|"Constraints" -> "assembly (77),(119),(117a-c)"|>];
    DGREMObject[DGREMConstraintObject,
      <|"GaussElectric" -> gaussE, "GaussMagnetic" -> gaussM,
        "Cartan" -> <|"117a" -> c117a, "117b" -> c117b, "117c" -> c117c|>,
        "PropagationNote" -> "use DGREMConstraintPropagation[constraints, system, metric] for (83)",
        "EinsteinMapNote" -> "(82): C_a maps to the Hamiltonian+momentum Einstein constraints",
        "MetricAssumptions" -> Lookup[fields, "MetricAssumptions", True],
        "TetradAssumptions" -> Lookup[fields, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)",
                     "Fields" -> "coordinate spatial slots (tetrad bundle converted via A^{i\:0302}{}_\[Mu] at consumption; frozen \[Section]12 frame note)"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"Role" -> "ConstraintMonitors", "Weights" -> "Sqrt[\[Gamma]] explicit"|>|>]
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMGaussElectric[c_Association]     := c["GaussElectric"];
DGREMGaussMagnetic[c_Association]     := c["GaussMagnetic"];
DGREMCartanConstraints[c_Association] := c["Cartan"];

(* ---- constraint propagation (O22 (83)) -- consumes the evolution system AS DATA ---- *)
(*   F^i_a = the (78) Ampere operator, reconstructed from the system's stored             *)
(*   (78) DensityVar / Flux / Source (NOT re-derived from fields):                        *)
(*     F^i_a = \[PartialD]_t(Sqrt[\[Gamma]] D^{\[Alpha]\:0302 i}) - \[PartialD]_j(flux78^{i,j}) - Source78^i                            *)
(*   then  (83) = \[PartialD]_t(Sqrt[-g] C_a) + \[PartialD]_i(Sqrt[-g] F^i_a).                                       *)
DGREMConstraintPropagation[constraints_Association, system_Association, metric_Association] :=
  Module[{coords = metric["Coords"], sdg = metric["SqrtDetG"],
          cVec = constraints["GaussElectric"], e78 = system["Equations"]["(78)"],
          dt, di, fAmpere},
    dt[e_] := D[e, coords[[1]]];
    di[e_, i_] := D[e, coords[[i + 1]]];
    (* the (78) operator F^i_a from the system's stored flux-balance pieces *)
    fAmpere = Table[
       dt[e78["DensityVar"][[a, i]]]
         + e78["FluxSign"] Sum[di[e78["Flux"][[a, i, j]], j], {j, 3}]
         - e78["Source"][[a, i]],
       {a, 4}, {i, 3}];
    Table[dt[sdg cVec[[a]]] + Sum[di[sdg fAmpere[[a, i]], i], {i, 3}], {a, 4}]
  ];

(* ---- verification-gate helper (potentially expensive) ------------- *)
DGREMConstraintsInvariantCheck[constraints_Association] :=
  Module[{ge = constraints["GaussElectric"], gm = constraints["GaussMagnetic"],
          ca = constraints["Cartan"],
          assum = And[Lookup[constraints, "MetricAssumptions", True],
                      Lookup[constraints, "TetradAssumptions", True]],
          allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    <|"GaussElectricResidual" -> Simplify[ge, assum],    "GaussElectricOK" -> allZeroQ[ge],
      "GaussMagneticResidual" -> Simplify[gm, assum],    "GaussMagneticOK" -> allZeroQ[gm],
      "Cartan117aResidual" -> Simplify[ca["117a"], assum], "Cartan117aOK" -> allZeroQ[ca["117a"]],
      "Cartan117bResidual" -> Simplify[ca["117b"], assum], "Cartan117bOK" -> allZeroQ[ca["117b"]],
      "Cartan117cResidual" -> Simplify[ca["117c"], assum], "Cartan117cOK" -> allZeroQ[ca["117c"]]|>
  ];

End[];        (* `Private` *)
EndPackage[]; (* DGREMConstraints` *)
