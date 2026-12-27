(* ::Package:: *)

(* :Title: DGREMConstitutive *)
(* :Context: DGREMConstitutive` *)
(* :Summary:
     Constitutive layer.  Maps (E,B) <-> (D,H) through the spacetime-as-medium
     constitutive relations.  All relations hold in the TETRAD (hatted) frame; the
     coordinate->tetrad conversion of E,B happens only at this boundary, via the
     inverse tetrad A^\[Mu]{}_{i\:0302}.

     FromEB route, forward, Eqs. (122)-(125) of [O22]:
       D^{0\:0302}{}_{i\:0302} = -\[Epsilon]_{i\:0302 j\:0302 k\:0302} B^{j\:0302 k\:0302}                                  (122)
       D^{k\:0302}{}_{i\:0302} = -1/2 (E^{k\:0302}{}_{i\:0302} + E^{i\:0302}{}_{k\:0302}) + \[Delta]^{k\:0302}_{i\:0302} E^{l\:0302}{}_{l\:0302}        (123)
       H^{0\:0302}{}_{i\:0302} = 1/2 \[Epsilon]_{i\:0302 j\:0302 k\:0302} E^{j\:0302 k\:0302}                                (124)
       H^{k\:0302}{}_{i\:0302} = -B^{i\:0302}{}_{k\:0302} + 1/2 \[Delta]^{k\:0302}_{i\:0302} B^{l\:0302}{}_{l\:0302} + \[Epsilon]^{k\:0302}{}_{i\:0302 l\:0302} E^{0\:0302}{}_{l\:0302}   (125)

     Inverse pair (D,B -> E,H), used by the evolution, Eqs. (125), (127) of [O22]:
       E^{j\:0302}{}_{k\:0302} = -D^{k\:0302}{}_{j\:0302} + 1/2 \[Delta]^{j\:0302}_{k\:0302} D^{l\:0302}{}_{l\:0302} + \[Epsilon]^{j\:0302}{}_{k\:0302 l\:0302} H^{0\:0302}{}_{l\:0302}    (127)

     Orientation: epsilon_0123 = -1, epsilon_123 = +1.
     Signs and coefficients are those that follow from this orientation; they are
     checked against the second route, through the Nester-Witten form.

     D,H produced here are tagged "Route" -> "FromEB" and are distinct from the
     Nester-Witten u-route D,H ("Route" -> "FromU").  One must not be substituted
     for the other.

     Dependencies: DGREMCore, DGREMTetrad, DGREMFieldStrength.
     [O22] = Olivares et al., Phys. Rev. D 105, 124038 (2022);
     [B25] = Boyeneni, Wu, Most, Phys. Rev. Lett. 135, 101401 (2025). *)

BeginPackage["DGREMConstitutive`",
  {"DGREMCore`", "DGREMTetrad`", "DGREMFieldStrength`"}];

DGREMConstitutiveObject::usage =
  "DGREMConstitutiveObject is the \"Type\" tag of a DGREM constitutive object "<>
  "(payload keys: \"D\" (D^{\[Alpha]\:0302}{}_{i\:0302}, 4x3), \"H\" (H^{\[Alpha]\:0302}{}_{i\:0302}, 4x3), \"Route\" -> "<>
  "\"FromEB\", \"GravitoPermittivity\", \"GravitoPermeability\", \"Etetrad\"/\"Btetrad\" "<>
  "(the converted tetrad-frame E,B as 4x3 blocks)).";

DGREMConstitutiveFields::usage =
  "DGREMConstitutiveFields[fieldStrength, tetrad] returns the DGREMConstitutiveObject "<>
  "for the FromEB route: it converts E,B from the coordinate frame to the tetrad frame "<>
  "(E^{\[Alpha]\:0302}{}_{i\:0302} = A^\[Mu]{}_{i\:0302} E^{\[Alpha]\:0302}{}_\[Mu], the single constitutive-boundary conversion) and "<>
  "applies Eqs. (122)-(125) of [O22] to produce D^{\[Alpha]\:0302}{}_{i\:0302}, H^{\[Alpha]\:0302}{}_{i\:0302}.  The result is tagged "<>
  "\"Route\" -> \"FromEB\" (distinct from the Nester-Witten u-route).";

DGREMConstitutivePair::usage =
  "DGREMConstitutivePair[constitutive] returns <|\"E\"->E^{j\:0302}{}_{k\:0302}, \"H\"->H^{k\:0302}{}_{i\:0302}|> "<>
  "(3x3 each), the inverse closure, Eqs. (125), (127) of [O22] (trace coefficient +1/2 in (127)), "<>
  "computed from the object's D and B and the gauge slots "<>
  "E^{0\:0302}{}_{i\:0302}, H^{0\:0302}{}_{i\:0302}.  Options \"E0\"->vec and \"H0\"->vec override the gauge "<>
  "slots (default: the FromEB values carried on the object).  This is the closure that "<>
  "the Ampere evolution, Eq. (78) of [O22], uses.";

DGREMGravitoPermittivity::usage =
  "DGREMGravitoPermittivity[constitutive] returns the (tetrad-frame) gravito-permittivity "<>
  "linear-response kernel \[Chi]E^{k\:0302}{}_{i\:0302}{}^{j\:0302}{}_{l\:0302} with D^{k\:0302}{}_{i\:0302} = \[Chi]E . E^{j\:0302}{}_{l\:0302} (from (123)).";

DGREMGravitoPermeability::usage =
  "DGREMGravitoPermeability[constitutive] returns the (tetrad-frame) gravito-permeability "<>
  "linear-response kernel \[Chi]B^{k\:0302}{}_{i\:0302}{}^{j\:0302}{}_{l\:0302} with the B-part of H^{k\:0302}{}_{i\:0302} = \[Chi]B . B^{j\:0302}{}_{l\:0302} (from (125)).";

DGREMConstitutiveInvariantCheck::usage =
  "DGREMConstitutiveInvariantCheck[constitutive] returns the (potentially expensive) "<>
  "residuals: tr D = 2 tr E (123); the inverse tr E = 1/2 tr D (127); and the "<>
  "derived D-symmetry D^{i\:0302}{}_{j\:0302} = D^{j\:0302}{}_{i\:0302}.";

Begin["`Private`"];

(* spatial slot s (1..3) maps to the orthonormal-frame array position s+1 (0\:0302 is pos 1) *)

(* convert a coordinate-frame field X^{\[Alpha]\:0302}{}_\[Mu] (4x4, lower \[Mu]) to the tetrad frame      *)
(*   X^{\[Alpha]\:0302}{}_{\[Beta]\:0302} = A^\[Mu]{}_{\[Beta]\:0302} X^{\[Alpha]\:0302}{}_\[Mu]   (= X . A^{-1}_up);  spatial slots are cols 2..4   *)
toTetradFrame[xCoord_, aUp_] := xCoord . aUp;

DGREMConstitutiveFields[fieldStrength_Association, tetrad_Association] :=
  Module[{aUp = tetrad["AUp"], eHat, bHat, eps3, trE, trB,
          dBlock, hBlock, eTet3, bTet3, permE, permB, valid, prov},
    eps3 = DGREMLeviCivitaSymbol[3];
    (* --- the single coordinate -> tetrad conversion at this boundary --- *)
    eHat = toTetradFrame[fieldStrength["E"], aUp];   (* 4x4 [field label, tetrad slot] *)
    bHat = toTetradFrame[fieldStrength["B"], aUp];
    (* tetrad-frame spatial traces  tr X = X^{l\:0302}{}_{l\:0302} *)
    trE = Sum[eHat[[l + 1, l + 1]], {l, 3}];
    trB = Sum[bHat[[l + 1, l + 1]], {l, 3}];
    (* --- FromEB forward relations, Eqs. (122)-(125) of [O22] --- *)
    dBlock = Table[
       Which[
         a == 1,                                       (* D^{0\:0302}{}_{i\:0302}  (122) *)
           -Sum[eps3[[i, j, k]] bHat[[j + 1, k + 1]], {j, 3}, {k, 3}],
         True,                                         (* D^{k\:0302}{}_{i\:0302}  (123) *)
           With[{k = a - 1},
             -(1/2) (eHat[[k + 1, i + 1]] + eHat[[i + 1, k + 1]])
               + KroneckerDelta[k, i] trE]],
       {a, 4}, {i, 3}];
    hBlock = Table[
       Which[
         a == 1,                                       (* H^{0\:0302}{}_{i\:0302}  (124) *)
           (1/2) Sum[eps3[[i, j, k]] eHat[[j + 1, k + 1]], {j, 3}, {k, 3}],
         True,                                         (* H^{k\:0302}{}_{i\:0302}  (125) *)
           With[{k = a - 1},
             -bHat[[i + 1, k + 1]] + (1/2) KroneckerDelta[k, i] trB
               + Sum[eps3[[k, i, l]] eHat[[1, l + 1]], {l, 3}]]],
       {a, 4}, {i, 3}];
    (* tetrad-frame E,B spatial blocks (4x3), used by DGREMFields *)
    eTet3 = Table[eHat[[a, i + 1]], {a, 4}, {i, 3}];
    bTet3 = Table[bHat[[a, i + 1]], {a, 4}, {i, 3}];
    (* gravito-permittivity / permeability linear-response kernels (constant, tetrad frame) *)
    permE = Table[-(1/2) (KroneckerDelta[k, j] KroneckerDelta[i, l]
                          + KroneckerDelta[i, j] KroneckerDelta[k, l])
                  + KroneckerDelta[k, i] KroneckerDelta[j, l],
             {k, 3}, {i, 3}, {j, 3}, {l, 3}];          (* D^{k\:0302}{}_{i\:0302} = \[Chi]E . E^{j\:0302}{}_{l\:0302} *)
    permB = Table[-KroneckerDelta[i, j] KroneckerDelta[k, l]
                  + (1/2) KroneckerDelta[k, i] KroneckerDelta[j, l],
             {k, 3}, {i, 3}, {j, 3}, {l, 3}];          (* H_B^{k\:0302}{}_{i\:0302} = \[Chi]B . B^{j\:0302}{}_{l\:0302} *)
    valid = <|"Passed" -> (Dimensions[dBlock] === {4, 3} && Dimensions[hBlock] === {4, 3}),
              "Residuals" -> <||>,
              "Checks" -> {"D,H shape 4x3",
                           "tr D = 2 tr E / tr E = 1/2 tr D / D-symmetry deferred to InvariantCheck"}|>;
    prov = Join[DGREMProvenance[fieldStrength], <|"Constitutive" -> "FromEB(122)-(125)"|>];
    DGREMObject[DGREMConstitutiveObject,
      <|"D" -> dBlock, "H" -> hBlock, "Route" -> "FromEB",
        "Etetrad" -> eTet3, "Btetrad" -> bTet3,
        "GravitoPermittivity" -> permE, "GravitoPermeability" -> permB,
        "MetricAssumptions" -> Lookup[fieldStrength, "MetricAssumptions", True],
        "TetradAssumptions" -> Lookup[fieldStrength, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)", "Spatial" -> "Tetrad"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"D" -> "PrimaryEvolvedVariable", "Route" -> "FromEB",
                           "Coefficient127" -> "+1/2 (trace term)",
                           "Boundary" -> "coordinate<->tetrad conversion confined here"|>|>]
  ];

(* ---- inverse closure, Eqs. (125), (127) of [O22] ---- *)
Options[DGREMConstitutivePair] = {"E0" -> Automatic, "H0" -> Automatic};
DGREMConstitutivePair[constitutive_Association, opts : OptionsPattern[]] :=
  Module[{dBlock = constitutive["D"], bTet = constitutive["Btetrad"],
          e0 = OptionValue["E0"], h0 = OptionValue["H0"], eps3, trD, eSp, hSp},
    eps3 = DGREMLeviCivitaSymbol[3];
    (* gauge slots default to the object's FromEB values: E^{0\:0302}{}_{i\:0302}, H^{0\:0302}{}_{i\:0302} *)
    If[e0 === Automatic, e0 = constitutive["Etetrad"][[1]]];
    If[h0 === Automatic, h0 = constitutive["H"][[1]]];
    trD = Sum[dBlock[[l + 1, l]], {l, 3}];
    (* Eq. (127):  E^{j\:0302}{}_{k\:0302} = -D^{k\:0302}{}_{j\:0302} + 1/2 \[Delta]^{j\:0302}_{k\:0302} tr D + \[Epsilon]^{j\:0302}{}_{k\:0302 l\:0302} H^{0\:0302}{}_{l\:0302} *)
    eSp = Table[
       -dBlock[[k + 1, j]] + (1/2) KroneckerDelta[j, k] trD
         + Sum[eps3[[j, k, l]] h0[[l]], {l, 3}],
       {j, 3}, {k, 3}];
    (* Eq. (125):  H^{k\:0302}{}_{i\:0302} = -B^{i\:0302}{}_{k\:0302} + 1/2 \[Delta]^{k\:0302}_{i\:0302} tr B + \[Epsilon]^{k\:0302}{}_{i\:0302 l\:0302} E^{0\:0302}{}_{l\:0302} *)
    hSp = With[{trB = Sum[bTet[[l + 1, l]], {l, 3}]},
       Table[
         -bTet[[i + 1, k]] + (1/2) KroneckerDelta[k, i] trB
           + Sum[eps3[[k, i, l]] e0[[l]], {l, 3}],
         {k, 3}, {i, 3}]];
    <|"E" -> eSp, "H" -> hSp,
      "Pair" -> "(125),(127)", "Coefficient127" -> "+1/2 (trace term)"|>
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMGravitoPermittivity[c_Association] := c["GravitoPermittivity"];
DGREMGravitoPermeability[c_Association] := c["GravitoPermeability"];

(* ---- consistency check (potentially expensive) ------------------- *)
DGREMConstitutiveInvariantCheck[c_Association] :=
  Module[{dBlock = c["D"], eTet = c["Etetrad"],
          assum = And[Lookup[c, "MetricAssumptions", True],
                      Lookup[c, "TetradAssumptions", True]],
          trD, trE, traceRes, dSymRes, allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum,
        (* Under unsatisfiable assumptions FullSimplify proves anything (1==0 -> True), *)
        (* so such a case returns False.                                                *)
        ! TrueQ[FullSimplify[1 == 0]] &&
        (And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}]))]];
    trD = Sum[dBlock[[l + 1, l]], {l, 3}];        (* tr D = D^{l\:0302}{}_{l\:0302} *)
    trE = Sum[eTet[[l + 1, l]], {l, 3}];          (* tr E = E^{l\:0302}{}_{l\:0302} *)
    traceRes = Simplify[trD - 2 trE, assum];      (* (123): tr D = 2 tr E ; equivalently (127): tr E = 1/2 tr D *)
    (* derived D-symmetry: D^{i\:0302}{}_{j\:0302} = D^{j\:0302}{}_{i\:0302} (spatial-spatial block) *)
    dSymRes = Simplify[
       Table[dBlock[[i + 1, j]] - dBlock[[j + 1, i]], {i, 3}, {j, 3}], assum];
    <|"TraceResidual" -> traceRes,
      "TraceOK" -> allZeroQ[traceRes],            (* confirms tr D = 2 tr E and tr E = 1/2 tr D *)
      "DSymmetryResidual" -> dSymRes,
      "DSymmetryOK" -> allZeroQ[dSymRes]|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMConstitutive` *)
