(* ::Package:: *)

(* :Title: DGREMConstitutive *)
(* :Context: DGREMConstitutive` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 3 / Constitutive layer (arch ::5.10).  Closes the system by mapping
     (E,B) <-> (D,H) through the spacetime-as-medium constitutive relations,
     the primary "Python route" for obtaining D,H.  All relations hold in the
     TETRAD (hatted) frame; the coordinate->tetrad conversion of E,B happens
     ONLY at this boundary, via the inverse tetrad A^\[Mu]{}_{i\:0302} (frozen ::10 / ::12).

     FromEB route (forward, O22 (122)-(125)):
       D^{0\:0302}{}_{i\:0302} = -\[Epsilon]_{i\:0302 j\:0302 k\:0302} B^{j\:0302 k\:0302}                                  (122)
       D^{k\:0302}{}_{i\:0302} = -1/2 (E^{k\:0302}{}_{i\:0302} + E^{i\:0302}{}_{k\:0302}) + \[Delta]^{k\:0302}_{i\:0302} E^{l\:0302}{}_{l\:0302}        (123)  [trace +1]
       H^{0\:0302}{}_{i\:0302} = 1/2 \[Epsilon]_{i\:0302 j\:0302 k\:0302} E^{j\:0302 k\:0302}                                (124)
       H^{k\:0302}{}_{i\:0302} = -B^{i\:0302}{}_{k\:0302} + 1/2 \[Delta]^{k\:0302}_{i\:0302} B^{l\:0302}{}_{l\:0302} - \[Epsilon]^{k\:0302}{}_{i\:0302 l\:0302} E^{0\:0302}{}_{l\:0302}   (125)
       
Editor's note: 1. The (- \[Epsilon]^{k\:0302}{}_{i\:0302 l\:0302} E^{0\:0302}{}_{l\:0302}) minus sign here is for when we have (E_{0\:0302}{}^{l\:0302}) and not
E^{0\:0302}{}_{l\:0302} which is E^{0\:0302}{}_{l\:0302} = eta^{0\:0302}^{j\:0302}*E_{j\:0302}{}^{l\:0302} which gives us a additional minus sign converting the 
- \[Epsilon]^{k\:0302}{}_{i\:0302 l\:0302} E^{0\:0302}{}_{l\:0302} to + \[Epsilon]^{k\:0302}{}_{i\:0302 l\:0302} E^{0\:0302}{}_{l\:0302}, which was not acounted for and has been changed independently.

2. There is also another descripency which is (H^{k\:0302}{}_{i\:0302} = -B^{i\:0302}{}_{k\:0302}) The espression is correct and gives 
corret value but the index strcuture from a bookkeeping point of view is reversed as on rhs {k\:0302} is contravariant 
and {i\:0302} is covariant but on rhs {i\:0302} becomes contravariant while {k\:0302} becomes covariant, which is wrong from indexing POV
but value is correct regardless.

     Evolution-critical inverse pair (D,B -> E,H), O22 (125) + CORRECTED (127):
       E^{j\:0302}{}_{k\:0302} = -D^{k\:0302}{}_{j\:0302} + 1/2 \[Delta]^{j\:0302}_{k\:0302} D^{l\:0302}{}_{l\:0302} + \[Epsilon]^{j\:0302}{}_{k\:0302 l\:0302} H^{0\:0302}{}_{l\:0302}    (127) [trace +1/2, C2 fix]
       
Editor's note: 1. Here also The (+ \[Epsilon]^{j\:0302}{}_{k\:0302 l\:0302} H^{0\:0302}{}_{l\:0302} ) plus sign here is for when we have (H_{0\:0302}{}^{l\:0302}) and not
H^{0\:0302}{}_{l\:0302} which is H^{0\:0302}{}_{l\:0302} = eta^{0\:0302}^{j\:0302}*H_{j\:0302}{}^{l\:0302} which gives us a additional minus sign converting the 
+ \[Epsilon]^{j\:0302}{}_{k\:0302 l\:0302} H^{0\:0302}{}_{l\:0302} to - \[Epsilon]^{j\:0302}{}_{k\:0302 l\:0302} H^{0\:0302}{}_{l\:0302}, which was not acounted for and has been changed independently.
(The note 1 is redundant now that we have identified that paper has typos on equation 127)
2. There is also another descripency which is (E^{j\:0302}{}_{k\:0302} = -D^{k\:0302}{}_{j\:0302}) The espression is correct and gives 
corret value but the index strcuture from a bookkeeping point of view is reversed as on rhs {j\:0302} is contravariant 
and {k\:0302} is covariant but on rhs {k\:0302} becomes contravariant while {j\:0302} becomes covariant, which is wrong from indexing POV
but value is correct regardless.
PS: Removed note 3 about reverting the trace sign.

   CORRECTIONS (Resolution Report):
     - (127) trace coefficient is the CORRECTED +1/2 (C2 fix), NOT the -1/2 typo.
     - (121) (the Sqrt[\[Gamma]] evolution, corrected -1/2) is owned by DGREMMaxwellSystem
       (Phase 4), NOT here; it is referenced only for awareness.

   DISCREPANCY (documented, frozen overrides DGREM.py): frozen (125) carries
     -\[Epsilon]^{k\:0302}{}_{i\:0302 l\:0302} E^{0\:0302}{}_{l\:0302}, whereas DGREM.py prints +\[Epsilon](k,i,j) E_hat[0,j].
     Per the authority hierarchy (frozen spec > DGREM.py) the frozen MINUS sign is
     implemented; see DGREM_Phase3_Report.md (constitutive-route audit).

   ROUTE SEPARATION (INV / arch): D,H produced here are tagged "Route" -> "FromEB"
     and are mathematically DISTINCT from the Nester-Witten u-route D,H
     ("Route" -> "FromU").  They must never be silently substituted for one another.

   Dependencies: DGREMCore, DGREMTetrad, DGREMFieldStrength.
   Phase: 3. *)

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
  "applies O22 (122)-(125) to produce D^{\[Alpha]\:0302}{}_{i\:0302}, H^{\[Alpha]\:0302}{}_{i\:0302}.  The result is tagged "<>
  "\"Route\" -> \"FromEB\" (distinct from the Nester-Witten u-route).";

DGREMConstitutivePair::usage =
  "DGREMConstitutivePair[constitutive] returns <|\"E\"->E^{j\:0302}{}_{k\:0302}, \"H\"->H^{k\:0302}{}_{i\:0302}|> "<>
  "(3x3 each), the evolution-critical inverse closure O22 (125),(127) [(127) with the "<>
  "CORRECTED +1/2 trace] computed from the object's D and B and the gauge slots "<>
  "E^{0\:0302}{}_{i\:0302}, H^{0\:0302}{}_{i\:0302}.  Options \"E0\"->vec and \"H0\"->vec override the gauge "<>
  "slots (default: the FromEB values carried on the object).  This is the closure the "<>
  "Phase-4 Ampere evolution (78) consumes.";

DGREMGravitoPermittivity::usage =
  "DGREMGravitoPermittivity[constitutive] returns the (tetrad-frame) gravito-permittivity "<>
  "linear-response kernel \[Chi]E^{k\:0302}{}_{i\:0302}{}^{j\:0302}{}_{l\:0302} with D^{k\:0302}{}_{i\:0302} = \[Chi]E . E^{j\:0302}{}_{l\:0302} (from (123)).";

DGREMGravitoPermeability::usage =
  "DGREMGravitoPermeability[constitutive] returns the (tetrad-frame) gravito-permeability "<>
  "linear-response kernel \[Chi]B^{k\:0302}{}_{i\:0302}{}^{j\:0302}{}_{l\:0302} with the B-part of H^{k\:0302}{}_{i\:0302} = \[Chi]B . B^{j\:0302}{}_{l\:0302} (from (125)).";

DGREMConstitutiveInvariantCheck::usage =
  "DGREMConstitutiveInvariantCheck[constitutive] returns the (potentially expensive) "<>
  "residuals: tr D = 2 tr E (123); the CORRECTED inverse tr E = 1/2 tr D (127); and the "<>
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
    (* --- FromEB forward relations O22 (122)-(125) --- *)
    dBlock = Table[
       Which[
         a == 1,                                       (* D^{0\:0302}{}_{i\:0302}  (122) *)
           -Sum[eps3[[i, j, k]] bHat[[j + 1, k + 1]], {j, 3}, {k, 3}],
         True,                                         (* D^{k\:0302}{}_{i\:0302}  (123), trace +1 *)
           With[{k = a - 1},
             -(1/2) (eHat[[k + 1, i + 1]] + eHat[[i + 1, k + 1]])
               + KroneckerDelta[k, i] trE]],
       {a, 4}, {i, 3}];
    hBlock = Table[
       Which[
         a == 1,                                       (* H^{0\:0302}{}_{i\:0302}  (124) *)
           (1/2) Sum[eps3[[i, j, k]] eHat[[j + 1, k + 1]], {j, 3}, {k, 3}],
         True,                                         (* H^{k\:0302}{}_{i\:0302}  (125), FROZEN minus on the \[Epsilon] E^{0\:0302} term *)
           With[{k = a - 1},
             -bHat[[i + 1, k + 1]] + (1/2) KroneckerDelta[k, i] trB
               + Sum[eps3[[k, i, l]] eHat[[1, l + 1]], {l, 3}]]],
       {a, 4}, {i, 3}];
    (* tetrad-frame E,B spatial blocks (4x3) carried for the field bundle (Phase 3 Fields) *)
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
                           "tr D = 2 tr E / corrected tr E = 1/2 tr D / D-symmetry deferred to InvariantCheck"}|>;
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
                           "Coefficient127" -> "+1/2 (corrected, C2)",
                           "Boundary" -> "coordinate<->tetrad conversion confined here"|>|>]
  ];

(* ---- evolution-critical inverse closure (125),(127) [corrected (127)] ---- *)
Options[DGREMConstitutivePair] = {"E0" -> Automatic, "H0" -> Automatic};
DGREMConstitutivePair[constitutive_Association, opts : OptionsPattern[]] :=
  Module[{dBlock = constitutive["D"], bTet = constitutive["Btetrad"],
          e0 = OptionValue["E0"], h0 = OptionValue["H0"], eps3, trD, eSp, hSp},
    eps3 = DGREMLeviCivitaSymbol[3];
    (* gauge slots default to the object's FromEB values: E^{0\:0302}{}_{i\:0302}, H^{0\:0302}{}_{i\:0302} *)
    If[e0 === Automatic, e0 = constitutive["Etetrad"][[1]]];
    If[h0 === Automatic, h0 = constitutive["H"][[1]]];
    trD = Sum[dBlock[[l + 1, l]], {l, 3}];
    (* (127) CORRECTED:  E^{j\:0302}{}_{k\:0302} = -D^{k\:0302}{}_{j\:0302} + 1/2 \[Delta]^{j\:0302}_{k\:0302} tr D + \[Epsilon]^{j\:0302}{}_{k\:0302 l\:0302} H^{0\:0302}{}_{l\:0302} *)
    eSp = Table[
       -dBlock[[k + 1, j]] + (1/2) KroneckerDelta[j, k] trD
         + Sum[eps3[[j, k, l]] h0[[l]], {l, 3}],
       {j, 3}, {k, 3}];
    (* (125):  H^{k\:0302}{}_{i\:0302} = -B^{i\:0302}{}_{k\:0302} + 1/2 \[Delta]^{k\:0302}_{i\:0302} tr B - \[Epsilon]^{k\:0302}{}_{i\:0302 l\:0302} E^{0\:0302}{}_{l\:0302} *)
    hSp = With[{trB = Sum[bTet[[l + 1, l]], {l, 3}]},
       Table[
         -bTet[[i + 1, k]] + (1/2) KroneckerDelta[k, i] trB
           + Sum[eps3[[k, i, l]] e0[[l]], {l, 3}],
         {k, 3}, {i, 3}]];
    <|"E" -> eSp, "H" -> hSp,
      "Pair" -> "(125),(127)", "Coefficient127" -> "+1/2 (corrected)"|>
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMGravitoPermittivity[c_Association] := c["GravitoPermittivity"];
DGREMGravitoPermeability[c_Association] := c["GravitoPermeability"];

(* ---- verification-gate helper (potentially expensive) ------------- *)
DGREMConstitutiveInvariantCheck[c_Association] :=
  Module[{dBlock = c["D"], eTet = c["Etetrad"],
          assum = And[Lookup[c, "MetricAssumptions", True],
                      Lookup[c, "TetradAssumptions", True]],
          trD, trE, traceRes, dSymRes, allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    trD = Sum[dBlock[[l + 1, l]], {l, 3}];        (* tr D = D^{l\:0302}{}_{l\:0302} *)
    trE = Sum[eTet[[l + 1, l]], {l, 3}];          (* tr E = E^{l\:0302}{}_{l\:0302} *)
    traceRes = Simplify[trD - 2 trE, assum];      (* (123): tr D = 2 tr E ; equiv. corrected (127) tr E = 1/2 tr D *)
    (* derived D-symmetry: D^{i\:0302}{}_{j\:0302} = D^{j\:0302}{}_{i\:0302} (spatial-spatial block) *)
    dSymRes = Simplify[
       Table[dBlock[[i + 1, j]] - dBlock[[j + 1, i]], {i, 3}, {j, 3}], assum];
    <|"TraceResidual" -> traceRes,
      "TraceOK" -> allZeroQ[traceRes],            (* confirms tr D = 2 tr E and tr E = 1/2 tr D *)
      "DSymmetryResidual" -> dSymRes,
      "DSymmetryOK" -> allZeroQ[dSymRes]|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMConstitutive` *)
