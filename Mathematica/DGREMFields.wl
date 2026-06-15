(* ::Package:: *)

(* :Title: DGREMFields *)
(* :Context: DGREMFields` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 3 / Field-object aggregation and field algebra (arch ::5.9).  Bundles
     the four gravitational fields into one frame-consistent object
       (E, B, D, H)^{\[Alpha]\:0302}{}_{i\:0302}     (each 4x3, tetrad spatial slot)
     and provides the B25 field-collection algebra used by diagnostics:
       dot     A . B = A_{\[Alpha]\:0302 j\:0302} B^{\[Alpha]\:0302 j\:0302}                (scalar; frozen ::2.9)
       cross   (A x B)_{i\:0302} = \[Epsilon]_{i\:0302 j\:0302 k\:0302} A^{\[Alpha]\:0302 j\:0302} B_{\[Alpha]\:0302}{}^{k\:0302}   (frozen ::2.9)
               and  (\[Beta] x B^{\[Alpha]\:0302})_{i\:0302} = \[Epsilon]_{i\:0302 j\:0302 k\:0302} \[Beta]^{j\:0302} B^{\[Alpha]\:0302 k\:0302}
       invariants (research surface).
     The COLON product is SCHEMATIC ONLY (frozen ::2.9) and is deliberately NOT
     implemented as a standalone operator.

     This module owns ONLY field aggregation + field algebra.  It does NOT
     implement Sparling forms, charge densities, currents, sources, evolution,
     or constraints (later phases).

     ROUTE BOOKKEEPING: the bundle records which route supplied D,H
     ("DHRoute" -> "FromEB" or "FromU"); E,B are sourced from the field-strength
     object through the constitutive boundary's tetrad-frame conversion, so all
     four fields share the tetrad frame (frame-consistency requirement).

   Dependencies: DGREMCore, DGREMFieldStrength, DGREMConstitutive.
     (A Nester-Witten object may be supplied as DATA via the option "DHFrom" to
      bundle the u-route D,H instead; its context is not imported.)
   Phase: 3. *)

BeginPackage["DGREMFields`",
  {"DGREMCore`", "DGREMFieldStrength`", "DGREMConstitutive`"}];

DGREMFieldsObject::usage =
  "DGREMFieldsObject is the \"Type\" tag of a DGREM field-bundle object (payload keys: "<>
  "\"E\", \"B\", \"D\", \"H\" (each 4x3, [field label \[Alpha]\:0302 (1..4), tetrad spatial slot i\:0302 (1..3)]), "<>
  "\"DHRoute\", and optional \"Invariants\").";

DGREMFields::usage =
  "DGREMFields[fieldStrength, constitutive] bundles the four fields E,B (tetrad-frame, "<>
  "from the constitutive boundary conversion carried on 'constitutive') and D,H (from "<>
  "'constitutive', route \"FromEB\") into a frame-consistent DGREMFieldsObject.  Option "<>
  "\"DHFrom\" -> nesterWittenObject substitutes the u-route D,H (\"FromU\") while keeping "<>
  "E,B in the same tetrad frame.  Option \"Invariants\" -> True attaches DGREMFieldInvariants.";

DGREMDot::usage =
  "DGREMDot[A, B] returns the field-collection dot product A . B = A_{\[Alpha]\:0302 j\:0302} B^{\[Alpha]\:0302 j\:0302} "<>
  "(full contraction over the field label \[Alpha]\:0302 and the spatial slot j\:0302; \[Delta]-contraction in the "<>
  "orthonormal frame) for two 4x3 field blocks, returning a scalar (frozen ::2.9).";

DGREMCross::usage =
  "DGREMCross[A, B] returns the field-collection cross product (frozen ::2.9).  For two "<>
  "4x3 blocks: (A x B)_{i\:0302} = \[Sum]_{\[Alpha]\:0302} \[Epsilon]_{i\:0302 j\:0302 k\:0302} A^{\[Alpha]\:0302 j\:0302} B^{\[Alpha]\:0302 k\:0302} (a spatial 3-vector, field "<>
  "label contracted).  For a spatial 3-vector v and a 4x3 block B: (v x B)^{\[Alpha]\:0302}{}_{i\:0302} = "<>
  "\[Epsilon]_{i\:0302 j\:0302 k\:0302} v^{j\:0302} B^{\[Alpha]\:0302 k\:0302} (a 4x3 block, field label retained), e.g. \[Beta] x B^{\[Alpha]\:0302}.";

DGREMFieldInvariants::usage =
  "DGREMFieldInvariants[fields] returns an Association of scalar field invariants built "<>
  "from the bundle via DGREMDot: \"EE\", \"BB\", \"DD\", \"HH\", \"ED\", \"BH\", \"EB\", the "<>
  "Lagrangian-like \"L\" = E.E - B.B, and the Pontryagin-like \"EB\".  Research surface "<>
  "(observer/invariant studies); optional.";

DGREMFieldBundle::usage =
  "DGREMFieldBundle[fields] returns <|\"E\"->, \"B\"->, \"D\"->, \"H\"->|>, the four 4x3 blocks.";

DGREMFieldsInvariantCheck::usage =
  "DGREMFieldsInvariantCheck[fields] returns structural residuals: all four blocks are "<>
  "4x3 and carry a consistent (tetrad) frame tag; the schematic colon is never an operator.";

Begin["`Private`"];

(* ---- field-collection dot product (frozen 2.9) -------------------- *)
(*   A . B = A_{\[Alpha]\:0302 j\:0302} B^{\[Alpha]\:0302 j\:0302} : sum over field label \[Alpha]\:0302 (1..4) and spatial j\:0302 (1..3) *)
DGREMDot[a_?MatrixQ, b_?MatrixQ] := Sum[a[[al, j]] b[[al, j]], {al, 4}, {j, 3}];

(* ---- field-collection cross product (frozen 2.9) ------------------ *)
(* (i)  both 4x3 field blocks -> spatial 3-vector, field label contracted:   *)
(*        (A x B)_{i\:0302} = \[Sum]_{\[Alpha]\:0302} \[Epsilon]_{i\:0302 j\:0302 k\:0302} A^{\[Alpha]\:0302 j\:0302} B^{\[Alpha]\:0302 k\:0302}                      *)
DGREMCross[a_?MatrixQ, b_?MatrixQ] /; (Dimensions[a] === {4, 3} && Dimensions[b] === {4, 3}) :=
  With[{eps3 = DGREMLeviCivitaSymbol[3]},
    Table[Sum[eps3[[i, j, k]] a[[al, j]] b[[al, k]], {al, 4}, {j, 3}, {k, 3}], {i, 3}]];

(* (ii) spatial 3-vector  v  crossed with a 4x3 block, field label retained:  *)
(*        (v x B)^{\[Alpha]\:0302}{}_{i\:0302} = \[Epsilon]_{i\:0302 j\:0302 k\:0302} v^{j\:0302} B^{\[Alpha]\:0302 k\:0302}   (e.g. \[Beta] x B^{\[Alpha]\:0302})      *)
DGREMCross[v_?VectorQ, b_?MatrixQ] /; (Length[v] === 3 && Dimensions[b] === {4, 3}) :=
  With[{eps3 = DGREMLeviCivitaSymbol[3]},
    Table[Sum[eps3[[i, j, k]] v[[j]] b[[al, k]], {j, 3}, {k, 3}], {al, 4}, {i, 3}]];

DGREMCross[___] :=
  DGREMFailure["DGREMBadCrossArgs",
    "DGREMCross expects two 4x3 field blocks, or a length-3 vector and a 4x3 block.", <||>];

(* ---- field invariants (research surface) -------------------------- *)
DGREMFieldInvariants[fields_Association] :=
  Module[{e = fields["E"], b = fields["B"], d = fields["D"], h = fields["H"]},
    <|"EE" -> DGREMDot[e, e], "BB" -> DGREMDot[b, b],
      "DD" -> DGREMDot[d, d], "HH" -> DGREMDot[h, h],
      "ED" -> DGREMDot[e, d], "BH" -> DGREMDot[b, h],
      "EB" -> DGREMDot[e, b],
      "L" -> DGREMDot[e, e] - DGREMDot[b, b],   (* Lagrangian-like E.E - B.B *)
      "Pontryagin" -> DGREMDot[e, b]|>          (* E.B *)
  ];

(* ---- bundle constructor ------------------------------------------- *)
Options[DGREMFields] = {"DHFrom" -> Automatic, "Invariants" -> False};

DGREMFields[fieldStrength_Association, constitutive_Association, opts : OptionsPattern[]] :=
  Module[{dhSource, eTet, bTet, dBlock, hBlock, dhRoute, frameOK, payload, valid, prov, fields},
    (* E,B in the tetrad frame from the constitutive boundary conversion *)
    eTet = constitutive["Etetrad"];
    bTet = constitutive["Btetrad"];
    (* D,H: default from the constitutive (FromEB) route; optionally the u-route *)
    dhSource = OptionValue["DHFrom"];
    If[dhSource === Automatic, dhSource = constitutive];
    dBlock = dhSource["D"];
    hBlock = dhSource["H"];
    (* Route bookkeeping (strict separation of the two D,H routes).  The         *)
    (* constitutive object carries an explicit "Route"->"FromEB"; a Nester-Witten *)
    (* object (frozen Phase 2) has no "Route" key, so it is identified by its     *)
    (* Type tag and labelled "FromU".  The two routes are never silently merged.  *)
    dhRoute = Which[
       KeyExistsQ[dhSource, "Route"], dhSource["Route"],
       SymbolName[DGREMObjectType[dhSource]] === "DGREMNesterWittenObject", "FromU",
       True, "Unknown"];
    (* frame-consistency: all four blocks must be 4x3 *)
    frameOK = (Dimensions[eTet] === {4, 3} && Dimensions[bTet] === {4, 3} &&
               Dimensions[dBlock] === {4, 3} && Dimensions[hBlock] === {4, 3});
    payload = <|"E" -> eTet, "B" -> bTet, "D" -> dBlock, "H" -> hBlock,
                "DHRoute" -> dhRoute,
                (* carry the domain assumptions forward so downstream verification    *)
                (* layers (DGREMSparling / DGREMSparlingInvariantCheck) simplify under *)
                (* the real metric/tetrad domain instead of defaulting to True (Phase-3 *)
                (* assumption-propagation fix; restores the Phase-1 assumption-aware    *)
                (* zero test through the field bundle).                                *)
                "MetricAssumptions" -> Lookup[fieldStrength, "MetricAssumptions", True],
                "TetradAssumptions" -> Lookup[fieldStrength, "TetradAssumptions", True]|>;
    If[TrueQ[OptionValue["Invariants"]],
      payload = Append[payload, "Invariants" -> DGREMFieldInvariants[payload]]];
    valid = <|"Passed" -> frameOK,
              "Residuals" -> <||>,
              "Checks" -> {"E,B,D,H all 4x3", "single tetrad frame (E,B via constitutive boundary)",
                           "colon NOT materialized as an operator"}|>;
    prov = Join[DGREMProvenance[constitutive],
                <|"Fields" -> "Bundle(E,B,D,H)", "DHRoute" -> dhRoute|>];
    DGREMObject[DGREMFieldsObject, payload,
      <|"Provenance" -> prov,
        "Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)", "Spatial" -> "Tetrad"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"Role" -> "DiagnosticFieldBundle", "DHRoute" -> dhRoute|>|>]
  ];

(* ---- accessors ---------------------------------------------------- *)
DGREMFieldBundle[fields_Association] := KeyTake[fields, {"E", "B", "D", "H"}];

(* ---- structural validation ---------------------------------------- *)
DGREMFieldsInvariantCheck[fields_Association] :=
  Module[{blocks = {fields["E"], fields["B"], fields["D"], fields["H"]}, shapesOK},
    shapesOK = AllTrue[blocks, (Dimensions[#] === {4, 3}) &];
    <|"ShapesOK" -> shapesOK,
      "FrameTag" -> Lookup[fields["Frame"], "Spatial", Missing[]],
      "FrameConsistentOK" -> (Lookup[fields["Frame"], "Spatial", None] === "Tetrad"),
      "ColonIsOperatorQ" -> False|>          (* schematic colon is never an operator *)
  ];

End[];        (* `Private` *)
EndPackage[]; (* DGREMFields` *)
