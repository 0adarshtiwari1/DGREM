(* ::Package:: *)

(* :Title: DGREMCore *)
(* :Context: DGREMCore` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Foundation (leaf) module of the DGREM Mathematica Symbolic Engine.
     Single source of truth for the sacred conventions (INV-1 .. INV-4 of
     DGREM_Architecture.md ::5.1):
       - the six index families (DGREM_Mathematical_Definitions_v1.0.md ::1.1),
       - the strict separation of the Levi-Civita SYMBOL (numeric +/-1,0) from
         the volume TENSOR (sqrt(-g) * symbol)  [INV-2, frozen ::4.1],
       - the tagged-Association object envelope and validation [INV-4, arch ::4.1],
       - the CollectionLabel tag protecting the non-tensorial hatted field index
         [INV-3, frozen ::8.4],
       - a light memoization harness used by every higher module.
   Target: Wolfram Mathematica 14.3.  Depends on Mathematica built-ins only. *)

(* :Phase: 1 (Geometry Core).  This module owns NO physical DGREM quantity;
   it owns conventions.  A convention leak here corrupts the whole framework. *)

BeginPackage["DGREMCore`"];

(* ------------------------------------------------------------------ *)
(*  Public symbol declarations + usage messages                        *)
(* ------------------------------------------------------------------ *)

DGREMCore$Version::usage =
  "DGREMCore$Version is the version string of the DGREMCore module.";

DGREMIndexSignature::usage =
  "DGREMIndexSignature[] returns an Association describing the six DGREM index "<>
  "families (frozen spec \[Section]1.1).  DGREMIndexSignature[name] returns the "<>
  "record <|\"Letters\"->, \"Range\"->{lo,hi}, \"Frame\"->, \"Metric\"->|> for the "<>
  "named family (one of \"Generic\", \"GenericOrthonormal\", \"Coordinate\", "<>
  "\"CoordinateSpatial\", \"Tetrad\", \"TetradSpatial\").";

DGREMLeviCivitaSymbol::usage =
  "DGREMLeviCivitaSymbol[rank] returns the Levi-Civita SYMBOL of the given rank "<>
  "as a dense numeric array of +1/-1/0 (NOT a tensor; carries no metric weight). "<>
  "This is \[Epsilon] in the frozen \[Epsilon]/\[CurlyEpsilon] separation (INV-2). Memoized.";

DGREMVolumeTensor::usage =
  "DGREMVolumeTensor[weight, rank:4] returns the (fully lowered) volume TENSOR "<>
  "\[CurlyEpsilon] = weight * \[Epsilon] of the given rank, where weight = Sqrt[-g] for the "<>
  "spacetime 4-form or Sqrt[\[Gamma]] for the spatial 3-form (frozen \[Section]4.1).  The "<>
  "weight is kept EXPLICIT so the symbol and the tensor are never silently mixed.";

DGREMEta::usage =
  "DGREMEta[] returns the orthonormal-frame metric \[Eta] = DiagonalMatrix[{-1,1,1,1}] "<>
  "used to raise/lower hatted (tetrad) spacetime indices (frozen \[Section]1.1).";

DGREMKronecker::usage =
  "DGREMKronecker[n] returns the n-dimensional Kronecker delta IdentityMatrix[n]. "<>
  "Spatial hatted indices raise/lower with DGREMKronecker[3] (frozen \[Section]1.1).";

DGREMRaise::usage =
  "DGREMRaise[tensor, slot, gUp] raises index 'slot' (1-based) of 'tensor' using the "<>
  "supplied UPPER metric gUp (one of g^{\[Mu]\[Nu]}, \[Eta], \[Delta], \[Gamma]^{ij}).  The metric is passed "<>
  "explicitly to keep the coordinate/tetrad family of the slot transparent (INV-1).";

DGREMLower::usage =
  "DGREMLower[tensor, slot, gDown] lowers index 'slot' (1-based) of 'tensor' using "<>
  "the supplied LOWER metric gDown (one of g_{\[Mu]\[Nu]}, \[Eta], \[Delta], \[Gamma]_{ij}).";

DGREMContract::usage =
  "DGREMContract[t1, t2, {s1, s2}] contracts slot s1 of t1 with slot s2 of t2 "<>
  "(1-based slot numbers within each tensor).  DGREMContract[{t1,t2,...}, slotPairs] "<>
  "contracts the tensor product over the given ABSOLUTE concatenated slot pairs "<>
  "(TensorContract semantics).  Family-aware naming is layered on top by callers; "<>
  "this routine never mixes the Levi-Civita symbol and tensor.";

DGREMObject::usage =
  "DGREMObject[type, payload] and DGREMObject[type, payload, meta] build the uniform "<>
  "tagged-Association DGREM object: the universal envelope keys \"Type\", \"Provenance\", "<>
  "\"Frame\", \"Validation\", \"CodeGenMeta\" (arch \[Section]4.1) joined with the object-specific "<>
  "'payload' keys.  'meta' (an Association) may supply any of the envelope values; "<>
  "missing ones default sensibly.";

DGREMObjectType::usage =
  "DGREMObjectType[obj] returns the \"Type\" tag of a DGREM object Association.";

DGREMProvenance::usage =
  "DGREMProvenance[obj] returns the \"Provenance\" sub-Association (Metric, Coordinates, "<>
  "Tetrad, Observer) recorded on a DGREM object (INV-4).";

DGREMValidateObject::usage =
  "DGREMValidateObject[obj] returns True if 'obj' carries the universal envelope keys, "<>
  "else a Failure.  DGREMValidateObject[obj, requiredKeys] additionally requires the "<>
  "listed payload keys to be present.";

DGREMCollectionLabel::usage =
  "DGREMCollectionLabel is the inert tag marking the NON-TENSORIAL hatted field label "<>
  "\[Alpha]\:0302 carried by u_a, t_a, T_a, \[Rho]_a, E,B,D,H (frozen \[Section]8.4, INV-3).  The covariant "<>
  "exterior derivative is forbidden from acting on a slot tagged this way.";

DGREMCollectionLabelQ::usage =
  "DGREMCollectionLabelQ[expr] returns True if 'expr' is tagged DGREMCollectionLabel.";

DGREMFailure::usage =
  "DGREMFailure[tag, message] and DGREMFailure[tag, message, data] build the uniform "<>
  "Failure object used across the framework (arch \[Section]3 error protocol).";

DGREMClearCache::usage =
  "DGREMClearCache[] clears the DGREMCore memoization cache.";

(* ------------------------------------------------------------------ *)
Begin["`Private`"];

DGREMCore$Version = "1.0.0 (Phase 1)";

(* ---- memoization harness ------------------------------------------ *)
$DGREMMemo = <||>;
SetAttributes[withMemo, HoldRest];
withMemo[key_, expr_] :=
  If[KeyExistsQ[$DGREMMemo, key], $DGREMMemo[key], $DGREMMemo[key] = expr];

DGREMClearCache[] := ($DGREMMemo = <||>;);

(* ---- uniform failure protocol ------------------------------------- *)
DGREMFailure[tag_String, msg_String, data_Association : <||>] :=
  Failure[tag, <|"MessageTemplate" -> msg, "MessageParameters" -> {}, "Data" -> data|>];

(* ---- index families (frozen spec 1.1) ----------------------------- *)
$DGREMIndexFamilies = <|
  "Generic" ->
     <|"Letters" -> "a,b,c,d,e", "Range" -> {0, 3}, "Frame" -> "Any",        "Metric" -> None|>,
  "GenericOrthonormal" ->
     <|"Letters" -> "a\:0302,b\:0302,c\:0302,\[Lambda]\:0302", "Range" -> {0, 3}, "Frame" -> "Tetrad", "Metric" -> "eta"|>,
  "Coordinate" ->
     <|"Letters" -> "\[Alpha],\[Beta],\[Mu],\[Nu]", "Range" -> {0, 3}, "Frame" -> "Coordinate", "Metric" -> "g"|>,
  "CoordinateSpatial" ->
     <|"Letters" -> "i,j,k,l", "Range" -> {1, 3}, "Frame" -> "Coordinate", "Metric" -> "gamma"|>,
  "Tetrad" ->
     <|"Letters" -> "\[Alpha]\:0302,\[Beta]\:0302,\[Gamma]\:0302", "Range" -> {0, 3}, "Frame" -> "Tetrad", "Metric" -> "eta"|>,
  "TetradSpatial" ->
     <|"Letters" -> "i\:0302,j\:0302,k\:0302", "Range" -> {1, 3}, "Frame" -> "Tetrad", "Metric" -> "delta"|>
|>;

DGREMIndexSignature[] := $DGREMIndexFamilies;
DGREMIndexSignature[name_String] :=
  Lookup[$DGREMIndexFamilies, name,
    DGREMFailure["DGREMUnknownIndexFamily", "Unknown index family.", <|"Name" -> name|>]];

(* ---- Levi-Civita symbol and volume tensor (INV-2) ----------------- *)
(* ORIENTATION (Phase-4 closure): the 4D Levi-Civita SYMBOL is fixed to the      *)
(* O22 orientation \[Epsilon]_{0123} = -1 (O22 App. A: (A18)+(A20)+(A22) with     *)
(* \[Alpha] Sqrt[\[Gamma]] = Sqrt[-g] force [0123] = -1), NOT Mathematica's       *)
(* default +1.  This single rank-4 knob flips \[Star]F, B=\[Star]F.n, the         *)
(* geometric u/H, and the quarantined \[CapitalSigma]/GEM-B, so the constitutive  *)
(* D^{0\:0302} matches the geometric D^{0\:0302} natively (closes (77)/(78)/(117c)). *)
(* The rank-3 spatial symbol stays +1 (\[Epsilon]_{123}=+1, agreeing with O22     *)
(* (A22)/(A24)).  RANK 4 ONLY -- do not generalise to other ranks.                *)
DGREMLeviCivitaSymbol[4] :=
  withMemo[{"LC", 4}, -Normal[LeviCivitaTensor[4]]];
DGREMLeviCivitaSymbol[rank_Integer?Positive] :=
  withMemo[{"LC", rank}, Normal[LeviCivitaTensor[rank]]];

DGREMVolumeTensor[weight_, rank_Integer : 4] :=
  weight * DGREMLeviCivitaSymbol[rank];

(* ---- frame-constant metrics --------------------------------------- *)
DGREMEta[] := DiagonalMatrix[{-1, 1, 1, 1}];
DGREMKronecker[n_Integer?Positive] := IdentityMatrix[n];

(* ---- raise / lower a single slot via an explicit metric ----------- *)
(* Contract the metric's 2nd slot with 'slot' of the tensor, then move    *)
(* the surviving metric slot back into position 'slot' so index order is  *)
(* preserved (symbolic transparency).                                     *)
raiseLowerSlot[t_, slot_Integer, metric_] :=
  Module[{r = ArrayDepth[t], c, perm},
    If[slot < 1 || slot > r,
      Return@DGREMFailure["DGREMBadSlot", "Slot index out of range.",
        <|"Slot" -> slot, "Rank" -> r|>]];
    c = TensorContract[TensorProduct[metric, t], {{2, 2 + slot}}];
    perm = Join[{slot}, Delete[Range[r], slot]];
    Transpose[c, perm]
  ];

DGREMRaise[t_?ArrayQ, slot_Integer, gUp_?MatrixQ]   := raiseLowerSlot[t, slot, gUp];
DGREMLower[t_?ArrayQ, slot_Integer, gDown_?MatrixQ] := raiseLowerSlot[t, slot, gDown];

(* ---- generic named contraction ------------------------------------ *)
DGREMContract[t1_?ArrayQ, t2_?ArrayQ, {s1_Integer, s2_Integer}] :=
  TensorContract[TensorProduct[t1, t2], {{s1, ArrayDepth[t1] + s2}}];

DGREMContract[tensors_List, slotPairs : {{_Integer, _Integer} ..}] :=
  TensorContract[TensorProduct @@ tensors, slotPairs];

(* ---- CollectionLabel (INV-3) -------------------------------------- *)
DGREMCollectionLabelQ[expr_] := MatchQ[expr, DGREMCollectionLabel[___]];

(* ---- object envelope (arch 4.1) ----------------------------------- *)
$DGREMEnvelopeKeys = {"Type", "Provenance", "Frame", "Validation", "CodeGenMeta"};

DGREMObject[type_, payload_Association] := DGREMObject[type, payload, <||>];
DGREMObject[type_, payload_Association, meta_Association] :=
  Join[
    <|"Type" -> type|>,
    payload,
    <|
      "Provenance"  -> Lookup[meta, "Provenance", <||>],
      "Frame"       -> Lookup[meta, "Frame", <||>],
      "Validation"  -> Lookup[meta, "Validation",
                          <|"Passed" -> True, "Residuals" -> <||>, "Checks" -> {}|>],
      "CodeGenMeta" -> Lookup[meta, "CodeGenMeta", <||>]
    |>
  ];

DGREMObjectType[obj_Association] := Lookup[obj, "Type", Missing["NoType"]];
DGREMProvenance[obj_Association] := Lookup[obj, "Provenance", <||>];

DGREMValidateObject[obj_Association, required_List : {}] :=
  Module[{missing},
    missing = Select[Join[$DGREMEnvelopeKeys, required], ! KeyExistsQ[obj, #] &];
    If[missing === {}, True,
      DGREMFailure["DGREMInvalidObject", "DGREM object is missing required keys.",
        <|"Missing" -> missing|>]]
  ];
DGREMValidateObject[_] :=
  DGREMFailure["DGREMInvalidObject", "Expected a DGREM object Association.", <||>];

End[];        (* `Private` *)
EndPackage[]; (* DGREMCore` *)
