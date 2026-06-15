(* ::Package:: *)

(* :Title: DGREMFoliation *)
(* :Context: DGREMFoliation` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     3+1 foliation / observer module (arch ::5.3).  Constructs the Eulerian
     observer and the 3+1 split that defines the projection frame against
     which every DGREM field is later projected.  Owns:
       n_\[Mu], n^\[Mu];  lapse \[Alpha] = (-g^{tt})^{-1/2}   [FROZEN \[Section]3.2, NOT -1/g^{tt}];
       shift \[Beta]^i;  spatial metric \[Gamma]_{ij} = g_{ij};  \[Gamma]^{ij};
       Sqrt[\[Gamma]] with the identity Sqrt[-g] = \[Alpha] Sqrt[\[Gamma]]  (frozen \[Section]3.3).
     The observer is a declared DGREM gauge freedom (INV-6): a metric never
     implies a unique observer.
   Dependencies: DGREMCore, DGREMMetric.
   Phase: 1 (Geometry Core). *)

BeginPackage["DGREMFoliation`", {"DGREMCore`", "DGREMMetric`"}];

DGREMFoliationObject::usage =
  "DGREMFoliationObject is the \"Type\" tag of a DGREM foliation object (payload "<>
  "keys: \"NDown\", \"NUp\", \"Lapse\", \"Shift\", \"GammaDown\", \"GammaUp\", "<>
  "\"ProjectorDown\", \"ProjectorUp\", \"SqrtGamma\", \"ObserverClass\").";

DGREMFoliation::usage =
  "DGREMFoliation[metric] returns the DGREMFoliationObject for the Eulerian observer "<>
  "of the given DGREMMetricObject (lapse \[Alpha]=(-g^{tt})^{-1/2}, shift \[Beta]^i, unit normal "<>
  "n^\[Mu], spatial metric \[Gamma]_{ij}, Sqrt[\[Gamma]]=Sqrt[-g]/\[Alpha]).  Option \"ObserverClass\" "<>
  "selects the observer (default \"Eulerian\").";

DGREMObserver::usage =
  "DGREMObserver[metric, class] returns the foliation object for the named observer "<>
  "class.  Phase 1 supports \"Eulerian\" (the zero-velocity normal observer).";

DGREMLapse::usage          = "DGREMLapse[foliation] returns the lapse \[Alpha].";
DGREMShift::usage          = "DGREMShift[foliation] returns the shift 3-vector \[Beta]^i.";
DGREMSpatialMetric::usage  =
  "DGREMSpatialMetric[foliation] returns the 3x3 spatial metric \[Gamma]_{ij}.  "<>
  "DGREMSpatialMetric[foliation, \"Upper\"] returns \[Gamma]^{ij}.";
DGREMSqrtGamma::usage      = "DGREMSqrtGamma[foliation] returns Sqrt[\[Gamma]] = Sqrt[-g]/\[Alpha].";
DGREMNormal::usage         =
  "DGREMNormal[foliation] returns the unit normal {n_\[Mu], n^\[Mu]} as a pair of length-4 lists.";

DGREMFoliationInvariantCheck::usage =
  "DGREMFoliationInvariantCheck[foliation] returns the (potentially expensive) "<>
  "geometry-identity residuals: n.n+1 (normalization), Sqrt[-g]-\[Alpha] Sqrt[\[Gamma]], and "<>
  "the spatial-projector idempotency.  Phase-1 verification-gate helper.";

Begin["`Private`"];

(* core construction of the Eulerian foliation from a metric object *)
eulerianFoliation[metric_Association] :=
  Module[{gD, gU, sdg, coords, alpha, nDown, nUp, shiftUp,
          projDown, projUp, gammaDown, gammaUp, sqrtGamma, valid, prov},
    gD = metric["gDown"]; gU = metric["gUp"];
    sdg = metric["SqrtDetG"]; coords = metric["Coords"];

    (* lapse: FROZEN \[Alpha] = (-g^{tt})^{-1/2}  (g^{tt} = gU[[1,1]]) *)
    alpha = 1/Sqrt[-gU[[1, 1]]];

    (* unit normal: n_\[Mu] = (-\[Alpha],0,0,0);  n^\[Mu] = g^{\[Mu]\[Nu]} n_\[Nu] *)
    nDown = {-alpha, 0, 0, 0};
    nUp = gU . nDown;

    (* shift: n^i = -\[Beta]^i/\[Alpha]  =>  \[Beta]^i = -\[Alpha] n^i *)
    shiftUp = -alpha nUp[[2 ;; 4]];

    (* spatial projector \[Gamma]_{\[Mu]\[Nu]} = g_{\[Mu]\[Nu]} + n_\[Mu] n_\[Nu];  \[Gamma]^{\[Mu]\[Nu]} = g^{\[Mu]\[Nu]} + n^\[Mu] n^\[Nu] *)
    projDown = gD + Outer[Times, nDown, nDown];
    projUp   = gU + Outer[Times, nUp, nUp];

    (* physical 3-metric = spatial block (n_i = 0 so \[Gamma]_{ij} = g_{ij}) *)
    gammaDown = projDown[[2 ;; 4, 2 ;; 4]];
    gammaUp   = projUp[[2 ;; 4, 2 ;; 4]];

    (* Sqrt[\[Gamma]] from the frozen identity Sqrt[-g] = \[Alpha] Sqrt[\[Gamma]] (avoids det noise) *)
    sqrtGamma = sdg/alpha;

    valid = <|"Passed" -> (Length[nDown] === 4 && Length[nUp] === 4),
              "Residuals" -> <||>,
              "Checks" -> {"normal length 4",
                           "n.n=-1 and Sqrt[-g]=\[Alpha] Sqrt[\[Gamma]] deferred to InvariantCheck"}|>;

    prov = Join[DGREMProvenance[metric],
                <|"Observer" -> "Eulerian"|>];

    DGREMObject[DGREMFoliationObject,
      <|"NDown" -> nDown, "NUp" -> nUp,
        "Lapse" -> alpha, "Shift" -> shiftUp,
        "GammaDown" -> gammaDown, "GammaUp" -> gammaUp,
        "ProjectorDown" -> projDown, "ProjectorUp" -> projUp,
        "SqrtGamma" -> sqrtGamma, "ObserverClass" -> "Eulerian",
        (* operative assumptions carried for a self-contained verification layer *)
        "MetricAssumptions" -> Lookup[metric, "Assumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"NormalSlot" -> "Coordinate", "SpatialMetric" -> "Coordinate"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"SqrtGamma" -> "EvolvedVariable",
                           "LapseShift" -> "GaugeVariables"|>|>]
  ];

Options[DGREMFoliation] = {"ObserverClass" -> "Eulerian"};

DGREMFoliation[metric_Association, opts : OptionsPattern[]] :=
  DGREMObserver[metric, OptionValue["ObserverClass"]];

DGREMObserver[metric_Association, "Eulerian"] := eulerianFoliation[metric];
DGREMObserver[metric_Association, class_] :=
  DGREMFailure["DGREMUnsupportedObserver",
    "Phase 1 supports only the \"Eulerian\" observer class.",
    <|"Requested" -> class|>];

(* ---- accessors ---------------------------------------------------- *)
DGREMLapse[fol_Association]         := fol["Lapse"];
DGREMShift[fol_Association]         := fol["Shift"];
DGREMSqrtGamma[fol_Association]     := fol["SqrtGamma"];
DGREMNormal[fol_Association]        := {fol["NDown"], fol["NUp"]};
DGREMSpatialMetric[fol_Association] := fol["GammaDown"];
DGREMSpatialMetric[fol_Association, "Lower"] := fol["GammaDown"];
DGREMSpatialMetric[fol_Association, "Upper"] := fol["GammaUp"];

(* ---- verification-gate helper (potentially expensive) ------------- *)
DGREMFoliationInvariantCheck[fol_Association] :=
  Module[{nDown = fol["NDown"], nUp = fol["NUp"],
          assum = Lookup[fol, "MetricAssumptions", True], mixedP, normRes, projRes, allZeroQ},
    (* assumption-aware zero test: an entry counts as zero iff it           *)
    (* FullSimplifies to 0 UNDER the operative assumptions (structural ===  *)
    (* gives false negatives on assumption-true-only zeros).                *)
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    normRes = Simplify[nDown . nUp + 1, assum];
    (* mixed spatial projector h^\[Mu]{}_\[Nu] = \[Delta]^\[Mu]{}_\[Nu] + n^\[Mu] n_\[Nu] is idempotent: h.h = h *)
    mixedP = IdentityMatrix[4] + Outer[Times, nUp, nDown];
    projRes = Simplify[mixedP . mixedP - mixedP, assum];
    <|"NormalizationResidual" -> normRes,       (* should be 0:  n.n = -1 *)
      "NormalizationOK" -> allZeroQ[normRes],
      "LapseSqrtGammaNote" -> "Sqrt[\[Gamma]] defined as Sqrt[-g]/\[Alpha]; identity holds by construction",
      "ProjectorIdempotencyResidual" -> projRes,
      "ProjectorIdempotencyOK" -> allZeroQ[projRes]|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMFoliation` *)
