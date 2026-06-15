(* ::Package:: *)

(* :Title: DGREMTetrad *)
(* :Context: DGREMTetrad` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Tetrad module (arch ::5.4).  Treats the tetrad
       A^{\[Alpha]\:0302}{}_\[Mu]  (and its inverse A^\[Mu]{}_{\[Alpha]\:0302})
     as a FIRST-CLASS object: the DGREM "vector potential" (frozen \[Section]5).  A metric
     never implies a unique tetrad (INV-6): the same (metric, foliation) admits
     many tetrad gauges, each a distinct observer/frame.  Every constructor
     populates the mandatory tetrad metadata (ClaudeInstructions \[Section]7).
     Conventions enforced (frozen \[Section]5):
       \[Eta]_{\[Alpha]\:0302\[Beta]\:0302} A^{\[Alpha]\:0302}{}_\[Mu] A^{\[Beta]\:0302}{}_\[Nu] = g_{\[Mu]\[Nu]};   A^{\[Alpha]\:0302}{}_\[Mu] A^\[Mu]{}_{\[Beta]\:0302} = \[Delta]^{\[Alpha]\:0302}{}_{\[Beta]\:0302};
       \[Delta]_{i\:0302j\:0302} A^{i\:0302}{}_i A^{j\:0302}{}_j = \[Gamma]_{ij};   Eulerian: A^{0\:0302}{}_\[Mu] = -n_\[Mu], A^\[Mu]{}_{0\:0302} = n^\[Mu];
       \[Alpha] Det[A^{i\:0302}{}_i] = Sqrt[-g].
   Dependencies: DGREMCore, DGREMMetric, DGREMFoliation.
   Phase: 1 (Geometry Core). *)

BeginPackage["DGREMTetrad`", {"DGREMCore`", "DGREMMetric`", "DGREMFoliation`"}];

DGREMTetradObject::usage =
  "DGREMTetradObject is the \"Type\" tag of a DGREM tetrad object (payload keys: "<>
  "\"ADown\" (A^{\[Alpha]\:0302}{}_\[Mu]), \"AUp\" (A^\[Mu]{}_{\[Alpha]\:0302}), \"SpatialBlock\" (A^{i\:0302}{}_i), \"Gauge\", "<>
  "\"ObserverInterpretation\", \"DomainOfValidity\", \"Regularity\", \"Limitations\", "<>
  "\"CoordinateCoverage\", \"PhysicalMotivation\", \"CoordinateSingularities\").";

DGREMTetrad::usage =
  "DGREMTetrad[metric, foliation, strategy] returns the DGREMTetradObject built by the "<>
  "named construction strategy: \"Natural\" (closed-form metric-adapted frame from the "<>
  "library), \"Eulerian\"/\"ADMAdapted\" (generic Cholesky construction adapted to the "<>
  "Eulerian normal), or \"Custom\" (user components via the option \"Components\"->A).  "<>
  "DGREMTetrad[metric, foliation] defaults to the \"Natural\" strategy.";

DGREMTetradInverse::usage =
  "DGREMTetradInverse[tetrad] returns the inverse tetrad A^\[Mu]{}_{\[Alpha]\:0302} (matrix indexed "<>
  "[\[Mu], \[Alpha]\:0302]) stored on the tetrad object.";

DGREMTetradList::usage =
  "DGREMTetradList[] returns <|\"Natural\"->{ {name,chart}, ... }, \"Generic\"->{...} |>: "<>
  "the library (metric, chart) pairs with a closed-form natural tetrad, plus the generic "<>
  "construction strategies.";

DGREMTetradMetadata::usage =
  "DGREMTetradMetadata[tetrad] returns the Association of tetrad metadata (observer "<>
  "interpretation, gauge, domain of validity, regularity, limitations, coordinate "<>
  "coverage, physical motivation, coordinate singularities).";

DGREMSpatialBlock::usage =
  "DGREMSpatialBlock[tetrad] returns the spatial 3x3 sub-block A^{i\:0302}{}_i (the DGREM "<>
  "vector-potential three-field).";

DGREMTetradInvariantCheck::usage =
  "DGREMTetradInvariantCheck[tetrad, metric, foliation] returns the (potentially "<>
  "expensive) tetrad identity residuals: orthonormality A^T \[Eta] A - g, inverse A.A^{-1}-\[Delta], "<>
  "spatial S^T S - \[Gamma], Eulerian-adaptation A^{0\:0302}{}_\[Mu]+n_\[Mu] and A^\[Mu]{}_{0\:0302}-n^\[Mu], and "<>
  "the determinant identity \[Alpha] Det[A^{i\:0302}{}_i] - Sqrt[-g].  Phase-1 verification gate.";

Begin["`Private`"];

gsym[s_String] := Symbol["Global`" <> s];

(* ================================================================== *)
(*  Closed-form natural tetrads  A^{\[Alpha]\:0302}{}_\[Mu]  (row = \[Alpha]\:0302, col = \[Mu])           *)
(*  Reproduced from the frozen reference (DGREM.py 'Tetrad' matrices).  *)
(* ================================================================== *)

naturalTetrad["Minkowski", "Cartesian"] := IdentityMatrix[4];

naturalTetrad["Minkowski", "Spherical"] :=
  With[{r = gsym["r"], th = gsym["theta"]},
    DiagonalMatrix[{1, 1, r, r Sin[th]}]];

naturalTetrad["Schwarzschild", "Spherical"] :=
  With[{r = gsym["r"], th = gsym["theta"], M = gsym["M"]},
    With[{al = Sqrt[1 - 2 M/r]},
      DiagonalMatrix[{al, 1/al, r, r Sin[th]}]]];

naturalTetrad["Schwarzschild", "Isotropic"] :=
  With[{x = gsym["x"], y = gsym["y"], z = gsym["z"], M = gsym["M"]},
    With[{rb = Sqrt[x^2 + y^2 + z^2]},
      With[{psi = 1 + M/(2 rb)},
        With[{al = (1 - M/(2 rb))/psi},
          DiagonalMatrix[{al, psi^2, psi^2, psi^2}]]]]];

naturalTetrad["ReissnerNordstrom", "Spherical"] :=
  With[{r = gsym["r"], th = gsym["theta"], M = gsym["M"], Q = gsym["Q"]},
    With[{al = Sqrt[1 - 2 M/r + Q^2/r^2]},
      DiagonalMatrix[{al, 1/al, r, r Sin[th]}]]];

naturalTetrad["ReissnerNordstrom", "Isotropic"] :=
  With[{x = gsym["x"], y = gsym["y"], z = gsym["z"], M = gsym["M"], Q = gsym["Q"]},
    With[{rb = Sqrt[x^2 + y^2 + z^2]},
      With[{H = 1 + M/rb + (M^2 - Q^2)/(4 rb^2)},
        With[{al = (1 - (M^2 - Q^2)/(4 rb^2))/H},
          DiagonalMatrix[{al, H, H, H}]]]]];

naturalTetrad["Kerr", "BoyerLindquist"] :=
  With[{r = gsym["r"], th = gsym["theta"], M = gsym["M"], a = gsym["a"]},
    Module[{Sig, Del, Aterm, al, betaphi, grr, gthth, gpp},
      Sig = r^2 + a^2 Cos[th]^2;
      Del = r^2 - 2 M r + a^2;
      Aterm = (r^2 + a^2)^2 - a^2 Del Sin[th]^2;
      al = Sqrt[Sig Del/Aterm];
      betaphi = -2 M a r/Aterm;
      grr = Sig/Del; gthth = Sig; gpp = (Aterm/Sig) Sin[th]^2;
      {{al, 0, 0, 0},
       {0, Sqrt[grr], 0, 0},
       {0, 0, Sqrt[gthth], 0},
       {betaphi Sqrt[gpp], 0, 0, Sqrt[gpp]}}]];

naturalTetrad["FLRW", "Cartesian"] :=
  With[{t = gsym["t"]},
    With[{at = gsym["a"][t]},
      DiagonalMatrix[{1, at, at, at}]]];

naturalTetrad[name_, chart_] :=
  DGREMFailure["DGREMNoNaturalTetrad",
    "No closed-form natural tetrad registered for this (metric, chart); "<>
    "use strategy \"ADMAdapted\" instead.", <|"Name" -> name, "Chart" -> chart|>];

$DGREMNaturalCatalogue = {
   {"Minkowski", "Cartesian"}, {"Minkowski", "Spherical"},
   {"Schwarzschild", "Spherical"}, {"Schwarzschild", "Isotropic"},
   {"ReissnerNordstrom", "Spherical"}, {"ReissnerNordstrom", "Isotropic"},
   {"Kerr", "BoyerLindquist"}, {"FLRW", "Cartesian"}};

DGREMTetradList[] :=
  <|"Natural" -> $DGREMNaturalCatalogue,
    "Generic" -> {"Eulerian", "ADMAdapted", "Custom"}|>;

(* ================================================================== *)
(*  Metadata (mandatory; ClaudeInstructions \[Section]7)                       *)
(* ================================================================== *)

naturalMeta[name_, chart_, sings_] :=
  <|"Gauge" -> "Natural (metric-adapted orthonormal coframe)",
    "ObserverInterpretation" ->
       "Static / metric-adapted Eulerian observer; A^{0\:0302}=-n aligns with the unit normal.",
    "DomainOfValidity" ->
       "Wherever the closed-form coframe is real and non-degenerate (outside horizons / throats).",
    "Regularity" ->
       "Smooth on the chart domain away from the listed coordinate singularities.",
    "Limitations" ->
       "Coordinate-singular at the listed loci; not horizon-penetrating for static charts.",
    "CoordinateCoverage" -> chart,
    "PhysicalMotivation" ->
       "Diagonal/closed-form frame reproducing the reference DGREM fields for "<>name<>".",
    "CoordinateSingularities" -> sings|>;

genericMeta[strategy_, sings_] :=
  <|"Gauge" -> strategy <> " (Cholesky spatial block; Eulerian normal)",
    "ObserverInterpretation" ->
       "Eulerian (zero-velocity normal) observer; spatial legs adapted to \[Gamma]_{ij}.",
    "DomainOfValidity" ->
       "Wherever \[Gamma]_{ij} is symbolically positive-definite (Cholesky succeeds).",
    "Regularity" ->
       "Inherits the regularity of the foliation; upper-triangular spatial gauge.",
    "Limitations" ->
       "Cholesky may not resolve a fully general off-diagonal symbolic \[Gamma]; "<>
       "spatial-rotation gauge fixed to upper-triangular form.",
    "CoordinateCoverage" -> "Inherited from the metric chart",
    "PhysicalMotivation" ->
       "Generic ADM-adapted frame; the DGREM 'square root' of the spatial metric.",
    "CoordinateSingularities" -> sings|>;

customMeta[sings_] :=
  <|"Gauge" -> "Custom (user-supplied components)",
    "ObserverInterpretation" -> "User-defined.",
    "DomainOfValidity" -> "User-asserted (orthonormality validated on request).",
    "Regularity" -> "User-asserted.",
    "Limitations" -> "Validity of metadata is the user's responsibility.",
    "CoordinateCoverage" -> "User-defined",
    "PhysicalMotivation" -> "User-supplied tetrad gauge.",
    "CoordinateSingularities" -> sings|>;

(* ================================================================== *)
(*  Assembly                                                           *)
(* ================================================================== *)

(* ------------------------------------------------------------------ *)
(*  Machine-readable tetrad domain-of-validity assumptions.            *)
(*  The natural/orthonormal tetrad is real and orthonormal only on a   *)
(*  STRONGER domain than the metric-level assumptions (e.g. outside a  *)
(*  horizon).  This derives that domain GENERICALLY from the tetrad's  *)
(*  own legs -- no metric-specific inequality is ever written here:    *)
(*    - the lapse leg squared is positive   (\[Alpha]^2 = A^{0\:0302}{}_t ^2 > 0),    *)
(*    - every nonzero spatial diagonal leg squared is positive.        *)
(*  Because Sqrt[x]^2 auto-reduces to x, each condition becomes the    *)
(*  reality/positivity statement of that leg's radicand, i.e. exactly  *)
(*  the machine-readable twin of the "DomainOfValidity" prose metadata.*)
deriveTetradAssumptions[aDown_, spatialBlock_] :=
  Module[{lapse = aDown[[1, 1]], diag = DeleteCases[Diagonal[spatialBlock], 0]},
    And @@ Join[{lapse^2 > 0}, (#^2 > 0 &) /@ diag]
  ];

assembleTetrad[aDown_, meta_, strategy_, metric_, foliation_] :=
  Module[{aUp, spatialBlock, valid, prov, tetradAssum, metricAssum},
    aUp = Inverse[aDown];                      (* A^\[Mu]{}_{\[Alpha]\:0302} = (A^{\[Alpha]\:0302}{}_\[Mu])^{-1} *)
    spatialBlock = aDown[[2 ;; 4, 2 ;; 4]];    (* A^{i\:0302}{}_i *)
    tetradAssum = deriveTetradAssumptions[aDown, spatialBlock];
    metricAssum = Lookup[metric, "Assumptions", True];
    valid = <|"Passed" -> MatchQ[Dimensions[aDown], {4, 4}],
              "Residuals" -> <||>,
              "Checks" -> {"4x4 shape",
                           "orthonormality / inverse / det identities deferred to InvariantCheck"}|>;
    prov = Join[DGREMProvenance[foliation],
                <|"Tetrad" -> strategy|>];
    DGREMObject[DGREMTetradObject,
      Join[
        <|"ADown" -> aDown, "AUp" -> aUp, "SpatialBlock" -> spatialBlock,
          (* operative assumptions carried on the object so the verification *)
          (* layer is self-contained (machine-readable companion to the     *)
          (* DomainOfValidity / Limitations prose):                         *)
          "MetricAssumptions" -> metricAssum,
          "TetradAssumptions" -> tetradAssum|>,
        meta],
      <|"Provenance" -> prov,
        "Frame" -> <|"TetradSlot" -> "Tetrad", "CoordinateSlot" -> "Coordinate"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"Role" -> "PrimaryEvolvedVariable",
                           "SpatialBlock" -> "EvolvedTriad"|>|>]
  ];

chartSingularities[metric_] :=
  Lookup[metric["CoordChart"], "Singularities", {}];

(* ---- generic Cholesky (ADM-adapted) construction ------------------ *)
genericADMTetrad[metric_, foliation_] :=
  Module[{gammaDown, shiftUp, alpha, nDown, spatialBlock, shiftHat, aDown},
    gammaDown = foliation["GammaDown"];        (* 3x3 \[Gamma]_{ij} *)
    shiftUp   = foliation["Shift"];            (* \[Beta]^i, length 3 *)
    alpha     = foliation["Lapse"];
    nDown     = foliation["NDown"];            (* (-\[Alpha],0,0,0) *)
    (* spatial block: upper-triangular S with S^T.S = \[Gamma]  (=> \[Delta] S^T S = \[Gamma]) *)
    spatialBlock = CholeskyDecomposition[gammaDown];
    shiftHat = spatialBlock . shiftUp;         (* \[Beta]^{i\:0302} = A^{i\:0302}{}_i \[Beta]^i *)
    (* A^{0\:0302}{}_\[Mu] = -n_\[Mu] = (\[Alpha],0,0,0);  A^{i\:0302}{}_\[Mu] = (\[Beta]^{i\:0302}, A^{i\:0302}{}_i) *)
    aDown = Join[
      {{-nDown[[1]], -nDown[[2]], -nDown[[3]], -nDown[[4]]}},
      MapThread[Prepend, {spatialBlock, shiftHat}]];
    aDown
  ];

(* ================================================================== *)
(*  Public constructor                                                 *)
(* ================================================================== *)

Options[DGREMTetrad] = {"Components" -> Automatic};

DGREMTetrad[metric_Association, foliation_Association] :=
  DGREMTetrad[metric, foliation, "Natural"];

DGREMTetrad[metric_Association, foliation_Association, "Natural", opts : OptionsPattern[]] :=
  Module[{name, chart, aDown, sings},
    name = Lookup[DGREMProvenance[metric], "Metric", None];
    chart = Lookup[DGREMProvenance[metric], "Coordinates", None];
    aDown = naturalTetrad[name, chart];
    If[FailureQ[aDown], Return[aDown]];
    sings = chartSingularities[metric];
    assembleTetrad[aDown, naturalMeta[name, chart, sings], "Natural", metric, foliation]
  ];

DGREMTetrad[metric_Association, foliation_Association, strategy : ("Eulerian" | "ADMAdapted"),
            opts : OptionsPattern[]] :=
  Module[{aDown = genericADMTetrad[metric, foliation], sings = chartSingularities[metric]},
    assembleTetrad[aDown, genericMeta[strategy, sings], strategy, metric, foliation]
  ];

DGREMTetrad[metric_Association, foliation_Association, "Custom", opts : OptionsPattern[]] :=
  Module[{aDown = OptionValue["Components"], sings = chartSingularities[metric]},
    If[aDown === Automatic || ! MatchQ[Dimensions[aDown], {4, 4}],
      Return@DGREMFailure["DGREMBadCustomTetrad",
        "Custom strategy requires \"Components\"->A with a 4x4 tetrad A^{\[Alpha]\:0302}{}_\[Mu].",
        <|"Components" -> aDown|>]];
    assembleTetrad[aDown, customMeta[sings], "Custom", metric, foliation]
  ];

DGREMTetrad[_, _, strategy_, ___] :=
  DGREMFailure["DGREMUnknownTetradStrategy", "Unknown tetrad construction strategy.",
    <|"Strategy" -> strategy|>];

(* ---- accessors ---------------------------------------------------- *)
DGREMTetradInverse[tetrad_Association]  := tetrad["AUp"];
DGREMSpatialBlock[tetrad_Association]   := tetrad["SpatialBlock"];
DGREMTetradMetadata[tetrad_Association] :=
  KeyTake[tetrad, {"Gauge", "ObserverInterpretation", "DomainOfValidity", "Regularity",
                   "Limitations", "CoordinateCoverage", "PhysicalMotivation",
                   "CoordinateSingularities", "TetradAssumptions"}];

(* ---- verification-gate helper (potentially expensive) ------------- *)
DGREMTetradInvariantCheck[tetrad_Association, metric_Association, foliation_Association] :=
  Module[{aDown = tetrad["ADown"], aUp = tetrad["AUp"], S = tetrad["SpatialBlock"],
          eta = DGREMEta[], gD = metric["gDown"], gammaDown = foliation["GammaDown"],
          nDown = foliation["NDown"], nUp = foliation["NUp"], alpha = foliation["Lapse"],
          sdg = metric["SqrtDetG"],
          assum = And[Lookup[metric, "Assumptions", True],
                      Lookup[tetrad, "TetradAssumptions", True]],
          orthoRes, invRes, spatRes, euA0, euAm, detRes, allZeroQ},
    orthoRes = Simplify[Transpose[aDown] . eta . aDown - gD, assum];
    invRes   = Simplify[aDown . aUp - IdentityMatrix[4], assum];
    spatRes  = Simplify[Transpose[S] . S - gammaDown, assum];
    euA0     = Simplify[aDown[[1]] + nDown, assum];          (* A^{0\:0302}{}_\[Mu] = -n_\[Mu] *)
    euAm     = Simplify[aUp[[All, 1]] - nUp, assum];         (* A^\[Mu]{}_{0\:0302} = n^\[Mu] *)
    detRes   = Simplify[alpha Det[S] - sdg, assum];
    (* assumption-aware zero test: a residual entry counts as zero iff it    *)
    (* FullSimplifies to 0 UNDER the metric assumptions (e.g.                 *)
    (* Sqrt[1/(-2M+r)] Sqrt[-2M+r]-1 -> 0 for r>2M).  Structural === would    *)
    (* give a false negative on such assumption-true-only zeros.             *)
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    <|"OrthonormalityResidual" -> orthoRes,
      "InverseResidual" -> invRes,
      "SpatialResidual" -> spatRes,
      "EulerianNormalCovariantResidual" -> euA0,
      "EulerianNormalContravariantResidual" -> euAm,
      "DeterminantResidual" -> detRes,
      "AllZeroQ" -> allZeroQ[{orthoRes, invRes, spatRes, detRes}]|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMTetrad` *)
