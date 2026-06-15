(* ::Package:: *)

(* :Title: DGREMMetric *)
(* :Context: DGREMMetric` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Geometry-input module (arch ::5.2).  Owns the fundamental metric object
       g_{\[Mu]\[Nu]}, g^{\[Mu]\[Nu]}, Sqrt[-g]
     and the coordinate-chart registry, and a library of verification /
     research spacetimes.  This module is DELIBERATELY independent of every
     DGREM field calculation (frozen Reference-Description: "the metric layer
     should remain independent from DGREM field calculations").
   Dependencies: DGREMCore.
   Phase: 1 (Geometry Core). *)

BeginPackage["DGREMMetric`", {"DGREMCore`"}];

(* ---- public type tags --------------------------------------------- *)
DGREMMetricObject::usage =
  "DGREMMetricObject is the \"Type\" tag of a DGREM metric object Association "<>
  "(payload keys: \"Coords\", \"gDown\", \"gUp\", \"SqrtDetG\", \"CoordChart\", "<>
  "\"Parameters\", \"Assumptions\").";

DGREMCoordChart::usage =
  "DGREMCoordChart is the \"Type\" tag of a DGREM coordinate-chart object "<>
  "(payload keys: \"Symbols\", \"Ranges\", \"Singularities\", \"ChartName\").";

(* ---- public API --------------------------------------------------- *)
DGREMMetric::usage =
  "DGREMMetric[name, chart] returns the library DGREMMetricObject for the named "<>
  "spacetime in the named coordinate chart, e.g. DGREMMetric[\"Schwarzschild\", "<>
  "\"Spherical\"].  Coordinate and parameter symbols are created in the Global` "<>
  "context.  Use DGREMMetricList[] to see the available (name, chart) pairs.";

DGREMMetricFromComponents::usage =
  "DGREMMetricFromComponents[g, coords] builds a DGREMMetricObject from an explicit "<>
  "4x4 metric matrix 'g' (assumed LOWER g_{\[Mu]\[Nu]}) and the coordinate symbol list "<>
  "'coords'.  Options: \"Variance\"->\"Lower\"|\"Upper\" (whether g is g_{\[Mu]\[Nu]} or g^{\[Mu]\[Nu]}, "<>
  "default \"Lower\"), \"SqrtDetG\"->expr (closed-form Sqrt[-g]; default Sqrt[-Det[g]]), "<>
  "\"Parameters\"->{...}, \"Assumptions\"->expr, \"ChartName\"->str, \"Singularities\"->{...}.";

DGREMCoordinateSystem::usage =
  "DGREMCoordinateSystem[name] returns the DGREMCoordChart object for the named chart "<>
  "(one of \"Cartesian\", \"Spherical\", \"Isotropic\", \"BoyerLindquist\").";

DGREMMetricList::usage =
  "DGREMMetricList[] returns the list of available {name, chart} library pairs.";

DGREMMetricInvariantCheck::usage =
  "DGREMMetricInvariantCheck[metric] returns an Association of the (potentially "<>
  "expensive) geometry-identity residuals for a metric object: g.g^{-1}-\[Delta], the "<>
  "metric signature, and the Sqrt[-g] consistency Sqrt[-Det[gDown]]-SqrtDetG.  This "<>
  "is the Phase-1 verification-gate helper; constructors do only cheap structural "<>
  "checks (arch ::3 validation strategy).";

Begin["`Private`"];

(* coordinate / parameter symbols live in Global` so the user can refer to them *)
gsym[s_String] := Symbol["Global`" <> s];

(* ================================================================== *)
(*  Coordinate charts                                                  *)
(* ================================================================== *)

chartData["Cartesian"] :=
  With[{t = gsym["t"], x = gsym["x"], y = gsym["y"], z = gsym["z"]},
    <|"Symbols" -> {t, x, y, z},
      "Ranges" -> {t \[Element] Reals, x \[Element] Reals, y \[Element] Reals, z \[Element] Reals},
      "Singularities" -> {},
      "ChartName" -> "Cartesian"|>];

chartData["Spherical"] :=
  With[{t = gsym["t"], r = gsym["r"], th = gsym["theta"], ph = gsym["phi"]},
    <|"Symbols" -> {t, r, th, ph},
      "Ranges" -> {t \[Element] Reals, r > 0, 0 < th < Pi, 0 <= ph < 2 Pi},
      "Singularities" -> {r -> 0, th -> 0, th -> Pi},
      "ChartName" -> "Spherical"|>];

chartData["Isotropic"] :=
  With[{t = gsym["t"], x = gsym["x"], y = gsym["y"], z = gsym["z"]},
    <|"Symbols" -> {t, x, y, z},
      "Ranges" -> {t \[Element] Reals, x \[Element] Reals, y \[Element] Reals, z \[Element] Reals},
      "Singularities" -> {Sqrt[x^2 + y^2 + z^2] -> 0},
      "ChartName" -> "Isotropic"|>];

chartData["BoyerLindquist"] :=
  With[{t = gsym["t"], r = gsym["r"], th = gsym["theta"], ph = gsym["phi"]},
    <|"Symbols" -> {t, r, th, ph},
      "Ranges" -> {t \[Element] Reals, r > 0, 0 < th < Pi, 0 <= ph < 2 Pi},
      "Singularities" -> {"Delta" -> 0, "Sigma" -> 0, th -> 0, th -> Pi},
      "ChartName" -> "BoyerLindquist"|>];

chartData[other_] :=
  DGREMFailure["DGREMUnknownChart", "Unknown coordinate chart.", <|"Name" -> other|>];

DGREMCoordinateSystem[name_String] :=
  Module[{d = chartData[name]},
    If[FailureQ[d], d,
      DGREMObject[DGREMCoordChart, d, <|"Frame" -> "Coordinate"|>]]];

(* ================================================================== *)
(*  Metric library                                                     *)
(*  Each builder returns the metric PAYLOAD (without the envelope).     *)
(*  Sqrt[-g] is supplied in closed form to avoid Det/Simplify noise     *)
(*  (frozen \[Section]3.3; arch ::5.2 "exact Sqrt[-g] providers").             *)
(* ================================================================== *)

(* -- Minkowski ----------------------------------------------------- *)
metricPayload["Minkowski", "Cartesian"] :=
  Module[{c = chartData["Cartesian"], coords},
    coords = c["Symbols"];
    <|"Coords" -> coords,
      "gDown" -> DiagonalMatrix[{-1, 1, 1, 1}],
      "gUp"   -> DiagonalMatrix[{-1, 1, 1, 1}],
      "SqrtDetG" -> 1,
      "Parameters" -> {},
      "Assumptions" -> True,
      "ChartName" -> "Cartesian",
      "Singularities" -> {}|>];

metricPayload["Minkowski", "Spherical"] :=
  Module[{c = chartData["Spherical"], t, r, th, ph},
    {t, r, th, ph} = c["Symbols"];
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-1, 1, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1, 1, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {},
      "Assumptions" -> (r > 0 && 0 < th < Pi),
      "ChartName" -> "Spherical",
      "Singularities" -> c["Singularities"]|>];

(* -- Schwarzschild -------------------------------------------------- *)
metricPayload["Schwarzschild", "Spherical"] :=
  Module[{c = chartData["Spherical"], t, r, th, ph, M, f},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"];
    f = 1 - 2 M/r;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-f, 1/f, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1/f, f, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M},
      "Assumptions" -> (M > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "Spherical",
      "Singularities" -> {r -> 0, r -> 2 M, th -> 0, th -> Pi}|>];

metricPayload["Schwarzschild", "Isotropic"] :=
  Module[{c = chartData["Isotropic"], t, x, y, z, M, rb, psi, al},
    {t, x, y, z} = c["Symbols"]; M = gsym["M"];
    rb = Sqrt[x^2 + y^2 + z^2];
    psi = 1 + M/(2 rb);
    al = (1 - M/(2 rb))/psi;
    <|"Coords" -> {t, x, y, z},
      "gDown" -> DiagonalMatrix[{-al^2, psi^4, psi^4, psi^4}],
      "gUp"   -> DiagonalMatrix[{-1/al^2, 1/psi^4, 1/psi^4, 1/psi^4}],
      "SqrtDetG" -> al psi^6,
      "Parameters" -> {M},
      "Assumptions" -> (M > 0 && x \[Element] Reals && y \[Element] Reals && z \[Element] Reals),
      "ChartName" -> "Isotropic",
      "Singularities" -> {rb -> 0, rb -> M/2}|>];

(* -- Reissner-Nordstrom -------------------------------------------- *)
metricPayload["ReissnerNordstrom", "Spherical"] :=
  Module[{c = chartData["Spherical"], t, r, th, ph, M, Q, f},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; Q = gsym["Q"];
    f = 1 - 2 M/r + Q^2/r^2;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-f, 1/f, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1/f, f, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M, Q},
      "Assumptions" -> (M > 0 && Q > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "Spherical",
      "Singularities" -> {r -> 0, th -> 0, th -> Pi}|>];

metricPayload["ReissnerNordstrom", "Isotropic"] :=
  Module[{c = chartData["Isotropic"], t, x, y, z, M, Q, rb, H, al},
    {t, x, y, z} = c["Symbols"]; M = gsym["M"]; Q = gsym["Q"];
    rb = Sqrt[x^2 + y^2 + z^2];
    H = 1 + M/rb + (M^2 - Q^2)/(4 rb^2);
    al = (1 - (M^2 - Q^2)/(4 rb^2))/H;
    <|"Coords" -> {t, x, y, z},
      "gDown" -> DiagonalMatrix[{-al^2, H^2, H^2, H^2}],
      "gUp"   -> DiagonalMatrix[{-1/al^2, 1/H^2, 1/H^2, 1/H^2}],
      "SqrtDetG" -> al H^3,
      "Parameters" -> {M, Q},
      "Assumptions" -> (M > 0 && Q > 0 && x \[Element] Reals && y \[Element] Reals && z \[Element] Reals),
      "ChartName" -> "Isotropic",
      "Singularities" -> {rb -> 0}|>];

(* -- Kerr (Boyer-Lindquist) ---------------------------------------- *)
metricPayload["Kerr", "BoyerLindquist"] :=
  Module[{c = chartData["BoyerLindquist"], t, r, th, ph, M, a,
          Sig, Del, Aterm, alsq, betaphi, grr, gthth, gpp},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; a = gsym["a"];
    Sig = r^2 + a^2 Cos[th]^2;
    Del = r^2 - 2 M r + a^2;
    Aterm = (r^2 + a^2)^2 - a^2 Del Sin[th]^2;
    alsq = Sig Del/Aterm;
    betaphi = -2 M a r/Aterm;
    grr = Sig/Del;
    gthth = Sig;
    gpp = (Aterm/Sig) Sin[th]^2;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {
         {-alsq + gpp betaphi^2, 0, 0, gpp betaphi},
         {0, grr, 0, 0},
         {0, 0, gthth, 0},
         {gpp betaphi, 0, 0, gpp}},
      "gUp" -> {
         {-1/alsq, 0, 0, betaphi/alsq},
         {0, 1/grr, 0, 0},
         {0, 0, 1/gthth, 0},
         {betaphi/alsq, 0, 0, 1/gpp - betaphi^2/alsq}},
      "SqrtDetG" -> Sig Sin[th],
      "Parameters" -> {M, a},
      "Assumptions" -> (M > 0 && a > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "BoyerLindquist",
      "Singularities" -> {"Delta=0" -> Del, "Sigma=0" -> Sig, th -> 0, th -> Pi}|>];

(* -- flat FLRW ------------------------------------------------------ *)
metricPayload["FLRW", "Cartesian"] :=
  Module[{c = chartData["Cartesian"], t, x, y, z, at},
    {t, x, y, z} = c["Symbols"];
    at = gsym["a"][t];      (* scale factor a(t) *)
    <|"Coords" -> {t, x, y, z},
      "gDown" -> DiagonalMatrix[{-1, at^2, at^2, at^2}],
      "gUp"   -> DiagonalMatrix[{-1, 1/at^2, 1/at^2, 1/at^2}],
      "SqrtDetG" -> at^3,
      "Parameters" -> {gsym["a"]},
      "Assumptions" -> (x \[Element] Reals && y \[Element] Reals && z \[Element] Reals),
      "ChartName" -> "Cartesian",
      "Singularities" -> {at -> 0}|>];

metricPayload[name_, chart_] :=
  DGREMFailure["DGREMUnknownMetric", "Unknown (metric, chart) pair.",
    <|"Name" -> name, "Chart" -> chart|>];

(* ---- library catalogue ------------------------------------------- *)
$DGREMMetricCatalogue = {
   {"Minkowski", "Cartesian"}, {"Minkowski", "Spherical"},
   {"Schwarzschild", "Spherical"}, {"Schwarzschild", "Isotropic"},
   {"ReissnerNordstrom", "Spherical"}, {"ReissnerNordstrom", "Isotropic"},
   {"Kerr", "BoyerLindquist"},
   {"FLRW", "Cartesian"}};

DGREMMetricList[] := $DGREMMetricCatalogue;

(* ================================================================== *)
(*  Constructors                                                       *)
(* ================================================================== *)

(* light structural validation (cheap; arch ::3).  Expensive g.g^{-1}=\[Delta]    *)
(* identities are deferred to DGREMMetricInvariantCheck / Phase-4 verify. *)
structuralMetricValidation[gDown_, gUp_] :=
  Module[{ok},
    ok = MatchQ[Dimensions[gDown], {4, 4}] && MatchQ[Dimensions[gUp], {4, 4}];
    <|"Passed" -> ok,
      "Residuals" -> <||>,
      "Checks" -> {"4x4 shape", "symmetry assumed by construction"}|>]

DGREMMetric[name_String, chart_String] :=
  DGREMMetric[name, chart] =     (* memoized *)
  Module[{p = metricPayload[name, chart], payload, valid},
    If[FailureQ[p], Return[p]];
    payload = <|
      "Coords" -> p["Coords"],
      "gDown" -> p["gDown"],
      "gUp" -> p["gUp"],
      "SqrtDetG" -> p["SqrtDetG"],
      "CoordChart" -> DGREMCoordinateSystem[p["ChartName"]],
      "Parameters" -> p["Parameters"],
      "Assumptions" -> p["Assumptions"]|>;
    valid = structuralMetricValidation[p["gDown"], p["gUp"]];
    DGREMObject[DGREMMetricObject, payload,
      <|"Provenance" -> <|"Metric" -> name, "Coordinates" -> p["ChartName"],
                          "Tetrad" -> None, "Observer" -> None|>,
        "Frame" -> <|"AllSlots" -> "Coordinate"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"Singularities" -> p["Singularities"],
                           "DensityWeight" -> "SqrtDetG"|>|>]
  ];

Options[DGREMMetricFromComponents] = {
   "Variance" -> "Lower", "SqrtDetG" -> Automatic,
   "Parameters" -> {}, "Assumptions" -> True,
   "ChartName" -> "Custom", "Singularities" -> {}};

DGREMMetricFromComponents[g_?MatrixQ, coords_List, opts : OptionsPattern[]] :=
  Module[{variance, gDown, gUp, sdg, valid},
    variance = OptionValue["Variance"];
    Which[
      variance === "Lower", gDown = g; gUp = Inverse[g],
      variance === "Upper", gUp = g;   gDown = Inverse[g],
      True, Return@DGREMFailure["DGREMBadVariance",
              "\"Variance\" must be \"Lower\" or \"Upper\".", <|"Variance" -> variance|>]];
    sdg = OptionValue["SqrtDetG"];
    If[sdg === Automatic, sdg = Sqrt[-Det[gDown]]];
    valid = structuralMetricValidation[gDown, gUp];
    DGREMObject[DGREMMetricObject,
      <|"Coords" -> coords, "gDown" -> gDown, "gUp" -> gUp, "SqrtDetG" -> sdg,
        "CoordChart" -> DGREMObject[DGREMCoordChart,
            <|"Symbols" -> coords, "Ranges" -> {}, "Singularities" -> OptionValue["Singularities"],
              "ChartName" -> OptionValue["ChartName"]|>, <|"Frame" -> "Coordinate"|>],
        "Parameters" -> OptionValue["Parameters"],
        "Assumptions" -> OptionValue["Assumptions"]|>,
      <|"Provenance" -> <|"Metric" -> "Custom", "Coordinates" -> OptionValue["ChartName"],
                          "Tetrad" -> None, "Observer" -> None|>,
        "Frame" -> <|"AllSlots" -> "Coordinate"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"Singularities" -> OptionValue["Singularities"],
                           "DensityWeight" -> "SqrtDetG"|>|>]
  ];

(* ================================================================== *)
(*  Verification-gate helper (potentially expensive)                   *)
(* ================================================================== *)
DGREMMetricInvariantCheck[metric_Association] :=
  Module[{gD = metric["gDown"], gU = metric["gUp"], sdg = metric["SqrtDetG"],
          assum = Lookup[metric, "Assumptions", True], idRes, detRes, allZeroQ},
    (* assumption-aware zero test (structural === gives false negatives on   *)
    (* assumption-true-only zeros such as Sqrt[r^4 Sin[\[Theta]]^2]-r^2 Sin[\[Theta]]).  *)
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    idRes = Simplify[gD . gU - IdentityMatrix[4], assum];
    detRes = Simplify[Sqrt[-Det[gD]] - sdg, assum];
    <|"InverseResidual" -> idRes,
      "InverseOK" -> allZeroQ[idRes],
      "SqrtDetGResidual" -> detRes,
      "SqrtDetGOK" -> allZeroQ[detRes],
      "SignatureNote" -> "mostly-plus (-,+,+,+) by construction"|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMMetric` *)
