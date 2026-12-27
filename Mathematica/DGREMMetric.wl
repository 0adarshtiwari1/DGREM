(* ::Package:: *)

(* :Title: DGREMMetric *)
(* :Context: DGREMMetric` *)
(* :Summary:
     Geometry-input module.  Owns the fundamental metric object
       g_{\[Mu]\[Nu]}, g^{\[Mu]\[Nu]}, Sqrt[-g],
     the coordinate-chart registry and a library of test and research spacetimes.
     It is independent of every DGREM field calculation.
     Dependencies: DGREMCore.
     [O22] = Olivares et al., Phys. Rev. D 105, 124038 (2022);
     [B25] = Boyeneni, Wu, Most, Phys. Rev. Lett. 135, 101401 (2025). *)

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
  "(one of \"Cartesian\", \"Spherical\", \"Isotropic\", \"BoyerLindquist\", \"PainleveGullstrand\", "<>
  "\"EFTime\", \"Doran\", \"IngoingKerrTime\", \"Static\", \"KerrSchildCartesian\", "<>
  "\"ProperCartesian\", \"QuasiIsotropic\", \"ProperRadial\").";

DGREMMetricList::usage =
  "DGREMMetricList[] returns the list of available {name, chart} library pairs.";

DGREMMetricInvariantCheck::usage =
  "DGREMMetricInvariantCheck[metric] returns an Association of the (potentially "<>
  "expensive) geometry-identity residuals for a metric object: g.g^{-1}-\[Delta], the "<>
  "metric signature, and the Sqrt[-g] consistency Sqrt[-Det[gDown]]-SqrtDetG.  "<>
  "Constructors do only cheap structural checks.";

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


(* ---- further charts ----------------------------------------------- *)
chartData["PainleveGullstrand"] := Append[chartData["Spherical"], "ChartName" -> "PainleveGullstrand"];
chartData["EFTime"]             := Append[chartData["Spherical"], "ChartName" -> "EFTime"];
chartData["Doran"]              := Append[chartData["Spherical"], "ChartName" -> "Doran"];
chartData["IngoingKerrTime"]    := Append[chartData["Spherical"], "ChartName" -> "IngoingKerrTime"];
chartData["Static"]             := Append[chartData["Spherical"], "ChartName" -> "Static"];
chartData["KerrSchildCartesian"] := Append[chartData["Cartesian"], "ChartName" -> "KerrSchildCartesian"];
chartData["ProperCartesian"]    := Append[chartData["Cartesian"], "ChartName" -> "ProperCartesian"];
chartData["QuasiIsotropic"] :=
  With[{t = gsym["t"], rb = gsym["rb"], th = gsym["theta"], ph = gsym["phi"]},
    <|"Symbols" -> {t, rb, th, ph},
      "Ranges" -> {t \[Element] Reals, rb > 0, 0 < th < Pi, 0 <= ph < 2 Pi},
      "Singularities" -> {rb -> 0, th -> 0, th -> Pi},
      "ChartName" -> "QuasiIsotropic"|>];
chartData["ProperRadial"] :=
  With[{t = gsym["t"], el = gsym["ell"], th = gsym["theta"], ph = gsym["phi"]},
    <|"Symbols" -> {t, el, th, ph},
      "Ranges" -> {t \[Element] Reals, el \[Element] Reals, 0 < th < Pi, 0 <= ph < 2 Pi},
      "Singularities" -> {th -> 0, th -> Pi},
      "ChartName" -> "ProperRadial"|>];

chartData[other_] :=
  DGREMFailure["DGREMUnknownChart", "Unknown coordinate chart.", <|"Name" -> other|>];

DGREMCoordinateSystem[name_String] :=
  Module[{d = chartData[name]},
    If[FailureQ[d], d,
      DGREMObject[DGREMCoordChart, d, <|"Frame" -> "Coordinate"|>]]];

(* ================================================================== *)
(*  Metric library                                                     *)
(*  Each builder returns the metric PAYLOAD (without the envelope).     *)
(*  Sqrt[-g] is supplied in closed form to avoid Det/Simplify noise.   *)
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
      "Assumptions" -> (at > 0 && x \[Element] Reals && y \[Element] Reals && z \[Element] Reals),
      "ChartName" -> "Cartesian",
      "Singularities" -> {at -> 0}|>];

(* -- flat FLRW / proper-Cartesian (PG-type) slicing ------------------ *)
(*  Same physical spacetime as FLRW/Cartesian, in proper coordinates    *)
(*  X^i = a(t) x^i_comoving.  Eulerian-observer = comoving, but now      *)
(*  alpha=1, beta^i = -H x^i (H=a'/a) != 0, flat spatial slices, sqrt-g=1.*)
metricPayload["FLRW", "ProperCartesian"] :=
  Module[{c = chartData["Cartesian"], t, x, y, z, at, H, r2},
    {t, x, y, z} = c["Symbols"];
    at = gsym["a"][t]; H = D[at, t]/at; r2 = x^2 + y^2 + z^2;
    <|"Coords" -> {t, x, y, z},
      "gDown" -> {{-(1 - H^2 r2), -H x, -H y, -H z},
                  {-H x, 1, 0, 0}, {-H y, 0, 1, 0}, {-H z, 0, 0, 1}},
      "gUp"   -> {{-1, -H x, -H y, -H z},
                  {-H x, 1 - H^2 x^2, -H^2 x y, -H^2 x z},
                  {-H y, -H^2 x y, 1 - H^2 y^2, -H^2 y z},
                  {-H z, -H^2 x z, -H^2 y z, 1 - H^2 z^2}},
      "SqrtDetG" -> 1,
      "Parameters" -> {gsym["a"]},
      "Assumptions" -> (at > 0 && x \[Element] Reals && y \[Element] Reals && z \[Element] Reals),
      "ChartName" -> "ProperCartesian",
      "Singularities" -> {at -> 0}|>];


(* ==================================================================== *)
(*  Further metrics.                                                     *)
(*  PG family:      alpha=1, beta^r=Sqrt[1-f], flat slices.             *)
(*  EFTime family:  Kerr-Schild spherical form (t=v-r slicing).  The    *)
(*                  null EF (v,r) chart has g^vv=0, hence no Eulerian   *)
(*                  lapse, and is not registered.                       *)
(* ==================================================================== *)

(* -- Schwarzschild / Painleve-Gullstrand (raindrop; Martel-Poisson) --- *)
metricPayload["Schwarzschild", "PainleveGullstrand"] :=
  Module[{c = chartData["PainleveGullstrand"], t, r, th, ph, M, P},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; P = 2 M/r;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - P), Sqrt[P], 0, 0}, {Sqrt[P], 1, 0, 0},
                  {0, 0, r^2, 0}, {0, 0, 0, r^2 Sin[th]^2}},
      "gUp"   -> {{-1, Sqrt[P], 0, 0}, {Sqrt[P], 1 - P, 0, 0},
                  {0, 0, 1/r^2, 0}, {0, 0, 0, 1/(r^2 Sin[th]^2)}},
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M},
      "Assumptions" -> (M > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "PainleveGullstrand",
      "Singularities" -> {r -> 0, th -> 0, th -> Pi}|>];

(* -- Schwarzschild / EF-time (KS spherical form; horizon-penetrating) - *)
metricPayload["Schwarzschild", "EFTime"] :=
  Module[{c = chartData["EFTime"], t, r, th, ph, M, P},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; P = 2 M/r;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - P), P, 0, 0}, {P, 1 + P, 0, 0},
                  {0, 0, r^2, 0}, {0, 0, 0, r^2 Sin[th]^2}},
      "gUp"   -> {{-(1 + P), P, 0, 0}, {P, 1 - P, 0, 0},
                  {0, 0, 1/r^2, 0}, {0, 0, 0, 1/(r^2 Sin[th]^2)}},
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M},
      "Assumptions" -> (M > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "EFTime",
      "Singularities" -> {r -> 0, th -> 0, th -> Pi}|>];

(* -- Reissner-Nordstrom / PG (Lin-Soo 0905.3244; domain 2Mr > Q^2) ---- *)
metricPayload["ReissnerNordstrom", "PainleveGullstrand"] :=
  Module[{c = chartData["PainleveGullstrand"], t, r, th, ph, M, Q, P},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; Q = gsym["Q"]; P = 2 M/r - Q^2/r^2;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - P), Sqrt[P], 0, 0}, {Sqrt[P], 1, 0, 0},
                  {0, 0, r^2, 0}, {0, 0, 0, r^2 Sin[th]^2}},
      "gUp"   -> {{-1, Sqrt[P], 0, 0}, {Sqrt[P], 1 - P, 0, 0},
                  {0, 0, 1/r^2, 0}, {0, 0, 0, 1/(r^2 Sin[th]^2)}},
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M, Q},
      "Assumptions" -> (M > 0 && Q > 0 && r > Q^2/(2 M) && 0 < th < Pi),
      "ChartName" -> "PainleveGullstrand",
      "Singularities" -> {r -> 0, r -> Q^2/(2 M), th -> 0, th -> Pi}|>];

(* -- Reissner-Nordstrom / EF-time ------------------------------------- *)
metricPayload["ReissnerNordstrom", "EFTime"] :=
  Module[{c = chartData["EFTime"], t, r, th, ph, M, Q, P},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; Q = gsym["Q"]; P = 2 M/r - Q^2/r^2;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - P), P, 0, 0}, {P, 1 + P, 0, 0},
                  {0, 0, r^2, 0}, {0, 0, 0, r^2 Sin[th]^2}},
      "gUp"   -> {{-(1 + P), P, 0, 0}, {P, 1 - P, 0, 0},
                  {0, 0, 1/r^2, 0}, {0, 0, 0, 1/(r^2 Sin[th]^2)}},
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M, Q},
      "Assumptions" -> (M > 0 && Q > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "EFTime",
      "Singularities" -> {r -> 0, th -> 0, th -> Pi}|>];

(* -- Kerr / Doran (raindrop, unit lapse; Doran gr-qc/9910099).          *)
(*    NOTE (lit.: Visser et al. 2210.11057): no flat-slice PG chart      *)
(*    exists for Kerr; Doran is the unit-lapse raindrop, slices curved. - *)
metricPayload["Kerr", "Doran"] :=
  Module[{c = chartData["Doran"], t, r, th, ph, M, a, Sig, R2, bf, s2},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; a = gsym["a"];
    Sig = r^2 + a^2 Cos[th]^2; R2 = r^2 + a^2; s2 = Sin[th]^2;
    bf = Sqrt[2 M r R2]/Sig;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-1 + Sig/R2 bf^2, Sig/R2 bf, 0, -Sig/R2 bf^2 a s2},
                  {Sig/R2 bf, Sig/R2, 0, -Sig/R2 bf a s2},
                  {0, 0, Sig, 0},
                  {-Sig/R2 bf^2 a s2, -Sig/R2 bf a s2, 0, R2 s2 + Sig/R2 bf^2 a^2 s2^2}},
      "gUp"   -> {{-1, Sqrt[2 M r R2]/Sig, 0, 0},
                  {Sqrt[2 M r R2]/Sig, (r^2 - 2 M r + a^2)/Sig, 0, Sqrt[2 M r] a/(Sqrt[R2] Sig)},
                  {0, 0, 1/Sig, 0},
                  {0, Sqrt[2 M r] a/(Sqrt[R2] Sig), 0, 1/(R2 s2)}},
      "SqrtDetG" -> Sig Sin[th],
      "Parameters" -> {M, a},
      "Assumptions" -> (M > 0 && a > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "Doran",
      "Singularities" -> {"Sigma=0" -> Sig, th -> 0, th -> Pi}|>];

(* -- Kerr / Ingoing-Kerr-time (t = v - r slicing; horizon-penetrating) - *)
metricPayload["Kerr", "IngoingKerrTime"] :=
  Module[{c = chartData["IngoingKerrTime"], t, r, th, ph, M, a, Sig, R2, H, s2},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; a = gsym["a"];
    Sig = r^2 + a^2 Cos[th]^2; R2 = r^2 + a^2; H = 2 M r/Sig; s2 = Sin[th]^2;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - H), H, 0, -a H s2},
                  {H, 1 + H, 0, -a (1 + H) s2},
                  {0, 0, Sig, 0},
                  {-a H s2, -a (1 + H) s2, 0, (R2 + a^2 H s2) s2}},
      "gUp"   -> {{-(1 + H), H, 0, 0},
                  {H, (R2 + a^2 H s2 - H^2 Sig)/((1 + H) Sig), 0, a/Sig},
                  {0, 0, 1/Sig, 0},
                  {0, a/Sig, 0, 1/(Sig s2)}},
      "SqrtDetG" -> Sig Sin[th],
      "Parameters" -> {M, a},
      "Assumptions" -> (M > 0 && a > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "IngoingKerrTime",
      "Singularities" -> {"Sigma=0" -> Sig, th -> 0, th -> Pi}|>];

(* -- Kerr / Quasi-isotropic (used in App. C of [B25]) ------------------ *)
metricPayload["Kerr", "QuasiIsotropic"] :=
  Module[{c = chartData["QuasiIsotropic"], t, rb, th, ph, M, a, r, Sig, Del, At, alsq, bp, s2},
    {t, rb, th, ph} = c["Symbols"]; M = gsym["M"]; a = gsym["a"];
    r = rb + M + (M^2 - a^2)/(4 rb);
    Sig = r^2 + a^2 Cos[th]^2; Del = r^2 - 2 M r + a^2;
    At = (r^2 + a^2)^2 - a^2 Del Sin[th]^2; s2 = Sin[th]^2;
    alsq = Sig Del/At; bp = -2 M a r/At;
    <|"Coords" -> {t, rb, th, ph},
      "gDown" -> {{-alsq + (At/Sig) s2 bp^2, 0, 0, (At/Sig) s2 bp},
                  {0, Sig/rb^2, 0, 0}, {0, 0, Sig, 0},
                  {(At/Sig) s2 bp, 0, 0, (At/Sig) s2}},
      "gUp"   -> {{-1/alsq, 0, 0, bp/alsq},
                  {0, rb^2/Sig, 0, 0}, {0, 0, 1/Sig, 0},
                  {bp/alsq, 0, 0, Sig/(At s2) - bp^2/alsq}},
      "SqrtDetG" -> Sqrt[alsq] Sqrt[(Sig/rb^2) Sig (At/Sig) s2],
      "Parameters" -> {M, a},
      "Assumptions" -> (M > 0 && a > 0 && M > a && rb > 0 && 0 < th < Pi),
      "ChartName" -> "QuasiIsotropic",
      "Singularities" -> {rb -> 0, th -> 0, th -> Pi}|>];

(* -- Kerr / Kerr-Schild Cartesian (horizon-penetrating) ---------------- *)
metricPayload["Kerr", "KerrSchildCartesian"] :=
  Module[{c = chartData["KerrSchildCartesian"], t, x, y, z, M, a, R2c, r2, rv, f, lx, ly, lz, lDown, lUp, eta, gD, gU},
    {t, x, y, z} = c["Symbols"]; M = gsym["M"]; a = gsym["a"];
    R2c = x^2 + y^2 + z^2;
    r2 = (R2c - a^2)/2 + Sqrt[(R2c - a^2)^2/4 + a^2 z^2]; rv = Sqrt[r2];
    f = 2 M rv^3/(r2^2 + a^2 z^2);
    lx = (rv x + a y)/(r2 + a^2); ly = (rv y - a x)/(r2 + a^2); lz = z/rv;
    lDown = {1, lx, ly, lz}; lUp = {-1, lx, ly, lz};
    eta = DiagonalMatrix[{-1, 1, 1, 1}];
    gD = Table[eta[[mu, nu]] + f lDown[[mu]] lDown[[nu]], {mu, 4}, {nu, 4}];
    gU = Table[eta[[mu, nu]] - f lUp[[mu]] lUp[[nu]], {mu, 4}, {nu, 4}];
    <|"Coords" -> {t, x, y, z},
      "gDown" -> gD, "gUp" -> gU,
      "SqrtDetG" -> 1,
      "Parameters" -> {M, a},
      "Assumptions" -> (M > 0 && a > 0 && x \[Element] Reals && y \[Element] Reals && z \[Element] Reals && R2c > a^2),
      "ChartName" -> "KerrSchildCartesian",
      "Singularities" -> {"RingSingularity" -> (r2 + a^2 z^2)}|>];

(* -- Bardeen / static, PG, EF-time (f = 1 - 2 M r^2/(r^2+Qm^2)^(3/2)) -- *)
metricPayload["Bardeen", "Spherical"] :=
  Module[{c = chartData["Spherical"], t, r, th, ph, M, Qm, f},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; Qm = gsym["Qm"];
    f = 1 - 2 M r^2/(r^2 + Qm^2)^(3/2);
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-f, 1/f, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1/f, f, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M, Qm},
      "Assumptions" -> (M > 0 && Qm > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "Spherical",
      "Singularities" -> {th -> 0, th -> Pi}|>];
metricPayload["Bardeen", "PainleveGullstrand"] :=
  Module[{c = chartData["PainleveGullstrand"], t, r, th, ph, M, Qm, P},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; Qm = gsym["Qm"];
    P = 2 M r^2/(r^2 + Qm^2)^(3/2);
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - P), Sqrt[P], 0, 0}, {Sqrt[P], 1, 0, 0},
                  {0, 0, r^2, 0}, {0, 0, 0, r^2 Sin[th]^2}},
      "gUp"   -> {{-1, Sqrt[P], 0, 0}, {Sqrt[P], 1 - P, 0, 0},
                  {0, 0, 1/r^2, 0}, {0, 0, 0, 1/(r^2 Sin[th]^2)}},
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M, Qm},
      "Assumptions" -> (M > 0 && Qm > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "PainleveGullstrand",
      "Singularities" -> {th -> 0, th -> Pi}|>];
metricPayload["Bardeen", "EFTime"] :=
  Module[{c = chartData["EFTime"], t, r, th, ph, M, Qm, P},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; Qm = gsym["Qm"];
    P = 2 M r^2/(r^2 + Qm^2)^(3/2);
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - P), P, 0, 0}, {P, 1 + P, 0, 0},
                  {0, 0, r^2, 0}, {0, 0, 0, r^2 Sin[th]^2}},
      "gUp"   -> {{-(1 + P), P, 0, 0}, {P, 1 - P, 0, 0},
                  {0, 0, 1/r^2, 0}, {0, 0, 0, 1/(r^2 Sin[th]^2)}},
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M, Qm},
      "Assumptions" -> (M > 0 && Qm > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "EFTime",
      "Singularities" -> {th -> 0, th -> Pi}|>];

(* -- Bardeen / Cartesian (radial-stretch tetrad) ------------------------ *)
metricPayload["Bardeen", "Cartesian"] :=
  Module[{c = chartData["Cartesian"], t, x, y, z, M, Qm, r, f, gU, gD, Cinv},
    {t, x, y, z} = c["Symbols"]; M = gsym["M"]; Qm = gsym["Qm"];
    r = Sqrt[x^2 + y^2 + z^2];
    f = 1 - 2 M r^2/(r^2 + Qm^2)^(3/2); Cinv = f - 1;
    gU = ArrayFlatten[{{{{-1/f}}, ConstantArray[0, {1, 3}]},
          {ConstantArray[0, {3, 1}],
           IdentityMatrix[3] + Cinv Outer[Times, {x, y, z}, {x, y, z}]/r^2}}];
    gD = ArrayFlatten[{{{{-f}}, ConstantArray[0, {1, 3}]},
          {ConstantArray[0, {3, 1}],
           IdentityMatrix[3] + (1/f - 1) Outer[Times, {x, y, z}, {x, y, z}]/r^2}}];
    <|"Coords" -> {t, x, y, z},
      "gDown" -> gD, "gUp" -> gU,
      "SqrtDetG" -> 1,
      "Parameters" -> {M, Qm},
      "Assumptions" -> (M > 0 && Qm > 0 && x \[Element] Reals && y \[Element] Reals && z \[Element] Reals),
      "ChartName" -> "Cartesian",
      "Singularities" -> {}|>];

(* -- Hayward / static, PG, EF-time (f = 1 - 2 M r^2/(r^3 + 2 M l^2)) --- *)
metricPayload["Hayward", "Spherical"] :=
  Module[{c = chartData["Spherical"], t, r, th, ph, M, lp, f},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; lp = gsym["l"];
    f = 1 - 2 M r^2/(r^3 + 2 M lp^2);
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-f, 1/f, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1/f, f, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M, lp},
      "Assumptions" -> (M > 0 && lp > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "Spherical",
      "Singularities" -> {th -> 0, th -> Pi}|>];
metricPayload["Hayward", "PainleveGullstrand"] :=
  Module[{c = chartData["PainleveGullstrand"], t, r, th, ph, M, lp, P},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; lp = gsym["l"];
    P = 2 M r^2/(r^3 + 2 M lp^2);
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - P), Sqrt[P], 0, 0}, {Sqrt[P], 1, 0, 0},
                  {0, 0, r^2, 0}, {0, 0, 0, r^2 Sin[th]^2}},
      "gUp"   -> {{-1, Sqrt[P], 0, 0}, {Sqrt[P], 1 - P, 0, 0},
                  {0, 0, 1/r^2, 0}, {0, 0, 0, 1/(r^2 Sin[th]^2)}},
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M, lp},
      "Assumptions" -> (M > 0 && lp > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "PainleveGullstrand",
      "Singularities" -> {th -> 0, th -> Pi}|>];
metricPayload["Hayward", "EFTime"] :=
  Module[{c = chartData["EFTime"], t, r, th, ph, M, lp, P},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; lp = gsym["l"];
    P = 2 M r^2/(r^3 + 2 M lp^2);
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - P), P, 0, 0}, {P, 1 + P, 0, 0},
                  {0, 0, r^2, 0}, {0, 0, 0, r^2 Sin[th]^2}},
      "gUp"   -> {{-(1 + P), P, 0, 0}, {P, 1 - P, 0, 0},
                  {0, 0, 1/r^2, 0}, {0, 0, 0, 1/(r^2 Sin[th]^2)}},
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {M, lp},
      "Assumptions" -> (M > 0 && lp > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "EFTime",
      "Singularities" -> {th -> 0, th -> Pi}|>];

(* -- Bronnikov-Ellis wormhole: r-chart and proper-l chart -------------- *)
metricPayload["BronnikovEllis", "Spherical"] :=
  Module[{c = chartData["Spherical"], t, r, th, ph, b0, fr},
    {t, r, th, ph} = c["Symbols"]; b0 = gsym["b0"]; fr = 1 - b0^2/r^2;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-1, 1/fr, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1, fr, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> Sqrt[1/fr] r^2 Sin[th],
      "Parameters" -> {b0},
      "Assumptions" -> (b0 > 0 && r > b0 && 0 < th < Pi),
      "ChartName" -> "Spherical",
      "Singularities" -> {r -> b0, th -> 0, th -> Pi}|>];
metricPayload["BronnikovEllis", "ProperRadial"] :=
  Module[{c = chartData["ProperRadial"], t, el, th, ph, b0, R2},
    {t, el, th, ph} = c["Symbols"]; b0 = gsym["b0"]; R2 = el^2 + b0^2;
    <|"Coords" -> {t, el, th, ph},
      "gDown" -> DiagonalMatrix[{-1, 1, R2, R2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1, 1, 1/R2, 1/(R2 Sin[th]^2)}],
      "SqrtDetG" -> R2 Sin[th],
      "Parameters" -> {b0},
      "Assumptions" -> (b0 > 0 && el \[Element] Reals && 0 < th < Pi),
      "ChartName" -> "ProperRadial",
      "Singularities" -> {th -> 0, th -> Pi}|>];

(* -- Kar wormholes ------------------------------------------------------ *)
metricPayload["ZeroTidalSchwarzschild", "Spherical"] :=
  Module[{c = chartData["Spherical"], t, r, th, ph, M, fr},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"]; fr = 1 - 2 M/r;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-1, 1/fr, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1, fr, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> Sqrt[1/fr] r^2 Sin[th],
      "Parameters" -> {M},
      "Assumptions" -> (M > 0 && r > 2 M && 0 < th < Pi),
      "ChartName" -> "Spherical",
      "Singularities" -> {r -> 2 M, th -> 0, th -> Pi}|>];
metricPayload["KappaLambdaWormhole", "Spherical"] :=
  Module[{c = chartData["Spherical"], t, r, th, ph, M, kap, lam, fr, al},
    {t, r, th, ph} = c["Symbols"]; M = gsym["M"];
    kap = gsym["kappa"]; lam = gsym["lambda"];
    fr = 1 - 2 M/r; al = kap + lam Sqrt[fr];
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-al^2, 1/fr, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1/al^2, fr, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> al Sqrt[1/fr] r^2 Sin[th],
      "Parameters" -> {M, kap, lam},
      "Assumptions" -> (M > 0 && kap > 0 && lam > 0 && r > 2 M && 0 < th < Pi),
      "ChartName" -> "Spherical",
      "Singularities" -> {r -> 2 M, th -> 0, th -> Pi}|>];

(* -- Morris-Thorne template (function-valued Phi(r), b(r); MT 1988) ---- *)
metricPayload["MorrisThorne", "Spherical"] :=
  Module[{c = chartData["Spherical"], t, r, th, ph, Ph, bf},
    {t, r, th, ph} = c["Symbols"];
    Ph = gsym["Phi"][r]; bf = gsym["b"][r];
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-E^(2 Ph), 1/(1 - bf/r), r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-E^(-2 Ph), 1 - bf/r, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> E^Ph Sqrt[1/(1 - bf/r)] r^2 Sin[th],
      "Parameters" -> {gsym["Phi"], gsym["b"]},
      "Assumptions" -> (r > 0 && 0 < th < Pi),
      "ChartName" -> "Spherical",
      "Singularities" -> {"Throat b(r)=r" -> (r - bf), th -> 0, th -> Pi}|>];

(* -- de Sitter / Anti-de Sitter --------------------------------------- *)
metricPayload["DeSitter", "Static"] :=
  Module[{c = chartData["Static"], t, r, th, ph, L, f},
    {t, r, th, ph} = c["Symbols"]; L = gsym["L"]; f = 1 - r^2/L^2;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-f, 1/f, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1/f, f, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {L},
      "Assumptions" -> (L > 0 && 0 < r < L && 0 < th < Pi),
      "ChartName" -> "Static",
      "Singularities" -> {r -> L, th -> 0, th -> Pi}|>];
metricPayload["DeSitter", "PainleveGullstrand"] :=
  Module[{c = chartData["PainleveGullstrand"], t, r, th, ph, L},
    {t, r, th, ph} = c["Symbols"]; L = gsym["L"];
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> {{-(1 - r^2/L^2), r/L, 0, 0}, {r/L, 1, 0, 0},
                  {0, 0, r^2, 0}, {0, 0, 0, r^2 Sin[th]^2}},
      "gUp"   -> {{-1, r/L, 0, 0}, {r/L, 1 - r^2/L^2, 0, 0},
                  {0, 0, 1/r^2, 0}, {0, 0, 0, 1/(r^2 Sin[th]^2)}},
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {L},
      "Assumptions" -> (L > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "PainleveGullstrand",
      "Singularities" -> {th -> 0, th -> Pi}|>];
metricPayload["AntiDeSitter", "Static"] :=
  Module[{c = chartData["Static"], t, r, th, ph, L, f},
    {t, r, th, ph} = c["Symbols"]; L = gsym["L"]; f = 1 + r^2/L^2;
    <|"Coords" -> {t, r, th, ph},
      "gDown" -> DiagonalMatrix[{-f, 1/f, r^2, r^2 Sin[th]^2}],
      "gUp"   -> DiagonalMatrix[{-1/f, f, 1/r^2, 1/(r^2 Sin[th]^2)}],
      "SqrtDetG" -> r^2 Sin[th],
      "Parameters" -> {L},
      "Assumptions" -> (L > 0 && r > 0 && 0 < th < Pi),
      "ChartName" -> "Static",
      "Singularities" -> {th -> 0, th -> Pi}|>];

metricPayload[name_, chart_] :=
  DGREMFailure["DGREMUnknownMetric", "Unknown (metric, chart) pair.",
    <|"Name" -> name, "Chart" -> chart|>];

(* ---- library catalogue ------------------------------------------- *)
$DGREMMetricCatalogue = {
   {"Minkowski", "Cartesian"}, {"Minkowski", "Spherical"},
   {"Schwarzschild", "Spherical"}, {"Schwarzschild", "Isotropic"},
   {"Schwarzschild", "PainleveGullstrand"}, {"Schwarzschild", "EFTime"},
   {"ReissnerNordstrom", "Spherical"}, {"ReissnerNordstrom", "Isotropic"},
   {"ReissnerNordstrom", "PainleveGullstrand"}, {"ReissnerNordstrom", "EFTime"},
   {"Kerr", "BoyerLindquist"}, {"Kerr", "Doran"}, {"Kerr", "IngoingKerrTime"},
   {"Kerr", "QuasiIsotropic"}, {"Kerr", "KerrSchildCartesian"},
   {"Bardeen", "Spherical"}, {"Bardeen", "Cartesian"},
   {"Bardeen", "PainleveGullstrand"}, {"Bardeen", "EFTime"},
   {"Hayward", "Spherical"}, {"Hayward", "PainleveGullstrand"}, {"Hayward", "EFTime"},
   {"BronnikovEllis", "Spherical"}, {"BronnikovEllis", "ProperRadial"},
   {"ZeroTidalSchwarzschild", "Spherical"}, {"KappaLambdaWormhole", "Spherical"},
   {"MorrisThorne", "Spherical"},
   {"DeSitter", "Static"}, {"DeSitter", "PainleveGullstrand"},
   {"AntiDeSitter", "Static"},
   {"FLRW", "Cartesian"}, {"FLRW", "ProperCartesian"}};

DGREMMetricList[] := $DGREMMetricCatalogue;

(* ================================================================== *)
(*  Constructors                                                       *)
(* ================================================================== *)

(* light structural validation (cheap).  The expensive g.g^{-1}=\[Delta]        *)
(* identities are checked by DGREMMetricInvariantCheck.                   *)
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
(*  Consistency check (potentially expensive)                          *)
(* ================================================================== *)
DGREMMetricInvariantCheck[metric_Association] :=
  Module[{gD = metric["gDown"], gU = metric["gUp"], sdg = metric["SqrtDetG"],
          assum = Lookup[metric, "Assumptions", True], idRes, detRes, allZeroQ},
    (* assumption-aware zero test (structural === gives false negatives on   *)
    (* assumption-true-only zeros such as Sqrt[r^4 Sin[\[Theta]]^2]-r^2 Sin[\[Theta]]).  *)
    allZeroQ = Function[expr,
      Assuming[assum,
        (* Under unsatisfiable assumptions FullSimplify proves anything (1==0 -> True), *)
        (* so such a case returns False.                                                *)
        ! TrueQ[FullSimplify[1 == 0]] &&
        (And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}]))]];
    idRes = Simplify[gD . gU - IdentityMatrix[4], assum];
    detRes = Simplify[Sqrt[-Det[gD]] - sdg, assum];
    <|"InverseResidual" -> idRes,
      "InverseOK" -> allZeroQ[idRes],
      "SqrtDetGResidual" -> detRes,
      "SqrtDetGOK" -> allZeroQ[detRes],
      "SignatureNote" -> "mostly-plus (-,+,+,+) by construction"|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMMetric` *)
