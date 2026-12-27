(* ::Package:: *)

(* :Title: DGREMPlotKit *)
(* :Context: DGREMPlotKit` *)
(* :Summary:
     Headless plotting and analysis kit (public APIs of the other modules only).
     (A) Causal structure computed from the metric, per (spacetime, chart,
         parameters): horizons, throats, ergosurfaces, penetration class and
         classification of the centre.
     (B) Field maps on three slice planes, 3D scenes and radial profiles.

     PAGE MAP ("PageMap"): "Coordinate" (default) uses the chart's radial
     coordinate, (X,Z) = (r sin th, r cos th).  "Circumferential" uses the
     invariant radius Rc(r,th) = Sqrt[g_phph/sin^2 th], (X,Z) = (Rc sin th,
     Rc cos th); its Jacobian degenerates for Kerr, giving blank fields.
     Horizon overlays are the computed circumferential curves
     (DGREMHorizonCurve).  For Kerr they have equatorial radius
     (r+^2+a^2)/r+ = 2M and polar radius Sqrt[r+^2+a^2], the same in the
     Boyer-Lindquist, Doran and quasi-isotropic charts.
     PENETRATION: DGREMPenetrationClass returns Penetrating, ChartSingular,
     DoubleCover or Tangent from finiteness AND the sign change of the Killing
     Gram det2 = g_tt g_pp - g_tp^2 across the surface.
     CENTRE: DGREMCentreProbe computes the Kretschmann scalar K = R_abcd R^abcd
     numerically along an approach sequence.
     PLANES: "SlicePlane" -> "XZ" | "YZ" | "XY" (spherical charts: phi=0,
     phi=Pi/2 and equatorial planes; Cartesian charts: y=0, x=0 and z=0).

     Dependencies: DGREMCore, DGREMMetric, DGREMFoliation, DGREMTetrad.
     [O22] = Olivares et al., Phys. Rev. D 105, 124038 (2022);
     [B25] = Boyeneni, Wu, Most, Phys. Rev. Lett. 135, 101401 (2025). *)

BeginPackage["DGREMPlotKit`",
  {"DGREMCore`", "DGREMMetric`", "DGREMFoliation`", "DGREMTetrad`"}];

DGREMCausalStructure::usage =
  "DGREMCausalStructure[metric, params] returns <|\"Horizons\"->{r..}, \"Throats\"->{r..}, "<>
  "\"Ergosurface\"->(rFunction[theta]|None), \"RadialCoordinate\"->sym, \"HorizonsZ\"->{..}, "<>
  "\"Det2Slice\"->expr, \"ArealStationary\"->{r..}, \"Notes\"->...|> computed FROM the "<>
  "metric at the given parameter values.  Cartesian charts are scanned along the x- and "<>
  "z-axes.  Results are memoised per (case, params).";

DGREMPenetrationQ::usage =
  "DGREMPenetrationQ[metric, tetrad, rh, params] returns True iff every metric component, "<>
  "Sqrt[-g] and every tetrad leg is finite and real just inside and outside rh "<>
  "(numeric probe at rh(1 +- 1/50)).  Finiteness only; see DGREMPenetrationClass.";

DGREMPenetrationClass::usage =
  "DGREMPenetrationClass[metric, tetrad, rh, params] classifies the chart's relation to "<>
  "the causal surface at rh: \"Penetrating\" (finite AND the Killing-Gram det2 flips sign), "<>
  "\"ChartSingular\" (components/tetrad blow up), \"DoubleCover\" (finite, NO det2 flip, "<>
  "areal radius stationary: isotropic-type second sheet), \"Tangent\" (finite, no flip, "<>
  "e.g. degenerate horizons).";

DGREMCentreProbe::usage =
  "DGREMCentreProbe[metric, params] classifies the central/inner region by computing the "<>
  "Kretschmann scalar numerically (finite differences; no symbolic blow-up) along approach "<>
  "sequences: <|\"Class\"->\"RegularCore\"|\"CurvatureSingularity\"|\"Unknown\", "<>
  "\"LocusType\"->\"Central\"|\"Ring\"|\"None\", \"K0\"->value (if bounded), "<>
  "\"Samples\"->{{pt,K}..}, \"RingRadius\"->x (Cartesian ring charts)|None|>.  Memoised.";

DGREMHorizonCurve::usage =
  "DGREMHorizonCurve[metric, params, rh] returns the CLOSED page curve of the surface "<>
  "r = rh under the physical page map (X,Z) = (Rc sin th, Rc cos th), "<>
  "Rc = Sqrt[g_phph/sin^2 th].  This is what the slice overlays draw; its equatorial/"<>
  "polar radii are invariants (identical across charts of one spacetime).";

DGREMSliceMap::usage =
  "DGREMSliceMap[fieldBlock, rowLabel, metric, tetrad, params, opts] renders one quantity "<>
  "out-of-plane component as a diverging density mesh "<>
  "(symmetric scale over the VISIBLE region) + in-plane streamlines, on a physics-informed "<>
  "page map with computed causal overlays.  Options: \"GridLimit\"->8, \"Resolution\"->144, "<>
  "\"Row\"->Automatic, \"Export\"->None|path, \"Title\"->\"\", \"CausalStructure\"->Automatic, "<>
  "\"SlicePlane\"->\"XZ\"|\"YZ\"|\"XY\", \"PageMap\"->\"Coordinate\" (default)|\"Circumferential\".";

DGREMScalarPair::usage =
  "DGREMScalarPair[{s1, label1}, {s2, label2}, metric, tetrad, params, opts] renders two "<>
  "scalar fields side-by-side (the rho0/q0 panel grammar).  Same options as DGREMSliceMap.";

DGREMStressGrid::usage =
  "DGREMStressGrid[block3x3, name, metric, tetrad, params, opts] renders the 3x3 spatial "<>
  "stress grid under ONE global symmetric color scale.  Same options as DGREMSliceMap.";

DGREMRadialProfile::usage =
  "DGREMRadialProfile[exprs, labels, metric, params, opts] renders radial profiles "<>
  "(theta = Pi/2; Cartesian charts: along the x-axis) with realified values, computed "<>
  "feature markers, shaded non-stationary (det2>0) interval, and r->infinity asymptotics.";

DGREMLapseShiftProfile::usage =
  "DGREMLapseShiftProfile[metric, foliation, params, opts] plots alpha, the PHYSICAL "<>
  "shift norm |beta|_gamma = Sqrt[gamma_ij beta^i beta^j], and Sqrt[gamma] against the "<>
  "radial coordinate, realified, with horizons marked and the non-stationary interval "<>
  "shaded.  Option \"Range\"->Automatic|{rmin,rmax}, \"Export\"->None|path.";

DGREMSliceMap3D::usage =
  "DGREMSliceMap3D[fieldBlock, rowLabel, metric, tetrad, params, opts] renders the "<>
  "out-of-plane component of one quantity on ALL THREE planes (XZ, YZ, XY) in a single "<>
  "3D scene under one symmetric scale, together with the computed causal skeleton.  "<>
  "Options: \"GridLimit\"->8, \"Resolution\"->72, \"Row\"->Automatic, "<>
  "\"PageMap\"->\"Coordinate\" (default)|\"Circumferential\", \"Export\"->None|path, \"Title\"->\"\".";

DGREMCausal3D::usage =
  "DGREMCausal3D[metric, tetrad, params, opts] renders the computed causal skeleton in "<>
  "3D: horizon surfaces via the Smarr isometric embedding of the induced 2-metric "<>
  "(invariant-area self-checked; circumferential fallback where the embedding fails), "<>
  "ergosurface, throats, and the computed ring-singularity locus.  "<>
  "Returns Legended[Graphics3D[..], ..]; DGREMCausal3DData[metric, params] returns the "<>
  "underlying numbers (\"Area\", \"Embedded\", profiles) for testing.";

DGREMCausal3DData::usage =
  "DGREMCausal3DData[metric, params] returns <|\"Horizons\"-> {<|\"r\"->rh, \"Area\"->A, "<>
  "\"AreaEmbedded\"->Ae, \"Embedded\"->True|False, \"rho\"->.., \"z\"->..|>..}, "<>
  "\"RingRadius\"->..|> -- the computed 3D causal data (Smarr embedding profiles).";

DGREMActiveRow::usage =
  "DGREMActiveRow[block, params] returns the index (1..4) of the most active field-label "<>
  "row at the given parameter values (deterministic numeric sampling; no Simplify).";

DGREMPlotKitClearCache::usage =
  "DGREMPlotKitClearCache[] empties the memoised causal/overlay/centre-probe caches.";

Begin["`Private`"];

toRules[params_Association] := Normal[params];
toRules[params_List] := params;

(* numeric hygiene: complex-tolerant realification *)
realify[v_] := If[NumericQ[v] && Abs[Im[v]] <= 10^-8 (1 + Abs[v]) && Abs[v] < 10^12,
  Re[v], Indeterminate];
realQ[v_] := NumericQ[v] && Abs[Im[v]] <= 10^-8 (1 + Abs[v]) && Abs[v] < 10^12;

chartString[metric_] := ToString[Lookup[metric, "ChartName",
  Lookup[DGREMProvenance[metric], "Coordinates", ""]]];
(* chart type is STRUCTURAL, not name-based: a chart is spherical-type iff    *)
(* g_44 vanishes on the coord3 -> 0 axis (angular coordinate); Cartesian-     *)
(* named charts and isotropic-Cartesian charts (e.g. Schwarzschild/Isotropic, *)
(* coords t,x,y,z) go down the Cartesian branch.                              *)
$chartTypeCache = <||>;
cartesianQ[metric_] := Module[{key = Hash[{metric["gDown"], metric["Coords"],
    chartString[metric]}]},
  If[KeyExistsQ[$chartTypeCache, key], $chartTypeCache[key],
    $chartTypeCache[key] = cartesianQ0[metric]]];
cartesianQ0[metric_] := Module[{name = chartString[metric],
    coords = metric["Coords"], g44, vars, sub0, v0, v1},
  If[StringContainsQ[name, "Cartesian"], True,
    g44 = metric["gDown"][[4, 4]];
    vars = Union[Cases[g44, s_Symbol /; ! NumericQ[s] :> s, {-1}, Heads -> False]];
    sub0 = Thread[vars -> 1.31 + Range[Length[vars]]/17.];
    v1 = Quiet[N[g44 /. coords[[3]] -> 1.5707 /. sub0]];
    v0 = Quiet[N[g44 /. coords[[3]] -> 10^-7 /. sub0]];
    If[NumericQ[v0] && NumericQ[v1] && Abs[v1] > 10^-12,
      ! (Abs[v0] < 10^-6 Abs[v1]), False]]];
properQ[metric_]    := StringContainsQ[chartString[metric], "ProperRadial"];
spacetimeName[metric_] := Lookup[Quiet[Check[DGREMProvenance[metric],
  Lookup[metric, "Provenance", <||>]]], "Metric", ""];

caseKey[metric_, pr_] := Hash[{metric["gDown"], metric["Coords"],
  chartString[metric], Sort[ToString /@ pr]}];

$csCache = <||>; $ovCache = <||>; $ctCache = <||>;
DGREMPlotKitClearCache[] := ($csCache = <||>; $ovCache = <||>; $ctCache = <||>;);

(* ---------- (A) causal-structure detection ---------- *)

dedupe[l_List] := DeleteDuplicates[Sort[l], Abs[#1 - #2] < 10^-7 &];

nsolveReal[eq_, rsym_, rlo_] := Module[{sols},
  sols = TimeConstrained[Quiet[NSolve[{eq == 0, rlo < rsym < 10^3}, rsym, Reals]], 15, $Failed];
  If[! ListQ[sols] || sols === {}, {},
    dedupe[Select[N[rsym /. sols, 12], NumericQ[#] && Abs[Im[#]] < 10^-10 &]]]];

bracketRoots[eq_, rsym_, propQ_] := Module[{grid, vals, roots = {}},
  grid = If[propQ, Range[-50., 50., 0.25],
    Join[10^Range[-3., 0., 0.1], Range[1.25, 100., 0.25]]];
  vals = realify[Quiet[N[eq /. rsym -> #]]] & /@ grid;
  Do[If[NumericQ[vals[[k]]] && NumericQ[vals[[k + 1]]] &&
        vals[[k]] vals[[k + 1]] < 0,
      AppendTo[roots, rsym /. Quiet[FindRoot[eq,
        {rsym, grid[[k]], grid[[k + 1]]}, WorkingPrecision -> 20]]]],
    {k, Length[grid] - 1}];
  dedupe[Select[N[roots, 12], NumericQ]]];

templateQ[exprs_List, rsym_] := ! VectorQ[
  Quiet[N[(exprs /. rsym -> 37/10) /. {x_Symbol /; NumericQ[x] :> x}]], NumericQ];

DGREMCausalStructure[metric_Association, params_] := Module[{key, res},
  key = caseKey[metric, toRules[params]];
  If[KeyExistsQ[$csCache, key], $csCache[key],
    res = causalCore[metric, toRules[params]];
    If[Length[$csCache] > 64, $csCache = <||>];
    $csCache[key] = res; res]];

causalCore[metric_Association, pr_] :=
  Module[{coords, rsym, th, gU, gD, grr, gtt, det2, areal, propQ, rlo, cand,
          horizons, throats, ergo, arealStat, cartQ, grrZ, hz = {}},
    coords = metric["Coords"];
    cartQ = cartesianQ[metric]; propQ = properQ[metric];
    If[cartQ,
      (* -------- Cartesian branch: scan the x- and z-axes -------- *)
      rsym = coords[[2]];
      grr  = Together[metric["gUp"][[2, 2]] /. pr /. {coords[[3]] -> 0, coords[[4]] -> 0}];
      grrZ = Together[metric["gUp"][[4, 4]] /. pr /.
        {coords[[2]] -> 0, coords[[3]] -> 0, coords[[4]] -> rsym}];
      det2 = Together[(metric["gDown"][[1, 1]] metric["gDown"][[3, 3]] -
        metric["gDown"][[1, 3]]^2) /. pr /. {coords[[3]] -> 0, coords[[4]] -> 0}];
      If[templateQ[{grr, det2}, rsym],
        Return[<|"Horizons" -> {}, "Throats" -> {}, "Ergosurface" -> None,
          "HorizonsZ" -> {}, "RadialCoordinate" -> rsym, "Det2Slice" -> det2,
          "ArealStationary" -> {},
          "Notes" -> "symbolic template after params (free functions remain); supply concrete parameter functions for causal detection"|>]];
      cand = dedupe[Join[Replace[nsolveReal[Numerator[grr], rsym, 10^-6], $Failed -> {}],
        bracketRoots[Numerator[grr], rsym, False]]];
      horizons = Select[cand, realQ[Quiet[N[det2 /. rsym -> #]]] &&
        Quiet[Abs[N[det2 /. rsym -> #]]] < 10^-6 &];
      throats  = Complement[cand, horizons];
      hz = dedupe[Join[Replace[nsolveReal[Numerator[grrZ], rsym, 10^-6], $Failed -> {}],
        bracketRoots[Numerator[grrZ], rsym, False]]];
      (* areal-stationarity ALSO on Cartesian axes (isotropic-Cartesian charts *)
      (* have no g^xx root at the horizon): circumferential radius about the   *)
      (* z-axis is x Sqrt[g_yy] on the x-axis, z-partner z Sqrt[g_xx].  These  *)
      (* candidates are checked with det2 and admitted as HORIZONS only (a KS-type *)
      (* disk-edge stationary point with det2 != 0 is a chart artifact, not a  *)
      (* throat).                                                              *)
      Module[{arealX, arealZ, det2Z, candA, candAZ},
        arealX = rsym Sqrt[Together[metric["gDown"][[3, 3]] /. pr /.
          {coords[[3]] -> 0, coords[[4]] -> 0}]];
        arealZ = rsym Sqrt[Together[metric["gDown"][[2, 2]] /. pr /.
          {coords[[2]] -> 0, coords[[3]] -> 0, coords[[4]] -> rsym}]];
        det2Z = Together[(metric["gDown"][[1, 1]] metric["gDown"][[2, 2]] -
          metric["gDown"][[1, 2]]^2) /. pr /.
          {coords[[2]] -> 0, coords[[3]] -> 0, coords[[4]] -> rsym}];
        candA = dedupe[Join[
          Replace[nsolveReal[Numerator[Together[D[arealX, rsym]]], rsym, 10^-6],
            $Failed -> {}],
          bracketRoots[Numerator[Together[D[arealX, rsym]]], rsym, False]]];
        horizons = dedupe[Join[horizons,
          Select[candA, realQ[Quiet[N[det2 /. rsym -> #]]] &&
            Quiet[Abs[N[det2 /. rsym -> #]]] < 10^-6 &]]];
        candAZ = dedupe[Join[
          Replace[nsolveReal[Numerator[Together[D[arealZ, rsym]]], rsym, 10^-6],
            $Failed -> {}],
          bracketRoots[Numerator[Together[D[arealZ, rsym]]], rsym, False]]];
        hz = dedupe[Join[hz,
          Select[candAZ, realQ[Quiet[N[det2Z /. rsym -> #]]] &&
            Quiet[Abs[N[det2Z /. rsym -> #]]] < 10^-6 &]]];
        arealStat = candA];
      Return[<|"Horizons" -> horizons, "Throats" -> throats, "Ergosurface" -> None,
        "HorizonsZ" -> hz, "RadialCoordinate" -> rsym, "Det2Slice" -> det2,
        "ArealStationary" -> arealStat,
        "Notes" -> "Cartesian chart: x/z-axis scan (g^rr roots + det2-vetted areal-stationary points); horizon overlay = ellipse {X_h, Z_h}; ergosurface overlay available on spherical charts of the same spacetime"|>]];
    (* -------- spherical-type branch -------- *)
    rsym = coords[[2]]; th = coords[[3]];
    gU = metric["gUp"] /. pr; gD = metric["gDown"] /. pr;
    grr = Together[gU[[2, 2]] /. th -> Pi/2];
    gtt = gD[[1, 1]] /. th -> Pi/2;
    det2 = Together[(gD[[1, 1]] gD[[4, 4]] - gD[[1, 4]]^2) /. th -> Pi/2];
    areal = Sqrt[Together[gD[[3, 3]] /. th -> Pi/2]];
    If[templateQ[{grr, det2, areal}, rsym],
      Return[<|"Horizons" -> {}, "Throats" -> {}, "Ergosurface" -> None,
        "HorizonsZ" -> {}, "RadialCoordinate" -> rsym, "Det2Slice" -> det2,
        "ArealStationary" -> {},
        "Notes" -> "symbolic template after params (free functions remain); supply concrete parameter functions for causal detection"|>]];
    rlo = If[propQ, -10^3, 10^-6];
    cand = dedupe[Join[Replace[nsolveReal[Numerator[grr], rsym, rlo], $Failed -> {}],
      bracketRoots[Numerator[grr], rsym, propQ]]];
    (* areal-stationary points join the pool; NSolve AND bracket merged      *)
    (* (isotropic-type radical numerators can defeat NSolve alone).          *)
    arealStat = dedupe[Join[
      Replace[nsolveReal[Numerator[Together[D[areal, rsym]]], rsym, rlo], $Failed -> {}],
      bracketRoots[Numerator[Together[D[areal, rsym]]], rsym, propQ]]];
    cand = dedupe[Join[cand, arealStat]];
    cand = Select[cand, Module[{v = Quiet[N[{gtt, areal} /. rsym -> # + 10^-4]]},
      VectorQ[v, NumericQ] && Max[Abs[Im[v]]] < 10^-10 && Max[Abs[v]] < 10^12] &];
    horizons = Select[cand, realQ[Quiet[N[det2 /. rsym -> #]]] &&
      Quiet[Abs[N[det2 /. rsym -> #]]] < 10^-6 &];
    throats = Select[Complement[cand, horizons],
      Quiet[Abs[N[grr /. rsym -> #]]] < 10^-6 ||
      Quiet[Abs[N[D[areal, rsym] /. rsym -> #]]] < 10^-6 &];
    ergo = Module[{gttFull = gD[[1, 1]], sols, branches, vals, best},
      If[FreeQ[gttFull, th], None,
        sols = TimeConstrained[Quiet[Solve[gttFull == 0, rsym]], 10, {}];
        If[! ListQ[sols] || sols === {}, None,
          branches = DeleteDuplicates[rsym /. sols];
          vals = Quiet[N[branches /. th -> Pi/2.]];
          best = Position[vals, x_ /; NumericQ[x] && Abs[Im[x]] < 10^-10 && Re[x] > 0, {1}];
          If[best === {}, None,
            With[{expr = branches[[
                First[First[MaximalBy[best, N[Re[vals[[First[#]]]]] &]]]]]},
              Function[thv, expr /. th -> thv]]]]]];
    If[ergo =!= None && horizons =!= {} &&
       Quiet[Abs[N[ergo[Pi/2.]] - Max[horizons]]] < 10^-6, ergo = None];
    <|"Horizons" -> horizons, "Throats" -> throats, "Ergosurface" -> ergo,
      "HorizonsZ" -> horizons, "RadialCoordinate" -> rsym, "Det2Slice" -> det2,
      "ArealStationary" -> arealStat,
      "Notes" -> "computed: g^rr=0 roots + areal-stationary points, ALL classified by the Killing Gram det g_tt g_pp - g_tp^2; g_tt=0 ergosurface"|>
  ];

DGREMPenetrationQ[metric_Association, tetrad_Association, rh_?NumericQ, params_] :=
  Module[{pr = toRules[params], coords = metric["Coords"], rsym, probe, sub},
    rsym = coords[[2]];
    sub[rv_] := If[cartesianQ[metric],
      Join[pr, {rsym -> rv, coords[[3]] -> 0, coords[[4]] -> 0}],
      Join[pr, {rsym -> rv, coords[[3]] -> Pi/3, coords[[4]] -> 1/5}]];
    probe[rv_] := Module[{vals},
      vals = Flatten[{metric["gDown"] /. sub[rv], metric["SqrtDetG"] /. sub[rv],
                      tetrad["ADown"] /. sub[rv]}];
      AllTrue[N[vals], NumericQ[#] && Im[#] == 0 && Abs[#] < 10^12 &]];
    Quiet[TrueQ[probe[rh (1 - 1/50)] && probe[rh (1 + 1/50)]]]
  ];

(* penetration classification (finiteness + det2 sign flip) *)
DGREMPenetrationClass[metric_Association, tetrad_Association, rh_?NumericQ, params_] :=
  Module[{pr = toRules[params], cs, fin, det2, d2i, d2o, flip, dcQ},
    cs = DGREMCausalStructure[metric, params];
    fin = DGREMPenetrationQ[metric, tetrad, rh, params];
    det2 = cs["Det2Slice"];
    d2i = realify[Quiet[N[det2 /. cs["RadialCoordinate"] -> rh (1 - 1/50)]]];
    d2o = realify[Quiet[N[det2 /. cs["RadialCoordinate"] -> rh (1 + 1/50)]]];
    flip = NumericQ[d2i] && NumericQ[d2o] && d2i d2o < 0;
    dcQ = AnyTrue[Lookup[cs, "ArealStationary", {}], Abs[# - rh] < 10^-4 &];
    Which[! fin, "ChartSingular",
          flip, "Penetrating",
          dcQ, "DoubleCover",
          True, "Tangent"]
  ];

(* ---------- numeric Kretschmann centre probe ---------- *)
(* High-precision finite differences of gDown/gUp; K = R_abcd R^abcd.        *)
numGamma[gdF_, guF_, p_List, hs_List] := Module[{dg, gup = guF[p]},
  dg = Table[(gdF[ReplacePart[p, k -> p[[k]] + hs[[k]]]] -
              gdF[ReplacePart[p, k -> p[[k]] - hs[[k]]]])/(2 hs[[k]]), {k, 4}];
  Table[Sum[gup[[l, s]] (dg[[mu, s, nu]] + dg[[nu, s, mu]] - dg[[s, mu, nu]]), {s, 4}]/2,
    {l, 4}, {mu, 4}, {nu, 4}]];

numKretschmann[metric_Association, pr_List, p0_List] := Module[
  {coords = metric["Coords"], gdE, guE, gdF, guF, p, hs, Gam0, dGam, Rie,
   gdn, gup, Rd, R1, R2, R3, R4},
  gdE = metric["gDown"] /. pr; guE = metric["gUp"] /. pr;
  gdF = Function[q, N[gdE /. Thread[coords -> q], 30]];
  guF = Function[q, N[guE /. Thread[coords -> q], 30]];
  p = SetPrecision[p0, 40];
  hs = SetPrecision[Table[10^-4 Max[Abs[p[[k]]], 10^-3], {k, 4}], 40];
  Quiet[Check[
    Gam0 = numGamma[gdF, guF, p, hs];
    dGam = Table[(numGamma[gdF, guF, ReplacePart[p, k -> p[[k]] + hs[[k]]], hs] -
                  numGamma[gdF, guF, ReplacePart[p, k -> p[[k]] - hs[[k]]], hs])/(2 hs[[k]]),
      {k, 4}];
    Rie = Table[dGam[[k, l, mu, nu]] - dGam[[nu, l, mu, k]] +
        Sum[Gam0[[l, k, s]] Gam0[[s, mu, nu]] - Gam0[[l, nu, s]] Gam0[[s, mu, k]], {s, 4}],
      {l, 4}, {mu, 4}, {k, 4}, {nu, 4}];
    gdn = gdF[p]; gup = guF[p];
    Rd = Table[Sum[gdn[[a, l]] Rie[[l, mu, k, nu]], {l, 4}], {a, 4}, {mu, 4}, {k, 4}, {nu, 4}];
    R1 = Table[Sum[gup[[a, b]] Rd[[b, mu, k, nu]], {b, 4}], {a, 4}, {mu, 4}, {k, 4}, {nu, 4}];
    R2 = Table[Sum[gup[[mu, b]] R1[[a, b, k, nu]], {b, 4}], {a, 4}, {mu, 4}, {k, 4}, {nu, 4}];
    R3 = Table[Sum[gup[[k, b]] R2[[a, mu, b, nu]], {b, 4}], {a, 4}, {mu, 4}, {k, 4}, {nu, 4}];
    R4 = Table[Sum[gup[[nu, b]] R3[[a, mu, k, b]], {b, 4}], {a, 4}, {mu, 4}, {k, 4}, {nu, 4}];
    With[{v = N[Total[Flatten[Rd R4]]]},   (* NO magnitude cap: divergence is the signal *)
      If[NumericQ[v] && Abs[Im[v]] <= 10^-6 (1 + Abs[v]), Re[v], Indeterminate]],
    Indeterminate]]];

(* divergence = max growth along the approach (the innermost FD sample can   *)
(* collapse to 0. by catastrophic cancellation AFTER divergence is already    *)
(* witnessed -- test the max, not the last)                                   *)
divergentSeqQ[ks_List] := Module[{v = Select[ks, NumericQ]},
  Length[v] >= 2 && Max[Abs[v]] > 10^3 Max[Abs[First[v]], 10^-30] &&
    Max[Abs[v]] > 10^6];

DGREMCentreProbe[metric_Association, params_] := Module[{key, res},
  key = Hash[{caseKey[metric, toRules[params]], "centre"}];
  If[KeyExistsQ[$ctCache, key], $ctCache[key],
    res = centreCore[metric, toRules[params]];
    $ctCache[key] = res; res]];

centreCore[metric_Association, pr_] := Module[
  {coords = metric["Coords"], cartQ = cartesianQ[metric], rsym, seqC, seqR,
   ksC, ksR, cls, locus, k0 = None, ring = None, samples, testv},
  rsym = coords[[2]];
  testv = Quiet[N[Flatten[metric["gDown"] /. pr /.
    Thread[coords -> {0, 37/10, 11/10, 3/10}]]]];
  If[! VectorQ[testv, NumericQ],
    Return[<|"Class" -> "Unknown", "LocusType" -> "None", "K0" -> None,
      "Samples" -> {}, "RingRadius" -> None|>]];
  TimeConstrained[
    If[cartQ,
      (* central approach + ring located as the sharp K-peak on the z=const   *)
      (* slice (metric components can stay FINITE on the disk approach; the   *)
      (* Kretschmann peak is the correct observable)                          *)
      Module[{xs, kx, valid, pk, xpk, xs2, kx2, pk2},
        seqC = Table[{0, s, s/10, s/10}, {s, {1/10, 1/100, 1/1000}}];
        ksC = numKretschmann[metric, pr, N[#]] & /@ seqC;
        ksR = {};
        xs = Range[0.05, 3.0, 0.05];
        kx = numKretschmann[metric, pr, N[{0, #, 0, 1/100}]] & /@ xs;
        valid = Select[Transpose[{xs, kx}], NumericQ[#[[2]]] &];
        If[Length[valid] > 8,
          pk = MaximalBy[valid, Abs[#[[2]]] &][[1]];
          If[Abs[pk[[2]]] > 10^3 Median[Abs[valid[[All, 2]]]],
            xpk = pk[[1]];
            xs2 = xpk + Range[-0.04, 0.04, 0.008];
            kx2 = numKretschmann[metric, pr, N[{0, #, 0, 1/1000}]] & /@ xs2;
            pk2 = Select[Transpose[{xs2, kx2}], NumericQ[#[[2]]] &];
            If[pk2 =!= {}, xpk = MaximalBy[pk2, Abs[#[[2]]] &][[1, 1]]];
            seqR = Table[{0, xpk, 0, z}, {z, {1/10, 1/100, 1/1000}}];
            ksR = numKretschmann[metric, pr, N[#]] & /@ seqR;
            If[divergentSeqQ[ksR], ring = xpk]]];
        samples = Join[Transpose[{seqC, ksC}], If[ksR === {}, {},
          Transpose[{seqR, ksR}]]];
        Which[divergentSeqQ[ksC], (cls = "CurvatureSingularity"; locus = "Central"),
              ring =!= None, (cls = "CurvatureSingularity"; locus = "Ring"),
              AnyTrue[Join[ksC, ksR], NumericQ],
                (cls = "RegularCore"; locus = "None";
                 k0 = Last[Select[ksC, NumericQ]]),
              True, (cls = "Unknown"; locus = "None")]],
      (* spherical-type: approach r->0 on the equator AND off-equator *)
      Module[{th = coords[[3]], ph = coords[[4]]},
        seqC = Table[{0, s, N[Pi/2], 3/10}, {s, {1/10, 1/100, 1/1000}}];
        seqR = Table[{0, s, 12/10, 3/10}, {s, {1/10, 1/100, 1/1000}}];
        ksC = numKretschmann[metric, pr, N[#]] & /@ seqC;   (* equatorial *)
        ksR = numKretschmann[metric, pr, N[#]] & /@ seqR;   (* off-axis   *)
        samples = Join[Transpose[{seqC, ksC}], Transpose[{seqR, ksR}]];
        Which[divergentSeqQ[ksC] && divergentSeqQ[ksR],
                (cls = "CurvatureSingularity"; locus = "Central"),
              divergentSeqQ[ksC] && ! divergentSeqQ[ksR],
                (cls = "CurvatureSingularity"; locus = "Ring"),
              AnyTrue[Join[ksC, ksR], NumericQ],
                (cls = "RegularCore"; locus = "None";
                 k0 = Last[Select[ksC, NumericQ]]),
              True, (cls = "Unknown"; locus = "None")]]],
    300,
    (cls = "Unknown"; locus = "None"; samples = {})];
  <|"Class" -> cls, "LocusType" -> locus, "K0" -> k0,
    "Samples" -> samples, "RingRadius" -> ring|>];

(* ---------- (B) page map + rendering ---------- *)
$divCF = ColorData["ThermometerColors"];

DGREMActiveRow[block_, params_] :=
  Module[{pr = toRules[params], b, vars, seeds, score},
    b = block /. pr;
    vars = Union[Cases[b, s_Symbol /; ! NumericQ[s] :> s, {-1}, Heads -> False]];
    seeds = Table[Thread[vars -> N[13/10 + 3 s/10 + Range[Length[vars]]/7]], {s, 0, 2}];
    score = Table[Module[{vals = Quiet[N[b[[a]] /. sub]]},
        Total[Boole[realQ[#] && Abs[#] > 10^-10] & /@ Flatten[{vals}]]],
      {a, Length[b]}, {sub, seeds}];
    First[Ordering[Total[score, {2}], -1]]];

cmp2[e_, a_, b_] := With[{bb = N[e] + 0. I},
  Quiet[Compile[{{u, _Real}, {v, _Real}}, Evaluate[bb /. {a -> u, b -> v}],
    RuntimeAttributes -> {Listable}, Parallelization -> True,
    RuntimeOptions -> "Quality"]]];

(* page map; circumferential radius Rc = Sqrt[g_phph / sin^2 th] (invariant) *)
pageFns[metric_, pr_, pmap_] := Module[{coords = metric["Coords"], rsym, th, gD, RcE, XE, ZE},
  rsym = coords[[2]]; th = coords[[3]];
  gD = metric["gDown"] /. pr /. {coords[[1]] -> 0, coords[[4]] -> 0};
  RcE = If[pmap === "Coordinate", rsym^2, Together[gD[[4, 4]]/Sin[th]^2]];
  XE = Sqrt[RcE] Sin[th]; ZE = Sqrt[RcE] Cos[th];
  <|"X" -> cmp2[XE, rsym, th], "Z" -> cmp2[ZE, rsym, th],
    "dXdr" -> cmp2[D[XE, rsym], rsym, th], "dZdr" -> cmp2[D[ZE, rsym], rsym, th],
    "dXdth" -> cmp2[D[XE, th], rsym, th], "dZdth" -> cmp2[D[ZE, th], rsym, th],
    "RcEq" -> cmp2[Sqrt[RcE] /. th -> Pi/2, rsym, th]|>];

(* plane-aware compiled kernel *)
buildKernel[exprs_List, metric_, pr_, plane_] :=
  Module[{coords = metric["Coords"], body, fixes, va, vb},
    body = N[exprs /. pr] + 0. I;
    If[cartesianQ[metric],
      Switch[plane,
        "XZ", (fixes = {coords[[1]] -> 0., coords[[3]] -> 0.};
               {va, vb} = {coords[[2]], coords[[4]]}),
        "YZ", (fixes = {coords[[1]] -> 0., coords[[2]] -> 0.};
               {va, vb} = {coords[[3]], coords[[4]]}),
        "XY", (fixes = {coords[[1]] -> 0., coords[[4]] -> 0.};
               {va, vb} = {coords[[2]], coords[[3]]})],
      Switch[plane,
        "XZ", (fixes = {coords[[1]] -> 0., coords[[4]] -> 0.};
               {va, vb} = {coords[[2]], coords[[3]]}),
        "YZ", (fixes = {coords[[1]] -> 0., coords[[4]] -> N[Pi/2]};
               {va, vb} = {coords[[2]], coords[[3]]}),
        "XY", (fixes = {coords[[1]] -> 0., coords[[3]] -> N[Pi/2]};
               {va, vb} = {coords[[2]], coords[[4]]})]];
    body = body /. fixes;
    With[{A = va, B = vb, bb = body},
      Quiet[Compile[{{u, _Real}, {v, _Real}}, Evaluate[bb /. {A -> u, B -> v}],
        RuntimeAttributes -> {Listable}, Parallelization -> True,
        RuntimeOptions -> "Quality"]]]];

(* in-plane component indices, out-of-plane index and sign, axis labels *)
planeComps[cartQ_, plane_] := Which[
  ! cartQ && plane === "XZ", <|"In" -> {1, 2}, "Out" -> 3, "Sign" -> 1,
      "Axes" -> {"X (M)", "Z (M)"}, "OutLabel" -> "+\[Phi]\:0302 (= +Y)"|>,
  ! cartQ && plane === "YZ", <|"In" -> {1, 2}, "Out" -> 3, "Sign" -> -1,
      "Axes" -> {"Y (M)", "Z (M)"}, "OutLabel" -> "-\[Phi]\:0302 (= +X)"|>,
  ! cartQ && plane === "XY", <|"In" -> {1, 3}, "Out" -> 2, "Sign" -> -1,
      "Axes" -> {"X (M)", "Y (M)"}, "OutLabel" -> "-\[Theta]\:0302 (= +Z)"|>,
  cartQ && plane === "XZ", <|"In" -> {1, 3}, "Out" -> 2, "Sign" -> 1,
      "Axes" -> {"X (M)", "Z (M)"}, "OutLabel" -> "+y\:0302"|>,
  cartQ && plane === "YZ", <|"In" -> {2, 3}, "Out" -> 1, "Sign" -> 1,
      "Axes" -> {"Y (M)", "Z (M)"}, "OutLabel" -> "+x\:0302"|>,
  True, <|"In" -> {1, 2}, "Out" -> 3, "Sign" -> 1,
      "Axes" -> {"X (M)", "Y (M)"}, "OutLabel" -> "+z\:0302"|>];

(* ---------- overlay DATA (memoised; drawing is per-plane) ---------- *)
causalOverlays[metric_, tetrad_, params_] := Module[{key, res},
  key = caseKey[metric, toRules[params]];
  If[KeyExistsQ[$ovCache, key], $ovCache[key],
    res = overlayCore[metric, tetrad, params];
    If[Length[$ovCache] > 64, $ovCache = <||>];
    $ovCache[key] = res; res]];

overlayCore[metric_, tetrad_, params_] := Module[
  {cs = DGREMCausalStructure[metric, params], pr = toRules[params], hs, classes,
   maskR = 0, maskOut = Infinity, foldR = 0, notes = {}, centre, sibs, det2,
   rsym, d2i, maskZ = 0},
  hs = cs["Horizons"]; rsym = cs["RadialCoordinate"]; det2 = cs["Det2Slice"];
  classes = Association[Table[
    hs[[k]] -> DGREMPenetrationClass[metric, tetrad, hs[[k]], params], {k, Length[hs]}]];
  (* mask side: ChartSingular masks the NON-STATIONARY side (det2>0: BH interior;   *)
  (* det2<0 inside: dS-type => exterior).  DoubleCover always hides the FOLD side    *)
  (* (the inner second exterior sheet), never the true exterior.                     *)
  Do[Module[{rh = hs[[k]], cl = classes[hs[[k]]]},
      Which[
        cl === "DoubleCover",
          foldR = Max[foldR, rh];
          AppendTo[notes, "r=" <> ToString[N[rh, 4]] <>
            ": tangent double-cover surface (isotropic-type second exterior sheet hidden)"],
        cl === "ChartSingular",
          d2i = realify[Quiet[N[det2 /. rsym -> rh (1 - 1/50)]]];
          If[NumericQ[d2i] && d2i > 0,
            maskR = Max[maskR, 1.02 rh],                   (* interior masked *)
            maskOut = Min[maskOut, 0.98 rh]];              (* exterior masked *)
          AppendTo[notes, "r=" <> ToString[N[rh, 4]] <>
            ": chart-singular horizon; " <>
            If[NumericQ[d2i] && d2i > 0, "interior", "exterior"] <> " masked"]]],
    {k, Length[hs]}];
  (* A black hole with inner and outer horizons must not have its exterior masked by *)
  (* the inner one: keep only the OUTER interior mask.                              *)
  If[maskR > 0 && maskOut < Infinity && maskR >= 0.98 maskOut, maskOut = Infinity];
  If[foldR > 0, maskR = Max[maskR, 1.0005 foldR]];
  (* Cartesian ellipse mask needs the z-partner of the outer masked horizon *)
  Module[{hzs = Lookup[cs, "HorizonsZ", hs], pos},
    maskZ = maskR;
    If[maskR > 0 && cartesianQ[metric] && Length[hzs] === Length[hs],
      pos = Position[hs, rh_ /; Abs[1.02 rh - maskR] < 10^-8, {1}, 1];
      If[pos =!= {}, maskZ = 1.02 Abs[hzs[[First[Flatten[pos]]]]]]]];
  (* non-penetrating chart: name registered sibling charts of the SAME spacetime *)
  If[hs =!= {} && classes[Max[hs]] === "ChartSingular",
    sibs = Quiet[Check[Cases[DGREMMetricList[],
      {spacetimeName[metric], c_} /; c =!= chartString[metric] :> c], {}]];
    If[sibs =!= {}, AppendTo[notes,
      "penetrating sibling charts may show the interior: " <>
        StringRiffle[ToString /@ sibs, ", "]]]];
  (* centre classification (numeric Kretschmann) *)
  centre = DGREMCentreProbe[metric, params];
  Switch[centre["Class"],
    "RegularCore", AppendTo[notes, "centre: REGULAR core (numeric Kretschmann bounded, K0 ~ " <>
      ToString[If[NumericQ[centre["K0"]], N[centre["K0"], 4], centre["K0"]]] <> ")"],
    "CurvatureSingularity", AppendTo[notes, "centre: CURVATURE singularity (" <>
      ToString[centre["LocusType"]] <> "; numeric Kretschmann divergent)"],
    _, Null];
  <|"CS" -> cs, "Classes" -> classes, "MaskR" -> maskR, "MaskZ" -> maskZ,
    "MaskOut" -> maskOut, "FoldR" -> foldR, "Centre" -> centre, "Notes" -> notes|>];

resolveOverlays[metric_, tetrad_, params_, opt_] :=
  If[AssociationQ[opt] && KeyExistsQ[opt, "Classes"], opt,
    causalOverlays[metric, tetrad, params]];

(* page curve of the surface r = rh (public, testable) *)
DGREMHorizonCurve[metric_Association, params_, rh_?NumericQ] := Module[
  {pf = pageFns[metric, toRules[params], "Circumferential"], ths, xs, zs, right, left},
  ths = Range[0.004, N[Pi] - 0.004, N[Pi]/180];
  xs = realify /@ pf["X"][ConstantArray[N[rh], Length[ths]], ths];
  zs = realify /@ pf["Z"][ConstantArray[N[rh], Length[ths]], ths];
  right = Select[Transpose[{xs, zs}], VectorQ[#, NumericQ] &];
  left = {-#[[1]], #[[2]]} & /@ Reverse[right];
  Join[right, left]];

(* overlay graphics for a given plane *)
ovGraphics[ovd_, metric_, pr_, plane_, lim_] := Module[
  {cs = ovd["CS"], gr = {}, cartQ = cartesianQ[metric], pf, hs, hzs, curve,
   eqR, centre = ovd["Centre"]},
  hs = cs["Horizons"]; hzs = Lookup[cs, "HorizonsZ", hs];
  If[Length[hzs] =!= Length[hs], hzs = hs];
  If[cartQ,
    Do[Module[{xh = Abs[hs[[k]]], zh = Abs[hzs[[k]]], cl},
        cl = ovd["Classes"][hs[[k]]];
        curve = Switch[plane,
          "XY", Circle[{0, 0}, xh],
          _,    Circle[{0, 0}, {xh, zh}]];
        If[cl === "Penetrating" || cl === "Tangent",
          AppendTo[gr, {Black, Dashed, Thick, curve}],
          AppendTo[gr, {If[cl === "DoubleCover", GrayLevel[0.25], Black],
            Switch[plane, "XY", Disk[{0, 0}, 1.02 xh],
              _, Disk[{0, 0}, {1.02 xh, 1.02 zh}]]}]]],
      {k, Length[hs]}];
    If[centre["RingRadius"] =!= None && MatchQ[plane, "XY"],
      AppendTo[gr, {Red, Thick, Circle[{0, 0}, N[centre["RingRadius"]]]}]];
    If[centre["RingRadius"] =!= None && ! MatchQ[plane, "XY"],
      AppendTo[gr, {Red, PointSize[0.012],
        Point[{{N[centre["RingRadius"]], 0}, {-N[centre["RingRadius"]], 0}}]}]],
    (* spherical-type *)
    pf = pageFns[metric, pr, "Circumferential"];
    Do[Module[{rh = hs[[k]], cl = ovd["Classes"][hs[[k]]], pts},
        If[plane === "XY",
          eqR = realify[First[pf["RcEq"][{N[rh]}, {0.}]]];
          If[NumericQ[eqR],
            If[cl === "Penetrating" || cl === "Tangent",
              AppendTo[gr, {Black, Dashed, Thick, Circle[{0, 0}, eqR]}],
              AppendTo[gr, {If[cl === "DoubleCover", GrayLevel[0.25], Black],
                Disk[{0, 0}, 1.02 eqR]}]]],
          pts = DGREMHorizonCurve[metric, pr, rh];
          If[Length[pts] > 8,
            If[cl === "Penetrating" || cl === "Tangent",
              AppendTo[gr, {Black, Dashed, Thick, Line[Append[pts, First[pts]]]}],
              AppendTo[gr, {If[cl === "DoubleCover", GrayLevel[0.25], Black],
                Polygon[1.02 pts]}]]]]],
      {k, Length[hs]}];
    Do[Module[{pts},
        If[plane === "XY",
          eqR = realify[First[pf["RcEq"][{N[rt]}, {0.}]]];
          If[NumericQ[eqR], AppendTo[gr,
            {Gray, Dashing[{0.02, 0.02}], Thick, Circle[{0, 0}, eqR]}]],
          pts = DGREMHorizonCurve[metric, pr, rt];
          If[Length[pts] > 8, AppendTo[gr,
            {Gray, Dashing[{0.02, 0.02}], Thick, Line[Append[pts, First[pts]]]}]]]],
      {rt, Select[cs["Throats"], # > 0 &]}];
    If[cs["Ergosurface"] =!= None,
      If[plane === "XY",
        eqR = realify[First[pf["RcEq"][{N[cs["Ergosurface"][Pi/2.]]}, {0.}]]];
        If[NumericQ[eqR], AppendTo[gr, {Black, Dotted, Thick, Circle[{0, 0}, eqR]}]],
        Module[{ths = Range[0.02, N[Pi] - 0.02, N[Pi]/150], re, exs, ezs, ptsR},
          re = Quiet[N[cs["Ergosurface"] /@ ths]];
          exs = MapThread[If[NumericQ[realify[#1]], realify[
              First[pf["X"][{realify[#1]}, {#2}]]], Indeterminate] &, {re, ths}];
          ezs = MapThread[If[NumericQ[realify[#1]], realify[
              First[pf["Z"][{realify[#1]}, {#2}]]], Indeterminate] &, {re, ths}];
          ptsR = Select[Transpose[{exs, ezs}], VectorQ[#, NumericQ] &];
          If[Length[ptsR] > 8, AppendTo[gr, {Black, Dotted, Thick,
            Line[Join[ptsR, {-#[[1]], #[[2]]} & /@ Reverse[ptsR], {First[ptsR]}]]}]]]]];
    (* centre marker (only if the centre is visible) *)
    If[ovd["MaskR"] == 0 && centre["Class"] === "CurvatureSingularity",
      AppendTo[gr, {Red, PointSize[0.014], Point[{0, 0}]}]];
  ];
  gr];

(* ---------- mesh scene builder (shared by 2D and 3D) ---------- *)
planeScene[exprs_List, metric_, tetrad_, params_, plane_, pmap_, lim0_, res_, ovd_] :=
 Module[{pr = toRules[params], cartQ = cartesianQ[metric], kern, lim = N[lim0],
         n1, n2, us, vs, UU, VV, vals, PX, PZ, maskv, okv, pf = None, rcEqV},
  kern = buildKernel[exprs, metric, pr, plane];
  n1 = res; n2 = res;
  If[cartQ,
    us = Range[-lim, lim, 2 lim/(n1 - 1)]; vs = us;
    UU = Outer[#1 &, us, vs]; VV = Outer[#2 &, us, vs];
    vals = Map[realify, kern[UU, VV], {3}];
    PX = UU; PZ = VV;
    maskv = Table[Module[{x = UU[[i, j]], z = VV[[i, j]]},
        (ovd["MaskR"] == 0 ||
          Switch[plane, "XY", Sqrt[x^2 + z^2] > ovd["MaskR"],
            _, (x/Max[ovd["MaskR"], 10^-10])^2 +
               (z/Max[Lookup[ovd, "MaskZ", ovd["MaskR"]], 10^-10])^2 > 1])],
      {i, n1}, {j, n2}];
    okv = ConstantArray[True, {n1, n2}],
    (* spherical-type *)
    pf = pageFns[metric, pr, pmap];
    Module[{rlo = 10^-3, rhi, rsamp, rcs, hit},
      If[ovd["FoldR"] > 0, rlo = 1.0005 ovd["FoldR"]];
      rsamp = DeleteDuplicates[Join[10^Range[-3., 0., 0.1],
        Range[1.1, 40. lim, Max[0.2, lim/40.]]]];
      rcs = realify /@ pf["RcEq"][rsamp, ConstantArray[0., Length[rsamp]]];
      hit = Position[Transpose[{rsamp, rcs}],
        {rv_, cv_} /; NumericQ[cv] && cv >= 1.02 lim, {1}, 1];
      rhi = If[hit === {}, Max[rsamp],
        rsamp[[First[Flatten[hit]]]]];
      rhi = Min[Max[rhi, If[ovd["MaskOut"] < Infinity, 1.2 ovd["MaskOut"], rhi]], 40. lim];
      us = rlo + (rhi - rlo) Range[0., 1., 1./(n1 - 1)];
      vs = If[plane === "XY", 2. N[Pi] (Range[n2] - 1)/(n2 - 1),
        N[Pi] (Range[n2] - 0.5)/n2]];
    UU = Outer[#1 &, us, vs]; VV = Outer[#2 &, us, vs];
    vals = Map[realify, kern[UU, VV], {3}];
    If[plane === "XY",
      rcEqV = realify /@ pf["RcEq"][us, ConstantArray[0., n1]];
      PX = Table[If[NumericQ[rcEqV[[i]]], rcEqV[[i]] Cos[vs[[j]]], Indeterminate],
        {i, n1}, {j, n2}];
      PZ = Table[If[NumericQ[rcEqV[[i]]], rcEqV[[i]] Sin[vs[[j]]], Indeterminate],
        {i, n1}, {j, n2}],
      PX = Map[realify, pf["X"][UU, VV], {2}];
      PZ = Map[realify, pf["Z"][UU, VV], {2}]];
    maskv = Table[us[[i]] >= ovd["MaskR"] && us[[i]] <= ovd["MaskOut"],
      {i, n1}, {j, n2}];
    okv = Table[NumericQ[PX[[i, j]]] && NumericQ[PZ[[i, j]]] &&
        Abs[PX[[i, j]]] <= 1.25 lim && Abs[PZ[[i, j]]] <= 1.25 lim,
      {i, n1}, {j, n2}]];
  <|"UU" -> UU, "VV" -> VV, "Vals" -> vals, "PX" -> PX, "PZ" -> PZ,
    "Mask" -> maskv, "OK" -> okv, "N1" -> n1, "N2" -> n2, "Lim" -> lim,
    "CartQ" -> cartQ, "PF" -> pf, "US" -> us, "VS" -> vs, "Plane" -> plane|>];

visibleMaxScene[sc_, comp_] := Module[{vals = {}},
  Do[If[TrueQ[sc["Mask"][[i, j]]] && TrueQ[sc["OK"][[i, j]]] &&
      NumericQ[sc["Vals"][[i, j, comp]]],
      AppendTo[vals, Abs[sc["Vals"][[i, j, comp]]]]],
    {i, sc["N1"]}, {j, sc["N2"]}];
  (* 99th-percentile symmetric scale (not Max): central spikes no longer wash out the map *)
  If[vals === {}, 10^-30, Max[Quantile[Sort[vals], 0.99], 10^-30]]];

(* quad mesh with vertex colors; embed=Function[{x,z},{..}] lifts to 2D/3D pts *)
meshGraphics[sc_, comp_, m_, embed_, mirrorQ_] := Module[
  {n1 = sc["N1"], n2 = sc["N2"], flat, cols, quads = {}, idx, meshes = {}, sides},
  sides = If[mirrorQ, {1, -1}, {1}];
  Do[Module[{s = side},
      flat = Flatten[Table[embed[s sc["PX"][[i, j]] /. Indeterminate -> 0.,
          sc["PZ"][[i, j]] /. Indeterminate -> 0.], {i, n1}, {j, n2}], 1];
      cols = Flatten[Table[Module[{v = sc["Vals"][[i, j, comp]]},
          If[TrueQ[sc["Mask"][[i, j]]] && NumericQ[v],
            $divCF[Clip[(v + m)/(2 m), {0, 1}]], GrayLevel[0.93]]],
        {i, n1}, {j, n2}]];
      idx = Function[{i, j}, (i - 1) n2 + j];
      quads = Reap[Do[
          If[TrueQ[sc["OK"][[i, j]]] && TrueQ[sc["OK"][[i + 1, j]]] &&
             TrueQ[sc["OK"][[i, j + 1]]] && TrueQ[sc["OK"][[i + 1, j + 1]]] &&
             (TrueQ[sc["Mask"][[i, j]]] || TrueQ[sc["Mask"][[i + 1, j]]] ||
              TrueQ[sc["Mask"][[i, j + 1]]] || TrueQ[sc["Mask"][[i + 1, j + 1]]]),
            Sow[{idx[i, j], idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]}]],
          {i, n1 - 1}, {j, n2 - 1}]][[2]];
      quads = If[quads === {}, {}, First[quads]];
      If[quads =!= {},
        AppendTo[meshes, GraphicsComplex[flat,
          {EdgeForm[], Polygon[quads]}, VertexColors -> cols]]]],
    {side, sides}];
  meshes];

(* scattered streamline data on the page *)
streamData[sc_, c1_, c2_, mirrorQ_] := Module[
  {n1 = sc["N1"], n2 = sc["N2"], step, out = {}, pf = sc["PF"], cartQ = sc["CartQ"]},
  step = Max[1, Ceiling[n1/40]];
  Do[Module[{v1 = sc["Vals"][[i, j, c1]], v2 = sc["Vals"][[i, j, c2]],
             x = sc["PX"][[i, j]], z = sc["PZ"][[i, j]], e1, e2, vv},
      If[realQ[v1] && realQ[v2] && TrueQ[sc["Mask"][[i, j]]] && TrueQ[sc["OK"][[i, j]]],
        If[cartQ,
          vv = {v1, v2};
          AppendTo[out, {{x, z}, vv}],
          Module[{u = sc["UU"][[i, j]], w = sc["VV"][[i, j]]},
            If[pf =!= None && sc["Plane"] =!= "XY",
              (* meridional: page dirs from the map Jacobian *)
              e1 = {realify[First[pf["dXdr"][{u}, {w}]]],
                    realify[First[pf["dZdr"][{u}, {w}]]]};
              e2 = {realify[First[pf["dXdth"][{u}, {w}]]],
                    realify[First[pf["dZdth"][{u}, {w}]]]};
              If[VectorQ[e1, NumericQ] && VectorQ[e2, NumericQ] &&
                 Norm[e1] > 10^-12 && Norm[e2] > 10^-12,
                vv = v1 Normalize[e1] + v2 Normalize[e2];
                AppendTo[out, {{x, z}, vv}];
                If[mirrorQ, AppendTo[out, {{-x, z}, {-vv[[1]], vv[[2]]}}]]],
              (* equatorial: e_r radial, e_phi tangential *)
              Module[{ph = w},
                vv = v1 {Cos[ph], Sin[ph]} + v2 {-Sin[ph], Cos[ph]};
                AppendTo[out, {{x, z}, vv}]]]]]]],
    {i, 1, n1, step}, {j, 1, n2, step}];
  out];

legendFor[m_, label_] := BarLegend[{($divCF[Clip[(# + m)/(2 m), {0, 1}]] &), {-m, m}},
  LegendLabel -> label];

notesCaption[ovd_, extra_] := Module[{n = Join[ovd["Notes"], extra]},
  If[n === {}, Nothing,
    Style[StringRiffle[n, " | "], 9, Gray]]];

Options[DGREMSliceMap] = {"GridLimit" -> 8, "Resolution" -> 144,
  "Row" -> Automatic, "Export" -> None, "Title" -> "",
  "CausalStructure" -> Automatic, "SlicePlane" -> "XZ",
  (* "Coordinate" page map: X=r sin th, Z=r cos th.  The "Circumferential" map uses *)
  (* Rc=Sqrt[g_phph/sin^2 th], whose Jacobian degenerates for Kerr (blank fields). *)
  (* The horizon overlays are the computed curves of DGREMHorizonCurve.            *)
  "PageMap" -> "Coordinate"};

DGREMSliceMap[block_, rowLabel_String, metric_Association, tetrad_Association,
              params_, opts : OptionsPattern[]] :=
  Module[{row, lim = OptionValue["GridLimit"], res = OptionValue["Resolution"],
          plane = OptionValue["SlicePlane"], pmap = OptionValue["PageMap"],
          pr = toRules[params], ov, sc, pc, m, meshes, sdata, stream, gr, lbl,
          cartQ = cartesianQ[metric], mirrorQ},
    row = Replace[OptionValue["Row"], Automatic :> DGREMActiveRow[block, params]];
    ov = resolveOverlays[metric, tetrad, params, OptionValue["CausalStructure"]];
    pc = planeComps[cartQ, plane];
    mirrorQ = ! cartQ && plane =!= "XY";
    sc = planeScene[{block[[row, 1]], block[[row, 2]], block[[row, 3]]},
      metric, tetrad, params, plane, pmap, lim, res, ov];
    m = visibleMaxScene[sc, pc["Out"]];
    (* apply the out-of-plane orientation sign to the color data *)
    If[pc["Sign"] < 0,
      sc = Append[sc, "Vals" -> Map[If[NumericQ[#], -#, #] &, sc["Vals"], {3}]]];
    meshes = meshGraphics[sc, pc["Out"], m, Function[{x, z}, {x, z}], mirrorQ];
    sdata = streamData[sc, pc["In"][[1]], pc["In"][[2]], mirrorQ];
    stream = If[Length[sdata] < 8 ||
        Max[Abs[Flatten[sdata[[All, 2]]]]] < 10^-25, Graphics[{}],
      Quiet[Check[ListStreamPlot[sdata, StreamStyle -> Directive[Black, Thin],
        StreamPoints -> Fine], Graphics[{}]]]];
    gr = Show[Graphics[meshes], stream, Graphics[ovGraphics[ov, metric, pr, plane, lim]],
      Frame -> True, FrameLabel -> pc["Axes"],
      PlotRange -> {{-lim, lim}, {-lim, lim}}, AspectRatio -> 1,
      PlotLabel -> Style[OptionValue["Title"] <> "  [row " <> ToString[row] <>
        ", plane " <> plane <> ", out-of-plane " <> pc["OutLabel"] <> "]", Bold, 13],
      ImageSize -> 460];
    lbl = Column[{Legended[gr, legendFor[m, rowLabel <> " (out-of-plane)"]],
      notesCaption[ov, {"page map: " <> ToString[pmap]}]}];
    If[OptionValue["Export"] =!= None, Export[OptionValue["Export"], lbl]];
    lbl
  ];

Options[DGREMScalarPair] = Options[DGREMSliceMap];
DGREMScalarPair[{s1_, l1_String}, {s2_, l2_String}, metric_Association,
                tetrad_Association, params_, opts : OptionsPattern[]] :=
  Module[{lim = OptionValue["GridLimit"], res = OptionValue["Resolution"],
          plane = OptionValue["SlicePlane"], pmap = OptionValue["PageMap"],
          pr = toRules[params], ov, sc, one, cartQ = cartesianQ[metric], mirrorQ},
    ov = resolveOverlays[metric, tetrad, params, OptionValue["CausalStructure"]];
    mirrorQ = ! cartQ && plane =!= "XY";
    sc = planeScene[{s1, s2}, metric, tetrad, params, plane, pmap, lim, res, ov];
    one[k_, lab_] := Module[{m = visibleMaxScene[sc, k], meshes},
      meshes = meshGraphics[sc, k, m, Function[{x, z}, {x, z}], mirrorQ];
      Legended[Show[Graphics[meshes],
        Graphics[ovGraphics[ov, metric, pr, plane, lim]],
        Frame -> True, FrameLabel -> planeComps[cartQ, plane]["Axes"],
        PlotRange -> {{-lim, lim}, {-lim, lim}}, AspectRatio -> 1,
        PlotLabel -> Style[lab, Bold, 13], ImageSize -> 360],
        legendFor[m, lab]]];
    GraphicsRow[{one[1, l1], one[2, l2]}, Spacings -> 20]
  ];

Options[DGREMStressGrid] = Options[DGREMSliceMap];
DGREMStressGrid[block_, name_String, metric_Association, tetrad_Association,
                params_, opts : OptionsPattern[]] :=
  Module[{lim = OptionValue["GridLimit"], res = OptionValue["Resolution"],
          plane = OptionValue["SlicePlane"], pmap = OptionValue["PageMap"],
          pr = toRules[params], ov, sc, gmax, panels, cartQ = cartesianQ[metric],
          lab, mirrorQ},
    lab = If[cartQ, {"x", "y", "z"}, {"r", "\[Theta]", "\[Phi]"}];
    ov = resolveOverlays[metric, tetrad, params, OptionValue["CausalStructure"]];
    mirrorQ = ! cartQ && plane =!= "XY";
    sc = planeScene[Flatten[Table[block[[i, j]], {i, 3}, {j, 3}]],
      metric, tetrad, params, plane, pmap, lim, res, ov];
    gmax = Max[Table[visibleMaxScene[sc, k], {k, 9}]];
    panels = Table[Module[{meshes = meshGraphics[sc, 3 (i - 1) + j, gmax,
          Function[{x, z}, {x, z}], mirrorQ]},
        Show[Graphics[meshes], Graphics[ovGraphics[ov, metric, pr, plane, lim]],
          Frame -> True, PlotRange -> {{-lim, lim}, {-lim, lim}},
          PlotLabel -> Style[name <> "[" <> lab[[i]] <> lab[[j]] <> "]", 11],
          AspectRatio -> 1, ImageSize -> 220]],
      {i, 3}, {j, 3}];
    Column[{Style[name <> " spatial stress (one global scale \[PlusMinus]" <>
        ToString[N[gmax, 3]] <> ", plane " <> plane <> ")", Bold, 14],
      GraphicsGrid[panels], notesCaption[ov, {}]}]
  ];

(* ---------- radial profiles ---------- *)
nonStationaryIntervals[cs_, pr_, rmin_, rmax_] := Module[
  {rsym = cs["RadialCoordinate"], det2 = cs["Det2Slice"], rs, sg, ints = {}, a = None},
  rs = Range[N[rmin], N[rmax], N[rmax - rmin]/400];
  sg = Sign[realify[Quiet[N[det2 /. rsym -> #]]] /. Indeterminate -> 0.] & /@ rs;
  Do[If[sg[[k]] > 0 && a === None, a = rs[[k]]];
     If[sg[[k]] <= 0 && a =!= None, AppendTo[ints, {a, rs[[k]]}]; a = None],
    {k, Length[rs]}];
  If[a =!= None, AppendTo[ints, {a, N[rmax]}]];
  ints];

safeReFns[es_List, rsym_] := Table[Module[{f},
    With[{e = es[[k]], rs = rsym},
      f[rv_?NumericQ] := realify[Quiet[N[e /. rs -> rv]]]]; f],
  {k, Length[es]}];

profilePlot[es_List, labels_List, metric_, params_, rangeOpt_] := Module[
  {pr = toRules[params], coords = metric["Coords"], rsym, esS, cs, feats,
   rmin, rmax, fs, shade, notes},
  rsym = coords[[2]];
  esS = If[cartesianQ[metric],
    (es /. pr) /. {coords[[1]] -> 0, coords[[3]] -> 0, coords[[4]] -> 0},
    (es /. pr) /. {coords[[1]] -> 0, coords[[3]] -> Pi/2}];
  cs = DGREMCausalStructure[metric, params];
  feats = Select[Join[cs["Horizons"], cs["Throats"]], NumericQ];
  {rmin, rmax} = Replace[rangeOpt, Automatic :>
    {Max[10^-3, If[feats === {}, 10^-3, 0.15 Min[Select[Abs[feats], # > 0 &, 1] ~Append~ 1]]],
     Max[12, If[feats === {}, 12, 1.8 Max[Abs[feats]]]]}];
  fs = safeReFns[esS, rsym];
  shade = nonStationaryIntervals[cs, pr, rmin, rmax];
  notes = Quiet[Check[Row[{"r\[Rule]\[Infinity]: ",
      TraditionalForm[Normal[Series[esS[[1]], {rsym, Infinity, 3}]]]}], ""]];
  Column[{Quiet[Plot[Evaluate[Through[fs[rv]]], {rv, rmin, rmax},
     PlotLegends -> labels, Frame -> True, FrameLabel -> {"r (M)", "value"},
     GridLines -> {feats, None},
     GridLinesStyle -> Directive[Black, Dashed], PlotRange -> All,
     Prolog -> {Opacity[0.12], Pink,
       Rectangle[{#[[1]], -10^6}, {#[[2]], 10^6}] & /@ shade},
     ImageSize -> 520]],
    Style[Row[{notes,
      If[shade =!= {}, "   [shaded: non-stationary region, det2 > 0]", ""]}],
      Small, Gray]}]];

Options[DGREMRadialProfile] = {"Range" -> Automatic, "Export" -> None};
DGREMRadialProfile[exprs_List, labels_List, metric_Association, params_,
                   opts : OptionsPattern[]] :=
  Module[{out = profilePlot[exprs, labels, metric, params, OptionValue["Range"]]},
    If[OptionValue["Export"] =!= None, Export[OptionValue["Export"], out]];
    out];

(* lapse, physical shift norm and Sqrt[gamma] profiles *)
Options[DGREMLapseShiftProfile] = {"Range" -> Automatic, "Export" -> None};
DGREMLapseShiftProfile[metric_Association, fol_Association, params_,
                       opts : OptionsPattern[]] :=
  Module[{alpha, beta, gam, sq, betaPhys, out},
    alpha = fol["Lapse"]; beta = fol["Shift"]; gam = fol["GammaDown"];
    sq = fol["SqrtGamma"];
    betaPhys = Sqrt[beta . gam . beta];    (* PHYSICAL norm: gamma_ij b^i b^j *)
    out = profilePlot[{alpha, betaPhys, sq},
      {"\[Alpha]", "|\[Beta]|_\[Gamma] = Sqrt[\[Gamma]_ij \[Beta]^i \[Beta]^j]",
       "Sqrt[\[Gamma]]"}, metric, params, OptionValue["Range"]];
    If[OptionValue["Export"] =!= None, Export[OptionValue["Export"], out]];
    out];

(* ---------- 3D ---------- *)
smarrEmbed[metric_, pr_, rh_] := Module[
  {coords = metric["Coords"], rsym, th, gD, gpp, gthth, rhoE, drhoE, ths, rho,
   integ, emb, zs, areaInv, areaEmb, pf},
  rsym = coords[[2]]; th = coords[[3]];
  gD = metric["gDown"] /. pr /. {coords[[1]] -> 0, coords[[4]] -> 0};
  gpp = Together[gD[[4, 4]] /. rsym -> rh];
  gthth = Together[gD[[3, 3]] /. rsym -> rh];
  rhoE = Sqrt[gpp]; drhoE = D[rhoE, th];
  ths = Range[0.004, N[Pi] - 0.004, N[Pi]/240];
  rho = realify[Quiet[N[rhoE /. th -> #]]] & /@ ths;
  integ = MapThread[If[NumericQ[#2], realify[Quiet[N[(gthth /. th -> #1)]]] -
      realify[Quiet[N[(drhoE /. th -> #1)]]]^2, Indeterminate] &, {ths, rho}];
  emb = VectorQ[integ, NumericQ] && Min[integ] > -10^-6;
  zs = Module[{dth = ths[[2]] - ths[[1]], acc = 0.},
    Table[acc += Sqrt[Max[If[NumericQ[integ[[k]]], integ[[k]], 0.], 0.]] dth; acc,
      {k, Length[ths]}]];
  zs = zs - zs[[Ceiling[Length[zs]/2]]];
  zs = -zs;   (* north pole up *)
  (* invariant area = 2 pi Int sqrt(g_thth g_phph) dth (self-check vs embedding) *)
  areaInv = Module[{dth = ths[[2]] - ths[[1]]},
    2. N[Pi] Total[Table[Module[{gt = realify[Quiet[N[(gthth /. th -> ths[[k]])]]],
        gp = realify[Quiet[N[(gpp /. th -> ths[[k]])]]]},
      If[NumericQ[gt] && NumericQ[gp] && gt gp >= 0, Sqrt[gt gp], 0.]],
      {k, Length[ths]}]] dth];
  (* independent check: area of the DISCRETE embedded mesh (must reproduce   *)
  (* the invariant area iff the embedding is isometric)                       *)
  areaEmb = 2. N[Pi] Total[Table[If[
      NumericQ[rho[[k]]] && NumericQ[rho[[k + 1]]],
      0.5 (rho[[k]] + rho[[k + 1]]) Sqrt[(rho[[k + 1]] - rho[[k]])^2 +
        (zs[[k + 1]] - zs[[k]])^2], 0.], {k, Length[ths] - 1}]];
  If[! emb,   (* circumferential fallback for the SHAPE (area stays invariant) *)
    zs = MapThread[If[NumericQ[#2], realify[Quiet[N[
        Sqrt[Together[gD[[4, 4]]/Sin[th]^2] /. rsym -> rh /. th -> #1]]]] Cos[#1],
        Indeterminate] &, {ths, rho}]];
  <|"theta" -> ths, "rho" -> rho, "z" -> zs, "Embedded" -> emb,
    "Area" -> areaInv, "AreaEmbedded" -> areaEmb, "r" -> rh|>];

DGREMCausal3DData[metric_Association, params_] := Module[
  {pr = toRules[params], cs = DGREMCausalStructure[metric, params], cartQ,
   hs, hzs, data, centre},
  cartQ = cartesianQ[metric];
  hs = cs["Horizons"]; hzs = Lookup[cs, "HorizonsZ", hs];
  If[Length[hzs] =!= Length[hs], hzs = hs];
  centre = DGREMCentreProbe[metric, params];
  data = If[cartQ,
    Table[Module[{xh = Abs[hs[[k]]], zh = Abs[hzs[[k]]], ths},
        ths = Range[0.004, N[Pi] - 0.004, N[Pi]/240];
        <|"r" -> hs[[k]], "rho" -> xh Sin[ths], "z" -> zh Cos[ths],
          "theta" -> ths, "Embedded" -> True,
          "Area" -> Indeterminate, "AreaEmbedded" -> Indeterminate|>],
      {k, Length[hs]}],
    Table[smarrEmbed[metric, pr, hs[[k]]], {k, Length[hs]}]];
  <|"Horizons" -> data, "RingRadius" -> centre["RingRadius"], "CS" -> cs,
    "Centre" -> centre|>];

revolveMesh[rho_, zz_, nphi_, style_] := Module[{n = Length[rho], pts, quads, idx},
  pts = Flatten[Table[{rho[[i]] Cos[2. Pi (j - 1)/nphi],
      rho[[i]] Sin[2. Pi (j - 1)/nphi], zz[[i]]}, {i, n}, {j, nphi}], 1];
  idx = Function[{i, j}, (i - 1) nphi + Mod[j - 1, nphi] + 1];
  quads = Flatten[Table[If[
      VectorQ[{rho[[i]], rho[[i + 1]], zz[[i]], zz[[i + 1]]}, NumericQ],
      {idx[i, j], idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]}, Nothing],
    {i, n - 1}, {j, nphi}], 1];
  If[quads === {}, {}, {style, EdgeForm[], GraphicsComplex[
    pts /. Indeterminate -> 0., Polygon[quads]]}]];

Options[DGREMCausal3D] = {"Export" -> None, "Title" -> ""};
DGREMCausal3D[metric_Association, tetrad_Association, params_,
              opts : OptionsPattern[]] := Module[
  {pr = toRules[params], d3 = DGREMCausal3DData[metric, params], cs, prims = {},
   pf, txt = {}, out, cartQ = cartesianQ[metric]},
  cs = d3["CS"];
  Do[Module[{h = d3["Horizons"][[k]], outer = k == Length[d3["Horizons"]]},
      Module[{rr = h["rho"] /. Indeterminate -> 0., zz = h["z"] /. Indeterminate -> 0.},
        prims = Join[prims, revolveMesh[rr, zz, 60,
          Directive[Opacity[If[outer, 0.85, 0.45]], GrayLevel[If[outer, 0.15, 0.45]]]]]];
      AppendTo[txt, "r_h=" <> ToString[N[h["r"], 4]] <>
        If[NumericQ[h["Area"]], ", area=" <> ToString[N[h["Area"], 5]] <>
          If[TrueQ[h["Embedded"]], " (isometric embedding)",
            " (embedding fails; circumferential shape)"], ""]]],
    {k, Length[d3["Horizons"]]}];
  If[! cartQ && cs["Ergosurface"] =!= None,
    pf = pageFns[metric, pr, "Circumferential"];
    Module[{ths = Range[0.02, N[Pi] - 0.02, N[Pi]/120], re, rho, zz},
      re = realify /@ Quiet[N[cs["Ergosurface"] /@ ths]];
      rho = MapThread[If[NumericQ[#1], realify[First[pf["X"][{#1}, {#2}]]],
        Indeterminate] &, {re, ths}];
      zz = MapThread[If[NumericQ[#1], realify[First[pf["Z"][{#1}, {#2}]]],
        Indeterminate] &, {re, ths}];
      prims = Join[prims, revolveMesh[rho /. Indeterminate -> 0.,
        zz /. Indeterminate -> 0., 60, Directive[Opacity[0.22], Orange]]];
      AppendTo[txt, "ergosurface (dotted-analogue: translucent orange)"]]];
  If[! cartQ,
    pf = pageFns[metric, pr, "Circumferential"];
    Do[Module[{ths = Range[0.02, N[Pi] - 0.02, N[Pi]/120], rho, zz},
        rho = realify /@ pf["X"][ConstantArray[N[rt], Length[ths]], ths];
        zz = realify /@ pf["Z"][ConstantArray[N[rt], Length[ths]], ths];
        prims = Join[prims, revolveMesh[rho /. Indeterminate -> 0.,
          zz /. Indeterminate -> 0., 60, Directive[Opacity[0.3], Blue]]];
        AppendTo[txt, "throat at r=" <> ToString[N[rt, 4]]]],
      {rt, Select[cs["Throats"], # > 0 &]}]];
  If[d3["RingRadius"] =!= None,
    prims = Join[prims, {Red, Tube[Table[{N[d3["RingRadius"]] Cos[p],
        N[d3["RingRadius"]] Sin[p], 0.}, {p, 0., 2. Pi, 2. Pi/90}], 0.02]}];
    AppendTo[txt, "ring singularity (computed locus, red)"]];
  If[d3["Centre"]["Class"] === "CurvatureSingularity" &&
     d3["Centre"]["LocusType"] === "Central",
    prims = Join[prims, {Red, Sphere[{0, 0, 0}, 0.05]}];
    AppendTo[txt, "central curvature singularity (red)"]];
  If[d3["Centre"]["Class"] === "RegularCore",
    AppendTo[txt, "REGULAR core (K0 ~ " <> ToString[
      If[NumericQ[d3["Centre"]["K0"]], N[d3["Centre"]["K0"], 4],
        d3["Centre"]["K0"]]] <> ")"]];
  out = Legended[Graphics3D[prims, Boxed -> True, Axes -> True,
      AxesLabel -> {"X (M)", "Y (M)", "Z (M)"}, ImageSize -> 480,
      PlotLabel -> Style[OptionValue["Title"] <> " causal skeleton (computed)",
        Bold, 13], Lighting -> "Neutral"],
    Placed[Style[StringRiffle[txt, "\n"], 9, Gray], Below]];
  If[OptionValue["Export"] =!= None, Export[OptionValue["Export"], out]];
  out];

Options[DGREMSliceMap3D] = {"GridLimit" -> 8, "Resolution" -> 72,
  "Row" -> Automatic, "PageMap" -> "Coordinate", "Export" -> None,
  "Title" -> ""};
DGREMSliceMap3D[block_, rowLabel_String, metric_Association, tetrad_Association,
                params_, opts : OptionsPattern[]] := Module[
  {row, lim = OptionValue["GridLimit"], res = OptionValue["Resolution"],
   pmap = OptionValue["PageMap"], pr = toRules[params], ov, scs, pcs, m, prims = {},
   cartQ = cartesianQ[metric], embeds, d3, out},
  row = Replace[OptionValue["Row"], Automatic :> DGREMActiveRow[block, params]];
  ov = causalOverlays[metric, tetrad, params];
  pcs = planeComps[cartQ, #] & /@ {"XZ", "YZ", "XY"};
  scs = Table[planeScene[{block[[row, 1]], block[[row, 2]], block[[row, 3]]},
      metric, tetrad, params, pl, pmap, lim, res, ov],
    {pl, {"XZ", "YZ", "XY"}}];
  m = Max[Table[visibleMaxScene[scs[[k]], pcs[[k]]["Out"]], {k, 3}]];
  embeds = {Function[{x, z}, {x, 0., z}],     (* XZ at y=0 *)
            Function[{x, z}, {0., x, z}],     (* YZ at x=0 *)
            Function[{x, z}, {x, z, 0.}]};    (* XY at z=0 *)
  Do[Module[{sck = scs[[k]]},
      If[pcs[[k]]["Sign"] < 0,
        sck = Append[sck, "Vals" -> Map[If[NumericQ[#], -#, #] &,
          sck["Vals"], {3}]]];
      prims = Join[prims, meshGraphics[sck, pcs[[k]]["Out"], m, embeds[[k]],
        ! cartQ && k < 3]]],
    {k, 3}];
  (* causal skeleton on top *)
  d3 = DGREMCausal3DData[metric, params];
  Do[Module[{h = d3["Horizons"][[k]], outer = k == Length[d3["Horizons"]]},
      prims = Join[prims, revolveMesh[h["rho"] /. Indeterminate -> 0.,
        h["z"] /. Indeterminate -> 0., 48,
        Directive[Opacity[0.25], GrayLevel[0.1]]]]],
    {k, Length[d3["Horizons"]]}];
  If[d3["RingRadius"] =!= None,
    prims = Join[prims, {Red, Tube[Table[{N[d3["RingRadius"]] Cos[p],
        N[d3["RingRadius"]] Sin[p], 0.}, {p, 0., 2. Pi, 2. Pi/90}], 0.02]}]];
  out = Legended[Graphics3D[prims, Boxed -> True, Axes -> True,
      AxesLabel -> {"X (M)", "Y (M)", "Z (M)"},
      PlotRange -> {{-lim, lim}, {-lim, lim}, {-lim, lim}},
      ImageSize -> 520, Lighting -> "Neutral",
      PlotLabel -> Style[OptionValue["Title"] <> "  [row " <> ToString[row] <>
        ", three planes, one scale]", Bold, 13]],
    legendFor[m, rowLabel <> " (out-of-plane per plane)"]];
  If[OptionValue["Export"] =!= None, Export[OptionValue["Export"], out]];
  out];

End[];
EndPackage[];
