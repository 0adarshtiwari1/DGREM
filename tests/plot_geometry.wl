(* Plot geometry against independently computed (SymPy) values: horizon page curves, chart penetration,
   centre classification, lapse and shift profiles, 3D embedding and slice planes, on Kerr,
   Schwarzschild, de Sitter, Bardeen and Hayward.
   Run: wolframscript -file tests/plot_geometry.wl *)
SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMPlotKit.wl"};
$pass = 0; $fail = 0;
$logf = FileNameJoin[{DirectoryName[$InputFileName], "logs", "plot_geometry.log"}]; Quiet[DeleteFile[$logf]];
log[s_] := (Print[s]; WriteString[$logf, s <> "\n"]);
rep[l_, ok_] := (If[TrueQ[ok], $pass++, $fail++];
  log["  " <> If[TrueQ[ok], "PASS", "FAIL"] <> "  " <> l]);
near[a_, b_, tol_ : 10^-4] := NumericQ[a] && Abs[a - b] < tol;
nearRel[a_, b_, tol_ : 10^-2] := NumericQ[a] && Abs[a - b] <= tol Abs[b];
graphQ[g_] := MatchQ[Head[g], Graphics | Legended | Column | Row | GraphicsRow];
g3Q[g_] := MatchQ[Head[g], Graphics3D | Legended];
$P = {Global`M -> 1, Global`a -> 1/2};
rp = 1 + Sqrt[3]/2 // N;

log["===== Kerr horizon page shape (circumferential page map) ====="];
Module[{met, crv, xmax, zmax, metQ, crvQ, metD, crvD},
  met = DGREMMetric["Kerr", "BoyerLindquist"];
  crv = DGREMHorizonCurve[met, $P, rp];
  xmax = Max[crv[[All, 1]]]; zmax = Max[crv[[All, 2]]];
  rep["Kerr/BL horizon curve equatorial page radius = 2M (reference value)",
      near[xmax, 2.0, 5 10^-3]];
  rep["Kerr/BL horizon curve polar page radius = Sqrt[2M r+] = 1.93185",
      near[zmax, 1.9318516525781366, 5 10^-3]];
  rep["Kerr/BL horizon page curve is OBLATE (X_eq > Z_pole), not a circle",
      xmax - zmax > 0.05];
  metQ = DGREMMetric["Kerr", "QuasiIsotropic"];
  crvQ = DGREMHorizonCurve[metQ, $P, Sqrt[3.]/4];
  rep["Kerr/QuasiIsotropic horizon curve has the SAME invariant radii "<>
      "(chart-invariance of the physical page map)",
      near[Max[crvQ[[All, 1]]], xmax, 10^-2] &&
      near[Max[crvQ[[All, 2]]], zmax, 10^-2]];
  metD = DGREMMetric["Kerr", "Doran"];
  crvD = DGREMHorizonCurve[metD, $P, rp];
  rep["Kerr/Doran horizon curve: same invariant radii",
      near[Max[crvD[[All, 1]]], xmax, 10^-2] &&
      near[Max[crvD[[All, 2]]], zmax, 10^-2]];
];

log["===== Isotropic-type chart classification ====="];
Module[{met, fol, tet, cs, cls},
  met = DGREMMetric["Kerr", "QuasiIsotropic"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  cs = DGREMCausalStructure[met, $P];
  rep["QuasiIsotropic: horizon FOUND at rb_h = Sqrt[M^2-a^2]/2 = 0.43301",
      Length[cs["Horizons"]] == 1 && near[First[cs["Horizons"]], Sqrt[3.]/4, 10^-4]];
  rep["QuasiIsotropic: horizon is a horizon (not throat) via det2",
      cs["Throats"] === {}];
  cls = DGREMPenetrationClass[met, tet, Sqrt[3.]/4, $P];
  rep["QuasiIsotropic: classified DoubleCover (finite, NO det2 flip, areal-"<>
      "stationary) -- NOT `penetrating'", cls === "DoubleCover"];
];
Module[{met, fol, tet, cs},
  met = DGREMMetric["Schwarzschild", "Isotropic"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  cs = DGREMCausalStructure[met, {Global`M -> 1}];
  rep["Schw/Isotropic (CARTESIAN isotropic chart): horizon FOUND at rb = M/2 "<>
      "(structural chart-type detection + areal stationarity)",
      MemberQ[cs["Horizons"], h_ /; near[h, 0.5, 10^-4]] &&
      MemberQ[Lookup[cs, "HorizonsZ", {}], h_ /; near[h, 0.5, 10^-4]]];
  rep["Schw/Isotropic: no fake throats", cs["Throats"] === {}];
  rep["Schw/Isotropic: classified DoubleCover",
      DGREMPenetrationClass[met, tet, 0.5, {Global`M -> 1}] === "DoubleCover"];
];
Module[{met, fol, tet},
  met = DGREMMetric["Schwarzschild", "PainleveGullstrand"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  rep["Schw/PG: classified Penetrating (finite AND det2 flips)",
      DGREMPenetrationClass[met, tet, 2., {Global`M -> 1}] === "Penetrating"]];
Module[{met, fol, tet},
  met = DGREMMetric["Kerr", "BoyerLindquist"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  rep["Kerr/BL: classified ChartSingular at r+",
      DGREMPenetrationClass[met, tet, rp, $P] === "ChartSingular"]];
Module[{met, fol, tet},
  met = DGREMMetric["DeSitter", "Static"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  Module[{cs = DGREMCausalStructure[met, {Global`L -> 5}], ov},
    ov = DGREMPlotKit`Private`causalOverlays[met, tet, {Global`L -> 5}];
    rep["dS/Static: cosmological horizon masks the EXTERIOR (computed side)",
        ov["MaskR"] == 0 && ov["MaskOut"] < Infinity &&
        near[ov["MaskOut"], 0.98 5., 10^-6]]]];

log["===== Centre / singularity treatment (numeric Kretschmann) ====="];
Module[{met, ct},
  met = DGREMMetric["Schwarzschild", "PainleveGullstrand"];
  ct = DGREMCentreProbe[met, {Global`M -> 1}];
  rep["Schw/PG: centre = CurvatureSingularity (K divergent)",
      ct["Class"] === "CurvatureSingularity"];
];
Module[{met, ct, kv},
  met = DGREMMetric["Bardeen", "Spherical"];
  ct = DGREMCentreProbe[met, {Global`M -> 1, Global`Qm -> 7/10}];
  rep["Bardeen: centre = RegularCore", ct["Class"] === "RegularCore"];
  kv = ct["K0"];
  rep["Bardeen: K0 matches reference value 96 M^2/Qm^6 = 815.99 (1%)",
      nearRel[kv, 815.9865362221523, 10^-2]];
];
Module[{met, ct},
  met = DGREMMetric["Hayward", "Spherical"];
  ct = DGREMCentreProbe[met, {Global`M -> 1, Global`l -> 1/2}];
  rep["Hayward: RegularCore with K0 = 24/l^4 = 384 (1%)",
      ct["Class"] === "RegularCore" && nearRel[ct["K0"], 384., 10^-2]];
];
Module[{met, ct},
  met = DGREMMetric["Kerr", "BoyerLindquist"];
  ct = DGREMCentreProbe[met, $P];
  rep["Kerr/BL: CurvatureSingularity of RING type (equatorial divergent, "<>
      "off-axis bounded)", ct["Class"] === "CurvatureSingularity" &&
      ct["LocusType"] === "Ring"];
];
Module[{met, ct},
  met = DGREMMetric["Kerr", "KerrSchildCartesian"];
  ct = DGREMCentreProbe[met, $P];
  rep["Kerr/KS-Cartesian: computed ring radius = a = 0.5 (no hardcoding)",
      ct["RingRadius"] =!= None && near[ct["RingRadius"], 0.5, 0.05]];
];
Module[{met, fol, tet, ov},
  met = DGREMMetric["Bardeen", "Spherical"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  ov = DGREMPlotKit`Private`causalOverlays[met, tet, {Global`M -> 1, Global`Qm -> 7/10}];
  rep["Bardeen static chart: interior masked BUT notes name penetrating "<>
      "siblings + regular core",
      ov["MaskR"] > 0 &&
      StringContainsQ[StringRiffle[ov["Notes"], " "], "sibling"] &&
      StringContainsQ[StringRiffle[ov["Notes"], " "], "REGULAR core"]];
];
Module[{met, fol, tet, ov},
  met = DGREMMetric["Bardeen", "PainleveGullstrand"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  ov = DGREMPlotKit`Private`causalOverlays[met, tet, {Global`M -> 1, Global`Qm -> 7/10}];
  rep["Bardeen/PG: penetrating chart => NO mask; regular core VISIBLE",
      ov["MaskR"] == 0 && ov["Centre"]["Class"] === "RegularCore"];
];

log["===== Lapse/shift physical profile ====="];
Module[{met, fol, r, th, shf, gam, phys},
  met = DGREMMetric["Kerr", "BoyerLindquist"]; fol = DGREMFoliation[met];
  {r, th} = met["Coords"][[{2, 3}]];
  shf = fol["Shift"] /. $P /. th -> Pi/2;
  gam = fol["GammaDown"] /. $P /. th -> Pi/2;
  phys = Sqrt[shf . gam . shf];
  rep["physical |beta|_gamma(r=10) = 0.0099850 (the Euclidean "<>
      "dot product gives a ~10x smaller value)", near[N[phys /. r -> 10.], 0.009985033665845888, 10^-8]];
  rep["DGREMLapseShiftProfile renders (Column)",
      Head[DGREMLapseShiftProfile[met, fol, $P]] === Column];
  rep["DGREMRadialProfile renders (Column)",
      Head[DGREMRadialProfile[{fol["Lapse"]}, {"alpha"}, met, $P]] === Column];
];

log["===== 3D: Smarr embedding + causal skeleton ====="];
Module[{met, d3, h},
  met = DGREMMetric["Kerr", "BoyerLindquist"];
  d3 = DGREMCausal3DData[met, $P];
  rep["two horizon surfaces computed", Length[d3["Horizons"]] == 2];
  h = Last[d3["Horizons"]];   (* outer *)
  rep["outer horizon isometric embedding EXISTS at a = M/2",
      TrueQ[h["Embedded"]]];
  rep["invariant area = 4 pi (r+^2+a^2) = 46.8983 (0.5%)",
      nearRel[h["Area"], 46.898333599528954, 5 10^-3]];
  rep["embedded-mesh area reproduces the invariant area (isometry self-check)",
      nearRel[h["AreaEmbedded"], h["Area"], 10^-2]];
];
Module[{met, fol, tet, g},
  met = DGREMMetric["Kerr", "BoyerLindquist"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  g = TimeConstrained[DGREMCausal3D[met, tet, $P, "Title" -> "Kerr"], 300, $Aborted];
  rep["DGREMCausal3D renders", g3Q[g]];
];

log["===== planes: XZ / YZ / XY + 3D slice map (fast field: Schw/PG) ====="];
Module[{met, fol, tet, blk, r, th, g},
  met = DGREMMetric["Schwarzschild", "PainleveGullstrand"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  (* cheap synthetic tetrad-frame block (4 rows x 3 cols): exercises the      *)
  (* render path without a full field build                                   *)
  {r, th} = met["Coords"][[{2, 3}]];
  blk = Table[{Global`M/r^2, Global`M Cos[th]/r^3, Global`M Sin[th]/r^3}, {4}];
  Do[Module[{},
      g = TimeConstrained[DGREMSliceMap[blk, "test", met, tet, {Global`M -> 1},
        "Resolution" -> 56, "SlicePlane" -> pl, "Title" -> "plane " <> pl],
        300, $Aborted];
      rep["SliceMap renders on plane " <> pl, graphQ[g]]],
    {pl, {"XZ", "YZ", "XY"}}];
  g = TimeConstrained[DGREMSliceMap3D[blk, "test", met, tet, {Global`M -> 1},
    "Resolution" -> 40, "Title" -> "Schw PG 3D"], 420, $Aborted];
  rep["DGREMSliceMap3D renders (three planes, one scale)", g3Q[g]];
  g = TimeConstrained[DGREMSliceMap[blk, "test", met, tet, {Global`M -> 1},
    "Resolution" -> 56, "PageMap" -> "Coordinate"], 300, $Aborted];
  rep["PageMap -> Coordinate view renders", graphQ[g]];
];
Module[{met, fol, tet, blk, x, g},
  met = DGREMMetric["Kerr", "KerrSchildCartesian"];
  fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
  x = met["Coords"][[2]];
  blk = Table[{Global`M x/(1 + x^2)^2, Global`M/(1 + x^2),
    Global`M x^2/(1 + x^2)^2}, {4}];
  g = TimeConstrained[DGREMSliceMap[blk, "test", met, tet, $P,
    "Resolution" -> 48, "SlicePlane" -> "XY", "Title" -> "KS z=0"], 300, $Aborted];
  rep["KS-Cartesian XY (z=0) plane renders with computed ring overlay", graphQ[g]];
];

log["\n===== Plot geometry: " <> ToString[$pass] <> " PASS / " <>
    ToString[$fail] <> " FAIL ====="];
