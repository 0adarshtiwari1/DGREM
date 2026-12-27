(* Horizons, throats, ergosurfaces and chart penetration computed from the metric, against closed forms:
   Schwarzschild, Reissner-Nordstrom, Kerr, Bardeen, Hayward, the Ellis and kappa-lambda wormholes,
   de Sitter and anti-de Sitter.
   Run: wolframscript -file tests/horizons_and_throats.wl *)
SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMPlotKit.wl"};
$pass = 0; $fail = 0;
$logf = FileNameJoin[{DirectoryName[$InputFileName], "logs", "horizons_and_throats.log"}]; Quiet[DeleteFile[$logf]];
log[s_] := (Print[s]; WriteString[$logf, s <> "\n"]);
rep[l_, ok_] := (If[TrueQ[ok], $pass++, $fail++];
  log["  " <> If[TrueQ[ok], "PASS", "FAIL"] <> "  " <> l]);
near[a_, b_, tol_ : 10^-6] := Abs[a - b] < tol;
cs[name_, chart_, pr_] := DGREMCausalStructure[DGREMMetric[name, chart], pr];
pen[name_, chart_, pr_, rh_] := Module[{m = DGREMMetric[name, chart], f, t},
  f = DGREMFoliation[m]; t = DGREMTetrad[m, f]; DGREMPenetrationQ[m, t, rh, pr]];

log["===== 1. Schwarzschild ====="];
Module[{c = cs["Schwarzschild", "Spherical", {Global`M -> 1}]},
  rep["static: one horizon at 2M", Length[c["Horizons"]] == 1 && near[c["Horizons"][[1]], 2.]];
  rep["static: no throat", c["Throats"] === {}];
  rep["static chart does NOT penetrate", ! pen["Schwarzschild", "Spherical", {Global`M -> 1}, 2.]]];
Module[{c = cs["Schwarzschild", "PainleveGullstrand", {Global`M -> 1}]},
  rep["PG: horizon at 2M detected via g^rr=0", Length[c["Horizons"]] == 1 && near[c["Horizons"][[1]], 2.]];
  rep["PG chart DOES penetrate", pen["Schwarzschild", "PainleveGullstrand", {Global`M -> 1}, 2.]]];
Module[{c = cs["Schwarzschild", "EFTime", {Global`M -> 1}]},
  rep["EFTime: horizon at 2M", Length[c["Horizons"]] == 1 && near[c["Horizons"][[1]], 2.]];
  rep["EFTime chart DOES penetrate", pen["Schwarzschild", "EFTime", {Global`M -> 1}, 2.]]];

log["===== 2. Reissner-Nordstrom: 2/1/0 horizon counts ====="];
Module[{c2 = cs["ReissnerNordstrom", "Spherical", {Global`M -> 1, Global`Q -> 4/5}],
        c1 = cs["ReissnerNordstrom", "Spherical", {Global`M -> 1, Global`Q -> 1}],
        c0 = cs["ReissnerNordstrom", "Spherical", {Global`M -> 1, Global`Q -> 6/5}]},
  rep["Q<M: two horizons at M±Sqrt[M^2-Q^2]",
      Length[c2["Horizons"]] == 2 && near[Max[c2["Horizons"]], 1 + 3/5] &&
      near[Min[c2["Horizons"]], 1 - 3/5]];
  rep["Q=M: one (degenerate) horizon at M", Length[c1["Horizons"]] >= 1 &&
      near[Max[c1["Horizons"]], 1.]];
  rep["Q>M: horizonless", c0["Horizons"] === {}]];

log["===== 3. Kerr: r± and the ergosphere ====="];
Module[{c = cs["Kerr", "BoyerLindquist", {Global`M -> 1, Global`a -> 1/2}], rp, rm},
  rp = 1 + Sqrt[1 - 1/4.]; rm = 1 - Sqrt[1 - 1/4.];
  rep["BL: two horizons at r±", Length[c["Horizons"]] == 2 &&
      near[Max[c["Horizons"]], rp] && near[Min[c["Horizons"]], rm]];
  rep["BL: ergosurface computed; r_e(Pi/2) = 2M",
      c["Ergosurface"] =!= None && near[c["Ergosurface"][Pi/2.], 2.]];
  rep["BL: ergosurface pumpkin r_e(theta) = M+Sqrt[M^2-a^2 cos^2]",
      c["Ergosurface"] =!= None &&
      near[c["Ergosurface"][Pi/3.], 1 + Sqrt[1 - (1/4.) Cos[Pi/3.]^2]]];
  rep["BL chart does NOT penetrate",
      ! pen["Kerr", "BoyerLindquist", {Global`M -> 1, Global`a -> 1/2}, rp]]];
Module[{c = cs["Kerr", "Doran", {Global`M -> 1, Global`a -> 1/2}], rp},
  rp = 1 + Sqrt[1 - 1/4.];
  rep["Doran: horizons detected (g^rr = Delta/Sigma)", Length[c["Horizons"]] == 2 &&
      near[Max[c["Horizons"]], rp]];
  rep["Doran chart DOES penetrate", pen["Kerr", "Doran", {Global`M -> 1, Global`a -> 1/2}, rp]]];

log["===== 4. Bardeen / Hayward: parameter-dependent counts ====="];
(* The extremal charge of Bardeen is q* = 4M/(3 Sqrt[3]) ~ 0.770M: Qm = 0.8 > q* is horizonless. *)
Module[{cB = cs["Bardeen", "Spherical", {Global`M -> 1, Global`Qm -> 7/10}],
        cB0 = cs["Bardeen", "Spherical", {Global`M -> 1, Global`Qm -> 4/5}],
        cH = cs["Hayward", "Spherical", {Global`M -> 1, Global`l -> 1/2}],
        cH0 = cs["Hayward", "Spherical", {Global`M -> 1, Global`l -> 1}]},
  rep["Bardeen(Qm=0.7 < q*): TWO horizons (computed)",
      Length[cB["Horizons"]] == 2];
  rep["Bardeen(Qm=0.8 > q* = 4M/(3Sqrt[3])): HORIZONLESS",
      cB0["Horizons"] === {}];
  rep["Hayward(l=1/2): two horizons", Length[cH["Horizons"]] == 2];
  rep["Hayward(l=1 > l*): HORIZONLESS", cH0["Horizons"] === {}]];

log["===== 5. Wormholes: throats classified, never 'horizons' ====="];
Module[{cE = cs["BronnikovEllis", "Spherical", {Global`b0 -> 1}],
        cEl = cs["BronnikovEllis", "ProperRadial", {Global`b0 -> 1}],
        cK = cs["KappaLambdaWormhole", "Spherical",
                {Global`M -> 1, Global`kappa -> 1, Global`lambda -> 1}]},
  rep["Ellis r-chart: throat at b0, NO horizon",
      cE["Horizons"] === {} && cE["Throats"] =!= {} && near[Max[cE["Throats"]], 1.]];
  rep["Ellis l-chart: throat at l=0 (areal minimum), NO horizon",
      cEl["Horizons"] === {} && MemberQ[near[#, 0.] & /@ cEl["Throats"], True]];
  rep["kappa-lambda: r=2M is a THROAT (alpha=kappa there), NO horizon",
      cK["Horizons"] === {} && cK["Throats"] =!= {} && near[Max[cK["Throats"]], 2.]]];

log["===== 6. de Sitter / AdS ====="];
Module[{cd = cs["DeSitter", "Static", {Global`L -> 10}],
        cdp = cs["DeSitter", "PainleveGullstrand", {Global`L -> 10}],
        ca = cs["AntiDeSitter", "Static", {Global`L -> 10}]},
  rep["dS static: cosmological horizon at r=L",
      Length[cd["Horizons"]] == 1 && near[cd["Horizons"][[1]], 10.]];
  rep["dS-PG: horizon at r=L, chart penetrates",
      cdp["Horizons"] =!= {} && near[Max[cdp["Horizons"]], 10.] &&
      pen["DeSitter", "PainleveGullstrand", {Global`L -> 10}, 10.]];
  rep["AdS: horizonless", ca["Horizons"] === {}]];

log["\n===== Horizons and throats: " <> ToString[$pass] <> " PASS / " <>
    ToString[$fail] <> " FAIL ====="];
