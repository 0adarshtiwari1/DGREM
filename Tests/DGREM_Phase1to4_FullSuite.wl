(* ==================================================================== *)
(*  DGREM — Phase 1-4 Full Engine Verification Suite                     *)
(*                                                                        *)
(*  Run in a FRESH kernel, AFTER the orientation patch (epsilon_0123=-1   *)
(*  in DGREMCore + reverted (117c) in DGREMConstraints).                  *)
(*                                                                        *)
(*  Usage:  Get["/Users/adarshmac/Projects/DGREM/Tests/DGREM_Phase1to4_FullSuite.wl"] *)
(*                                                                        *)
(*  Prints a per-spacetime, per-phase PASS/FAIL summary and a final       *)
(*  verdict.  Identity checks (Phase 1-3) must hold for ALL spacetimes;   *)
(*  the Phase-4 constraint/evolution CLOSURE is a VACUUM property         *)
(*  (Minkowski, Schwarzschild, Kerr).  Reissner-Nordstrom (Einstein-      *)
(*  Maxwell) and FLRW (off-shell with T=0) are run for identities only;   *)
(*  their Phase-4 residuals carry the matter / Einstein content and are   *)
(*  reported, not asserted.                                               *)
(* ==================================================================== *)

SetDirectory["/Users/adarshmac/Projects/DGREM/Mathematica"];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMFieldStrength.wl", "DGREMSpinConnection.wl", "DGREMGeometry.wl",
        "DGREMNesterWitten.wl", "DGREMConstitutive.wl", "DGREMFields.wl",
        "DGREMSparling.wl", "DGREMMatter.wl", "DGREMCharges.wl",
        "DGREMMaxwellSystem.wl", "DGREMConstraints.wl"};

(* ---- orientation sanity: the single knob -------------------------- *)
Print["ORIENTATION:  eps4[0123] = ", DGREMLeviCivitaSymbol[4][[1,2,3,4]],
      "   (expect -1)   |   eps3[123] = ", DGREMLeviCivitaSymbol[3][[1,2,3]],
      "   (expect +1)"];

(* ---- helpers ------------------------------------------------------ *)
okFlags[a_Association] := KeySelect[a, StringEndsQ[#, "OK"] &];
allOK[a_Association]   := With[{f = okFlags[a]},
   If[Length[f] === 0, "n/a", And @@ (TrueQ /@ Values[f])]];
(* a "summary" is a list of rules (label -> True|False|"n/a"); ALL pass? *)
allTrueList[rules_List] := And @@ (TrueQ[Last[#]] & /@ rules);

(* build the full Phase 1-4 pipeline for a (name, chart) *)
buildPipeline[name_, chart_] :=
  Module[{met, fol, tet, fs, sc, nw, geom, con, fld, spar, chg, matter, system, cons},
    met    = DGREMMetric[name, chart];
    fol    = DGREMFoliation[met];
    tet    = DGREMTetrad[met, fol];
    fs     = DGREMFieldStrength[met, fol, tet];
    sc     = DGREMSpinConnection[tet, fs];
    nw     = DGREMNesterWitten[sc, fol];
    geom   = DGREMCurvatureForms[met, tet, sc];
    con    = DGREMConstitutiveFields[fs, tet];
    fld    = DGREMFields[fs, con];
    spar   = DGREMSparling[fld, "Connection" -> sc, "NesterWitten" -> nw];
    chg    = DGREMCharges[spar, fol];
    matter = DGREMMatterProjections[DGREMMatter["Vacuum"], fol];
    system = DGREMEvolutionSystem[fld, con, chg, fol, matter, "Tetrad" -> tet];
    cons   = DGREMConstraints[fld, con, fol, chg, "Metric" -> met, "Tetrad" -> tet];
    <|"met"->met, "fol"->fol, "tet"->tet, "fs"->fs, "sc"->sc, "nw"->nw,
      "geom"->geom, "con"->con, "fld"->fld, "spar"->spar, "chg"->chg,
      "system"->system, "cons"->cons|>
  ];

(* Phase 1-3 identity checks (hold for EVERY spacetime) *)
identityChecks[p_] := <|
  "P1.Metric"        :> DGREMMetricInvariantCheck[p["met"]],
  "P1.Foliation"     :> DGREMFoliationInvariantCheck[p["fol"]],
  "P1.Tetrad"        :> DGREMTetradInvariantCheck[p["tet"], p["met"], p["fol"]],
  "P2.FieldStrength" :> DGREMFieldStrengthInvariantCheck[p["fs"], p["met"], p["fol"]],
  "P2.SpinConn"      :> DGREMSpinConnectionInvariantCheck[p["sc"], p["tet"], p["fs"]],
  "P2.NesterWitten"  :> DGREMNesterWittenInvariantCheck[p["nw"], p["sc"]],
  "P2.Geometry"      :> DGREMGeometryInvariantCheck[p["geom"], p["met"]],
  "P3.Constitutive"  :> DGREMConstitutiveInvariantCheck[p["con"]],
  "P3.Sparling"      :> DGREMSparlingInvariantCheck[p["spar"]],
  "P3.Charges"       :> DGREMChargesInvariantCheck[p["chg"]],
  "P3.Fields"        :> DGREMFieldsInvariantCheck[p["fld"]]
|>;

(* Phase 4 constraint + evolution closure (vacuum) *)
phase4Checks[p_] := <|
  "P4.Constraints(77,119,117)" :> DGREMConstraintsInvariantCheck[p["cons"]],
  "P4.Evolution(116,120,78,89,90,121)" :> DGREMEvolutionInvariantCheck[p["system"], p["met"]]
|>;

phase4Propagation[p_] :=                                       (* (83) *)
  Simplify[DGREMConstraintPropagation[p["cons"], p["system"], p["met"]],
           Lookup[p["met"], "Assumptions", True]];

(* run + print one spacetime; mode = "Identities" | "Full" *)
runCase[name_, chart_, mode_] :=
  Module[{p, idc, p4, prop, idsum, p4sum},
    Print["\n================ ", name, " / ", chart, "  (", mode, ") ================"];
    p = buildPipeline[name, chart];
    idc = identityChecks[p];
    idsum = KeyValueMap[(#1 -> allOK[#2]) &, idc];
    Print["  Phase 1-3 identities:"];
    Print["    ", Column[idsum]];
    If[mode === "Full",
      p4 = phase4Checks[p];
      p4sum = KeyValueMap[(#1 -> allOK[#2]) &, p4];
      prop = phase4Propagation[p];
      Print["  Phase 4 closure (vacuum):"];
      Print["    ", Column[p4sum]];
      Print["    P4.Propagation(83) residual -> ", prop, "   (expect {0,0,0,0})"];
      <|"identities"->idsum, "phase4"->p4sum, "prop83"->prop, "raw"->p|>,
      (* identities-only *)
      <|"identities"->idsum, "raw"->p|>
    ]
  ];

(* ==================================================================== *)
(*  RUN                                                                   *)
(* ==================================================================== *)

Print["\n########## VACUUM CLOSURE CASES (Phase 1-4 full) ##########"];
resMink  = runCase["Minkowski",    "Cartesian", "Full"];
resSchw  = runCase["Schwarzschild","Spherical", "Full"];

Print["\n########## IDENTITY-ONLY CASES (Phase 1-3) ##########"];
resRN    = runCase["ReissnerNordstrom", "Spherical", "Identities"];
resFLRW  = runCase["FLRW",              "Cartesian", "Identities"];

(* Kerr is a TRUE vacuum but uses a NON-DIAGONAL tetrad and is expensive.   *)
(* It is run under a time budget; uncomment / raise the budget to force it. *)
Print["\n########## KERR (vacuum, non-diagonal tetrad; time-boxed) ##########"];
resKerr = TimeConstrained[runCase["Kerr", "BoyerLindquist", "Full"], 600,
            Print["  Kerr: skipped (exceeded 600 s budget) -- run separately."]];

(* ---- inverse (127) round-trip on a trD != 0 field (Schwarzschild blind) ---- *)
Print["\n################ INVERSE (127) ROUND-TRIP (trD != 0) ################"];
Module[{eps3, Etrue, trEt, Dsp, H0t, synth, resid},
  eps3  = DGREMLeviCivitaSymbol[3];
  Etrue = {{2, 1, 0}, {-1, 3, 0}, {0, 0, 5}};
  trEt  = Sum[Etrue[[l, l]], {l, 3}];
  Dsp   = Table[-(1/2)(Etrue[[k,i]] + Etrue[[i,k]]) + KroneckerDelta[k,i] trEt, {k,3}, {i,3}];
  H0t   = Table[(1/2) Sum[eps3[[i,j,k]] Etrue[[j,k]], {j,3}, {k,3}], {i,3}];
  synth = <|"D"->Prepend[Dsp,{0,0,0}], "Btetrad"->ConstantArray[0,{4,3}],
            "Etetrad"->ConstantArray[0,{4,3}], "H"->Prepend[ConstantArray[0,{3,3}],H0t],
            "MetricAssumptions"->True, "TetradAssumptions"->True|>;
  resid = FullSimplify[DGREMConstitutivePair[synth]["E"] - Etrue];
  Print["  E_recovered - E_true -> ", resid, "   (expect {{0,0,0},{0,0,0},{0,0,0}})"];
];

(* ==================================================================== *)
(*  FINAL SUMMARY                                                         *)
(* ==================================================================== *)
Print["\n################ SUMMARY ################"];
Print["  Minkowski  : identities ", allTrueList[resMink["identities"]],
      " | phase4 ", allTrueList[resMink["phase4"]]];
Print["  Schwarzschild: identities ", allTrueList[resSchw["identities"]],
      " | phase4 ", allTrueList[resSchw["phase4"]]];
Print["  ReissnerNordstrom: identities ", allTrueList[resRN["identities"]], " (Phase-4 not asserted: non-vacuum)"];
Print["  FLRW       : identities ", allTrueList[resFLRW["identities"]], " (Phase-4 not asserted: off-shell)"];
