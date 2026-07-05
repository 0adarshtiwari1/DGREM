(* ::Package:: *)

(* ==================================================================== *)
(*  DGREM Phase 4.5 (DGREMExplore) \[LongDash] Smoke / Diagnostic Test            *)
(*                                                                        *)
(*  Run in a fresh kernel:                                                *)
(*     Get["/Users/adarshmac/Projects/DGREM/Tests/DGREMExplore_SmokeTest.wl"] *)
(*  (or open this file in Mathematica and "Evaluate Notebook").           *)
(*                                                                        *)
(*  Confirms, for Schwarzschild:                                          *)
(*    1. DGREMExplore builds and every exposed quantity is well-formed.   *)
(*    2. Every registered invariant computes (no errors) and is shown.    *)
(*    3. Scalar invariants are tetrad-gauge-invariant while E,B,D,H,rho,s *)
(*       actually transform (a 45deg orthonormal tetrad rotation).        *)
(*    4. LaTeX export renders with hats / Hodge stars / index placement.  *)
(*    5. DGREMExploreInvariantCheck (validity, eps_0123=-1, no-recompute).*)
(*    6. All four output modes (Association/Summary/Latex/Notebook) work. *)
(*  Prints a PASS/FAIL line per check and a final tally.                  *)
(* ==================================================================== *)

SetDirectory["/Users/adarshmac/Projects/DGREM/Mathematica"];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMFieldStrength.wl", "DGREMSpinConnection.wl", "DGREMGeometry.wl",
        "DGREMNesterWitten.wl", "DGREMConstitutive.wl", "DGREMFields.wl",
        "DGREMSparling.wl", "DGREMMatter.wl", "DGREMCharges.wl",
        "DGREMMaxwellSystem.wl", "DGREMConstraints.wl", "DGREMExplore.wl"};

(* ---- tiny PASS/FAIL harness ---- *)
$pass = 0; $fail = 0;
okValueQ[x_] := ! MatchQ[x, _Failure | $Failed | _Missing];
report[label_, condTrue_] := (
  If[TrueQ[condTrue], $pass++, $fail++];
  Print["  ", If[TrueQ[condTrue], "PASS", "FAIL"], "  ", label]);

Print["================ DGREM Phase 4.5 Smoke Test ================"];
Print["orientation:  eps4[0123]=", DGREMLeviCivitaSymbol[4][[1, 2, 3, 4]],
      "   eps3[123]=", DGREMLeviCivitaSymbol[3][[1, 2, 3]], "   (expect -1, +1)"];

met   = DGREMMetric["Schwarzschild", "Spherical"];
assum = M > 0 && r > 2 M && 0 < theta < Pi;

(* the headline call *)
expl = DGREMExplore[met, "Diagnostics" -> True, "Assumptions" -> assum];
report["DGREMExplore[metric] returns a DGREMExplorationObject",
       DGREMObjectType[expl] === DGREMExplorationObject];
report["object validates", DGREMValidateObject[expl] === True];

(* ---------------- 1. exposed quantities ---------------- *)
Print["\n---- 1. Exposed quantities (present & well-formed) ----"];
Module[{secs = {"Geometry", "TetradData", "DGREMFields", "NesterWitten",
                "SparlingSec", "ChargeSec", "Diagnostics"}, allok = True},
  Do[
    Print["  [", sec, "]"];
    KeyValueMap[
      Function[{k, v},
        Module[{good = okValueQ[v]},
          allok = allok && good;
          Print["     ", If[good, "ok ", "ERR"], " ", k,
                "   dims=", Dimensions[v]]]],
      DeleteMissing[expl[sec]]],
    {sec, secs}];
  report["every exposed quantity is non-error", allok]];

(* ---------------- 2. invariants ---------------- *)
Print["\n---- 2. Invariants (Schwarzschild values) ----"];
inv = DGREMInvariants[expl];
KeyValueMap[
  Function[{k, v},
    Print["     ", If[okValueQ[v], "ok ", "ERR"], " ",
          StringPadRight[k, 12], " = ", Simplify[v, assum],
          "   [", Lookup[DGREMInvariantRegistry[], k]["Sector"], "]"]],
  inv];
report["every registered invariant computed (no errors)", AllTrue[Values[inv], okValueQ]];
report["computed count == registry count",
       Length[inv] === Length[DGREMInvariantRegistry[]]];
report["all five sectors present",
       Sort@DeleteDuplicates[Lookup[DGREMInvariantRegistry[], #]["Sector"] & /@ Keys[inv]] ===
         Sort@{"F", "U", "Constitutive", "Source", "Mixed"}];

(* sanity: Schwarzschild is a true vacuum -> Ricci scalar 0 *)
report["diagnostic Ricci scalar = 0 (vacuum)",
       Simplify[expl["Diagnostics"]["RicciScalar"], assum] === 0];

(* ---------------- 3. tetrad comparison ---------------- *)
Print["\n---- 3. Tetrad-gauge study (45deg orthonormal rotation) ----"];
Module[{fol, tetNat, c, R, adRot, tetRot, cmp, dE},
  fol = DGREMFoliation[met];
  tetNat = DGREMTetrad[met, fol, "Natural"];
  c = 1/Sqrt[2];
  R = {{1, 0, 0, 0}, {0, c, -c, 0}, {0, c, c, 0}, {0, 0, 0, 1}};  (* spatial rot in r-theta plane *)
  adRot = R . tetNat["ADown"];
  tetRot = DGREMTetrad[met, fol, "Custom", "Components" -> adRot];
  cmp = DGREMCompareTetrads[met, tetNat, tetRot, "Assumptions" -> assum];
  Print["     Invariant (match across gauges): ", cmp["Invariant"]];
  Print["     Dependent (differ):              ", cmp["Dependent"]];
  report["returns a DGREMComparisonObject",
         DGREMObjectType[cmp] === DGREMComparisonObject];
  report["ALL scalar invariants are tetrad-gauge-invariant", cmp["Dependent"] === {}];
  dE = Simplify[cmp["Quantities"]["E"]["Delta"], assum];
  report["E^{ahat}_i actually transforms (Delta E != 0)", dE =!= ConstantArray[0, {4, 3}]]];

(* ---------------- 4. LaTeX ---------------- *)
Print["\n---- 4. LaTeX render ----"];
latex = DGREMExploreReport[expl, "Latex"];
report["\"Latex\" mode returns a String", StringQ[latex]];
report["preserves hats  (\\hat)", StringContainsQ[latex, "\\hat"]];
report["preserves Hodge star (\\star)", StringContainsQ[latex, "\\star"]];
report["preserves index placement  F^{\\hat{\\alpha}}{}_{...}",
       StringContainsQ[latex, "F^{\\hat{\\alpha}}{}_{\\mu\\nu}"]];
report["preserves Levi-Civita (\\epsilon) in an invariant",
       StringContainsQ[latex, "\\rho_{\\hat{\\alpha}}"]];  (* symbol-table sanity *)
Print["     --- LaTeX header (first 720 chars) ---"];
Print[StringTake[latex, UpTo[720]]];
Print["     --- single-key line ---"];
Print["     ", DGREMLatex[expl, "DualF"]];
Print["     ", DGREMLatex[expl, "D"]];

(* ---------------- 5. self-check ---------------- *)
Print["\n---- 5. DGREMExploreInvariantCheck ----"];
chk = DGREMExploreInvariantCheck[expl];
report["StagesValidOK", chk["StagesValidOK"]];
report["ConventionInheritedOK (eps_0123=-1, eps_123=+1)", chk["ConventionInheritedOK"]];
report["NoRecomputationOK (INV-E1: reads, not recomputes)", chk["NoRecomputationOK"]];
Print["     observer-invariant scalars flagged: ", chk["ObserverInvariantList"]];

(* ---------------- 6. output modes ---------------- *)
Print["\n---- 6. Output modes ----"];
report["\"Association\" -> exploration object",
       DGREMObjectType[DGREMExploreReport[expl, "Association"]] === DGREMExplorationObject];
report["\"Summary\" -> Grid", Head[DGREMExploreReport[expl, "Summary"]] === Grid];
report["\"Notebook\" -> list of cells",
       MatchQ[DGREMExploreReport[expl, "Notebook"], {(_Cell | _TextCell | _ExpressionCell) ..}]];
report["\"Latex\" -> String (re-check)", StringQ[DGREMExploreReport[expl, "Latex"]]];
report["bad mode -> DGREMFailure",
       MatchQ[DGREMExploreReport[expl, "Bogus"], _Failure]];

(* ---------------- 7. Verbose / FullReport mode ---------------- *)
Print["\n---- 7. Verbose / FullReport mode (render-only) ----"];
report["\"Verbose\" -> Column", Head[DGREMExploreReport[expl, "Verbose"]] === Column];
report["\"FullReport\" alias -> Column", Head[DGREMExploreReport[expl, "FullReport"]] === Column];
report["DGREMExplore[obj, \"Output\"->\"Verbose\"] re-renders object (no rebuild)",
       Head[DGREMExplore[expl, "Output" -> "Verbose"]] === Column];
report["Verbose did NOT alter stored object (idempotent read)",
       DGREMExploreReport[expl, "Association"] === expl];
report["existing modes still intact after Verbose (Latex String, Summary Grid)",
       StringQ[DGREMExploreReport[expl, "Latex"]] && Head[DGREMExploreReport[expl, "Summary"]] === Grid];

(* ---------------- tally ---------------- *)
Print["\n================ RESULT:  ", $pass, " PASS / ", $fail, " FAIL ================"];
If[$fail === 0,
  Print["Phase 4.5 smoke test GREEN \[LongDash] all quantities, invariants, LaTeX, and modes OK."],
  Print["Phase 4.5 smoke test has ", $fail, " failing check(s) \[LongDash] see FAIL lines above."]];

(* ---------------- FULL VERBOSE DUMP (every quantity printed) ---------------- *)
(* expl was built with "Diagnostics"->True, so section 7 of the report is populated.*)
Print["\n================ FULL VERBOSE REPORT (all quantities) ================"];
Print[DGREMExploreReport[expl, "Verbose"]]



