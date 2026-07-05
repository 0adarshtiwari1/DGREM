(* ::Package:: *)

(* :Title: DGREMExplore *)
(* :Context: DGREMExplore` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 4.5 / Exploration & Analysis (research laboratory + publication engine).
     Sits BETWEEN Phase 4 (Verification) and Phase 5 (Code Generation).  It does
     NOT modify or re-derive any Phase 1-4 mathematics: it CONSUMES already-verified
     DGREM objects and exposes / contracts / compares / renders them.

     INVARIANTS (Phase-4.5, INV-E):
       INV-E1  READ-ONLY.   No physical DGREM quantity is recomputed; every value is a
               key-read of a frozen object (or a DGREMCore contraction of such reads).
       INV-E2  NON-EVOLVING. Off the evolution path and out of the verification
               hierarchy; honours INV-5 (GEM diagnostics stay DoNotEvolve).
       INV-E3  CONVENTION-FAITHFUL. Inherits (never overrides) the Phase-4 fixes:
               \[Epsilon]_{0123}=-1 (rank 4), reverted (117c), (125)/(127) signs, the (78)
               -\[Alpha]\[Epsilon]\[CapitalEpsilon]H Ampere sign.  All contractions use DGREMCore primitives.
       INV-E4  PROVENANCE-PRESERVING.  Every exposed quantity records its owning
               module + object key (see DGREM_Phase4_5_Architecture.md, audit).

     Build (exactly the frozen pipeline, each constructor invoked ONCE):
       Metric -> Foliation -> Tetrad -> FieldStrength -> SpinConnection
              -> NesterWitten -> [Geometry] -> Constitutive -> Fields
              -> Sparling -> Charges.

   Dependencies (public contexts only -- no Private reach-in):
     DGREMCore, DGREMMetric, DGREMFoliation, DGREMTetrad, DGREMFieldStrength,
     DGREMSpinConnection, DGREMGeometry, DGREMNesterWitten, DGREMConstitutive,
     DGREMFields, DGREMSparling, DGREMCharges, DGREMMatter.
   (DGREMMaxwellSystem / DGREMConstraints are NOT imported -- Phase 4.5 is off the
    evolution path.)
   Phase: 4.5. *)

BeginPackage["DGREMExplore`",
  {"DGREMCore`", "DGREMMetric`", "DGREMFoliation`", "DGREMTetrad`",
   "DGREMFieldStrength`", "DGREMSpinConnection`", "DGREMGeometry`",
   "DGREMNesterWitten`", "DGREMConstitutive`", "DGREMFields`",
   "DGREMSparling`", "DGREMCharges`", "DGREMMatter`"}];

(* ------------------------------------------------------------------ *)
(*  Public symbols                                                      *)
(* ------------------------------------------------------------------ *)

DGREMExplore$Version::usage =
  "DGREMExplore$Version is the version string of the DGREMExplore (Phase 4.5) module.";

DGREMExplorationObject::usage =
  "DGREMExplorationObject is the \"Type\" tag of a Phase-4.5 exploration object: a "<>
  "DGREMObject whose payload bundles the full Phase 1-4 pipeline handles (\"Stages\"), the "<>
  "exposed geometry/tetrad/field/Nester-Witten/Sparling/charge quantities, the computed "<>
  "scalar \"Invariants\", and the LaTeX \"Symbols\" map.  Every value is a key-read of a "<>
  "frozen object (INV-E1); nothing is recomputed.";

DGREMComparisonObject::usage =
  "DGREMComparisonObject is the \"Type\" tag of a Phase-4.5 observer/tetrad comparison "<>
  "object produced by DGREMCompareObservers / DGREMCompareTetrads.";

DGREMExplore::usage =
  "DGREMExplore[metric] (or DGREMExplore[name, chart]) assembles the complete DGREM "<>
  "research-analysis object for the given DGREMMetricObject, building the frozen pipeline "<>
  "Metric->Foliation->Tetrad->FieldStrength->SpinConnection->NesterWitten->Constitutive->"<>
  "Fields->Sparling->Charges and exposing all physically meaningful quantities plus a "<>
  "registry of scalar invariants.  Options: \"Observer\"->foliation|class, \"Tetrad\"->"<>
  "tetrad|strategy, \"Route\"->\"FromEB\"|\"FromU\", \"Invariants\"->True|False|sector|list, "<>
  "\"Diagnostics\"->False, \"Matter\"->\"Vacuum\", \"Output\"->Association|\"Summary\"|"<>
  "\"Latex\"|\"Notebook\"|\"Verbose\", \"Assumptions\"->expr.  DGREMExplore[explorationObject, "<>
  "\"Output\"->mode] re-renders an already-built object (it is NOT rebuilt).  No Phase 1-4 "<>
  "mathematics is modified (INV-E1..E4).";

DGREMExploreReport::usage =
  "DGREMExploreReport[exploration, mode] renders a DGREMExplorationObject.  mode is one of "<>
  "\"Association\" (raw payload), \"Summary\" (human-readable Grid), \"Latex\" (complete "<>
  "LaTeX report string), \"Notebook\" (a list of notebook-ready Cell[] expressions), or "<>
  "\"Verbose\"/\"FullReport\" (a render-only Column dumping the ACTUAL contents of every "<>
  "exposed quantity -- MatrixForm for arrays, TraditionalForm for scalars -- plus every "<>
  "invariant; nothing is recomputed).";

DGREMInvariants::usage =
  "DGREMInvariants[exploration] returns the Association of computed scalar invariants. "<>
  "DGREMInvariants[exploration, sector] or DGREMInvariants[exploration, {names...}] selects "<>
  "a sector (\"F\",\"U\",\"Constitutive\",\"Source\",\"Mixed\") or named invariants.";

DGREMInvariantRegistry::usage =
  "DGREMInvariantRegistry[] returns the (extensible) invariant registry: an Association "<>
  "name -> <|\"Sector\"->, \"Latex\"->, \"Compute\"->fn, \"Observer\"->bool|>.  \"Observer\"->"<>
  "True flags a genuine (observer-independent) scalar; False flags an n-projection.";

DGREMRegisterInvariant::usage =
  "DGREMRegisterInvariant[name, sector, latex, fn] adds (or replaces) an invariant in the "<>
  "registry.  fn[ctx] consumes the contraction context Association and returns a scalar. "<>
  "Optional 5th arg observerInvariantQ (default False).  This is the Phase-4.5 extension point.";

DGREMLatex::usage =
  "DGREMLatex[exploration] returns the complete LaTeX report (= DGREMExploreReport[..,\"Latex\"]). "<>
  "DGREMLatex[exploration, key] returns the 'symbol = value' LaTeX line for one payload key. "<>
  "DGREMLatex[expr, symbolString] renders symbolString = TeXForm[expr].  Index placement, hats, "<>
  "Greek, Levi-Civita and Hodge notation are preserved via the $DGREMSymbolTable.";

DGREMSymbolTable::usage =
  "DGREMSymbolTable[] returns the default LaTeX symbol table (payload key -> LaTeX symbol). "<>
  "Override per call via DGREMExplore[..., \"Symbols\"->customAssoc].";

DGREMCompareObservers::usage =
  "DGREMCompareObservers[metric, observer1, observer2] returns a DGREMComparisonObject "<>
  "comparing E,B,D,H,\[Rho],s and all scalar invariants between the two foliations (same metric "<>
  "and tetrad strategy).  Genuine scalars must agree (\"ObserverInvariant\"); n-projections "<>
  "are reported as \"ObserverDependent\".";

DGREMCompareTetrads::usage =
  "DGREMCompareTetrads[metric, tetrad1, tetrad2] returns a DGREMComparisonObject comparing "<>
  "E,B,D,H,\[Rho],s and all scalar invariants between two tetrad gauges (same metric and observer).";

DGREMExploreInvariantCheck::usage =
  "DGREMExploreInvariantCheck[exploration] returns the Phase-4.5 self-check residuals: stage "<>
  "object validity, the convention probe (\[Epsilon]_{0123}=-1), and the no-recomputation structural "<>
  "check (payload values are key-identical to the frozen stage objects).";

DGREMExploreStage::usage =
  "DGREMExploreStage[exploration, name] returns the underlying frozen object for a build stage "<>
  "(\"Metric\",\"Foliation\",\"Tetrad\",\"FieldStrength\",\"SpinConnection\",\"Geometry\","<>
  "\"NesterWitten\",\"Constitutive\",\"Fields\",\"Sparling\",\"Charges\").";

DGREMExploreGeometry::usage = "DGREMExploreGeometry[exploration] returns the exposed geometry sub-Association.";
DGREMExploreFields::usage   = "DGREMExploreFields[exploration] returns the exposed DGREM-field sub-Association (F,\[Star]F,E,B,D,H).";
DGREMExploreSources::usage  = "DGREMExploreSources[exploration] returns the exposed Sparling/charge sub-Association (t,\[Rho],s,q,j).";

Begin["`Private`"];

DGREMExplore$Version = "1.0.0 (Phase 4.5)";

(* ================================================================== *)
(*  Contraction primitives (DGREMCore only; no physics re-derived)     *)
(* ================================================================== *)

(* coordinate 2-form * coordinate 2-form:  X^{a}{}_{\[Mu]\[Nu]} Y_{a}{}^{\[Mu]\[Nu]}                 *)
(*   field label a raised/lowered with \[Eta]; form indices \[Mu]\[Nu] with g^{\[Mu]\[Nu]}                   *)
contractForm2[X_, Y_, gUp_, eta_] :=
  Sum[eta[[a, b]] gUp[[mu, rho]] gUp[[nu, sig]] X[[a, mu, nu]] Y[[b, rho, sig]],
    {a, 4}, {b, 4}, {mu, 4}, {nu, 4}, {rho, 4}, {sig, 4}];

(* tetrad rank-3 * tetrad rank-3 (all upper):  X^{a b\:0302 c\:0302} Y_{a b\:0302 c\:0302}  via \[Eta] on every index  *)
contractTet3[X_, Y_, eta_] :=
  Sum[eta[[a, b]] eta[[p, q]] eta[[u, v]] X[[a, p, u]] Y[[b, q, v]],
    {a, 4}, {b, 4}, {p, 4}, {q, 4}, {u, 4}, {v, 4}];

(* coordinate 2-form -> tetrad 2-form (lower):  F^{a}{}_{b\:0302 c\:0302} = A^\[Mu]{}_{b\:0302} A^\[Nu]{}_{c\:0302} F^{a}{}_{\[Mu]\[Nu]} *)
toTetradForm[Fdown_, aUp_] :=
  Table[Sum[aUp[[mu, bb]] aUp[[nu, cc]] Fdown[[a, mu, nu]], {mu, 4}, {nu, 4}],
    {a, 4}, {bb, 4}, {cc, 4}];

(* mixed:  Fhat^{a}{}_{b\:0302 c\:0302} u_{a}{}^{b\:0302 c\:0302}  (Fhat lower tetrad, U upper tetrad; \[Eta] on label) *)
mixedTet3[Fhat_, U_, eta_] :=
  Sum[eta[[a, b]] Fhat[[a, p, q]] U[[b, p, q]], {a, 4}, {b, 4}, {p, 4}, {q, 4}];

(* field-label scalar:  v_a v^a   (length-4, raise with \[Eta]) *)
labelDot4[v_, w_, eta_] := Sum[eta[[a, b]] v[[a]] w[[b]], {a, 4}, {b, 4}];

(* spatial-block field-label scalar:  X^{i\:0302}{}_a Y_{i\:0302}{}^{a}  (4x3; \[Eta] on label, \[Delta] on spatial) *)
labelSpatialDot[X_, Y_, eta_] := Sum[eta[[a, b]] X[[a, i]] Y[[b, i]], {a, 4}, {b, 4}, {i, 3}];

(* ================================================================== *)
(*  LaTeX symbol table (index placement / hats / Greek / Hodge)        *)
(* ================================================================== *)

$DGREMSymbolTable = <|
  "gDown" -> "g_{\\mu\\nu}", "gUp" -> "g^{\\mu\\nu}", "SqrtDetG" -> "\\sqrt{-g}",
  "gammaDown" -> "\\gamma_{ij}", "gammaUp" -> "\\gamma^{ij}", "SqrtGamma" -> "\\sqrt{\\gamma}",
  "alpha" -> "\\alpha", "shift" -> "\\beta^{i}", "nDown" -> "n_{\\mu}", "nUp" -> "n^{\\mu}",
  "ADown" -> "A^{\\hat{\\alpha}}{}_{\\mu}", "AUp" -> "A^{\\mu}{}_{\\hat{\\alpha}}",
  "SpatialBlock" -> "A^{\\hat{i}}{}_{j}",
  "FDown" -> "F^{\\hat{\\alpha}}{}_{\\mu\\nu}", "DualF" -> "{\\star F}^{\\hat{\\alpha}}{}_{\\mu\\nu}",
  "E" -> "E^{\\hat{\\alpha}}{}_{i}", "B" -> "B^{\\hat{\\alpha}}{}_{i}",
  "D" -> "D^{\\hat{\\alpha}}{}_{\\hat{i}}", "H" -> "H^{\\hat{\\alpha}}{}_{\\hat{i}}",
  "U" -> "u_{a}{}^{\\hat{b}\\hat{c}}", "DualU" -> "{\\star u}_{a}{}^{\\hat{b}\\hat{c}}",
  "Dgeo" -> "\\mathcal{D}^{\\hat{\\alpha}}{}_{\\hat{i}}", "Hgeo" -> "\\mathcal{H}^{\\hat{\\alpha}}{}_{\\hat{i}}",
  "H0Free" -> "H^{\\hat{0}}{}_{\\hat{i}}",
  "Omega" -> "\\omega_{\\hat{\\alpha}\\hat{\\mu}\\hat{\\nu}}",
  "t" -> "t^{\\hat{\\gamma}}{}_{\\hat{\\alpha}}", "Rho" -> "\\rho_{\\hat{\\alpha}}",
  "S" -> "s^{\\hat{i}}{}_{\\hat{\\alpha}}", "q" -> "q_{\\hat{\\alpha}}",
  "j" -> "j^{\\hat{i}}{}_{\\hat{\\alpha}}", "FluxCurrent" -> "j^{k}{}_{\\hat{\\alpha}}",
  "Riemann" -> "R^{\\hat{\\alpha}}{}_{\\hat{\\beta}\\hat{\\gamma}\\hat{\\delta}}",
  "Ricci" -> "R_{\\hat{\\beta}\\hat{\\delta}}", "RicciScalar" -> "R",
  "Torsion" -> "T^{\\hat{\\alpha}}{}_{\\hat{\\mu}\\hat{\\nu}}"
|>;

DGREMSymbolTable[] := $DGREMSymbolTable;

(* ================================================================== *)
(*  Invariant registry (extensible)                                    *)
(* ================================================================== *)

$DGREMInvariantRegistry = <|
  (* --- F-sector --- *)
  "FF"     -> <|"Sector" -> "F", "Observer" -> True,
                "Latex" -> "F^{\\hat{\\alpha}}{}_{\\mu\\nu}F_{\\hat{\\alpha}}{}^{\\mu\\nu}",
                "Compute" -> Function[ctx, contractForm2[ctx["FDown"], ctx["FDown"], ctx["gUp"], ctx["eta"]]]|>,
  "FdualF" -> <|"Sector" -> "F", "Observer" -> True,
                "Latex" -> "F^{\\hat{\\alpha}}{}_{\\mu\\nu}(\\star F)_{\\hat{\\alpha}}{}^{\\mu\\nu}",
                "Compute" -> Function[ctx, contractForm2[ctx["FDown"], ctx["DualF"], ctx["gUp"], ctx["eta"]]]|>,
  "EE"     -> <|"Sector" -> "F", "Observer" -> False, "Latex" -> "E\\cdot E",
                "Compute" -> Function[ctx, DGREMDot[ctx["Efield"], ctx["Efield"]]]|>,
  "BB"     -> <|"Sector" -> "F", "Observer" -> False, "Latex" -> "B\\cdot B",
                "Compute" -> Function[ctx, DGREMDot[ctx["Bfield"], ctx["Bfield"]]]|>,
  "EB"     -> <|"Sector" -> "F", "Observer" -> False, "Latex" -> "E\\cdot B",
                "Compute" -> Function[ctx, DGREMDot[ctx["Efield"], ctx["Bfield"]]]|>,
  (* --- U-sector --- *)
  "uu"        -> <|"Sector" -> "U", "Observer" -> True,
                   "Latex" -> "u_{a\\hat{\\mu}\\hat{\\nu}}u^{a\\hat{\\mu}\\hat{\\nu}}",
                   "Compute" -> Function[ctx, contractTet3[ctx["U"], ctx["U"], ctx["eta"]]]|>,
  "uDualu"    -> <|"Sector" -> "U", "Observer" -> True,
                   "Latex" -> "u_{a\\hat{\\mu}\\hat{\\nu}}(\\star u^{a})^{\\hat{\\mu}\\hat{\\nu}}",
                   "Compute" -> Function[ctx, contractTet3[ctx["U"], ctx["DualU"], ctx["eta"]]]|>,
  "DualuDualu"-> <|"Sector" -> "U", "Observer" -> True,
                   "Latex" -> "(\\star u_{a})(\\star u^{a})",
                   "Compute" -> Function[ctx, contractTet3[ctx["DualU"], ctx["DualU"], ctx["eta"]]]|>,
  (* --- Constitutive sector --- *)
  "DD" -> <|"Sector" -> "Constitutive", "Observer" -> False, "Latex" -> "D\\cdot D",
            "Compute" -> Function[ctx, DGREMDot[ctx["Dfield"], ctx["Dfield"]]]|>,
  "HH" -> <|"Sector" -> "Constitutive", "Observer" -> False, "Latex" -> "H\\cdot H",
            "Compute" -> Function[ctx, DGREMDot[ctx["Hfield"], ctx["Hfield"]]]|>,
  "DH" -> <|"Sector" -> "Constitutive", "Observer" -> False, "Latex" -> "D\\cdot H",
            "Compute" -> Function[ctx, DGREMDot[ctx["Dfield"], ctx["Hfield"]]]|>,
  "ED" -> <|"Sector" -> "Constitutive", "Observer" -> False, "Latex" -> "E\\cdot D",
            "Compute" -> Function[ctx, DGREMDot[ctx["Efield"], ctx["Dfield"]]]|>,
  "BH" -> <|"Sector" -> "Constitutive", "Observer" -> False, "Latex" -> "B\\cdot H",
            "Compute" -> Function[ctx, DGREMDot[ctx["Bfield"], ctx["Hfield"]]]|>,
  (* --- Source sector --- *)
  "rhorho" -> <|"Sector" -> "Source", "Observer" -> False, "Latex" -> "\\rho_{a}\\rho^{a}",
                "Compute" -> Function[ctx, labelDot4[ctx["Rho"], ctx["Rho"], ctx["eta"]]]|>,
  "ss"     -> <|"Sector" -> "Source", "Observer" -> False, "Latex" -> "s_{a}\\cdot s^{a}",
                "Compute" -> Function[ctx, labelSpatialDot[ctx["S"], ctx["S"], ctx["eta"]]]|>,
  "qq"     -> <|"Sector" -> "Source", "Observer" -> False, "Latex" -> "q_{a}q^{a}",
                "Compute" -> Function[ctx, labelDot4[ctx["q"], ctx["q"], ctx["eta"]]]|>,
  "jj"     -> <|"Sector" -> "Source", "Observer" -> False, "Latex" -> "j_{a}\\cdot j^{a}",
                "Compute" -> Function[ctx, labelSpatialDot[ctx["j"], ctx["j"], ctx["eta"]]]|>,
  (* --- Mixed invariants --- *)
  "FU"          -> <|"Sector" -> "Mixed", "Observer" -> True,
                     "Latex" -> "F^{\\hat{\\alpha}}{}_{\\hat{\\mu}\\hat{\\nu}}u_{\\hat{\\alpha}}{}^{\\hat{\\mu}\\hat{\\nu}}",
                     "Compute" -> Function[ctx, mixedTet3[toTetradForm[ctx["FDown"], ctx["AUp"]], ctx["U"], ctx["eta"]]]|>,
  "FdualU"      -> <|"Sector" -> "Mixed", "Observer" -> True,
                     "Latex" -> "F^{\\hat{\\alpha}}{}_{\\hat{\\mu}\\hat{\\nu}}(\\star u_{\\hat{\\alpha}})^{\\hat{\\mu}\\hat{\\nu}}",
                     "Compute" -> Function[ctx, mixedTet3[toTetradForm[ctx["FDown"], ctx["AUp"]], ctx["DualU"], ctx["eta"]]]|>,
  "dualFU"      -> <|"Sector" -> "Mixed", "Observer" -> True,
                     "Latex" -> "(\\star F)^{\\hat{\\alpha}}{}_{\\hat{\\mu}\\hat{\\nu}}u_{\\hat{\\alpha}}{}^{\\hat{\\mu}\\hat{\\nu}}",
                     "Compute" -> Function[ctx, mixedTet3[toTetradForm[ctx["DualF"], ctx["AUp"]], ctx["U"], ctx["eta"]]]|>,
  "dualFdualU"  -> <|"Sector" -> "Mixed", "Observer" -> True,
                     "Latex" -> "(\\star F)^{\\hat{\\alpha}}{}_{\\hat{\\mu}\\hat{\\nu}}(\\star u_{\\hat{\\alpha}})^{\\hat{\\mu}\\hat{\\nu}}",
                     "Compute" -> Function[ctx, mixedTet3[toTetradForm[ctx["DualF"], ctx["AUp"]], ctx["DualU"], ctx["eta"]]]|>
|>;

DGREMInvariantRegistry[] := $DGREMInvariantRegistry;

DGREMRegisterInvariant[name_String, sector_String, latex_String, fn_, obsQ_: False] :=
  ($DGREMInvariantRegistry =
     Append[$DGREMInvariantRegistry,
       name -> <|"Sector" -> sector, "Observer" -> obsQ, "Latex" -> latex, "Compute" -> fn|>];
   name);

(* compute the (selected) invariants from a context Association *)
computeInvariants[ctx_Association, which_] :=
  Module[{names, reg = $DGREMInvariantRegistry},
    names = Which[
      which === True || which === All, Keys[reg],
      StringQ[which], Select[Keys[reg], reg[#]["Sector"] === which &],
      ListQ[which], Select[which, KeyExistsQ[reg, #] &],
      True, {}];
    Association[# ->
       Simplify[reg[#]["Compute"][ctx], Lookup[ctx, "assum", True]] & /@ names]
  ];

(* ================================================================== *)
(*  Stage resolution (Observer / Tetrad options)                       *)
(* ================================================================== *)

isObjectQ[x_, tag_] := AssociationQ[x] && (DGREMObjectType[x] === tag);

resolveFoliation[met_, obs_] := Which[
  obs === Automatic, DGREMFoliation[met],
  isObjectQ[obs, DGREMFoliationObject], obs,
  StringQ[obs], DGREMFoliation[met, "ObserverClass" -> obs],
  True, DGREMFoliation[met]];

resolveTetrad[met_, fol_, tt_] := Which[
  isObjectQ[tt, DGREMTetradObject], tt,
  StringQ[tt], DGREMTetrad[met, fol, tt],
  True, DGREMTetrad[met, fol]];

(* the single frozen-pipeline build; each constructor invoked once *)
buildStages[met_, fol_, tet_, route_, diagQ_] :=
  Module[{fs, sc, nw, geom, con, fld, spar, chg},
    fs   = DGREMFieldStrength[met, fol, tet];
    sc   = DGREMSpinConnection[tet, fs];
    nw   = DGREMNesterWitten[sc, fol];
    geom = If[TrueQ[diagQ], DGREMCurvatureForms[met, tet, sc], Missing["NotBuilt"]];
    con  = DGREMConstitutiveFields[fs, tet];
    fld  = If[route === "FromU",
              DGREMFields[fs, con, "DHFrom" -> nw],
              DGREMFields[fs, con]];
    spar = DGREMSparling[fld, "Connection" -> sc, "NesterWitten" -> nw];
    chg  = DGREMCharges[spar, fol];
    <|"Metric" -> met, "Foliation" -> fol, "Tetrad" -> tet, "FieldStrength" -> fs,
      "SpinConnection" -> sc, "Geometry" -> geom, "NesterWitten" -> nw,
      "Constitutive" -> con, "Fields" -> fld, "Sparling" -> spar, "Charges" -> chg|>
  ];

(* ================================================================== *)
(*  Main constructor                                                   *)
(* ================================================================== *)

Options[DGREMExplore] = {
  "Observer" -> Automatic, "Tetrad" -> "Natural", "Route" -> "FromEB",
  "Invariants" -> True, "Diagnostics" -> False, "Matter" -> "Vacuum",
  "Symbols" -> Automatic, "Output" -> Association, "Assumptions" -> Automatic};

DGREMExplore[name_String, chart_String, opts : OptionsPattern[]] :=
  DGREMExplore[DGREMMetric[name, chart], opts];

DGREMExplore[met_Association, opts : OptionsPattern[]] :=
  Module[{fol, tet, route, diagQ, st, assum, symtab, ctx, invs, geomSec, tetSec,
          fldSec, nwSec, sparSec, chgSec, diagSec, payload, valid, prov, out, obj},
    route  = OptionValue["Route"];
    diagQ  = TrueQ[OptionValue["Diagnostics"]];
    symtab = Replace[OptionValue["Symbols"], Automatic :> $DGREMSymbolTable];
    fol = resolveFoliation[met, OptionValue["Observer"]];
    tet = resolveTetrad[met, fol, OptionValue["Tetrad"]];
    assum = Replace[OptionValue["Assumptions"],
              Automatic :> And[Lookup[met, "Assumptions", True],
                               Lookup[tet, "TetradAssumptions", True]]];
    st = buildStages[met, fol, tet, route, diagQ];

    (* --- exposed quantities (pure key-reads; INV-E1) --- *)
    geomSec = <|"gDown" -> met["gDown"], "gUp" -> met["gUp"], "SqrtDetG" -> met["SqrtDetG"],
                "gammaDown" -> fol["GammaDown"], "gammaUp" -> fol["GammaUp"],
                "alpha" -> fol["Lapse"], "shift" -> fol["Shift"], "SqrtGamma" -> fol["SqrtGamma"],
                "nDown" -> fol["NDown"], "nUp" -> fol["NUp"]|>;
    tetSec  = <|"ADown" -> tet["ADown"], "AUp" -> tet["AUp"], "SpatialBlock" -> tet["SpatialBlock"]|>;
    fldSec  = <|"FDown" -> st["FieldStrength"]["FDown"], "DualF" -> st["FieldStrength"]["DualF"],
                "E" -> st["FieldStrength"]["E"], "B" -> st["FieldStrength"]["B"],
                "D" -> st["Fields"]["D"], "H" -> st["Fields"]["H"]|>;
    nwSec   = <|"U" -> st["NesterWitten"]["U"], "DualU" -> st["NesterWitten"]["DualU"],
                "Dgeo" -> st["NesterWitten"]["D"], "Hgeo" -> st["NesterWitten"]["H"],
                "H0Free" -> st["NesterWitten"]["H0Free"], "Omega" -> st["SpinConnection"]["Omega"]|>;
    sparSec = <|"t" -> Lookup[st["Sparling"], "T", Missing["NoT"]],
                "Rho" -> st["Sparling"]["Rho"], "S" -> st["Sparling"]["S"]|>;
    chgSec  = <|"q" -> st["Charges"]["QB25"], "j" -> st["Charges"]["JB25"],
                "FluxCurrent" -> st["Charges"]["FluxCurrent"]|>;
    diagSec = If[diagQ,
                <|"Riemann" -> DGREMRiemannTensor[st["Geometry"], tet],
                  "Ricci" -> DGREMRicciTensor[st["Geometry"], tet],
                  "RicciScalar" -> DGREMRicciScalar[st["Geometry"], tet],
                  "Torsion" -> st["Geometry"]["Torsion"],
                  "GEM" -> DGREMGEMFields[met, fol, tet, st["SpinConnection"]]|>,
                <||>];

    (* --- invariant context + computation --- *)
    ctx = <|"gUp" -> met["gUp"], "eta" -> DGREMEta[], "AUp" -> tet["AUp"],
            "FDown" -> fldSec["FDown"], "DualF" -> fldSec["DualF"],
            "U" -> nwSec["U"], "DualU" -> nwSec["DualU"],
            "Efield" -> st["Fields"]["E"], "Bfield" -> st["Fields"]["B"],
            "Dfield" -> st["Fields"]["D"], "Hfield" -> st["Fields"]["H"],
            "Rho" -> sparSec["Rho"], "S" -> sparSec["S"],
            "q" -> chgSec["q"], "j" -> chgSec["j"], "assum" -> assum|>;
    invs = If[TrueQ[OptionValue["Invariants"]] || OptionValue["Invariants"] =!= False,
              computeInvariants[ctx, OptionValue["Invariants"]], <||>];

    payload = <|"Stages" -> st, "Geometry" -> geomSec, "TetradData" -> tetSec,
                "DGREMFields" -> fldSec, "NesterWitten" -> nwSec, "SparlingSec" -> sparSec,
                "ChargeSec" -> chgSec, "Diagnostics" -> diagSec, "Invariants" -> invs,
                "Symbols" -> symtab, "Route" -> route, "Assumptions" -> assum|>;
    valid = <|"Passed" -> (DGREMValidateObject[met] === True),
              "Residuals" -> <||>,
              "Checks" -> {"all stages built once (no recomputation)",
                           "conventions inherited from Phase 1-4 (INV-E3)"}|>;
    prov = Join[DGREMProvenance[met],
                <|"Explore" -> "Phase4.5(read-only)", "Observer" -> fol["ObserverClass"],
                  "Route" -> route|>];
    obj = DGREMObject[DGREMExplorationObject, payload,
      <|"Provenance" -> prov,
        "Frame" -> <|"Geometry" -> "Coordinate", "Fields" -> "mixed (coord F; tetrad D,H)",
                     "Sources" -> "Tetrad"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"Role" -> "ExplorationDiagnostic(DoNotEvolve)", "Phase" -> "4.5"|>|>];
    out = OptionValue["Output"];
    If[out === Association || out === Automatic, obj, DGREMExploreReport[obj, out]]
  ];

(* render-only dispatch: an ALREADY-built exploration object is re-rendered in   *)
(* the requested "Output" mode (it is NOT rebuilt).  Guarded so a metric object  *)
(* still falls through to the builder above.                                     *)
explorationObjectQ[x_] := AssociationQ[x] && (DGREMObjectType[x] === DGREMExplorationObject);

DGREMExplore[expl_Association /; explorationObjectQ[expl], opts : OptionsPattern[]] :=
  DGREMExploreReport[expl, OptionValue["Output"]];

(* ================================================================== *)
(*  Accessors                                                          *)
(* ================================================================== *)

DGREMExploreStage[expl_Association, name_String] := Lookup[expl["Stages"], name, Missing["NoStage", name]];
DGREMExploreGeometry[expl_Association] := expl["Geometry"];
DGREMExploreFields[expl_Association]   := expl["DGREMFields"];
DGREMExploreSources[expl_Association]  := Join[expl["SparlingSec"], expl["ChargeSec"]];
DGREMInvariants[expl_Association]      := expl["Invariants"];
DGREMInvariants[expl_Association, which_] :=
  Module[{reg = $DGREMInvariantRegistry, inv = expl["Invariants"]},
    Which[
      StringQ[which], KeySelect[inv, (KeyExistsQ[reg, #] && reg[#]["Sector"] === which) &],
      ListQ[which], KeyTake[inv, which],
      True, inv]];

(* ================================================================== *)
(*  Rendering : Summary / Association / Latex / Notebook               *)
(* ================================================================== *)

simp[expr_, assum_] := Simplify[expr, assum];

DGREMExploreReport[expl_Association, "Association"] := expl;

DGREMExploreReport[expl_Association, "Summary"] :=
  Module[{assum = expl["Assumptions"], rows},
    rows = {
      {"Route", expl["Route"]},
      {"Observer", Lookup[DGREMProvenance[expl], "Observer", "Eulerian"]},
      {"Geometry keys", Keys[expl["Geometry"]]},
      {"Field keys", Keys[expl["DGREMFields"]]},
      {"Source keys", Join[Keys[expl["SparlingSec"]], Keys[expl["ChargeSec"]]]},
      {"Invariants", Dataset[expl["Invariants"]]}};
    Grid[rows, Alignment -> Left, Frame -> All, Dividers -> All]];

(* one 'symbol = TeXForm[value]' line *)
latexLine[symtab_, key_, value_, assum_] :=
  Module[{sym = Lookup[symtab, key, key]},
    sym <> " = " <> ToString[simp[value, assum], TeXForm]];

DGREMExploreReport[expl_Association, "Latex"] :=
  Module[{assum = expl["Assumptions"], symtab = expl["Symbols"], sec, body, inv},
    sec[title_, assoc_] :=
      "\\section*{" <> title <> "}\n\\begin{align*}\n" <>
      StringRiffle[
        KeyValueMap[(latexLine[symtab, #1, #2, assum] <> " \\\\") &,
          DeleteMissing[assoc]], "\n"] <> "\n\\end{align*}\n";
    inv = "\\section*{Invariants}\n\\begin{align*}\n" <>
      StringRiffle[
        KeyValueMap[
          (Lookup[$DGREMInvariantRegistry, #1, <|"Latex" -> #1|>]["Latex"] <> " = " <>
            ToString[#2, TeXForm] <> " \\\\") &,
          expl["Invariants"]], "\n"] <> "\n\\end{align*}\n";
    body = StringJoin[
      "% DGREM Phase 4.5 exploration report (auto-generated; read-only).\n",
      sec["Geometry", expl["Geometry"]],
      sec["Tetrad", expl["TetradData"]],
      sec["DGREM fields", expl["DGREMFields"]],
      sec["Nester--Witten sector", expl["NesterWitten"]],
      sec["Sparling sector", expl["SparlingSec"]],
      sec["Charge sector", expl["ChargeSec"]],
      inv];
    body];

DGREMExploreReport[expl_Association, "Notebook"] :=
  Module[{assum = expl["Assumptions"], symtab = expl["Symbols"], cellOf, secOf},
    cellOf[key_, value_] :=
      ExpressionCell[Row[{Lookup[symtab, key, key], " = ", MatrixForm[simp[value, assum]]}], "Output"];
    secOf[title_, assoc_] :=
      Prepend[KeyValueMap[cellOf, DeleteMissing[assoc]], TextCell[title, "Section"]];
    Flatten[{
      TextCell["DGREM Phase 4.5 Exploration", "Title"],
      secOf["Geometry", expl["Geometry"]],
      secOf["Tetrad", expl["TetradData"]],
      secOf["DGREM fields", expl["DGREMFields"]],
      secOf["Nester-Witten sector", expl["NesterWitten"]],
      secOf["Sparling sector", expl["SparlingSec"]],
      secOf["Charge sector", expl["ChargeSec"]],
      TextCell["Invariants", "Section"],
      ExpressionCell[Dataset[expl["Invariants"]], "Output"]}]];

(* ---- Verbose / FullReport : human-readable full dump (RENDER-ONLY) ----------- *)
(*   Prints the ACTUAL contents of every exposed quantity (MatrixForm for arrays, *)
(*   TraditionalForm for scalars).  It reads keys from the object and renders     *)
(*   them only -- nothing is recomputed and no stored data is altered (the        *)
(*   Simplify is a display transformation on a copy, consistent with "Latex").    *)
DGREMExploreReport[expl_Association, m : ("Verbose" | "FullReport")] :=
  Module[{assum = expl["Assumptions"], render, idx, item, panel, invPanel, diag,
          ink   = GrayLevel[0.12],          (* body text                     *)
          face  = GrayLevel[0.99],          (* panel background              *)
          titlc = RGBColor[0.10, 0.22, 0.48], (* section titles              *)
          keyc  = RGBColor[0.07, 0.17, 0.55], (* quantity names              *)
          idxc  = RGBColor[0.42, 0.42, 0.50], (* index-structure annotation  *)
          frmc  = GrayLevel[0.80]},          (* frame outline               *)
    render[v_] := If[ListQ[v], MatrixForm[Simplify[v, assum]], TraditionalForm[Simplify[v, assum]]];
    (* index structure (LaTeX from the symbol table) shown for EVERY quantity *)
    idx[key_] := With[{s = Lookup[$DGREMSymbolTable, key, ""]},
      If[s === "", Nothing, Style["      " <> s, idxc, Small, Italic]]];
    item[key_, v_] := Row[{Style[key, Bold, keyc], "  =  ", render[v], idx[key]}];
    panel[title_, assoc_] :=
      Framed[
        Column[
          Prepend[
            If[Length[DeleteMissing[assoc]] === 0,
              {Style["(not built \[LongDash] pass \"Diagnostics\"->True)", Gray, Italic]},
              KeyValueMap[item, DeleteMissing[assoc]]],
            Style[title, Bold, 14, titlc]],
          Spacings -> 1.2],
        RoundingRadius -> 6, FrameMargins -> 8, Background -> face, FrameStyle -> frmc];
    (* Diagnostics section: only the four requested tensors (GEM omitted -- bulky/quarantined) *)
    diag = KeyTake[Lookup[expl, "Diagnostics", <||>], {"Riemann", "Ricci", "RicciScalar", "Torsion"}];
    invPanel =
      Framed[
        Column[
          Prepend[
            KeyValueMap[
              Function[{k, v},
                Row[{Style[k, Bold, keyc], "  =  ", TraditionalForm[Simplify[v, assum]],
                     Style["      " <> Lookup[$DGREMInvariantRegistry, k, <|"Latex" -> ""|>]["Latex"], idxc, Small, Italic]}]],
              expl["Invariants"]],
            Style["8. Invariants", Bold, 14, titlc]],
          Spacings -> 1.2],
        RoundingRadius -> 6, FrameMargins -> 8, Background -> face, FrameStyle -> frmc];
    (* Outer Framed forces white bg + dark ink so the report stays legible    *)
    (* regardless of the notebook's light/dark theme (the previous faint look).*)
    Framed[
      Column[{
        Style["DGREM Phase 4.5 \[LongDash] Verbose Report  (Route: " <> ToString[expl["Route"]] <> ")", Bold, 18, titlc],
        Style["index structure shown in gray to the right of each quantity (\\,= the symbol table\\,)", idxc, Small, Italic],
        panel["1. Geometry", expl["Geometry"]],
        panel["2. TetradData", expl["TetradData"]],
        panel["3. DGREMFields", expl["DGREMFields"]],
        panel["4. NesterWitten", expl["NesterWitten"]],
        panel["5. SparlingSec", expl["SparlingSec"]],
        panel["6. ChargeSec", expl["ChargeSec"]],
        panel["7. Diagnostics", diag],
        invPanel},
       Spacings -> 1.5],
      Background -> White, FrameMargins -> 14, RoundingRadius -> 8,
      FrameStyle -> GrayLevel[0.7], BaseStyle -> {FontColor -> ink}]
  ];

DGREMExploreReport[expl_Association, mode_] :=
  DGREMFailure["DGREMUnknownReportMode",
    "Mode must be \"Association\", \"Summary\", \"Latex\", \"Notebook\" or \"Verbose\".",
    <|"Mode" -> mode|>];

(* ---- LaTeX convenience ---- *)
DGREMLatex[expl_Association] := DGREMExploreReport[expl, "Latex"];
DGREMLatex[expl_Association, key_String] :=
  Module[{all = Join[expl["Geometry"], expl["TetradData"], expl["DGREMFields"],
                     expl["NesterWitten"], expl["SparlingSec"], expl["ChargeSec"]]},
    If[KeyExistsQ[all, key], latexLine[expl["Symbols"], key, all[key], expl["Assumptions"]],
      DGREMFailure["DGREMUnknownKey", "No such payload key.", <|"Key" -> key|>]]];
DGREMLatex[expr_, sym_String] := sym <> " = " <> ToString[expr, TeXForm];

(* ================================================================== *)
(*  Observer / tetrad comparison                                       *)
(* ================================================================== *)

compareExplorations[e1_, e2_, label_] :=
  Module[{assum, qd, regObs, invc, names},
    assum = And[e1["Assumptions"], e2["Assumptions"]];
    (* field/source quantity differences *)
    qd = Association[# ->
       <|"1" -> e1["DGREMFields"][#], "2" -> e2["DGREMFields"][#],
         "Delta" -> Simplify[e1["DGREMFields"][#] - e2["DGREMFields"][#], assum]|> & /@ {"E", "B", "D", "H"}];
    qd = Join[qd,
       Association[# ->
         <|"1" -> e1["SparlingSec"][#], "2" -> e2["SparlingSec"][#],
           "Delta" -> Simplify[e1["SparlingSec"][#] - e2["SparlingSec"][#], assum]|> & /@ {"Rho", "S"}]];
    (* invariant comparison *)
    names = Keys[e1["Invariants"]];
    invc = Association[# ->
       <|"1" -> e1["Invariants"][#], "2" -> e2["Invariants"][#],
         "Equal?" -> TrueQ[Simplify[e1["Invariants"][#] - e2["Invariants"][#] == 0, assum]],
         "PredictedInvariant" -> Lookup[$DGREMInvariantRegistry, #, <|"Observer" -> False|>]["Observer"]|> & /@ names];
    DGREMObject[DGREMComparisonObject,
      <|"Axis" -> label, "Quantities" -> qd, "Invariants" -> invc,
        "Invariant" -> Select[names, invc[#]["Equal?"] &],
        "Dependent" -> Select[names, ! invc[#]["Equal?"] &]|>,
      <|"Provenance" -> <|"Explore" -> "Phase4.5 comparison", "Axis" -> label|>,
        "Frame" -> <|"Note" -> "two explorations differing along one build axis"|>,
        "Validation" -> <|"Passed" -> True, "Residuals" -> <||>,
          "Checks" -> {"genuine scalars expected in \"Invariant\"; n-projections in \"Dependent\""}|>,
        "CodeGenMeta" -> <|"Role" -> "ComparisonDiagnostic"|>|>]
  ];

DGREMCompareObservers[met_Association, obs1_, obs2_, opts : OptionsPattern[DGREMExplore]] :=
  compareExplorations[
    DGREMExplore[met, "Observer" -> obs1, opts],
    DGREMExplore[met, "Observer" -> obs2, opts], "Observer"];

DGREMCompareTetrads[met_Association, tet1_, tet2_, opts : OptionsPattern[DGREMExplore]] :=
  compareExplorations[
    DGREMExplore[met, "Tetrad" -> tet1, opts],
    DGREMExplore[met, "Tetrad" -> tet2, opts], "Tetrad"];

(* ================================================================== *)
(*  Phase-4.5 self-check (non-gating)                                  *)
(* ================================================================== *)

DGREMExploreInvariantCheck[expl_Association] :=
  Module[{st = expl["Stages"], stagesValid, conv, noRecomp},
    stagesValid = AllTrue[Values[DeleteMissing[st]],
                          (DGREMValidateObject[#] === True) &];
    conv = (DGREMLeviCivitaSymbol[4][[1, 2, 3, 4]] === -1) &&
           (DGREMLeviCivitaSymbol[3][[1, 2, 3]] === 1);
    (* no-recomputation: exposed values are key-identical to the frozen stage objects *)
    noRecomp = And[
      expl["DGREMFields"]["FDown"] === st["FieldStrength"]["FDown"],
      expl["DGREMFields"]["D"] === st["Fields"]["D"],
      expl["NesterWitten"]["DualU"] === st["NesterWitten"]["DualU"],
      expl["SparlingSec"]["Rho"] === st["Sparling"]["Rho"],
      expl["ChargeSec"]["q"] === st["Charges"]["QB25"]];
    <|"StagesValidOK" -> stagesValid,
      "ConventionInheritedOK" -> conv,   (* \[Epsilon]_{0123}=-1 (rank 4); \[Epsilon]_{123}=+1 (rank 3) *)
      "NoRecomputationOK" -> noRecomp,    (* INV-E1 structural check *)
      "ObserverInvariantList" ->
        Select[Keys[expl["Invariants"]],
          Lookup[$DGREMInvariantRegistry, #, <|"Observer" -> False|>]["Observer"] &],
      "Note" -> "Phase 4.5 is non-gating; use DGREMCompareObservers for the cross-observer scalar test."|>
  ];

End[];        (* `Private` *)
EndPackage[]; (* DGREMExplore` *)
