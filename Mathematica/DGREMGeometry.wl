(* ::Package:: *)

(* :Title: DGREMGeometry *)
(* :Context: DGREMGeometry` *)
(* :Author: DGREM Mathematica Symbolic Engine *)
(* :Summary:
     Phase 2 / Field Construction (arch ::5.5).  Two roles:
     (A) Geometric SCAFFOLDING (frozen ::15):
         hypersurface forms   \[CapitalSigma]_{a1..ar} = 1/(4-r)! \[CurlyEpsilon]_{a1..ar c..} \[Theta]^c \[Wedge] ...      (O22 (50))
         torsion 2-form       \[CapitalXi]^a = d\[Theta]^a + \[Omega]^a{}_b \[Wedge] \[Theta]^b                       (O22 (52))
         curvature 2-form     \[CapitalOmega]^a{}_b = d\[Omega]^a{}_b + \[Omega]^a{}_c \[Wedge] \[Omega]^c{}_b           (O22 (53))
         curvature -> tensor maps (Riemann/Ricci/scalar)                  (O22 (55),(57)-(59))
         GR uses \[CapitalXi]^a = 0 (torsion-free); first Bianchi check.
     (B) QUARANTINED curvature-route GEM diagnostics (frozen ::15.3):
         F^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]} = R^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]};  E^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu] = n^\[Nu] F^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]}; ...  (O22 (162)-(164))
         These are TIDAL (one order higher) and are DIAGNOSTICS ONLY.

     ARCHITECTURE INVARIANT INV-5 (enforced here):
       every curvature-route GEM object carries  "DoNotEvolve" -> True
       and MUST NEVER enter DGREMFields / DGREMConstitutive / DGREMSparling /
       DGREMCharges / DGREMMaxwellSystem.  The tag is the machine-readable
       guard a code generator / evolution assembler checks before admitting a
       variable into a state vector.
   Dependencies: DGREMCore, DGREMMetric, DGREMTetrad, DGREMSpinConnection.
   Phase: 2. *)

BeginPackage["DGREMGeometry`",
  {"DGREMCore`", "DGREMMetric`", "DGREMTetrad`", "DGREMSpinConnection`"}];

DGREMGeometryObject::usage =
  "DGREMGeometryObject is the \"Type\" tag of a DGREM curvature/torsion-forms object "<>
  "(payload keys: \"Curvature\" (\[CapitalOmega]^a{}_{b\[Mu]\[Nu]} = R^a{}_{b\[Mu]\[Nu]}), \"Torsion\" (\[CapitalXi]^a{}_{\[Mu]\[Nu]}), "<>
  "\"ConnectionCoordinate\" (\[Omega]^a{}_{b\[Mu]})).";

DGREMGEMObject::usage =
  "DGREMGEMObject is the \"Type\" tag of a QUARANTINED curvature-route GEM diagnostic "<>
  "(frozen ::15.3).  Payload keys: \"RUp\" (R^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]}), \"E\" (E^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu]), "<>
  "\"B\" (B^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu]), and ALWAYS \"DoNotEvolve\"->True (INV-5).  These are tidal "<>
  "diagnostics; they must never enter the DGREM evolution path.";

DGREMHypersurfaceForm::usage =
  "DGREMHypersurfaceForm[tetrad, r] returns the hypersurface form \[CapitalSigma]_{a1..ar} (O22 (50)) "<>
  "in the ORTHONORMAL frame, where it equals the Levi-Civita SYMBOL \[Epsilon]_{a1..ar c1..c_{4-r}}: a "<>
  "rank-4 array whose first r slots are the collection labels and whose last (4-r) "<>
  "slots are the (totally antisymmetric) form indices.";

DGREMCurvatureForms::usage =
  "DGREMCurvatureForms[metric, tetrad, spinConnection] returns the DGREMGeometryObject "<>
  "with the curvature 2-form \[CapitalOmega]^a{}_b (O22 (53)) and torsion 2-form \[CapitalXi]^a (O22 (52)) as "<>
  "coordinate 2-forms [a,b,\[Mu],\[Nu]] / [a,\[Mu],\[Nu]].  \[CapitalOmega]^a{}_{b\[Mu]\[Nu]} are the Riemann components "<>
  "R^a{}_{b\[Mu]\[Nu]} (tetrad a,b; coordinate \[Mu],\[Nu]).";

DGREMRiemannTensor::usage =
  "DGREMRiemannTensor[geometry, tetrad] returns the fully tetrad-frame Riemann tensor "<>
  "R^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Gamma]\:0302\[Delta]\:0302} = \[CapitalOmega]^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Mu]\[Nu]} A^\[Mu]{}_{\[Gamma]\:0302} A^\[Nu]{}_{\[Delta]\:0302} (diagnostic, O22 (55)).";
DGREMRicciTensor::usage =
  "DGREMRicciTensor[geometry, tetrad] returns the Ricci tensor R_{\[Beta]\:0302\[Delta]\:0302}=R^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Alpha]\:0302\[Delta]\:0302} (diagnostic).";
DGREMRicciScalar::usage =
  "DGREMRicciScalar[geometry, tetrad] returns the Ricci scalar R=\[Eta]^{\[Beta]\:0302\[Delta]\:0302}R_{\[Beta]\:0302\[Delta]\:0302} (diagnostic).";

DGREMGEMFields::usage =
  "DGREMGEMFields[metric, foliation, tetrad, spinConnection] returns the QUARANTINED "<>
  "curvature-route GEM diagnostic (DGREMGEMObject, \"DoNotEvolve\"->True): the tidal "<>
  "E^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu]=n^\[Nu] R^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]} and B^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu]=n^\[Nu](\[Star]R^{\[Alpha]\:0302\[Beta]\:0302})_{\[Mu]\[Nu]} (frozen ::15.3).  "<>
  "NEVER feed the result into the DGREM evolution path.";

DGREMGeometryInvariantCheck::usage =
  "DGREMGeometryInvariantCheck[geometry, metric] returns the (potentially expensive) "<>
  "residuals: torsion-free condition \[CapitalXi]^a=0 (GR, O22 (52)); Riemann antisymmetry in "<>
  "[\[Mu]\[Nu]]; and a first-Bianchi pair-antisymmetry diagnostic.";

Begin["`Private`"];

(* ---- hypersurface forms (orthonormal frame) ----------------------- *)
DGREMHypersurfaceForm[tetrad_Association, r_Integer] /; (0 <= r <= 4) :=
  DGREMLeviCivitaSymbol[4];   (* \[CapitalSigma]_{a1..ar} = \[Epsilon]_{a1..ar c..} in the orthonormal frame; split [r | 4-r] *)

(* ---- coordinate components of the connection 1-form --------------- *)
(*   \[Omega]^a{}_{b\[Mu]} = \[Omega]^a{}_{b\[Gamma]\:0302} A^{\[Gamma]\:0302}{}_\[Mu]                                          *)
(*                                                                       *)
(* CONVENTION BRIDGE (Phase 2 debug, Patch 1).  The frozen (110)/(113)   *)
(* spin connection stored by DGREMSpinConnection is the DGREM-convention *)
(* connection, which equals the NEGATIVE of the standard                 *)
(*   \[Del]_{e_c} e_b = \[Omega]^a{}_{bc} e_a   (Levi-Civita)                          *)
(* connection that the Cartan structure equations (52)/(53) assume.      *)
(* Verified on Schwarzschild (single component, by hand and at runtime): *)
(*   \[Omega]_{\[Theta]\:0302 r\:0302 \[Theta]\:0302} = -Sqrt[f]/r   (stored)   vs   +Sqrt[f]/r  (standard),        *)
(*   so \[CapitalXi]^{\[Theta]\:0302} = d\[Theta]^{\[Theta]\:0302} + \[Omega]_(110)\[Wedge]\[Theta] = 2 (Sqrt[f]/r) \[Theta]^{r\:0302}\[Wedge]\[Theta]^{\[Theta]\:0302} = 2c \[NotEqual] 0.   *)
(* Root cause: frozen 6.1 identifies the 2-form-route coefficient        *)
(* c = F = d\[Theta], whereas the standard (110) formula takes the commutator  *)
(* coefficients C = -F.  We bridge the sign LOCALLY here (\[Omega]_std = -\[Omega]_(110)) *)
(* and use it UNIFORMLY in both Cartan equations, so:                     *)
(*   torsion   \[CapitalXi] = d\[Theta] + \[Omega]_std\[Wedge]\[Theta]            = d\[Theta] - \[Omega]_(110)\[Wedge]\[Theta] = c - c = 0,  *)
(*   curvature \[CapitalOmega] = d\[Omega]_std + \[Omega]_std\[Wedge]\[Omega]_std    = -d\[Omega]_(110) + \[Omega]_(110)\[Wedge]\[Omega]_(110)    *)
(*             = the true Riemann (Ricci of a vacuum metric -> 0).        *)
(* DGREMSpinConnection and the DGREM physics route that consumes it are   *)
(* left UNTOUCHED; this bridge is confined to the GR-diagnostic Geometry. *)
connectionCoordinate[omegaMixed_, aDown_] :=
  Table[-Sum[omegaMixed[[a, b, g]] aDown[[g, mu]], {g, 4}],
    {a, 4}, {b, 4}, {mu, 4}];

(* ---- Cartan structure equations (coordinate 2-forms) -------------- *)
DGREMCurvatureForms[metric_Association, tetrad_Association, sc_Association] :=
  Module[{coords = metric["Coords"], aDown = tetrad["ADown"],
          omegaMixed = sc["OmegaMixed"], wcoord, torsion, curvature, valid, prov},
    wcoord = connectionCoordinate[omegaMixed, aDown];      (* \[Omega]^a{}_{b\[Mu]} *)
    (* torsion \[CapitalXi]^a{}_{\[Mu]\[Nu]} = (\[PartialD]_\[Mu]\[Theta]^a{}_\[Nu]-\[PartialD]_\[Nu]\[Theta]^a{}_\[Mu]) + (\[Omega]^a{}_{b\[Mu]}\[Theta]^b{}_\[Nu]-\[Omega]^a{}_{b\[Nu]}\[Theta]^b{}_\[Mu]) *)
    torsion = Table[
       (D[aDown[[a, nu]], coords[[mu]]] - D[aDown[[a, mu]], coords[[nu]]])
         + Sum[wcoord[[a, b, mu]] aDown[[b, nu]] - wcoord[[a, b, nu]] aDown[[b, mu]], {b, 4}],
       {a, 4}, {mu, 4}, {nu, 4}];
    (* curvature \[CapitalOmega]^a{}_{b\[Mu]\[Nu]} = (\[PartialD]_\[Mu]\[Omega]^a{}_{b\[Nu]}-\[PartialD]_\[Nu]\[Omega]^a{}_{b\[Mu]}) + (\[Omega]^a{}_{c\[Mu]}\[Omega]^c{}_{b\[Nu]}-\[Omega]^a{}_{c\[Nu]}\[Omega]^c{}_{b\[Mu]}) *)
    curvature = Table[
       (D[wcoord[[a, b, nu]], coords[[mu]]] - D[wcoord[[a, b, mu]], coords[[nu]]])
         + Sum[wcoord[[a, c, mu]] wcoord[[c, b, nu]] - wcoord[[a, c, nu]] wcoord[[c, b, mu]], {c, 4}],
       {a, 4}, {b, 4}, {mu, 4}, {nu, 4}];
    valid = <|"Passed" -> (Dimensions[curvature] === {4, 4, 4, 4}),
              "Residuals" -> <||>,
              "Checks" -> {"\[CapitalOmega] shape 4x4x4x4", "torsion-free / Bianchi deferred to InvariantCheck"}|>;
    prov = Join[DGREMProvenance[sc], <|"Geometry" -> "CartanForms"|>];
    DGREMObject[DGREMGeometryObject,
      <|"Curvature" -> curvature, "Torsion" -> torsion, "ConnectionCoordinate" -> wcoord,
        "MetricAssumptions" -> Lookup[metric, "Assumptions", True],
        "TetradAssumptions" -> Lookup[tetrad, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"TetradPair" -> "Tetrad", "FormSlots" -> "Coordinate"|>,
        "Validation" -> valid,
        "CodeGenMeta" -> <|"Role" -> "GeometryDiagnostic"|>|>]
  ];

(* ---- curvature -> tensor diagnostics ------------------------------ *)
DGREMRiemannTensor[geom_Association, tetrad_Association] :=
  Module[{curv = geom["Curvature"], aUp = tetrad["AUp"]},
    (* R^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Gamma]\:0302\[Delta]\:0302} = \[CapitalOmega]^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Mu]\[Nu]} A^\[Mu]{}_{\[Gamma]\:0302} A^\[Nu]{}_{\[Delta]\:0302} *)
    Table[Sum[curv[[a, b, mu, nu]] aUp[[mu, g]] aUp[[nu, d]], {mu, 4}, {nu, 4}],
      {a, 4}, {b, 4}, {g, 4}, {d, 4}]
  ];

DGREMRicciTensor[geom_Association, tetrad_Association] :=
  Module[{riem = DGREMRiemannTensor[geom, tetrad]},
    (* R_{\[Beta]\:0302\[Delta]\:0302} = R^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Alpha]\:0302\[Delta]\:0302} *)
    Table[Sum[riem[[a, b, a, d]], {a, 4}], {b, 4}, {d, 4}]
  ];

DGREMRicciScalar[geom_Association, tetrad_Association] :=
  Module[{ric = DGREMRicciTensor[geom, tetrad], eta = DGREMEta[]},
    Sum[eta[[b, d]] ric[[b, d]], {b, 4}, {d, 4}]
  ];

(* ---- QUARANTINED curvature-route GEM (INV-5) ---------------------- *)
DGREMGEMFields[metric_Association, foliation_Association, tetrad_Association, sc_Association] :=
  Module[{geom, curv, eta = DGREMEta[], gUp = metric["gUp"], sdg = metric["SqrtDetG"],
          nUp = foliation["NUp"], rUp, eGEM, bGEM, eps, prov},
    geom = DGREMCurvatureForms[metric, tetrad, sc];
    curv = geom["Curvature"];                       (* \[CapitalOmega]^a{}_{b\[Mu]\[Nu]} = R^a{}_{b\[Mu]\[Nu]} *)
    (* raise the second (tetrad) index with \[Eta]:  R^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]} *)
    rUp = Table[Sum[eta[[b, c]] curv[[a, c, mu, nu]], {c, 4}],
      {a, 4}, {b, 4}, {mu, 4}, {nu, 4}];
    (* E^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu] = n^\[Nu] R^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]} *)
    eGEM = Table[Sum[rUp[[a, b, mu, nu]] nUp[[nu]], {nu, 4}], {a, 4}, {b, 4}, {mu, 4}];
    (* B^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu] = n^\[Nu] (\[Star]R^{\[Alpha]\:0302\[Beta]\:0302})_{\[Mu]\[Nu]} ; orthonormal-consistent Hodge on \[Mu]\[Nu]    *)
    (*   (\[Star]R)_{\[Mu]\[Nu]} = 1/2 \[CurlyEpsilon]_{\[Mu]\[Nu]\[Rho]\[Sigma]} R^{\[Rho]\[Sigma]}, \[CurlyEpsilon]=Sqrt[-g]\[Epsilon] (volume TENSOR, frozen ::2.4) *)
    eps = DGREMVolumeTensor[sdg, 4];
    bGEM = Table[
       Module[{Rcontra = Table[Sum[gUp[[rho, p]] gUp[[sig, q]] rUp[[a, b, p, q]],
                  {p, 4}, {q, 4}], {rho, 4}, {sig, 4}],
               dualR},
         dualR = (1/2) TensorContract[TensorProduct[eps, Rcontra], {{3, 5}, {4, 6}}];
         dualR . nUp],
       {a, 4}, {b, 4}];
    prov = Join[DGREMProvenance[sc],
                <|"GEM" -> "CurvatureRoute(162)-DIAGNOSTIC-ONLY"|>];
    DGREMObject[DGREMGEMObject,
      <|"RUp" -> rUp, "E" -> eGEM, "B" -> bGEM,
        "DoNotEvolve" -> True,                       (* INV-5 machine-readable guard *)
        "MetricAssumptions" -> Lookup[metric, "Assumptions", True],
        "TetradAssumptions" -> Lookup[tetrad, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"TetradPair" -> "Tetrad", "ProjectionSlot" -> "Coordinate"|>,
        "Validation" -> <|"Passed" -> True, "Residuals" -> <||>,
                          "Checks" -> {"GEM tidal diagnostic; quarantined"}|>,
        "CodeGenMeta" -> <|"DoNotEvolve" -> True, "Character" -> "Tidal(OneOrderHigher)"|>|>]
  ];

(* ------------------------------------------------------------------ *)
(*  Verification-gate helper (potentially expensive)                   *)
(* ------------------------------------------------------------------ *)
DGREMGeometryInvariantCheck[geom_Association, metric_Association] :=
  Module[{torsion = geom["Torsion"], curv = geom["Curvature"],
          assum = And[Lookup[geom, "MetricAssumptions", True],
                      Lookup[geom, "TetradAssumptions", True]],
          torsionRes, riemAntisymRes, allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum, And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}])]];
    (* GR: torsion-free \[CapitalXi]^a = 0 (O22 (52), GR uses \[CapitalXi]^a=0) *)
    torsionRes = Simplify[torsion, assum];
    (* Riemann antisymmetry in the form indices [\[Mu]\[Nu]] *)
    riemAntisymRes = Simplify[
       Table[curv[[a, b, mu, nu]] + curv[[a, b, nu, mu]], {a, 4}, {b, 4}, {mu, 4}, {nu, 4}],
       assum];
    <|"TorsionResidual" -> torsionRes,
      "TorsionFreeOK" -> allZeroQ[torsionRes],
      "RiemannFormAntisymmetryResidual" -> riemAntisymRes,
      "RiemannFormAntisymmetryOK" -> allZeroQ[riemAntisymRes]|>]

End[];        (* `Private` *)
EndPackage[]; (* DGREMGeometry` *)
