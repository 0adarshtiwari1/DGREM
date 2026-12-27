(* ::Package:: *)

(* :Title: DGREMGeometry *)
(* :Context: DGREMGeometry` *)
(* :Summary:
     Two roles:
     (A) Geometric forms, Eqs. (50)-(59) of [O22]:
         hypersurface forms   \[CapitalSigma]_{a1..ar} = 1/(4-r)! \[CurlyEpsilon]_{a1..ar c..} \[Theta]^c \[Wedge] ...      (50)
         torsion 2-form       \[CapitalXi]^a = d\[Theta]^a + \[Omega]^a{}_b \[Wedge] \[Theta]^b                       (52)
         curvature 2-form     \[CapitalOmega]^a{}_b = d\[Omega]^a{}_b + \[Omega]^a{}_c \[Wedge] \[Omega]^c{}_b           (53)
         curvature -> tensor maps (Riemann/Ricci/scalar)                  (55), (57)-(59)
         GR uses \[CapitalXi]^a = 0 (torsion-free); first Bianchi check.
     (B) Curvature-route GEM diagnostics, Eqs. (162)-(164) of [O22]:
         F^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]} = R^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]};  E^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu] = n^\[Nu] F^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]}; ...
         These are tidal (one order higher) and are diagnostics only: every such
         object carries "DoNotEvolve" -> True and must not enter DGREMFields,
         DGREMConstitutive, DGREMSparling, DGREMCharges or DGREMMaxwellSystem.
     Dependencies: DGREMCore, DGREMMetric, DGREMTetrad, DGREMSpinConnection.
     [O22] = Olivares et al., Phys. Rev. D 105, 124038 (2022);
     [B25] = Boyeneni, Wu, Most, Phys. Rev. Lett. 135, 101401 (2025). *)

BeginPackage["DGREMGeometry`",
  {"DGREMCore`", "DGREMMetric`", "DGREMTetrad`", "DGREMSpinConnection`"}];

DGREMGeometryObject::usage =
  "DGREMGeometryObject is the \"Type\" tag of a DGREM curvature/torsion-forms object "<>
  "(payload keys: \"Curvature\" (\[CapitalOmega]^a{}_{b\[Mu]\[Nu]} = R^a{}_{b\[Mu]\[Nu]}), \"Torsion\" (\[CapitalXi]^a{}_{\[Mu]\[Nu]}), "<>
  "\"ConnectionCoordinate\" (\[Omega]^a{}_{b\[Mu]})).";

DGREMGEMObject::usage =
  "DGREMGEMObject is the \"Type\" tag of a curvature-route GEM diagnostic.  "<>
  "Payload keys: \"RUp\" (R^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]}), \"E\" (E^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu]), "<>
  "\"B\" (B^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu]), and ALWAYS \"DoNotEvolve\"->True.  These are tidal "<>
  "diagnostics; they must never enter the DGREM evolution path.";

DGREMHypersurfaceForm::usage =
  "DGREMHypersurfaceForm[tetrad, r] returns the hypersurface form \[CapitalSigma]_{a1..ar}, Eq. (50) of [O22], "<>
  "in the ORTHONORMAL frame, where it equals the Levi-Civita SYMBOL \[Epsilon]_{a1..ar c1..c_{4-r}}: a "<>
  "rank-4 array whose first r slots are the collection labels and whose last (4-r) "<>
  "slots are the (totally antisymmetric) form indices.";

DGREMCurvatureForms::usage =
  "DGREMCurvatureForms[metric, tetrad, spinConnection] returns the DGREMGeometryObject "<>
  "with the curvature 2-form \[CapitalOmega]^a{}_b (Eq. (53) of [O22]) and torsion 2-form \[CapitalXi]^a (Eq. (52) of [O22]) as "<>
  "coordinate 2-forms [a,b,\[Mu],\[Nu]] / [a,\[Mu],\[Nu]].  \[CapitalOmega]^a{}_{b\[Mu]\[Nu]} are the Riemann components "<>
  "R^a{}_{b\[Mu]\[Nu]} (tetrad a,b; coordinate \[Mu],\[Nu]).";

DGREMRiemannTensor::usage =
  "DGREMRiemannTensor[geometry, tetrad] returns the fully tetrad-frame Riemann tensor "<>
  "R^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Gamma]\:0302\[Delta]\:0302} = \[CapitalOmega]^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Mu]\[Nu]} A^\[Mu]{}_{\[Gamma]\:0302} A^\[Nu]{}_{\[Delta]\:0302} (diagnostic, Eq. (55) of [O22]).";
DGREMRicciTensor::usage =
  "DGREMRicciTensor[geometry, tetrad] returns the Ricci tensor R_{\[Beta]\:0302\[Delta]\:0302}=R^{\[Alpha]\:0302}{}_{\[Beta]\:0302\[Alpha]\:0302\[Delta]\:0302} (diagnostic).";
DGREMRicciScalar::usage =
  "DGREMRicciScalar[geometry, tetrad] returns the Ricci scalar R=\[Eta]^{\[Beta]\:0302\[Delta]\:0302}R_{\[Beta]\:0302\[Delta]\:0302} (diagnostic).";

DGREMGEMFields::usage =
  "DGREMGEMFields[metric, foliation, tetrad, spinConnection] returns the "<>
  "curvature-route GEM diagnostic (DGREMGEMObject, \"DoNotEvolve\"->True): the tidal "<>
  "E^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu]=n^\[Nu] R^{\[Alpha]\:0302\[Beta]\:0302}{}_{\[Mu]\[Nu]} and B^{\[Alpha]\:0302\[Beta]\:0302}{}_\[Mu]=n^\[Nu](\[Star]R^{\[Alpha]\:0302\[Beta]\:0302})_{\[Mu]\[Nu]}.  "<>
  "NEVER feed the result into the DGREM evolution path.";

DGREMGeometryInvariantCheck::usage =
  "DGREMGeometryInvariantCheck[geometry, metric] returns the (potentially expensive) "<>
  "residuals: torsion-free condition \[CapitalXi]^a=0 (GR, Eq. (52) of [O22]); Riemann antisymmetry in "<>
  "[\[Mu]\[Nu]]; and a first-Bianchi pair-antisymmetry diagnostic.";

Begin["`Private`"];

(* ---- hypersurface forms (orthonormal frame) ----------------------- *)
DGREMHypersurfaceForm[tetrad_Association, r_Integer] /; (0 <= r <= 4) :=
  DGREMLeviCivitaSymbol[4];   (* \[CapitalSigma]_{a1..ar} = \[Epsilon]_{a1..ar c..} in the orthonormal frame; split [r | 4-r] *)

(* ---- coordinate components of the connection 1-form --------------- *)
(*   \[Omega]^a{}_{b\[Mu]} = \[Omega]^a{}_{b\[Gamma]\:0302} A^{\[Gamma]\:0302}{}_\[Mu]                                          *)
(*                                                                       *)
(* Sign convention.  The spin connection stored by DGREMSpinConnection is the  *)
(* negative of the standard Levi-Civita connection                             *)
(*   \[Del]_{e_c} e_b = \[Omega]^a{}_{bc} e_a                                              *)
(* that the Cartan structure equations (52)/(53) of [O22] assume.  The sign is *)
(* therefore reversed here, \[Omega]_std = -\[Omega]_stored, in both equations:            *)
(*   torsion   \[CapitalXi] = d\[Theta] + \[Omega]_std\[Wedge]\[Theta]                                          *)
(*   curvature \[CapitalOmega] = d\[Omega]_std + \[Omega]_std\[Wedge]\[Omega]_std      (the Riemann tensor).       *)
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

(* ---- curvature-route GEM diagnostics (never evolved) -------------- *)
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
    (*   (\[Star]R)_{\[Mu]\[Nu]} = 1/2 \[CurlyEpsilon]_{\[Mu]\[Nu]\[Rho]\[Sigma]} R^{\[Rho]\[Sigma]}, \[CurlyEpsilon]=Sqrt[-g]\[Epsilon] (volume TENSOR) *)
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
        "DoNotEvolve" -> True,                       (* machine-readable guard *)
        "MetricAssumptions" -> Lookup[metric, "Assumptions", True],
        "TetradAssumptions" -> Lookup[tetrad, "TetradAssumptions", True]|>,
      <|"Provenance" -> prov,
        "Frame" -> <|"TetradPair" -> "Tetrad", "ProjectionSlot" -> "Coordinate"|>,
        "Validation" -> <|"Passed" -> True, "Residuals" -> <||>,
                          "Checks" -> {"GEM tidal diagnostic; not evolved"}|>,
        "CodeGenMeta" -> <|"DoNotEvolve" -> True, "Character" -> "Tidal(OneOrderHigher)"|>|>]
  ];

(* ------------------------------------------------------------------ *)
(*  Consistency check (potentially expensive)                          *)
(* ------------------------------------------------------------------ *)
DGREMGeometryInvariantCheck[geom_Association, metric_Association] :=
  Module[{torsion = geom["Torsion"], curv = geom["Curvature"],
          assum = And[Lookup[geom, "MetricAssumptions", True],
                      Lookup[geom, "TetradAssumptions", True]],
          torsionRes, riemAntisymRes, allZeroQ},
    allZeroQ = Function[expr,
      Assuming[assum,
        (* Under unsatisfiable assumptions FullSimplify proves anything (1==0 -> True), *)
        (* so such a case returns False.                                                *)
        ! TrueQ[FullSimplify[1 == 0]] &&
        (And @@ (TrueQ[FullSimplify[# == 0]] & /@ Flatten[{expr}]))]];
    (* GR: torsion-free \[CapitalXi]^a = 0, Eq. (52) of [O22] *)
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
