(* ==================================================================== *)
(*  FABLE AUDIT PROBE (additive, audit-only).  Nothing frozen modified.  *)
(*  A. Kerr/BL pipeline at an exact numeric point (cross-engine diff).   *)
(*  B. Reissner-Nordstrom: symbolic fields + (77) WITH the EM matter     *)
(*     term (kappa P) -- the matter-coupling sign probe (vacuum-blind).  *)
(*  C. Hayward regular BH via MetricFromComponents + Custom tetrad:      *)
(*     numeric-point fields + core-finiteness of rho.                    *)
(* ==================================================================== *)

SetDirectory["/Users/adarshmac/Projects/DGREM/Mathematica"];
Get /@ {"DGREMCore.wl", "DGREMMetric.wl", "DGREMFoliation.wl", "DGREMTetrad.wl",
        "DGREMFieldStrength.wl", "DGREMSpinConnection.wl", "DGREMGeometry.wl",
        "DGREMNesterWitten.wl", "DGREMConstitutive.wl", "DGREMFields.wl",
        "DGREMSparling.wl", "DGREMMatter.wl", "DGREMCharges.wl",
        "DGREMMaxwellSystem.wl", "DGREMConstraints.wl"};

Print["ORIENTATION: eps4[0123]=", DGREMLeviCivitaSymbol[4][[1,2,3,4]],
      "  eps3[123]=", DGREMLeviCivitaSymbol[3][[1,2,3]]];

buildP[met_, tet_: Automatic] :=
  Module[{fol, tt, fs, sc, nw, con, fld, spar, chg},
    fol = DGREMFoliation[met];
    tt  = If[tet === Automatic, DGREMTetrad[met, fol], tet[met, fol]];
    fs  = DGREMFieldStrength[met, fol, tt];
    sc  = DGREMSpinConnection[tt, fs];
    nw  = DGREMNesterWitten[sc, fol];
    con = DGREMConstitutiveFields[fs, tt];
    fld = DGREMFields[fs, con];
    spar= DGREMSparling[fld, "Connection" -> sc, "NesterWitten" -> nw];
    chg = DGREMCharges[spar, fol];
    <|"met"->met,"fol"->fol,"tet"->tt,"fs"->fs,"sc"->sc,"nw"->nw,"con"->con,
      "fld"->fld,"spar"->spar,"chg"->chg|>];

(* ---------------- A. KERR / BoyerLindquist, exact point -------------- *)
Print["\n===== A. Kerr/BL at {M->1, a->1/2, r->5, theta->7/10} ====="];
Module[{p, pt, nn},
  p = buildP[DGREMMetric["Kerr", "BoyerLindquist"]];
  pt = {Global`M -> 1, Global`a -> 1/2, Global`r -> 5, Global`theta -> 7/10};
  nn[x_] := N[x /. pt, 12];
  Print["Ehat = ", nn[p["con"]["Etetrad"]] // MatrixForm];
  Print["Bhat = ", nn[p["con"]["Btetrad"]] // MatrixForm];
  Print["D    = ", nn[p["fld"]["D"]] // MatrixForm];
  Print["H    = ", nn[p["fld"]["H"]] // MatrixForm];
  Print["Dgeo = ", nn[p["nw"]["D"]] // MatrixForm];
  Print["Hgeo = ", nn[p["nw"]["H"]] // MatrixForm];
  Print["rho  = ", nn[p["spar"]["Rho"]]];
  Print["s    = ", nn[p["spar"]["S"]] // MatrixForm];
  Print["q    = ", nn[p["chg"]["QB25"]]];
  Print["j    = ", nn[p["chg"]["JB25"]] // MatrixForm];
];

(* ---------------- B. Reissner-Nordstrom + EM matter (77) ------------- *)
Print["\n===== B. Reissner-Nordstrom (symbolic) ====="];
Module[{p, assum, r = Global`r, th = Global`theta, M = Global`M, Q = Global`Q,
        pEM, cons, consP, consM, ge, geP, geM},
  p = buildP[DGREMMetric["ReissnerNordstrom", "Spherical"]];
  assum = M > 0 && Q > 0 && r > M + Sqrt[M^2 - Q^2] && M > Q && 0 < th < Pi;
  Print["Ehat = ", Simplify[p["con"]["Etetrad"], assum] // MatrixForm];
  Print["Bhat = ", Simplify[p["con"]["Btetrad"], assum] // MatrixForm];
  Print["D    = ", Simplify[p["fld"]["D"], assum] // MatrixForm];
  Print["H    = ", Simplify[p["fld"]["H"], assum] // MatrixForm];
  Print["rho  = ", Simplify[p["spar"]["Rho"], assum]];
  Print["q    = ", Simplify[p["chg"]["QB25"], assum]];
  Print["D-Dgeo = ", Simplify[p["fld"]["D"] - p["nw"]["D"], assum]];
  Print["H-Hgeo = ", Simplify[p["fld"]["H"] - p["nw"]["H"], assum]];
  (* EM matter: P_ahat = n_mu T^mu_nu A^nu_ahat; energy density Q^2/(8 Pi r^4) *)
  pEM = {Q^2/(8 Pi r^4), 0, 0, 0};
  consP = DGREMConstraints[p["fld"], p["con"], p["fol"], p["chg"],
            "Metric" -> p["met"], "Tetrad" -> p["tet"], "MatterP" -> pEM];
  consM = DGREMConstraints[p["fld"], p["con"], p["fol"], p["chg"],
            "Metric" -> p["met"], "Tetrad" -> p["tet"], "MatterP" -> (-pEM)];
  cons  = DGREMConstraints[p["fld"], p["con"], p["fol"], p["chg"],
            "Metric" -> p["met"], "Tetrad" -> p["tet"]];
  ge  = Simplify[cons["GaussElectric"], assum];
  geP = Simplify[consP["GaussElectric"], assum];
  geM = Simplify[consM["GaussElectric"], assum];
  Print["(77) residual, P=0        -> ", ge];
  Print["(77) residual, P=+EM      -> ", geP, "   (papers' sign: expect 0)"];
  Print["(77) residual, P=-EM      -> ", geM];
  Print["(119) residual            -> ", Simplify[cons["GaussMagnetic"], assum]];
  Print["(117c) residual           -> ", Simplify[cons["Cartan"]["117c"], assum]];
];

(* ---------------- C. Hayward regular BH ------------------------------ *)
Print["\n===== C. Hayward (MetricFromComponents + Custom tetrad) ====="];
Module[{r = Global`r, th = Global`theta, M = Global`M, l = Global`l,
        f, met, fol, tet, p, assum, pt, nn, rho0},
  f = 1 - 2 M r^2/(r^3 + 2 M l^2);
  met = DGREMMetricFromComponents[
    DiagonalMatrix[{-f, 1/f, r^2, r^2 Sin[th]^2}],
    {Global`t, r, th, Global`phi},
    "SqrtDetG" -> r^2 Sin[th],
    "Parameters" -> {M, l},
    "Assumptions" -> (M > 0 && l > 0 && r > 0 && 0 < th < Pi && f > 0),
    "ChartName" -> "Spherical"];
  fol = DGREMFoliation[met];
  tet = DGREMTetrad[met, fol, "Custom",
    "Components" -> DiagonalMatrix[{Sqrt[f], 1/Sqrt[f], r, r Sin[th]}]];
  p = Module[{fs, sc, nw, con, fld, spar, chg},
    fs  = DGREMFieldStrength[met, fol, tet];
    sc  = DGREMSpinConnection[tet, fs];
    nw  = DGREMNesterWitten[sc, fol];
    con = DGREMConstitutiveFields[fs, tet];
    fld = DGREMFields[fs, con];
    spar= DGREMSparling[fld, "Connection" -> sc, "NesterWitten" -> nw];
    chg = DGREMCharges[spar, fol];
    <|"fs"->fs,"nw"->nw,"con"->con,"fld"->fld,"spar"->spar,"chg"->chg|>];
  assum = M > 0 && l > 0 && r > 0 && 0 < th < Pi && f > 0;
  pt = {M -> 1, l -> 1/2, r -> 3, th -> 7/10};
  nn[x_] := N[x /. pt, 12];
  Print["Ehat(num) = ", nn[p["con"]["Etetrad"]] // MatrixForm];
  Print["Bhat(num) = ", nn[p["con"]["Btetrad"]] // MatrixForm];
  Print["D(num)    = ", nn[p["fld"]["D"]] // MatrixForm];
  Print["H(num)    = ", nn[p["fld"]["H"]] // MatrixForm];
  Print["rho(num)  = ", nn[p["spar"]["Rho"]]];
  Print["q(num)    = ", nn[p["chg"]["QB25"]]];
  Print["D-Dgeo    = ", Simplify[p["fld"]["D"] - p["nw"]["D"], assum]];
  rho0 = Simplify[p["spar"]["Rho"][[1]], assum];
  Print["rho0 (symbolic) = ", rho0];
  Print["rho0 core limit r->0 : ", Limit[rho0, r -> 0, Assumptions -> M > 0 && l > 0]];
];
Print["\nPROBE DONE"];
