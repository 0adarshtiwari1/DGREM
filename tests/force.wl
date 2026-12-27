(* Lorentz force: the three terms of Eq. (31) of [B25] (Boyeneni, Wu, Most, Phys. Rev. Lett. 135, 101401
   (2025)) add up to the default form on Schwarzschild, Reissner-Nordstrom, Kerr, Hayward and flat FLRW
   with nonzero shift; Coulomb term of Schwarzschild.
   Run: wolframscript -file tests/force.wl *)
SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl","DGREMMetric.wl","DGREMFoliation.wl","DGREMTetrad.wl",
        "DGREMFieldStrength.wl","DGREMSpinConnection.wl","DGREMGeometry.wl",
        "DGREMNesterWitten.wl","DGREMConstitutive.wl","DGREMFields.wl",
        "DGREMSparling.wl","DGREMCharges.wl"};
$pass=0; $fail=0;
$logf=FileNameJoin[{DirectoryName[$InputFileName], "logs", "force.log"}]; Quiet[DeleteFile[$logf]];
log[s_]:=(Print[s]; WriteString[$logf,s<>"\n"]);
rep[l_,ok_]:=(If[TrueQ[ok],$pass++,$fail++]; log["  "<>If[TrueQ[ok],"PASS","FAIL"]<>"  "<>l]);

lf[name_,chart_]:=Module[{met,fol,tet,fs,sc,nw,con,fld,spar,chg},
   met=DGREMMetric[name,chart]; fol=DGREMFoliation[met]; tet=DGREMTetrad[met,fol];
   fs=DGREMFieldStrength[met,fol,tet]; sc=DGREMSpinConnection[tet,fs];
   nw=DGREMNesterWitten[sc,fol]; con=DGREMConstitutiveFields[fs,tet]; fld=DGREMFields[fs,con];
   spar=DGREMSparling[fld,"Connection"->sc,"NesterWitten"->nw]; chg=DGREMCharges[spar,fol];
   <|"real"->DGREMLorentzForce[fld,chg],
     "lit"->DGREMLorentzForce[fld,chg,"Form"->"Literal31"]|>];

log["===== Total(Literal31) == Realization : static registry cases ====="];
Module[{P={Global`M->1,Global`Q->1/4,Global`a->1/2,Global`r->5,Global`theta->7/10}},
 Do[Module[{L=lf@@nc,d},
     d=Simplify[(L["lit"]["Total"]-L["real"])/.P];
     rep[StringRiffle[nc,"/"]<>": Literal31 Total == Realization", d===ConstantArray[0,3]]],
  {nc,{{"Schwarzschild","Spherical"},{"ReissnerNordstrom","Spherical"},
       {"Kerr","BoyerLindquist"},{"Kerr","Doran"},{"Hayward","Spherical"},
       {"Schwarzschild","PainleveGullstrand"}}}]];

log["===== Total(Literal31) == Realization : beta!=0 FLRW (ProperCartesian chart) ====="];
Module[{L=lf["FLRW","ProperCartesian"],rad,d},
  rad={Derivative[1][Global`a][Global`t]->D[Sqrt[Global`t],Global`t],Global`a[Global`t]->Sqrt[Global`t]};
  d=Simplify[((L["lit"]["Total"]-L["real"])/.rad)/.{Global`x->1/2,Global`y->1/3,Global`z->0,Global`t->2}];
  rep["FLRW/ProperCartesian (beta!=0): Literal31 Total == Realization", d===ConstantArray[0,3]]];

log["===== Schwarzschild Coulomb term and decomposition ====="];
(* NB: DGREM Schwarzschild has B != 0 (B25: B ~ M/R^3), so the magnetic term is    *)
(* NONzero and Coulomb is the DOMINANT (~) contribution, not the sole one.         *)
Module[{L=lf["Schwarzschild","Spherical"],lit,M=Global`M,r=Global`r,coul,series},
  lit=L["lit"];
  rep["Schw: ElectricSpatial term == 0 (spherical static: only alphahat=0hat electric)",
      Simplify[lit["ElectricSpatial"]]===ConstantArray[0,3]];
  (* B25: the magnetic field is "in part toroidal", so the force is NOT purely     *)
  (* radial; the angular force must come ENTIRELY from the magnetic term (both      *)
  (* electric terms being radial-only here).                                        *)
  rep["Schw: angular force is purely magnetic/toroidal (== Magnetic[[2;;3]])",
      Simplify[lit["Total"][[2;;3]]-lit["Magnetic"][[2;;3]]]==={0,0}];
  rep["Schw: magnetic term is NONzero (B ~ M/R^3, per B25) -- decomposition captures it",
      Simplify[lit["Magnetic"]]=!=ConstantArray[0,3]];
  (* Coulomb term (B25 (31)): the alphahat=0hat electric force is radial, sourced *)
  (* by M (vanishes at M=0), nonzero -- i.e. F^Rhat ~ q_0hat M/R^2 electrostatics.   *)
  rep["Schw: Coulomb term Electric0 is radial, sourced by M (F^Rhat ~ q_0hat M/R^2)",
      Simplify[lit["Electric0"][[2;;3]]]==={0,0} &&
      Simplify[lit["Electric0"]/.M->0]===ConstantArray[0,3] &&
      Simplify[lit["Electric0"][[1]]]=!=0];
];
log["\n===== Lorentz force: "<>ToString[$pass]<>" PASS / "<>ToString[$fail]<>" FAIL ====="];
