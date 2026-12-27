(* Matter terms for a perfect fluid on flat FLRW (radiation and dust, with zero and nonzero shift):
   projections, matter balance (90), exchange term Q and current J, against values computed
   independently with SymPy; and their vanishing for Schwarzschild.
   Run: wolframscript -file tests/matter.wl *)
SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl","DGREMMetric.wl","DGREMFoliation.wl","DGREMTetrad.wl",
        "DGREMFieldStrength.wl","DGREMSpinConnection.wl","DGREMGeometry.wl",
        "DGREMNesterWitten.wl","DGREMConstitutive.wl","DGREMFields.wl",
        "DGREMSparling.wl","DGREMCharges.wl","DGREMMatter.wl","DGREMMaxwellSystem.wl"};
$pass=0; $fail=0;
$logf=FileNameJoin[{DirectoryName[$InputFileName], "logs", "matter.log"}]; Quiet[DeleteFile[$logf]];
log[s_]:=(Print[s]; WriteString[$logf,s<>"\n"]);
rep[l_,ok_]:=(If[TrueQ[ok],$pass++,$fail++]; log["  "<>If[TrueQ[ok],"PASS","FAIL"]<>"  "<>l]);
near[x_,y_]:=NumericQ[x]&&Abs[x-y]<10^-9 Max[1,Abs[y]];
tt=Global`t;
radRule={Derivative[2][Global`a][tt]->D[Sqrt[tt],{tt,2}],Global`a'[tt]->D[Sqrt[tt],tt],Global`a[tt]->Sqrt[tt]};
dustRule={Derivative[2][Global`a][tt]->D[tt^(2/3),{tt,2}],Global`a'[tt]->D[tt^(2/3),tt],Global`a[tt]->tt^(2/3)};
P1={Global`x->1/2,Global`y->1/3,Global`z->0,tt->2};
P2={Global`x->1,Global`y->1/4,Global`z->1/5,tt->3};

fluidSys[chart_,wfac_]:=Module[{met,fol,tet,fs,sc,nw,con,fld,spar,chg,nUp,gU,gD,aUp,rhoF,pr,Tmix,Tup,matter},
   met=DGREMMetric["FLRW",chart]; fol=DGREMFoliation[met]; tet=DGREMTetrad[met,fol];
   fs=DGREMFieldStrength[met,fol,tet]; sc=DGREMSpinConnection[tet,fs];
   nw=DGREMNesterWitten[sc,fol]; con=DGREMConstitutiveFields[fs,tet]; fld=DGREMFields[fs,con];
   spar=DGREMSparling[fld,"Connection"->sc,"NesterWitten"->nw]; chg=DGREMCharges[spar,fol];
   nUp=fol["NUp"]; gU=met["gUp"]; gD=met["gDown"]; aUp=tet["AUp"];
   rhoF=3(Global`a'[tt]/Global`a[tt])^2/(8 Pi); pr=wfac rhoF;
   Tmix=((rhoF+pr) Outer[Times,nUp,nUp]+pr gU) . gD;
   Tup=Table[Sum[Tmix[[mu,nu]] aUp[[nu,lab]],{nu,4}],{mu,4},{lab,4}];
   matter=DGREMMatterProjections[DGREMMatter[Tup],fol];
   <|"sys"->DGREMEvolutionSystem[fld,con,chg,fol,matter,"Tetrad"->tet],
     "matter"->matter,"fld"->fld,"coords"->met["Coords"]|>];

bal[chart_,wfac_,rule_,pt_]:=Module[{S,e90,dens,flux,src,sp3},
   S=fluidSys[chart,wfac]; sp3=S["coords"][[2;;4]];
   e90=S["sys"]["Equations"]["(90)"]; dens=e90["DensityVar"]; flux=e90["Flux"]; src=e90["Source"];
   Simplify[(Table[D[dens[[a]],tt]-Sum[D[flux[[a,i]],sp3[[i]]],{i,3}]-src[[a]],{a,4}]/.rule)/.pt]];

log["===== P_a, S^i_a projections (76) vs independent SymPy values ====="];
Module[{S,Pv,Sv},
  S=fluidSys["Cartesian",1/3]; Pv=Simplify[(S["matter"]["P"]/.radRule)/.tt->2];
  Sv=Simplify[(S["matter"]["S"]/.radRule)/.tt->2];
  rep["FLRW radiation t=2: P = {3/(128 Pi),0,0,0}", near[Pv[[1]],3/(128 Pi)]&&Pv[[2;;4]]=={0,0,0}];
  rep["FLRW radiation t=2: S^i_j = Sqrt2/(256 Pi) delta",
      And@@Table[near[Sv[[i+1,i+1]],Sqrt[2]/(256 Pi)],{i,3}]];
];
log["===== matter (90) balance = 0 on-shell ====="];
rep["radiation comoving (beta=0) t=2: (90) residual 0", bal["Cartesian",1/3,radRule,P1]===ConstantArray[0,4]];
rep["radiation comoving (beta=0) t=3: (90) residual 0", bal["Cartesian",1/3,radRule,P2]===ConstantArray[0,4]];
rep["dust comoving (beta=0) t=2: (90) residual 0",      bal["Cartesian",0,dustRule,P1]===ConstantArray[0,4]];
rep["radiation ProperCartesian (beta!=0) t=2: (90) residual 0", bal["ProperCartesian",1/3,radRule,P1]===ConstantArray[0,4]];
rep["radiation ProperCartesian (beta!=0) t=3: (90) residual 0", bal["ProperCartesian",1/3,radRule,P2]===ConstantArray[0,4]];
rep["dust ProperCartesian (beta!=0) t=2: (90) residual 0 (tests beta^k P of (80))",
    bal["ProperCartesian",0,dustRule,P1]===ConstantArray[0,4]];
log["===== exchange term Q0 = independent value; matter current J nonzero ====="];
Module[{S,Q0,jM},
  S=fluidSys["Cartesian",1/3]; Q0=Simplify[(S["sys"]["Sources"]["Q"][[1]]/.radRule)/.tt->2];
  rep["exchange Q0 (radiation t=2) = +3/(512 Pi)", near[Q0,3/(512 Pi)]];
  S=fluidSys["ProperCartesian",0];
  jM=Simplify[(S["sys"]["Fluxes"]["J(80)"]/.dustRule)/.P1];
  rep["dust beta!=0: jMat != 0 (beta^k P present)", jM=!=ConstantArray[0,{4,3}]];
];
log["===== vacuum: no matter current, no exchange term ====="];
Module[{met,fol,tet,fs,sc,nw,con,fld,spar,chg,matter,sys},
  met=DGREMMetric["Schwarzschild","Spherical"]; fol=DGREMFoliation[met]; tet=DGREMTetrad[met,fol];
  fs=DGREMFieldStrength[met,fol,tet]; sc=DGREMSpinConnection[tet,fs];
  nw=DGREMNesterWitten[sc,fol]; con=DGREMConstitutiveFields[fs,tet]; fld=DGREMFields[fs,con];
  spar=DGREMSparling[fld,"Connection"->sc,"NesterWitten"->nw]; chg=DGREMCharges[spar,fol];
  matter=DGREMMatterProjections[DGREMMatter["Vacuum"],fol];
  sys=DGREMEvolutionSystem[fld,con,chg,fol,matter,"Tetrad"->tet];
  rep["Schwarzschild vacuum: jMat == 0", Simplify[sys["Fluxes"]["J(80)"]]===ConstantArray[0,{4,3}]];
  rep["Schwarzschild vacuum: qExch == 0", Simplify[sys["Sources"]["Q"]]===ConstantArray[0,4]];
];
log["\n===== Matter sector: "<>ToString[$pass]<>" PASS / "<>ToString[$fail]<>" FAIL ====="];
