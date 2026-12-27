(* Matter that moves against the slicing, with lapse and shift.
   Part 1: a metric with free choice of lapse, shift and spatial metric; its matter is taken from the Einstein tensor, which is
   computed here from the metric with a few lines of its own. Such matter is conserved and solves the field equations by
   construction, so every balance law of the evolution system has to close. It has momentum density and stress.
   Part 2: the exchange term against T^{cb} e_b.(nabla_c e_a) from Christoffel symbols, for arbitrary symmetric matter at exact points.
   Part 3: the conservation law of matter in divergence form.
   Run: wolframscript -file tests/moving_matter.wl *)
SetDirectory[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica"}]];
Get /@ {"DGREMCore.wl","DGREMMetric.wl","DGREMFoliation.wl","DGREMTetrad.wl",
        "DGREMFieldStrength.wl","DGREMSpinConnection.wl","DGREMGeometry.wl",
        "DGREMNesterWitten.wl","DGREMConstitutive.wl","DGREMFields.wl",
        "DGREMSparling.wl","DGREMCharges.wl","DGREMMatter.wl","DGREMMaxwellSystem.wl"};
$pass=0; $fail=0;
$logf=FileNameJoin[{DirectoryName[$InputFileName], "logs", "moving_matter.log"}]; Quiet[DeleteFile[$logf]];
log[s_]:=(Print[s]; WriteString[$logf,s<>"\n"]);
rep[l_,ok_]:=(If[TrueQ[ok],$pass++,$fail++]; log["  "<>If[TrueQ[ok],"PASS","FAIL"]<>"  "<>l]);

(* ---- second route: Christoffel symbols and Einstein tensor from the metric alone ---- *)
christoffel[g_,x_]:=Module[{gi=Inverse[g]},Table[Sum[gi[[i,l]](D[g[[l,j]],x[[k]]]+D[g[[l,k]],x[[j]]]-D[g[[j,k]],x[[l]]]),{l,4}]/2,{i,4},{j,4},{k,4}]];
einsteinMixed[g_,x_]:=Module[{G=christoffel[g,x],ric,gi=Inverse[g],mix},
   ric=Table[Sum[D[G[[k,i,j]],x[[k]]]-D[G[[k,i,k]],x[[j]]]+Sum[G[[k,k,l]]G[[l,i,j]]-G[[k,j,l]]G[[l,i,k]],{l,4}],{k,4}],{i,4},{j,4}];
   mix=gi.ric; mix-Tr[mix]IdentityMatrix[4]/2];                       (* G^mu_nu *)

pipeline[met_,kind___]:=Module[{fol,tet,fs,sc,nw,con,fld,spar,chg},
   fol=DGREMFoliation[met]; tet=DGREMTetrad[met,fol,kind]; fs=DGREMFieldStrength[met,fol,tet]; sc=DGREMSpinConnection[tet,fs];
   nw=DGREMNesterWitten[sc,fol]; con=DGREMConstitutiveFields[fs,tet]; fld=DGREMFields[fs,con];
   spar=DGREMSparling[fld,"Connection"->sc,"NesterWitten"->nw]; chg=DGREMCharges[spar,fol];
   <|"fol"->fol,"tet"->tet,"sc"->sc,"con"->con,"fld"->fld,"chg"->chg|>];

log["===== 1. matter from the Einstein tensor of a metric with lapse and shift ====="];
Module[{t=Global`t,x=Global`x,y=Global`y,z=Global`z,X,lapse,shift,gam,g,met,p,mix,tup,matter,sys,eq,pt,sp,res,P,E0,S,Q},
  X={t,x,y,z}; sp={x,y,z}; pt={t->1/3,x->1/2,y->1/5,z->1/7};
  lapse=1+x/3+t/9; shift={t/5+x/7,0,0}; gam=DiagonalMatrix[{(1+t/4)^2,(1+x/2+t/6)^2,(1+x t/5)^2}];
  g=Join[{Join[{-lapse^2+shift.gam.shift},gam.shift]},Table[Join[{(gam.shift)[[i]]},gam[[i]]],{i,3}]];
  met=DGREMMetricFromComponents[g,X,"Assumptions"->(0<t<1&&0<x<1&&0<y<1&&0<z<1)];
  p=pipeline[met,"ADMAdapted"]; mix=einsteinMixed[g,X]/(8 Pi);
  tup=mix.p["tet"]["AUp"];                                               (* T^mu_a = T^mu_nu e_a^nu *)
  matter=DGREMMatterProjections[DGREMMatter[tup],p["fol"]];
  sys=DGREMEvolutionSystem[p["fld"],p["con"],p["chg"],p["fol"],matter,"Tetrad"->p["tet"]]; eq=sys["Equations"];
  P=Simplify[matter["P"]/.pt]; E0=Simplify[p["fld"]["E"][[1]]/.pt];
  rep["the matter has momentum density and pushes against the acceleration of the observers: E^0.P != 0", P[[2;;4]]=!={0,0,0} && Simplify[E0.P[[2;;4]]]=!=0];
  rep["the lapse is not one at the test point", Simplify[p["fol"]["Lapse"]/.pt]=!=1];
  res[e_]:=Simplify[Table[D[e["DensityVar"][[a]],t]-Sum[D[e["Flux"][[a,i]],sp[[i]]],{i,3}]-e["Source"][[a]],{a,4}]/.pt];
  rep["balance of energy of matter (label 0) closes", res[eq["(90)"]][[1]]===0];
  rep["balance of momentum of matter (labels 1, 2, 3) closes", res[eq["(90)"]][[2;;4]]==={0,0,0}];
  rep["balance of the gravitational energy-momentum (all labels) closes", res[eq["(89)"]]==={0,0,0,0}];
  rep["evolution of D with the matter current closes", Simplify[Table[D[eq["(78)"]["DensityVar"][[a,k]],t]-Sum[D[eq["(78)"]["Flux"][[a,k,i]],sp[[i]]],{i,3}]-eq["(78)"]["Source"][[a,k]],{a,4},{k,3}]/.pt]===ConstantArray[0,{4,3}]];
];

log["===== 2. exchange term against Christoffel symbols, arbitrary symmetric matter ====="];
SeedRandom[11];
second[{name_,chart_},pt_]:=Module[{met=DGREMMetric[name,chart],p,x,g,e,G,T,Tm,mat,q1,q2,nabla,ei,eta=DiagonalMatrix[{-1,1,1,1}]},
   p=pipeline[met]; x=met["Coords"]; g=met["gDown"]; e=p["tet"]["AUp"]; G=christoffel[g,x];        (* e[[mu,label]] *)
   T=#+Transpose[#]&[RandomInteger[{-5,5},{4,4}]/7];                        (* T^{ab} in the frame *)
   Tm=e.T.eta;                                                              (* T^mu_a *)
   mat=DGREMMatterProjections[DGREMMatter[Tm],p["fol"]];
   q1=DGREMExchangeTerm[p["fld"],<|"P"->mat["P"],"S"->p["tet"]["ADown"].mat["S"]|>];
   nabla[ic_,ia_]:=Table[Sum[e[[m,ic]](D[e[[n,ia]],x[[m]]]+Sum[G[[n,m,l]]e[[l,ia]],{l,4}]),{m,4}],{n,4}];             (* (nabla_{e_c} e_a)^nu; a is the spin of Kerr here *)
   q2=Table[Sum[T[[ic,ib]](e[[All,ib]].g.nabla[ic,ia]),{ib,4},{ic,4}],{ia,4}];
   {Simplify[(q1-q2)/.pt],Simplify[q2/.pt]}];
Module[{M=Global`M,a=Global`a,r=Global`r,th=Global`theta,d},
 Do[d=second@@c; rep[StringRiffle[c[[1]],"/"]<>": Q_a = T^{cb} e_b.(nabla_c e_a), all four labels, not zero",Chop[N[d[[1]],20],10^-15]==={0,0,0,0}&&FreeQ[Chop[N[d[[2]],20]],0]],
  {c,{{{"Schwarzschild","EFTime"},{M->1,r->3,th->ArcCos[1/3]}},{{"Kerr","Doran"},{M->1,a->3/5,r->4,th->ArcCos[1/3]}},{{"Kerr","BoyerLindquist"},{M->1,a->3/5,r->4,th->ArcCos[1/3]}}}}]];

log["===== 3. conservation law of matter ====="];
Module[{met=DGREMMetric["FLRW","Cartesian"],p,tt=Global`t,rho,rule,n,mix,mat},
  p=pipeline[met]; rho=3(Global`a'[tt]/Global`a[tt])^2/(8 Pi); n=p["fol"]["NUp"];
  rule={Derivative[2][Global`a][tt]->D[Sqrt[tt],{tt,2}],Global`a'[tt]->D[Sqrt[tt],tt],Global`a[tt]->Sqrt[tt]};
  mix=((4/3) rho Outer[Times,n,n]+(rho/3) met["gUp"]).met["gDown"]; mat=DGREMMatter[mix.p["tet"]["AUp"]];
  rep["radiation in an expanding universe: d(T_a) + connection terms = 0",Simplify[DGREMMatterConservation[mat,met,p["tet"],p["sc"]]/.rule/.tt->2]==={0,0,0,0}]];
log["\n===== Moving matter: "<>ToString[$pass]<>" PASS / "<>ToString[$fail]<>" FAIL ====="];
