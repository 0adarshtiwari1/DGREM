#!/usr/bin/env wolframscript
(* One Kerr black hole in two slicings.  The components that do not vanish differ, although the spacetime is the same.
   D and H are computed twice, from E and B and from the spin connection; both routes must agree.
   Run from the repository root:  wolframscript -file examples/02_kerr_two_slicings.wls *)

$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "Mathematica", "DGREM.wl"}]];

point = {M -> 1, a -> 3/5, r -> 10, theta -> Pi/2};   (* in the equatorial plane, at ten times the mass *)
labels = {"0", "r", "theta", "phi"}; slots = {"r", "theta", "phi"};

Do[Module[{met, fol, tet, fs, con, fld, nw, value},
   met = DGREMMetric["Kerr", chart]; fol = DGREMFoliation[met]; tet = DGREMTetrad[met, fol];
   fs = DGREMFieldStrength[met, fol, tet]; con = DGREMConstitutiveFields[fs, tet]; fld = DGREMFields[fs, con];
   nw = DGREMExcitationFields[DGREMNesterWitten[DGREMSpinConnection[tet, fs], fol]];
   Print[chart];
   Do[value = Simplify[fld[field] /. point];
      Do[If[value[[i, j]] =!= 0,
         Print["  ", field, ", label ", StringPadRight[labels[[i]] <> ",", 6], " slot ", StringPadRight[slots[[j]], 7],
            ToString[NumberForm[N[value[[i, j]], 12], {13, 10}], OutputForm]]],
         {i, 4}, {j, 3}],
      {field, {"E", "B", "D", "H"}}];
   Print["  the two routes to D and H agree: ",
      Union[Flatten[Simplify[(fld[#] - nw[#]) /. point] & /@ {"D", "H"}]] === {0}]],
  {chart, {"BoyerLindquist", "Doran"}}];
