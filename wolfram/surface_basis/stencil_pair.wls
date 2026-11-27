(* Wall: 60 s including startup. Paired production second derivative and hats. *)
$HistoryLength = 0;
k7 = {1/90,-23/180,37/30,-23/180,1/90};
k9 = {-1/560,11/504,-779/5040,533/420,-779/5040,11/504,-1/560};
d7 = {2,-27,270,-490,270,-27,2}/180;
d9 = {-1/560,8/315,-1/5,8/5,-205/72,8/5,-1/5,8/315,-1/560};
stencil[k_] := (PadRight[k,Length[k]+2] - 2 PadLeft[PadRight[k,Length[k]+1],Length[k]+2]
  + PadLeft[k,Length[k]+2]);
gaps = {stencil[k7]-d7, stencil[k9]-d9, Table[d9 . (Range[-4,4]^i) - If[i==2,2,0],{i,1,9}]};
mismatch = Max[Abs[PadLeft[PadRight[d7,8],9]-d9]];
Print["STENCIL_GAPS ", gaps, " UNPAIRED_GAP ", mismatch];
If[Max[Abs[Flatten[gaps]]] == 0 && mismatch > 0, Print["PASS stencil_pair"], Exit[1]];
