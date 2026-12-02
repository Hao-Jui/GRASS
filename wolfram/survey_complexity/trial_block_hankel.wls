(* 30 s. Two simple trial-port poles in the same direction cancel the zeroth moment. *)
$HistoryLength = 0;
a = 1/4; b = -1/3;
port = DiagonalMatrix[{1/(z-a)-1/(z-b),1}];
moment[j_] := Residue[z^j port[[1,1]],{z,a}] + Residue[z^j port[[1,1]],{z,b}];
moments = Table[moment[j],{j,0,3}];
h0 = Table[moments[[i+j-1]],{i,2},{j,2}];
h1 = Table[moments[[i+j]],{i,2},{j,2}];
checks = {moments[[1]] === 0, Det[h0] === -(a-b)^2,
  Expand[Det[h1-x h0]-Det[h0] (x-a) (x-b)] === 0,
  Residue[port[[1,1]],{z,a}] === 1, Residue[port[[1,1]],{z,b}] === -1,
  Residue[port[[2,2]],{z,a}] === 0, Residue[port[[2,2]],{z,b}] === 0,
  (* A double pole also has a vanishing zeroth moment. *)
  Residue[1/(z-a)^2,{z,a}] === 0, Residue[z/(z-a)^2,{z,a}] === 1};
ClearSystemCache[];
If[And @@ checks, Print["PASS trial_block_hankel"]; Exit[0],
  Print["FAIL trial_block_hankel ",checks]; Exit[1]];
