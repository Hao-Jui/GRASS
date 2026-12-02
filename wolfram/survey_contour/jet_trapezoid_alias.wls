(* 30 s. Second angular derivative cancels exactly the first pair of trapezoidal aliases. *)
$HistoryLength = 0;
nodes = {1,I,-1,-I};
raw[n_] := Mean[(#^n)& /@ nodes];
corr[n_] := Mean[((1-n^2/16) #^n)& /@ nodes];
(* Positive and negative aliases give the same strip bound. *)
geometric = q^2/(1-q);
tail = Together[q D[q D[geometric,q],q]-geometric-q^2 (3-q)/(1-q)^3];
checks = {raw[4]===1, raw[-4]===1, corr[4]===0, corr[-4]===0,
  corr[0]===1, corr[8]===-3, corr[-8]===-3, corr[3]===0, tail===0};
ClearSystemCache[];
If[And @@ checks, Print["PASS jet_trapezoid_alias"]; Exit[0],
  Print["FAIL jet_trapezoid_alias ",checks]; Exit[1]];
