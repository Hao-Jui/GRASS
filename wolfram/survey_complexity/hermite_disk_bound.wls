(* 30 s. Sharp disk interpolation factor for two Hermite samples. *)
$HistoryLength = 0;
a=1/3; b=-I/2;
factor[node_] := (z-node)/(1-Conjugate[node] z);
(* This is the conjugate on |z|=1. *)
reflected[node_] := (1/z-Conjugate[node])/(1-node/z);
sharp = factor[a]^2 factor[b];
star = reflected[a]^2 reflected[b];
zero[expr_] := Expand[Numerator[Together[expr]]] === 0;
checks = {zero[sharp star-1],
  zero[sharp /. z->a], zero[D[sharp,z] /. z->a],
  !zero[D[sharp,{z,2}] /. z->a], zero[sharp /. z->b],
  !zero[D[sharp,z] /. z->b], TrueQ[0<Abs[sharp /. z->0]<1],
  !zero[(D[factor[a] factor[b],z] /. z->a)]};
ClearSystemCache[];
If[And @@ checks, Print["PASS hermite_disk_bound"]; Exit[0],
  Print["FAIL hermite_disk_bound ",checks]; Exit[1]];
