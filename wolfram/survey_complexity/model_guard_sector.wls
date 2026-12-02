(* 30 s. A guard homotopy can preserve counts far outside the relative unit norm disk. *)
$HistoryLength = 0;
primary = {{z-1/4,1+z},{0,z-2}};
relative = {{3,7},{0,4}};
guard = primary.relative;
ident = IdentityMatrix[2];
homotopy = (1-s) primary+s guard;
bad = {{-1,7},{0,4}};
zero[expr_] := Expand[Numerator[Together[expr]]] === 0;
checks = {zero[Det[homotopy]/Det[primary] - (1+2s) (1+3s)],
  Resolve[Exists[s,0<=s<=1 && (1+2s)(1+3s)==0],Reals] === False,
  Max[Total[Abs[#]]& /@ (relative-ident)] > 1,
  Sort[Eigenvalues[relative]] === {3,4},
  Det[(ident+bad)/2] === 0,
  Expand[Det[(1-s) ident+s bad] - (1-2s)(1+3s)] === 0};
ClearSystemCache[];
If[And @@ checks, Print["PASS model_guard_sector"]; Exit[0],
  Print["FAIL model_guard_sector ",checks]; Exit[1]];
