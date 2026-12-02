(* 30 s. Restore metric shell parity and native row scales to get the coupled determinant. *)
$HistoryLength = 0;
raw = {{0,2+I,1},{3,1-I,2 I},{I,4,2+I}};
scales = {2,5,3};
scaled = DiagonalMatrix[1/scales].raw;
shell = scaled[[1;;2,1;;2]];
last = scaled[[3,3]]-scaled[[3,1;;2]].Inverse[shell].scaled[[1;;2,3]];
source = {1+I,-1,2}; weak = {I,1,1-I}; fluid = 3-I;
coupled = Join[MapThread[Append,{raw,-source}], {Append[weak,fluid]}];
trial = fluid+weak.Inverse[raw].source;
embedded = ArrayFlatten[{{Re[shell],-Im[shell]},{Im[shell],Re[shell]}}];
correct = Times @@ scales;
checks = {Together[correct Det[shell] last trial-Det[coupled]]===0,
  Together[Det[embedded]-Abs[Det[shell]]^2]===0, Im[Det[shell]]!=0,
  Together[Det[shell]+shell[[1,2]] shell[[2,1]]]===0,
  Together[-correct Det[shell] last trial-Det[coupled]] =!= 0,
  Together[Det[shell] last trial-Det[coupled]] =!= 0};
ClearSystemCache[];
If[And @@ checks, Print["PASS shell_phase_product"]; Exit[0],
  Print["FAIL shell_phase_product ",checks]; Exit[1]];
