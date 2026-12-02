(* 30 s. Exact feasibility witnesses for the maximum signed cycle-mean bound. *)
$HistoryLength = 0;
delays = {5+x,1+y-x,-y,-1};
cycle = Take[delays,3];
witness = {x->-3,y->-2};
constraints[list_,cap_] := And @@ ((-cap <= # <= cap)& /@ list);
withLoop = ReplacePart[delays,4->-3];
checks = {Expand[Total[cycle]] === 6,
  (cycle /. witness) === {2,2,2},
  Resolve[Exists[{x,y,h},h<2 && constraints[delays,h]],Reals] === False,
  TrueQ[constraints[delays,2] /. witness],
  Resolve[Exists[{x,y,h},h<3 && constraints[withLoop,h]],Reals] === False,
  TrueQ[constraints[withLoop,3] /. witness],
  Max[Abs[delays /. {x->0,y->0}]] === 5};
ClearSystemCache[];
If[And @@ checks, Print["PASS delay_cycle_minimax"]; Exit[0],
  Print["FAIL delay_cycle_minimax ",checks]; Exit[1]];
