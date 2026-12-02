(* 30 s. Discrete ellipse moments of a pole, with leakage and the first aliased order. *)
$HistoryLength = 0;
nodes = {1,I,-1,-I};
a = 5/8; b = 2/5;
point[w_] := a w+b/w;
diff[w_] := a w-b/w;
moment[p_,xi_] := Mean[(point[#]^p diff[#]/(point[#]-xi))& /@ nodes];
response[pair_] := Total[(1/(1-#^4))& /@ pair]-1;
cases = {{3/5,{(12+16 I)/25,(12-16 I)/25}}, {29/20,{2,8/25}}};
checks = Flatten[Table[With[{xi=c[[1]], roots=c[[2]]},
  {AllTrue[roots,(Together[point[#]-xi]===0)&],
   Table[Together[moment[p,xi]-xi^p response[roots]]===0,{p,0,3}],
   Together[moment[4,xi]-xi^4 response[roots]] =!= 0}], {c,cases}]];
checks = Join[checks,{Together[response[cases[[2,2]]]] =!= 0}];
ClearSystemCache[];
If[And @@ checks, Print["PASS ellipse_pole_filter"]; Exit[0],
  Print["FAIL ellipse_pole_filter ",checks]; Exit[1]];
