(* 30 s. Confocal annular mean counts an interior root and fractionally weights a collar root. *)
$HistoryLength = 0;
(* exp(mean log|x(w)-xi|), xi=(a+1/a)/2, a>1, rho>1. *)
level[rho_,a_] := Max[rho,a] Max[rho,1/a]/(2 rho);
(* Derive the finite angular product for four nodes directly from x(w)-xi. *)
nodes = {1,I,-1,-I};
point[w_] := (w+1/w)/2;
direct[r_,a_,rot_] := Times @@ (Abs[point[r rot #]-point[a]]& /@ nodes);
product[r_,a_,rot_] := Abs[(r rot)^4-a^4] Abs[(r rot)^4-a^(-4)]/(2 r)^4;
ratio[a_] := level[8,a]/level[2,a];
checks = {ratio[3/2]===4, ratio[4]===2, ratio[16]===1,
  ratio[4]^2===8/2, level[2,4]===2, level[8,4]===4,
  FullSimplify[direct[2,3/2,1]-product[2,3/2,1]]===0,
  FullSimplify[direct[2,3/2,(3+4 I)/5]-product[2,3/2,(3+4 I)/5]]===0,
  product[2,3/2,1] =!= level[2,3/2]^4};
ClearSystemCache[];
If[And @@ checks, Print["PASS annular_log_index"]; Exit[0],
  Print["FAIL annular_log_index ",checks]; Exit[1]];
