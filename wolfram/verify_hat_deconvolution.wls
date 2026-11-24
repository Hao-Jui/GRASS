(* Symmetric weights m(-4..4) with Sum_d m(d) <p>_(i+d) = p(s_i) for polynomials of degree <= 8, where
   <p>_n = Integrate[(1-|y|) p(n+y), {y,-1,1}] is the unit hat moment on a uniform grid (h = 1, s_i = 0).
   Checks: uniqueness, Sum m = 1, Sum d m = 0, first failing degree, l1 norm. *)
$HistoryLength = 0;
hat[k_, d_] := Integrate[(1 - Abs[y]) (d + y)^k, {y, -1, 1}];
vars = Array[m, 5, 0];
w[d_] := m[Abs[d]];
eqs = Table[Sum[w[d] hat[k, d], {d, -4, 4}] == If[k == 0, 1, 0], {k, 0, 8}];
sol = Solve[eqs, vars];
Print["solutions: ", Length[sol]];
mm = vars /. First[sol];
Print["m(0..4) exact: ", mm];
Print["m(0..4) numeric: ", N[mm, 8]];
ww[d_] := mm[[Abs[d] + 1]];
Print["sum m: ", Sum[ww[d], {d, -4, 4}], "  sum d m: ", Sum[d ww[d], {d, -4, 4}]];
Print["residual degree 9, 10: ", Table[Sum[ww[d] hat[k, d], {d, -4, 4}], {k, 9, 10}]];
Print["l1 norm: ", N[Sum[Abs[ww[d]], {d, -4, 4}], 8]];
