(* Wall 30 s. Different row/column permutations expose an invariant
   angular pivot. Check both physical inverse actions with the permutations
   undone, including complex entries and unequal row scales. *)
$HistoryLength = 0;
minor = {{2, I, 0}, {1, 3, 0}, {0, 0, 1 - I}};
upper = {{1 + z, I}, {2, 3}, {z^2, 0}};
left = {{1, 2, I z}, {2, 0, 1}};
tail = {{4 + z, 1}, {I, 3 - z}};
rows = {3, 5, 1, 2, 4};
cols = {4, 2, 5, 1, 3};
rowScale = DiagonalMatrix[{2, 1/3, 5, 1/7, 11}];
rhs = {1, 2 I, -3, 5, 1 - I};
(* Solve the permuted, unscaled system by eliminating its first variables. *)
solve[b_, c_, d_, e_, f_] := Module[{k = Length[b], y},
  y = LinearSolve[e - d.LinearSolve[b, c], Drop[f, k] - d.LinearSolve[b, Take[f, k]]];
  Join[LinearSolve[b, Take[f, k] - c.y], y]
];
check[shift_] := Module[{c, d, e, permuted, physical, x, adj, u},
  {c, d, e} = {upper, left, tail} /. z -> shift;
  permuted = ArrayFlatten[{{minor, c}, {d, e}}];
  physical = rowScale.permuted[[Ordering[rows], Ordering[cols]]];
  x = solve[minor, c, d, e, LinearSolve[rowScale, rhs][[rows]]][[Ordering[cols]]];
  adj = ConjugateTranspose;
  u = solve[adj[minor], adj[d], adj[c], adj[e], rhs[[cols]]][[Ordering[rows]]];
  x === LinearSolve[physical, rhs] &&
    LinearSolve[rowScale, u] === LinearSolve[adj[physical], rhs] &&
    Det[permuted] === Det[minor] Det[e - d.LinearSolve[minor, c]]
];
(* A regular full matrix can have a singular prescribed angular minor. *)
bad = {{0, 1}, {1, 0}};
checks = {check[1/5], check[-I/3], Det[bad] != 0 && bad[[1, 1]] == 0};
ClearSystemCache[];
If[And @@ checks, Print["PASS angular_minor"]; Exit[0],
  Print["FAIL angular_minor ", checks]; Exit[1]];
