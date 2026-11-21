(* Exact identity for the unscaled Fortran pencil A - t B. *)
$HistoryLength = 0;
ClearAll[t, residues, linearization, check, randomCase, closeCase, scalarCase];

residues[f_, node_, p_] := Table[
  (D[Cancel[(t - node)^p f], {t, p - k}] /. t -> node)/(p - k)!, {k, p}];

linearization[nodes_, r_, tail_, p_] := Module[{n, blocks, chain, j, b, c},
  n = Length[tail];
  blocks = Length[nodes];
  chain[x_] := (x - t) IdentityMatrix[p] + Table[Boole[col == row + 1], {row, p}, {col, p}];
  j = KroneckerProduct[ArrayFlatten[Table[
      If[row == col, chain[nodes[[row]]], ConstantArray[0, {p, p}]], {row, blocks}, {col, blocks}]],
    IdentityMatrix[n]];
  b = KroneckerProduct[Transpose[{Flatten[ConstantArray[UnitVector[p, p], blocks]]}], IdentityMatrix[n]];
  c = ArrayFlatten[{Flatten[Reverse /@ r, 1]}];
  ArrayFlatten[{{j, b}, {c, tail}}]
];

check[nodes_, weights_, jets_, exact_, p_, target_: None] := Module[
  {q, numerator, n, exactJets, r, coeff, tail, determinant, factors, full},
  n = Length[exact];
  q = Total[Table[Total[Table[weights[[j, k]]/(t - nodes[[j]])^k, {k, p}]], {j, Length[nodes]}]];
  numerator = Total[Table[Total[Table[
    weights[[j, k]] Total[Table[jets[[j, l + 1]] (t - nodes[[j]])^l/l!, {l, 0, k - 1}]]/
      (t - nodes[[j]])^k, {k, p}]], {j, Length[nodes]}]];
  full = Map[Cancel, numerator + q exact, {2}];
  exactJets = Table[Map[D[#, {t, h}] &, exact, {2}], {h, 0, p - 1}];
  r = Table[Total[Table[weights[[j, m]] (jets[[j, m - k + 1]] +
      (exactJets[[m - k + 1]] /. t -> nodes[[j]]))/(m - k)!, {m, k, p}]], {j, Length[nodes]}, {k, p}];
  coeff[k_] := Map[Coefficient[#, t, k] &, exact, {2}];
  tail = Total[Table[weights[[j, 1]] (coeff[1] + (t + nodes[[j]]) coeff[2]) +
    weights[[j, 2]] coeff[2], {j, Length[nodes]}]];
  determinant = Det[linearization[nodes, r, tail, p]];
  factors = Times @@ ((# - t)^(p n) & /@ nodes);
  TrueQ[Together[determinant - factors Det[full]] === 0] &&
    If[target === None, True, TrueQ[Together[determinant - factors q^n target] === 0]]
];

SeedRandom[72];
randomCase[p_] := check[{-1, 1/2}, RandomInteger[{1, 5}, {2, p}],
  RandomInteger[{-4, 4}, {2, p, 2, 2}], RandomInteger[{-4, 4}, {2, 2}] +
    t RandomInteger[{-4, 4}, {2, 2}] + t^2 RandomInteger[{-4, 4}, {2, 2}], p];

closeCase[p_] := Module[{nodes = {-1, 1}, zeros, q, weights, exact, model, jets},
  zeros = {17/100 - 3 I/250, 17003/100000 - 1199 I/100000};
  q = 1/((t + 1) (t - 1))^p;
  weights = residues[q, #, p] & /@ nodes;
  exact = DiagonalMatrix[{2/5 + t/5 + 3 t^2/10, 3/5 + 3 t/10 + t^2/10}];
  model = DiagonalMatrix[t - zeros] - exact;
  jets = Table[Map[D[#, {t, k}] &, model, {2}] /. t -> node, {node, nodes}, {k, 0, p - 1}];
  check[nodes, weights, jets, exact, p, Times @@ (t - zeros)]
];

scalarCase[] := check[{1/3}, {{1, 2, 3}}, {{{{2}}, {{-1}}, {{3}}}}, {{1 + 2 t + 3 t^2}}, 3];
results = {randomCase[2], randomCase[3], closeCase[2], closeCase[3], scalarCase[]};
Print["H1 random, H2 random, H1 close pair, H2 close pair, H2 scalar = ", results];
Exit[If[And @@ results, 0, 1]];
