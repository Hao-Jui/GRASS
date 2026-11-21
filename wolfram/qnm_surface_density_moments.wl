$HistoryLength = 0;
assumptions = 0 < f < 1 && q >= 1;
primitive[k_] := (1 - (1 - f)^(q + k))/(q + k);
moments = {primitive[0]/f, (primitive[0] - primitive[1])/f^2,
  (primitive[0] - 2 primitive[1] + primitive[2])/f^3};
antiderivatives = Table[
  -Sum[Binomial[j, k] (-1)^k (1 - f t)^(q + k)/(q + k), {k, 0, j}]/f^(j + 1),
  {j, 0, 2}];
checks = {
  FullSimplify[Table[D[antiderivatives[[j + 1]], t] == t^j (1 - f t)^(q - 1),
    {j, 0, 2}], assumptions && 0 <= t <= 1],
  FullSimplify[(antiderivatives /. t -> 1) - (antiderivatives /. t -> 0) == moments, assumptions],
  FullSimplify[(moments /. q -> 1) == {1, 1/2, 1/3}, 0 < f < 1],
  FullSimplify[FunctionExpand[Binomial[q - 1, k] (-f)^k ==
    Binomial[q - 1, k - 1] (-f)^(k - 1) f (k - q)/k], assumptions && k > 0 && Element[k, Integers]]
};
Print["SURFACE_MOMENT_FORMULAS ", checks];
Exit[If[And @@ Flatten[checks], 0, 1]];
