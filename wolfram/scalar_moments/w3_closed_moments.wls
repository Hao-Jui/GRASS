(* Wall budget 95 s. Differentiate the primitives, then check all four cardinals against NIntegrate. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];

polePrimitive[j_, sig_, z_] := If[j == 1, ExpIntegralEi[sig z],
  (sig polePrimitive[j - 1, sig, z] - Exp[sig z] z^(1 - j))/(j - 1)];
polePrimitive[j_, 0, z_] := If[j == 1, Log[z], z^(1 - j)/(1 - j)];
powerPrimitive[j_, sig_, z_] := If[j == 0, Exp[sig z]/sig,
  Exp[sig z] z^j/sig - j powerPrimitive[j - 1, sig, z]/sig];
powerPrimitive[j_, 0, z_] := z^(j + 1)/(j + 1);

primitive[f_, sig_, z_, re_, ell_] := Module[{q, parts, poles},
  parts = Together[f];
  q = PolynomialQuotient[Numerator[parts], Denominator[parts], z];
  poles = Join[Table[{0, j}, {j, 1, ell + 1}], Table[{-re, j}, {j, 1, 3}]];
  Total[MapIndexed[#1 powerPrimitive[First[#2] - 1, sig, z] &, CoefficientList[q, z]]] +
    Total[Function[pole, With[{p = pole[[1]], j = pole[[2]]},
      SeriesCoefficient[parts, {z, p, -j}] Exp[sig p] polePrimitive[j, sig, z - p]]] /@ poles]
];

verify["W3", 95, Module[{gap, check, identities, primitiveCheck, z, sig},
  SetAttributes[primitiveCheck, HoldAll];
  primitiveCheck[kind_, rate_, order_, computation_] := Module[{residual},
    beginCase[<|"primitive" -> kind, "rate" -> rate, "order" -> order, "variable" -> z|>];
    residual = caseValue["differentiated primitive minus integrand", computation];
    testComparison[residual, 0, If[residual === 0, 0, 1], residual === 0];
    residual];
  identities = Join[
    Table[primitiveCheck["pole", sig, j,
      FullSimplify[D[polePrimitive[j, sig, z], z] - Exp[sig z]/z^j, sig != 0 && z > 0]], {j, 1, 21}],
    Table[primitiveCheck["power", sig, j, Together[D[powerPrimitive[j, sig, z], z] - Exp[sig z] z^j]], {j, 0, 3}],
    Table[primitiveCheck["pole", 0, j, Together[D[polePrimitive[j, 0, z], z] - z^-j]], {j, 1, 21}],
    Table[primitiveCheck["power", 0, j, Together[D[powerPrimitive[j, 0, z], z] - z^j]], {j, 0, 3}]];
  check[ell_, m_, re_, cell_, sub_, dir_, wet_] := Module[
    {z0, z1, a, b, anchor, tau, laurent, cardinals, exact, reference, reduced, localGap},
    beginCase[<|"ell" -> ell, "m" -> m, "re" -> re, "cell" -> cell, "subinterval" -> sub,
      "direction" -> dir, "matter measure" -> wet, "stencil" -> {-1, 0, 1, 2}|>];
    {z0, z1} = cell;
    {a, b} = radius[#, re] & /@ sub;
    anchor = If[dir == "in", b, a];
    tau = (z/(z + re) - z0)/(z1 - z0);
    laurent = polynomialAt[kCoefficients[ell], 1/(m z)];
    reduced = If[wet, z^2, 1];
    cardinals = cardinalCoefficients[{-1, 0, 1, 2}];
    exact = Table[caseValue["closed moment " <> ToString[j], Module[{coeff = cardinals[[j]], card,
        antiderivative, scale, upper, lower},
      card = polynomialAt[coeff, tau];
      If[dir == "in",
        antiderivative = (primitive[reduced card polynomialAt[kCoefficients[ell], -1/(m z)]/(m z),
          m, z, re, ell] - (-1)^ell primitive[reduced card laurent/(m z), -m, z, re, ell])/2;
        scale = m kRef[ell, N[m anchor, 85]],
        antiderivative = primitive[reduced card laurent/(m z), -m, z, re, ell];
        scale = m If[anchor == 0, 1, iRef[ell, N[m anchor, 85]]]];
      lower = If[a == 0, Limit[antiderivative, z -> 0, Direction -> "FromAbove"], antiderivative /. z -> N[a, 85]];
      upper = If[b === Infinity, 0, antiderivative /. z -> N[b, 85]];
      scale N[upper - lower, 75]]], {j, 4}];
    reference = Table[caseValue["direct integral " <> ToString[j], Module[{f, coeff = cardinals[[j]]},
      f[t_?NumericQ] := polynomialAt[coeff, (t/(t + re) - z0)/(z1 - z0)]
        referenceWeight[ell, m, anchor, t - anchor, dir, wet];
      integral[f, a, b, 60, 36]]], {j, 4}];
    localGap = Max[Abs[exact - reference]]/Max[Abs[reference]];
    testComparison[exact, reference, localGap, localGap <= 10^-25];
    localGap
  ];
  gap = Max[check @@@ {
    {0, 2, 2, {0, 1/4}, {0, 1/4}, "in", True},
    {2, 3/2, 2, {1/4, 3/8}, {9/32, 3/8}, "in", False},
    {4, 2, 1, {1/4, 3/8}, {1/4, 3/8}, "out", True},
    {2, 1/8, 1, {3/4, 1}, {3/4, 1}, "out", False}}];
  {Max[gap, If[AllTrue[identities, # === 0 &], 0, 1]], gap <= 10^-25 && AllTrue[identities, # === 0 &]}
]];
