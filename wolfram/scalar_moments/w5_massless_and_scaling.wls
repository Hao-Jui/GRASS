(* Wall budget 100 s. Check small-x expansions, the massless moments and the evaluation switches. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];

verify["W5", 100, Module[{z, seriesOK, check, momentsGap, scaledGap, pairs, gaps, boundOK, mCut,
    drop, switchOK, referenceDrop, switchArgument, dropGap},
  seriesOK = And @@ Table[Module[{poly, expansion, reference},
    beginCase[<|"identity" -> "small-argument decaying series", "ell" -> ell, "degree" -> 2|>];
    poly = polynomialAt[Reverse[kCoefficients[ell]], z]/(2 ell - 1)!!;
    expansion = caseValue["Bessel expansion", Normal[Series[Exp[-z] poly, {z, 0, 2}]]];
    reference = If[ell == 0, 1 - z + z^2/2, 1 - z^2/(2 (2 ell - 1))];
    testComparison[expansion, reference, If[expansion === reference, 0, 1], expansion === reference]],
    {ell, 0, 20, 2}];
  check[ell_, re_, ss_, dir_, wet_] := Module[
    {a, b, anchor, m = 1/10^28, f, g, left, width, c, actual, exact, gap},
    beginCase[<|"identity" -> "power-law moments", "ell" -> ell, "m" -> m, "re" -> re, "s interval" -> ss,
      "direction" -> dir, "matter measure" -> wet|>];
    {left, width} = {First[ss], Last[ss] - First[ss]};
    {a, b} = radius[#, re] & /@ ss;
    anchor = If[dir == "in", b, a];
    c = cardinalCoefficients[If[a == 0, {0, 1, 2, 3}, {-1, 0, 1, 2}]];
    f[t_?NumericQ, j_] := (2 ell + 1) momentWeight[ell, m, anchor, t - anchor, dir, wet]
      cardinalAt[c, left, width, re, anchor, t - anchor][[j]];
    g[t_?NumericQ, j_] := If[dir == "in", (t/anchor)^(ell + 1), If[ell == 0, 1, (anchor/t)^ell]]
      If[wet, t, 1/t] cardinalAt[c, left, width, re, anchor, t - anchor][[j]];
    actual = Table[caseValue["massive cardinal " <> ToString[j],
      integral[Function[{v}, f[v, j]], a, b, 57, 36]], {j, 4}];
    exact = Table[caseValue["power-law cardinal " <> ToString[j],
      integral[Function[{v}, g[v, j]], a, b, 57, 36]], {j, 4}];
    gap = Max[Abs[actual - exact]]/Max[Abs[exact]];
    testComparison[actual, exact, gap, gap <= 10^-25];
    gap
  ];
  momentsGap = Max[check @@@ {{0, 1, {0, 1/5}, "out", True}, {20, 1, {0, 1/5}, "in", True},
    {0, 2, {1/3, 1/2}, "in", False}, {8, 2, {1/3, 1/2}, "out", False},
    {20, 1, {1/4, 3/7}, "out", True}}];
  pairs[ell_] := With[{edge = iSwitch[ell]},
    {{1/10^50, 1/10^25}, {1 - 1/1000, 1 + 1/1000}, {edge - 1/1000, edge + 1/1000},
      {2 edge, 2 edge + 1/3}, {10000, 10000 + 1/20}}];
  gaps = Flatten[Table[Module[{x, y, cut, computed, reference, gap},
    beginCase[<|"identity" -> {"growing transfer", "decaying transfer", "diagonal"},
      "ell" -> ell, "x and y" -> pair|>];
    {x, y} = N[pair, 63];
    cut = N[Last[pair] - First[pair], 63];
    computed = caseValue["scaled evaluator",
      {iTransfer[ell, x, y, cut], kTransfer[ell, x, y, cut], diagonal[ell, x]}];
    reference = caseValue["direct Bessel evaluator",
      {iRef[ell, x]/iRef[ell, y], kRef[ell, y]/kRef[ell, x], x iRef[ell, x] kRef[ell, x]}];
    gap = Max[Abs[computed/reference - 1]];
    testComparison[computed, reference, gap, gap <= 10^-42];
    gap],
    {ell, 0, 20, 2}, {pair, pairs[ell]}]];
  scaledGap = Max[gaps];
  boundOK = And @@ Flatten[Table[With[{a = N[First[pair], 55], b = N[Last[pair], 55]},
    Module[{relative, limits, gap},
      beginCase[<|"identity" -> "massive to massless kernel bounds", "ell" -> ell, "x and y" -> pair|>];
      relative = caseValue["kernel ratio", (2 ell + 1) b iRef[ell, a] kRef[ell, b]/(a/b)^ell];
      limits = {Exp[-b] - 10^-45, 1 + 10^-45};
      gap = Max[0, limits[[1]] - relative, relative - limits[[2]]];
      testComparison[relative, limits, gap, limits[[1]] <= relative <= limits[[2]]]]],
    {ell, 0, 20, 2}, {pair, pairs[ell]}]];
  mCut = (10^-11/(14769994423016508/10^16)) Sqrt[10^-15 (29979245800)^2/(667408/10^13)/10^10];
  beginCase[<|"identity" -> "native mass switch monopole loss", "ell" -> 0, "m" -> N[mCut, 20],
    "r" -> 0, "source radius" -> 10^9 - 1, "re" -> 1|>];
  switchArgument = N[mCut (10^9 - 1), 60];
  drop = caseValue["one minus Yukawa over Poisson", 1 - switchArgument kRef[0, switchArgument]];
  referenceDrop = caseValue["one minus exponential", 1 - Exp[-switchArgument]];
  dropGap = Abs[drop - referenceDrop];
  switchOK = testComparison[drop, referenceDrop, dropGap, dropGap <= 10^-42] &&
    testComparison[drop, {219/1000, 221/1000}, Abs[drop - 22/100], 219/1000 < drop < 221/1000];
  AssociateTo[$checkEvidence, "mass switch lost fraction" -> N[drop, 12]];
  {Max[momentsGap, scaledGap, dropGap, If[seriesOK && boundOK && switchOK, 0, 1]],
    seriesOK && boundOK && switchOK && momentsGap <= 10^-25 && scaledGap <= 10^-42}
]];
