(* Wall budget 105 s. Check the certified orders and optical tails against independent integration. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];

gaussRule[n_Integer] := gaussRule[n] = Module[{half, root, step, slope, pn, pprev},
  half = Table[
    root = N[Cos[Pi (j - 1/4)/(n + 1/2)], 65];
    Do[
      pn = LegendreP[n, root]; pprev = LegendreP[n - 1, root];
      slope = n (pprev - root pn)/(1 - root^2);
      step = pn/slope;
      root -= step;
      If[Abs[step] < 10^-56, Break[]], {12}];
    slope = n (LegendreP[n - 1, root] - root LegendreP[n, root])/(1 - root^2);
    {root, 2/((1 - root^2) slope^2)}, {j, n/2}];
  Join[({-#[[1]], #[[2]]} & /@ half), Reverse[half]]
];

panelOrder[ell_, m_, a_, b_, re_, coefficients_, target_] := Module[
  {h = (b - a)/2, center = (a + b)/2, delta, eta, beta, card, majorant, lower, needed},
  delta = m h;
  eta = h/(re + center);
  beta = h/center;
  card = Max[Total[Abs[#] (1 + 1/(1 - 2 eta))^Range[0, 3]] & /@ coefficients];
  majorant = Exp[2 delta] If[a == 0, 3^(ell + 2), (1 + 2 beta)^(ell + 2)/(1 - 2 beta)^(ell + 1)];
  lower = Exp[-delta] If[a == 0, 1, (1 + beta)^(-ell - 1)];
  needed = Max[2, Ceiling[N[Log[4, 32 card majorant/(lower target)], 30]]];
  2^Ceiling[Log[2, needed]]
];

trimRange[ell_, m_, a_, b_, direction_, wet_, card_, target_] := Module[{length = 40, bound, full = m (b - a)},
  If[full <= length, Return[{a, b}]];
  bound[l_] := If[direction == "in",
    4 card Exp[1 - l] If[wet, 1, b/a]/(1 - 1/(m b))^(ell + If[wet, 2, 0]),
    4 card Exp[2 - l] (1 + 1/(m a + 1))^(ell + 1) If[wet, 1 + l/(m a + 1), 1]];
  While[length < full && N[bound[length], 30] > target, length += 8];
  If[length >= full, {a, b}, If[direction == "in", {b - length/m, b}, {a, a + length/m}]]
];

verify["W4", 105, Module[{check, cases, gap},
  check[ell_, m_, re_, cell_, sub_, direction_, wet_, stencil_] := Module[
    {a, b, anchor, width, cellRadius, c, card, endpoints, start, panel, nodes, evaluate, moments, f, normalization,
      reference, referenceA, referenceB, referenceLo, referenceHi, useLog, sample, scale, localGap, eps = 10^-15},
    beginCase[<|"ell" -> ell, "m" -> m, "re" -> re, "cell" -> cell, "subinterval" -> sub,
      "direction" -> direction, "matter measure" -> wet, "stencil" -> stencil|>];
    {a, b} = radius[#, re] & /@ sub;
    If[a == 0 && direction == "out" && ell > 0,
      moments = caseValue["centre weight", momentWeight[ell, m, 0, b/2, "out", True]];
      testComparison[moments, 0, Abs[moments], Abs[moments] <= 10^-14];
      Return[Abs[moments]]];
    anchor = If[direction == "in", b, a];
    width = cell[[2]] - cell[[1]];
    cellRadius = radius[cell[[1]], re];
    c = cardinalCoefficients[stencil];
    card = Max[Total[Abs[#]] & /@ c];
    endpoints = caseValue["retained radial interval", trimRange[ell, m, a, b, direction, wet, card, eps]];
    start = First[endpoints];
    panel = Reap[While[start < Last[endpoints],
      With[{stop = Min[Last[endpoints], If[start == 0, re/2, 3 start/2], start + 4/m]},
        Sow[{start, stop}]; start = stop]]][[2, 1]];
    evaluate[d_, point_, fromCell_] := momentWeight[ell, N[m], N[anchor], d, direction, wet, point]
      cardinalAt[N[c], N[cell[[1]]], N[width], N[re], N[anchor], d, point, fromCell];
    moments = caseValue["Gauss moments", Total[Function[bounds, Module[{lo, hi, h, center, order},
      {lo, hi} = bounds;
      h = (hi - lo)/2;
      center = (lo + hi)/2;
      order = panelOrder[ell, m, lo, hi, re, c, eps];
      nodes = N[gaussRule[order]];
      Total[Function[node, With[{d = N[h] node[[1]]}, node[[2]] N[h]
        evaluate[N[center - anchor] + d, N[center] + d, N[center - cellRadius] + d]]] /@ nodes]]] /@ panel]];
    (* Reference spans up to 160 e-folds, where the same positive tail bound is below 10^-49 on this grid. *)
    {referenceA, referenceB} = If[direction == "in", {Max[a, b - 160/m], b}, {a, Min[b, a + 160/m]}];
    useLog = referenceA > 0 && referenceB/referenceA > 4 && m (referenceB - referenceA) < 2;
    {referenceLo, referenceHi} = If[useLog, Log[{referenceA, referenceB}], m ({referenceA, referenceB} - anchor)];
    f[t_?NumericQ, j_] := Module[{d, jac, w},
      {d, jac} = If[useLog, {Exp[t] - anchor, Exp[t]}, {t/m, 1/m}];
      w = referenceWeight[ell, m, anchor, d, direction, wet] jac;
      If[j == 0, w, w cardinalAt[c, cell[[1]], width, re, anchor, d][[j]]]];
    sample = Which[useLog, (referenceLo + referenceHi)/2, direction == "in", Max[referenceLo/2, -1],
      anchor == 0, Min[referenceHi/2, 1], True, Min[referenceHi/2, m anchor/2, 1]];
    scale = f[N[sample, 58], 0];
    normalization = caseValue["reference zeroth moment",
      scale integral[Function[{v}, f[v, 0]/scale], referenceLo, referenceHi, 49, 26]];
    reference = Table[caseValue["reference cardinal " <> ToString[j],
      scale integral[Function[{v}, f[v, j]/scale], referenceLo, referenceHi, 49, 26]], {j, 4}];
    localGap = Max[Abs[moments - reference]]/Max[Max[Abs[reference]], normalization/4];
    testComparison[moments, reference, localGap, localGap <= 10^-14];
    localGap
  ];
  cases = Join[
    Flatten[Table[{ell, m, 1, {41/100, 42/100}, {41/100, 42/100}, dir, True, {-1, 0, 1, 2}},
      {ell, {0, 20}}, {m, {1/100000, 1000}}, {dir, {"in", "out"}}], 2],
    {{0, 1/5, 1, {0, 1/100}, {0, 1/100}, "out", True, {0, 1, 2, 3}},
      {20, 1/5, 1, {0, 1/100}, {0, 1/100}, "out", True, {0, 1, 2, 3}},
      {20, 1/5, 1, {0, 1/100}, {0, 1/100}, "in", True, {0, 1, 2, 3}},
      {20, 1/5, 1, {0, 1/100}, {1/10^7, 1/150}, "out", True, {0, 1, 2, 3}},
      {0, 1/10^12, 1, {99/100, 1 - 1/10^9}, {99/100, 1 - 1/10^9}, "in", False, {-2, -1, 0, 1}},
      {20, 1/25, 1, {99/100, 1 - 1/10^9}, {99/100, 1 - 1/10^9}, "out", False, {-2, -1, 0, 1}},
      {20, 800, 1, {99/100, 1 - 1/10^9}, {99/100, 1 - 1/10^9}, "in", False, {-2, -1, 0, 1}},
      {8, 800, 1, {99/100, 1}, {99/100, 1}, "out", False, {-2, -1, 0, 1}}}];
  gap = Max[check @@@ cases];
  {gap, gap <= 10^-14}
]];
