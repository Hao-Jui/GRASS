(* Wall budget 90 s. Compare analytic radial derivatives to independent high-precision differences. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];

verify["W6", 90, Module[{check, gap, z, m0, d0, d2, monopole, center},
  check[ell_, m_, r_, end_] := Module[
    {parts, direct, f, value, d1, d2, n1, n2, h = 10^-6, samples, slopes, localGap},
    beginCase[<|"ell" -> ell, "m" -> m, "r" -> r, "R" -> end, "difference step" -> h|>];
    parts[at_] := Module[{inner, outer},
      inner[t_?NumericQ] := referenceWeight[ell, m, at, t - at, "in", True] Exp[-t^2];
      outer[t_?NumericQ] := referenceWeight[ell, m, at, t - at, "out", True] Exp[-t^2];
      {integral[inner, 0, at, 67, 46], integral[outer, at, end, 67, 46]}];
    direct[at_] := Module[{integrand},
      integrand[t_?NumericQ] := m iRef[ell, m Min[t, at]] kRef[ell, m Max[t, at]] t^2 Exp[-t^2];
      integral[integrand, 0, at, 67, 46] + integral[integrand, at, end, 67, 46]];
    f = caseValue["inner and outer integrals", parts[r]];
    value = Total[f];
    slopes = caseValue["log slopes", logSlopes[ell, N[m r, 62]]];
    d1 = {-slopes[[2]], slopes[[1]]} . f/r;
    d2 = (m^2 + ell (ell + 1)/r^2) value - 2 d1/r - Exp[-r^2];
    samples = Table[caseValue["direct integral at r=" <> ToString[r + j h, InputForm], direct[r + j h]],
      {j, -2, 2}];
    n1 = {1, -8, 0, 8, -1} . samples/(12 h);
    n2 = {-1, 16, -30, 16, -1} . samples/(12 h^2);
    localGap = Max[Abs[{value - samples[[3]], d1 - n1, d2 - n2}]];
    testComparison[{value, d1, d2}, {samples[[3]], n1, n2}, localGap, localGap <= 10^-20];
    localGap
  ];
  beginCase[<|"identity" -> "centre monopole", "ell" -> 0, "r" -> 0, "m" -> m0|>];
  monopole = d0 + d2 z^2/2;
  center = caseValue["centre operator residual",
    Together[Limit[D[monopole, {z, 2}] + 2 D[monopole, z]/z - m0^2 monopole, z -> 0] -
      (3 d2 - m0^2 d0)]];
  testComparison[center, 0, If[center === 0, 0, 1], center === 0];
  gap = Max[check @@@ {{0, 1/3, 3/5, 9}, {8, 11, 4/5, 6}}];
  {Max[gap, If[center === 0, 0, 1]], gap <= 10^-20 && center === 0}
]];
