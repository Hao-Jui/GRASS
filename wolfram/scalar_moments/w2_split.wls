(* Wall budget 80 s. Compare direct G against transported prefixes/suffixes plus partial cells. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];

verify["W2", 80, Module[{gap, check},
  check[ell_, m_, left_, at_, right_, end_] := Module[
    {direct, inner, outer, finitePart, integrand, transported, atMost, tail, gap, x = m at},
    beginCase[<|"ell" -> ell, "m" -> m, "left" -> left, "r" -> at, "right" -> right, "R" -> end|>];
    (* On an infinite Gaussian case, each tail is bounded by Integrate[t Exp[-t^2],{t,16,Infinity}]/(2 ell+1). *)
    atMost = If[end === Infinity, 16, end];
    tail = caseValue["tail bound per side", If[end === Infinity, Exp[-atMost^2]/(2 (2 ell + 1)), 0]];
    integrand[t_?NumericQ] := m iRef[ell, m Min[t, at]] kRef[ell, m Max[t, at]] t^2 Exp[-t^2];
    direct = caseValue["direct inner", integral[integrand, 0, at, 48, 34]] +
      caseValue["direct outer", integral[integrand, at, atMost, 48, 34]];
    finitePart[anchor_, lo_, hi_, dir_] := Module[{f},
      f[d_?NumericQ] := momentWeight[ell, m, anchor, d, dir, True] Exp[-(anchor + d)^2];
      integral[f, lo - anchor, hi - anchor, 55, 39]];
    inner = caseValue["prefix transfer", kTransfer[ell, m left, x, m (at - left)]] *
        caseValue["stored prefix", finitePart[left, 0, left, "in"]] +
      caseValue["inner partial cell", finitePart[at, left, at, "in"]];
    outer = caseValue["suffix transfer", iTransfer[ell, x, m right, m (right - at)]] *
        caseValue["stored suffix", finitePart[right, right, atMost, "out"]] +
      caseValue["outer partial cell", finitePart[at, at, right, "out"]];
    transported = inner + outer;
    gap = (Abs[transported - direct] + 2 tail)/Abs[direct];
    testComparison[transported, direct, gap, gap <= 10^-25];
    gap
  ];
  gap = Max[check @@@ {{0, 1/1000, 1/10, 3/5, 5/4, Infinity},
    {2, 3/4, 1/5, 9/10, 13/10, 8}, {8, 6, 1/2, 5/4, 2, Infinity}, {20, 31, 3/4, 9/5, 5/2, 8}}];
  {gap, gap <= 10^-25}
]];
