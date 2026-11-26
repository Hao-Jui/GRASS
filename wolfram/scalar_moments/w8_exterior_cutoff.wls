(* Wall budget 45 s. Check the finite-domain omission bound for a bounded dry source. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];

verify["W8", 45, Module[{check, delivered, worst},
  check[ell_, m_, r_, end_] := Module[{f, bound, x, ratio},
    beginCase[<|"ell" -> ell, "m" -> m, "r" -> r, "R" -> end, "source bound" -> 1|>];
    x = m r;
    bound = caseValue["analytic omission bound", If[x == 0, 1, iRef[ell, N[x, 57]]] kRef[ell, N[m end, 57]]];
    f[u_?NumericQ] := referenceWeight[ell, m, r, end - r + u/m, "out", False]/(m bound);
    ratio = caseValue["omitted integral divided by bound", integral[f, 0, Infinity, 52, 30]];
    testComparison[ratio bound, {0, bound}, Max[0, -ratio, ratio - 1], 0 < ratio <= 1];
    ratio
  ];
  delivered = check @@@ {{0, 1/10^8, 0, 10^9}, {0, 20, 30, 30}, {8, 3/5, 5, 8}, {20, 1/100, 999/10, 100}};
  worst = Max[delivered];
  {Abs[1 - worst], AllTrue[delivered, 0 < # <= 1 &]}
]];
