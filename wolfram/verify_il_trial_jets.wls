#!/usr/bin/env wolframscript
$HistoryLength = 0;

radialCheck[l_, j_] := Module[{z, r, q},
  q = JacobiP[j, 0, l + 1/2, z];
  Expand[D[r^l (q /. z -> 2 r^2 - 1), r] -
    l r^(l - 1) (q /. z -> 2 r^2 - 1) -
    4 r^(l + 1) (D[q, z] /. z -> 2 r^2 - 1)] === 0
];

angularCheck[l_, m_] := Module[{u, p, dp, dpRaised, angular, raised, sine, slope},
  p = LegendreP[l, u];
  dp = D[p, {u, m}];
  dpRaised = D[p, {u, m + 1}];
  sine = Sqrt[1 - u^2];
  angular = (-1)^m sine^m dp;
  raised = (-1)^(m + 1) sine^(m + 1) dpRaised;
  slope = FullSimplify[-sine D[angular, u], -1 < u < 1];
  TrueQ[FullSimplify[slope == m u angular/sine + raised, -1 < u < 1]] &&
    Limit[slope, u -> -1, Direction -> "FromAbove"] === 0 &&
    Limit[slope, u -> 1, Direction -> "FromBelow"] === 0
];

radial = Flatten[Table[radialCheck[m + 2 k, j], {m, 2, 5}, {k, 0, 2}, {j, 0, 8}]];
angular = Flatten[Table[angularCheck[m + 2 k, m], {m, 2, 5}, {k, 0, 2}]];
Print["Radial identities: ", Count[radial, True], "/", Length[radial]];
Print["Angular identities and both axis limits: ", Count[angular, True], "/", Length[angular]];
If[And @@ Join[radial, angular], Exit[0], Exit[1]];
