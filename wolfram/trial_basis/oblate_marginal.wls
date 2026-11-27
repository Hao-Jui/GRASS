(* Wall: 50 s including startup. Local measure for an equatorial quadratic cap. *)
$HistoryLength = 0;

assumptions = delta > 0 && curvature > 0 && 0 < u < 1 && q >= 0 && s >= 0;
ray = Sqrt[delta/curvature] u;
amplitude = delta^(q + s + 1/2)/curvature^(s + 1/2);
scaled = FullSimplify[(delta - curvature ray^2)^q ray^(2 s) D[ray, u]/amplitude,
  Assumptions -> assumptions];
substitution = TrueQ[FullSimplify[scaled == (1 - u^2)^q u^(2 s), Assumptions -> assumptions]];
gaps = Flatten[Table[FullSimplify[
  Integrate[Evaluate[scaled /. {q -> a, s -> b}], {u, 0, 1}] - Beta[b + 1/2, a + 1]/2],
  {a, {0, 1, 2, 3/2}}, {b, {0, 1, 2}}]];
Print["OBLATE_MARGINAL ", substitution, " ", Count[gaps, 0], "/", Length[gaps]];
If[substitution && AllTrue[gaps, PossibleZeroQ], Print["PASS oblate_marginal"]; Exit[0], Exit[1]];
