(* Wall: 50 s including startup. The shifted radial chain rule at general alpha. *)
$HistoryLength = 0;

gaps = Flatten[Table[
  polynomial = JacobiP[j, alpha, p + metricPower + 1/2, z];
  trial = r^p (polynomial /. z -> 2 r^2 - 1);
  slope = p r^(p - 1) (polynomial /. z -> 2 r^2 - 1) +
    4 r^(p + 1) (D[polynomial, z] /. z -> 2 r^2 - 1);
  Expand[D[trial, r] - slope],
  {alpha, {0, 1, 3/2, 7/3}}, {p, {0, 1, 2, 5, 8, 10}}, {metricPower, {0, 1}}, {j, 0, 6}]];
Print["RADIAL_TRIAL_DERIVATIVE ", Count[gaps, 0], "/", Length[gaps]];
If[AllTrue[gaps, SameQ[#, 0] &], Print["PASS radial_trial_derivative"]; Exit[0], Exit[1]];
