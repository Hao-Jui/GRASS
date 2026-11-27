(* Wall: 50 s including startup. Shifted Jacobi radial masses. *)
$HistoryLength = 0;

gaps = Flatten[Table[
  product = Expand[JacobiP[j, alpha, beta, 2 x - 1] JacobiP[k, alpha, beta, 2 x - 1]];
  integral = Total[Table[Coefficient[product, x, h] Beta[beta + h + 1, alpha + 1], {h, 0, j + k}]]/2;
  expected = If[j == k,
    Gamma[j + alpha + 1] Gamma[j + beta + 1]/
      (2 (2 j + alpha + beta + 1) Gamma[j + 1] Gamma[j + alpha + beta + 1]), 0];
  FullSimplify[integral - expected],
  {alpha, {0, 1, 3/2, 7/3}}, {beta, {1/2, 3/2, 9/2}}, {j, 0, 5}, {k, 0, j}]];
Print["JACOBI_RADIAL_NORM ", Count[gaps, 0], "/", Length[gaps]];
If[AllTrue[gaps, PossibleZeroQ], Print["PASS jacobi_radial_norm"]; Exit[0], Exit[1]];
