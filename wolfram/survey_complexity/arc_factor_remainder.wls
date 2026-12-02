(* 30 s. Exact complex matrix interpolation defect with two nonzero endpoint residuals. *)
$HistoryLength = 0;
l0 = {{1, 0}, {1-I, 1}};
l1 = {{1, 0}, {-2+I, 1}};
u0 = {{1, 2}, {0, 3-I}};
u1 = {{2+I, -1}, {0, 1+I}};
left = l0 + u (l1-l0);
right = u0 + u (u1-u0);
e0 = {{1, 0}, {0, I}}/101;
e1 = {{0, -I}, {2, 0}}/103;
bow = {{3-I, 1}, {-1, 2 I}};
native = (1-u) (l0.u0+e0) + u (l1.u1+e1) + u (1-u) bow;
residual = native - left.right;
curvature = D[native,{u,2}] - 2 (l1-l0).(u1-u0);
linearResidual = (1-u) e0 + u e1;
zeroMatrix[m_] := AllTrue[Flatten[m], (Expand[#] === 0) &];
checks = {
  zeroMatrix[D[residual,{u,2}] - curvature],
  zeroMatrix[residual - linearResidual + u (1-u) curvature/2],
  zeroMatrix[(residual /. u->0)-e0], zeroMatrix[(residual /. u->1)-e1],
  !zeroMatrix[curvature - D[native,{u,2}]],
  !zeroMatrix[(residual - linearResidual + u (1-u) D[native,{u,2}]/2) /. u->1/2]};
ClearSystemCache[];
If[And @@ checks, Print["PASS arc_factor_remainder"]; Exit[0],
  Print["FAIL arc_factor_remainder ",checks]; Exit[1]];
