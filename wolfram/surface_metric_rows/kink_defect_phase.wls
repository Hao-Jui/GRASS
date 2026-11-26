(* surface_metric_rows S-A2 (2026-11-26, base e1b2807): per-row defect of a pointwise-sampled kinked coefficient
   against its five-hat moment, and its node sum as a function of the surface offset (T6 of
   records/qnm/surface_rows_design.md:72-82; the model problem F3 is wolfram/egal_surface_rows.wl section 3).
   Unit grid, nodes at integers, surface at s* = theta in (0, 1], f(s) = (s* - s)_+^q, q = 5/4 (MPA1_SR tail,
   q = 1/(Gamma_tail - 1), Gamma_tail = 1.8). Kernel m2 = (1/90, -23/180, 37/30, -23/180, 1/90)
   (src/perturbation/perturbation_grid_mod.f90:35-36), hat average <f>_k = int hat_k f ds.
   K_i(theta) = f(i) - sum_d m2(d) <f>_(i+d); claim: sum_i K_i = HurwitzZeta(-q, theta) (an Euler-Maclaurin defect,
   since sum_i sum_d m2(d) <f>_(i+d) = int f), so the ratio at theta = 1/2 against theta = 1 is 2^(-q) - 1.
   Wall: 120 s per section; run only through Formosa developer/wolfram_run.sh -m 4. *)
$HistoryLength = 0;

SetAttributes[verifyIdentity, HoldRest];
verifyIdentity[label_String, wallSeconds_Integer, residuals_] := Module[{result},
  result = TimeConstrained[Check[residuals, $Failed], wallSeconds, $Aborted];
  ClearSystemCache[];
  Which[
    result === $Aborted, Print["FAIL ", label, " (timeout)"]; Exit[1],
    result === $Failed, Print["FAIL ", label, " (evaluation message)"]; Exit[1],
    VectorQ[Flatten[{result}], Function[residual, residual === 0]], Print["PASS ", label],
    True, Print["FAIL ", label, " residuals: ", InputForm[Short[result, 5]]]; Exit[1]
  ]
];

q = 5/4;
m2 = {1/90, -23/180, 37/30, -23/180, 1/90};
(* int over [a, b] (a < b <= theta) of (theta - s)^q times the hat of node k; exact primitives. *)
prim[theta_, k_, side_, s_] := Which[
  side == -1, (* rising half on [k-1, k]: s - k + 1 *)
    -(theta - s)^(q + 1) (s - k + 1)/(q + 1) - (theta - s)^(q + 2)/((q + 1) (q + 2)),
  side == 1, (* falling half on [k, k+1]: k + 1 - s *)
    -(theta - s)^(q + 1) (k + 1 - s)/(q + 1) + (theta - s)^(q + 2)/((q + 1) (q + 2))];
halfMoment[theta_, k_, side_] := Module[{a, b},
  {a, b} = If[side == -1, {k - 1, k}, {k, k + 1}];
  b = Min[b, theta];
  If[b <= a, 0, prim[theta, k, side, b] - prim[theta, k, side, a]]];
hat[theta_, k_] := halfMoment[theta, k, -1] + halfMoment[theta, k, 1];
f[theta_, s_] := If[s < theta, (theta - s)^q, 0];
defect[theta_, i_] := f[theta, i] - Sum[m2[[d + 3]] hat[theta, i + d], {d, -2, 2}];

verifyIdentity["(1) the five-hat moment reproduces polynomials of degree <= 5 at the node", 60,
  Table[Simplify[Sum[m2[[d + 3]] Integrate[(1 - Abs[s - d]) s^n, {s, d - 1, d + 1}], {d, -2, 2}] -
    If[n == 0, 1, 0]], {n, 0, 5}]];

sums = Table[{theta, N[Sum[defect[theta, i], {i, -400, 4}], 30], N[HurwitzZeta[-q, theta], 30]},
  {theta, {1/8, 1/4, 1/2, 3/4, 1}}];
Print["NODE_SUM theta, sum_{i=-400..4} K_i, HurwitzZeta(-q, theta): ", InputForm[N[sums, 16]]];
verifyIdentity["(2) node sum of the per-row defect = HurwitzZeta(-q, theta) to 1e-8 (truncation L = 400)", 120,
  Table[If[Abs[s[[2]] - s[[3]]] < 10^-8 Abs[s[[3]]], 0, s[[2]] - s[[3]]], {s, sums}]];
verifyIdentity["(3) ratio at a mid-cell surface against a node-aligned one: 2^(-q) - 1", 60,
  {FullSimplify[HurwitzZeta[-q, 1/2]/HurwitzZeta[-q, 1] - (2^(-q) - 1)]}];
Print["RATIO 2^(-q)-1 = ", N[2^(-q) - 1, 16]];
Print["ROWS node-aligned (theta = 1), rows i = -6..4, K_i: ", InputForm[N[Table[defect[1, i], {i, -6, 4}], 8]]];
Print["ROWS mid-cell (theta = 1/2), rows i = -6..4, K_i: ", InputForm[N[Table[defect[1/2, i], {i, -6, 4}], 8]]];
Print["HURWITZ zeta(-q,1) = ", N[HurwitzZeta[-q, 1], 16], "  zeta(-q,1/2) = ", N[HurwitzZeta[-q, 1/2], 16]];
