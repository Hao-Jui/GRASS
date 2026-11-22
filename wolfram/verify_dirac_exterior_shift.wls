(* Exact Dirac shift identities on the isotropic Schwarzschild exterior. *)
$HistoryLength = 0;
ClearAll[r, theta, phi, M, B, reduce, divergence, mixedCurvature];

coords = {r, theta, phi};
assumptions = M > 0 && r > M/2 && 0 < theta < Pi && Element[B, Reals];
reduce[expr_] := Simplify[Together[expr], assumptions];

psi = 1 + M/(2 r);
lapse = (1 - M/(2 r))/psi;
metric = psi^4 DiagonalMatrix[{1, r^2, r^2 Sin[theta]^2}];
inverseMetric = Inverse[metric];
metricDerivative = Table[D[metric[[i, j]], coords[[k]]], {i, 3}, {j, 3}, {k, 3}];
christoffel = Table[reduce[Sum[inverseMetric[[i, l]]
    (metricDerivative[[l, k, j]] + metricDerivative[[l, j, k]] - metricDerivative[[j, k, l]])/2,
    {l, 3}]], {i, 3}, {j, 3}, {k, 3}];

divergence[shift_] := Total[Table[D[shift[[i]], coords[[i]]] +
    Sum[christoffel[[i, i, j]] shift[[j]], {j, 3}], {i, 3}]];

mixedCurvature[shift_, shiftLapse_] := Module[{shiftCov, covDerivative},
  shiftCov = metric.shift;
  covDerivative = Table[D[shiftCov[[j]], coords[[i]]] -
      Sum[christoffel[[k, i, j]] shiftCov[[k]], {k, 3}], {i, 3}, {j, 3}];
  Map[reduce, inverseMetric.((covDerivative + Transpose[covDerivative])/(2 shiftLapse)), {2}]
];

shift = {B/(psi^6 r^2), 0, 0};
dKMixed = mixedCurvature[shift, lapse];
dKTrace = Tr[dKMixed];
momentum = Table[Total[Table[D[dKMixed[[j, i]], coords[[j]]] +
      Sum[christoffel[[j, j, k]] dKMixed[[k, i]] -
        christoffel[[k, j, i]] dKMixed[[j, k]], {k, 3}], {j, 3}]] -
    D[dKTrace, coords[[i]]], {i, 3}];

radialTarget = 2 B/(psi^6 r^3);
unitLapseCurvature = mixedCurvature[shift, 1];
names = {"E0", "E1", "E2_R", "E2_THETA", "E3_R", "E3_THETA", "E3_PHI",
  "CONTROL_E1_NO_PSI6", "CONTROL_E2_UNIT_LAPSE"};
residuals = {1 + 2 r D[psi, r]/psi - lapse, divergence[shift],
  dKMixed[[1, 1]] + radialTarget, dKMixed[[2, 2]] + dKMixed[[1, 1]]/2,
  momentum[[1]], momentum[[2]], momentum[[3]]};
controlResiduals = {divergence[{B/r^2, 0, 0}], unitLapseCurvature[[1, 1]] + radialTarget};
results = Join[(reduce[#] === 0 & /@ residuals),
  (TrueQ[Simplify[reduce[#] != 0, assumptions && B != 0]] & /@ controlResiduals)];
MapThread[Print[#1, " ", #2] &, {names, results}];
Print["DIRAC_EXTERIOR ", results];
Exit[If[And @@ results, 0, 1]];
