$HistoryLength = 0;

(* Two coupled rows and RHS columns exercise the ordering in the metric solve and weak projection. *)
shift = -I ut (lambda + I m omegaSpin);
pole = 1/(shift - sigma);
chi = (1 - compactRadius) Exp[-lambda phase];
operator = {{3 + lambda + pole, 2 pole}, {lambda^2, 4 - pole}};
rhs = ({{1, 2}, {3, 4}} + pole {{0, 1}, {1, 0}})/chi;
solution = LinearSolve[operator, rhs];
solutionSlope = LinearSolve[operator, D[rhs, lambda] - D[operator, lambda].solution];
weakMetric = {{1 + lambda, pole}, {0, 2}};
weakTrial = {{pole, 1}, {1, lambda}};
trial = {{2, 1}, {0, 3}};
projection = Transpose[trial].(chi weakMetric.solution + weakTrial.trial);
projectionSlope = Transpose[trial].(chi ((D[weakMetric, lambda] - phase weakMetric).solution +
    weakMetric.solutionSlope) + D[weakTrial, lambda].trial);
zeroMatrix = ConstantArray[0, {2, 2}];

(* Differentiated S x = mu G x, contracted with y^H S = mu y^H G. *)
pencil = {{a, b}, {c, d}};
gram = {{g11, g12}, {g12, g22}};
left = {y1, y2};
rightSlope = {x1p, x2p};
leftResidual = left.pencil - eigenvalue left.gram;
eigenvectorTerms = left.(pencil.rightSlope - eigenvalue gram.rightSlope);

conditions = {
  FullSimplify[D[pole, lambda] - I ut pole^2] === 0,
  FullSimplify[D[1/chi, lambda] - phase/chi] === 0,
  Map[Together, D[solution, lambda] - solutionSlope, {2}] === zeroMatrix,
  Map[Together, D[projection, lambda] - projectionSlope, {2}] === zeroMatrix,
  Expand[eigenvectorTerms - leftResidual.rightSlope] === 0,
  FullSimplify[
    (shift /. {lambda -> Conjugate[lambda], m -> -m}) + Conjugate[shift],
    Element[{ut, m, omegaSpin}, Reals]] === 0
};
Print["IL QNM derivative identities: ", conditions];
Exit[If[And @@ conditions, 0, 1]];
