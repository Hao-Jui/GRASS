$HistoryLength = 0;

check[label_, expression_] := (
  If[TrueQ[FullSimplify[expression]], Print["PASS ", label], Print["FAIL ", label]; Exit[1]];
  ClearSystemCache[]);

(* A unit-width cell, t in [0,1]. K_i has the physical scale 1/h. *)
coefficients = {1/90, -23/180, 37/30, -23/180, 1/90};
weight[j_Integer] := If[-2 <= j <= 2, coefficients[[j + 3]], 0];
cellWeight[j_Integer, x_] := (1 - x) weight[j] + x weight[j + 1];

check["principal stencil by integrating the two hat slopes",
  Table[weight[j - 1] - 2 weight[j] + weight[j + 1], {j, -3, 3}] ==
  {2, -27, 270, -490, 270, -27, 2}/180];
check["zeroth through fifth moments",
  Table[Total[Table[Integrate[cellWeight[j, t] (j + t)^p, {t, 0, 1}], {j, -3, 2}]], {p, 0, 5}] ==
  {1, 0, 0, 0, 0, 0}];
check["constant and affine reproduction by the translates",
  Total[Table[{1, j + t} cellWeight[j, t], {j, -3, 2}]] == {1, 0}];

(* The principal row is independent of which nodal C^1 reconstruction is used. *)
bubble = Product[x - j, {j, -3, 3}] (b0 + b1 x);
check["second derivative of a nodally zero bubble",
  Expand[Total[Table[Integrate[cellWeight[j, x - j] D[bubble, {x, 2}], {x, j, j + 1}], {j, -3, 2}]]] == 0];
blend = t^2 (3 - 2 t);
check["blending preserves the endpoint nodal jets",
  ({blend, D[blend, t], blend /. t -> 1, D[blend, t] /. t -> 1} /. t -> 0) == {0, 0, 1, 0}];
sigma = (1 - x)^2/re;
compactSecond = D[u[r/(r + re)], {r, 2}] /. r -> re x/(1 - x);
check["compact-coordinate drift enters the principal decomposition once",
  FullSimplify[compactSecond == sigma^2 u''[x] + sigma D[sigma, x] u'[x],
    re > 0 && 0 < x < 1]];

(* The differentiated mass relation must use the fixed-areal-radius density. *)
gradientVariation = 4 Pi (areal[s]^2 areal'[s] deltaEnergy[s] +
    energy[s] D[areal[s]^2 deltaRadius[s], s]);
check["fixed-areal-radius Eulerian density",
  gradientVariation - D[4 Pi areal[s]^2 energy[s] deltaRadius[s], s] ==
  4 Pi areal[s]^2 (areal'[s] deltaEnergy[s] - energy'[s] deltaRadius[s])];
displacedRadius = deltaRadius[s] + areal'[s] radialDisplacement[s];
lagrangianMass = -4 Pi areal[s]^2 pressure[s] displacedRadius;
massAtFixedRadius = lagrangianMass - 4 Pi areal[s]^2 energy[s] displacedRadius;
check["mass constraint after the same pullback",
  massAtFixedRadius == -4 Pi areal[s]^2 (energy[s] + pressure[s]) displacedRadius];

(* The metric load has both the derivative of its coefficient and the area-radius term. *)
flux = (x + 3) (x - 3)^2 (g0 + g1 x);
normalization = n0 + n1 x + n2 x^2;
workSource = Total[Table[Integrate[-cellWeight[j, x - j] normalization D[flux, x], {x, j, j + 1}], {j, -3, 2}]];
workFlux = Total[Table[Integrate[D[cellWeight[j, x - j] normalization, x] flux, {x, j, j + 1}], {j, -3, 2}]];
check["product-normalized differentiated constraint", Expand[workSource - workFlux] == 0];

check["tail and join primitives",
  FullSimplify[D[(cut - x)^(q + 1)/((q + 1) q), {x, 2}] == (cut - x)^(q - 1),
    x < cut && q >= 1] && D[(x - join)^3/6, {x, 2}] == x - join];
check["paired tail derivative with a vanishing density weight",
  Integrate[d^(2 q + 1), {d, 0, h}, Assumptions -> h > 0 && q >= 1] ==
    h^(2 q + 2)/(2 q + 2)];

(* A conservative source and adjoint return can still see a complex exterior inverse. *)
direction = {1, -1}/Sqrt[2];
metric = IdentityMatrix[2] + I epsilon Outer[Times, direction, direction];
check["shared conservative coupling is insufficient for reality",
  Total[direction] == 0 &&
  direction . Inverse[metric] . direction == 1/(1 + I epsilon) &&
  Normal[Series[Sqrt[2 - 1/(1 + I epsilon)], {epsilon, 0, 1}]] == 1 + I epsilon/2];

(* The two exact lifts can have dependent samples modulo the fourth degree. *)
liftNodes = Range[-3, 3];
sixth = {1, -6, 15, -20, 15, -6, 1}/720;
fifth = liftNodes sixth;
check["highest two Vandermonde rows",
  Prepend[Table[{fifth, sixth} . (liftNodes^k), {k, 1, 6}], {Total[fifth], Total[sixth]}] ==
    Join[ConstantArray[{0, 0}, 5], {{1, 0}, {0, 1}}]];
shapePower = 9/4;
aliasRatio = 5^(1/shapePower);
aliasCut = (2 - aliasRatio)/(aliasRatio - 1);
joinOffset = aliasCut - 2051/1000;
check["double-lift singular phase lies inside the two primitive branches",
  -1 < aliasCut < 0 && -3 < joinOffset < -2];
check["double-lift sampling degeneracy",
  (fifth + 3 sixth) . Table[
    If[j < 0, (aliasCut - j)^shapePower, 0], {j, liftNodes}] == 0 &&
  (fifth + 3 sixth) . Table[
    If[j == -3, 0, (j - joinOffset)^3], {j, liftNodes}] == 0];

(* The split response gives the sound-speed derivative jump at the join. *)
inertia = w0 + w1 x;
responseOut = r0 + rOut x;
responseIn = r0 + rIn x;
check["sound-speed derivative jump with matched inertia jet",
  (D[inertia/responseOut - inertia/responseIn, x] /. x -> 0) ==
    -w0 (rOut - rIn)/r0^2];
regularTail = Exp[2 x] (Exp[x] - 1)^(q - 1);
check["analytic log derivative of the tail response",
  FullSimplify[D[regularTail, x]/regularTail ==
    2 + (q - 1) Exp[x]/(Exp[x] - 1), x > 0 && q >= 1]];
Exit[0];
