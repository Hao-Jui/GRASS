$HistoryLength = 0;
failed = False;
check[name_, expressions_] := Module[{pass},
  pass = And @@ (TrueQ[Expand[Numerator[Together[#]]] == 0] & /@ Flatten[{expressions}]);
  Print[If[pass, "PASS ", "FAIL "], name];
  If[!pass, failed = True];
  ClearSystemCache[];
];

(* ::Section:: *)
(* Cardinal products and the single degree-six correction *)
nodes = Range[6]/7;
omega[t_] := Times @@ (t - nodes);
cardinal[i_, t_] := Times @@ Table[If[j == i, 1, (t - nodes[[j]])/(nodes[[i]] - nodes[[j]])], {j, 6}];
check["hat lift", Table[
  (t - nodes[[i]]) cardinal[i, t] - Coefficient[Expand[cardinal[i, t]], t, 5] omega[t], {i, 6}]];
check["hat partition", Table[(1 - a - b t) cardinal[i, t] + (a + b t) cardinal[i, t] - cardinal[i, t],
  {i, 6}]];

(* ::Section:: *)
(* Exact Gaussian corrections for polynomial clips *)
clip = Sum[c[j] (mid + half z)^j, {j, 0, 11}];
clipCoefficient = Table[Coefficient[Expand[clip], z, j], {j, 0, 11}];
centralMoment[q_] := If[EvenQ[q], 1/(q + 1), 0];
polynomialMean[polynomial_] := CoefficientList[Expand[polynomial], z] .
  Table[centralMoment[j], {j, 0, Exponent[Expand[polynomial], z]}];
gaussDefect[n_, q_] := centralMoment[q] -
  polynomialMean[PolynomialRemainder[z^q, LegendreP[n, z], z]];
defect[n_, j_] := Total[Table[clipCoefficient[[k + 1]] gaussDefect[n, k + j], {k, 0, 11}]];
check["seven point correction", Table[
  defect[7, j] - Total[Table[If[0 <= k - j <= 11,
    clipCoefficient[[k - j + 1]] gaussDefect[7, k], 0], {k, {14, 16}}]], {j, 0, 6}]];
check["eight point correction", Table[
  defect[8, j] - If[j >= 5, clipCoefficient[[17 - j]] gaussDefect[8, 16], 0], {j, 0, 6}]];

(* ::Section:: *)
(* Rebased interval moments and composition of translations *)
translate[j_, shift_, scale_, values_] := Total[Table[Binomial[j, k] shift^(j - k) scale^k values[[k + 1]],
  {k, 0, j}]];
moments = Array[m, 7, 0];
check["translation", Table[Sum[Coefficient[Expand[(a + b z)^j], z, k] m[k], {k, 0, j}] -
  translate[j, a, b, moments], {j, 0, 6}]];
check["composition", Table[translate[j, a, b, Table[translate[k, u, v, moments], {k, 0, 6}]] -
  translate[j, a + b u, b v, moments], {j, 0, 6}]];

(* ::Section:: *)
(* Projection, endpoint anchors and degree bounds *)
lagrangeBasis = Expand[cardinal[3, t]];
cubic = aa + bb t + cc t^2 + dd t^3;
check["geometry degree", {
  Exponent[Expand[(1 - t) lagrangeBasis LegendreP[6, cubic]], t] - 24,
  Exponent[Expand[lagrangeBasis LegendreP[6, cubic]], t] - 23,
  Exponent[Expand[(1 - t) lagrangeBasis cubic^11], t] - 39}];
correction = (right - left)/2 LegendreP[7, z] + (right + left)/2 LegendreP[8, z];
check["value anchors", { (correction /. z -> -1) - left, (correction /. z -> 1) - right,
  Table[polynomialMean[correction z^j], {j, 0, 6}]}];
constantLane = 1/2 Sum[(2 j + 1) LegendreP[j, z]^2, {j, 0, 6}];
check["projector norm at endpoint", {2 (constantLane /. z -> 1) - 49}];

(* ::Section:: *)
(* Moving endpoints and the derivative of normalized moments *)
f[h_] := 4 + 3 h + 2 h^2 + h^3;
integrated = Table[polynomialMean[z^j f[(a + b)/2 + (b - a) z/2]], {j, 0, 6}];
check["normalised Leibniz", Table[With[{mj = integrated[[j + 1]],
    previous = If[j == 0, 0, integrated[[j]]]},
  da D[mj, a] + db D[mj, b] -
    (db (f[b] - mj) - da ((-1)^j f[a] - mj) -
      j ((da + db) previous + (db - da) mj))/(b - a)], {j, 0, 6}]];
mapped = (2 h - a - b)/(b - a);
check["geometry variation", da D[mapped, a] + db D[mapped, b] + dh D[mapped, h] -
  (2 dh - (1 - mapped) da - (1 + mapped) db)/(b - a)];

(* ::Section:: *)
(* Width-free tangent of a single locally rebased row *)
rowCentre = (a + b - 2 rowOrigin)/rowWidth;
rowHalf = (b - a)/rowWidth;
mappedRow = Table[polynomialMean[z^j f[rowCentre + rowHalf z]], {j, 0, 6}];
check["local row tangent", Table[With[{mj = mappedRow[[j + 1]]},
  da D[mj, a] + db D[mj, b] - polynomialMean[
    z^j f'[rowCentre + rowHalf z] ((da + db) + (db - da) z)/rowWidth]], {j, 0, 6}]];

(* ::Section:: *)
(* Continuous knots and a stationary root *)
(* t = a signed distance from the birth of a wet interval, with h = t^2 - eps^2. *)
check["stationary root exponents", {
  Integrate[1, {t, -eps, eps}, Assumptions -> eps > 0] - 2 eps,
  Integrate[t^2 - eps^2, {t, -eps, eps}, Assumptions -> eps > 0] + 4 eps^3/3}];

(* ::Section:: *)
(* Pressure lanes common to the frame-dragging source and scalar trace *)
check["nodal source matter cancellation", {
  (1 + speedSquared) energy + 2 speedSquared pressure -
    ((1 + speedSquared) (energy + pressure) - (1 - speedSquared) pressure),
  energy - 3 pressure - ((energy + pressure) - 4 pressure)}];

(* ::Section:: *)
(* Transpose of the combined EOS and receiver maps *)
projection = Array[p, {3, 3}];
readout = Array[r, {2, 3}];
eosVariation = Array[e, 3];
dualReceiver = Array[d, 2];
check["reaction transpose", dualReceiver . readout . projection . eosVariation -
  (Transpose[projection] . Transpose[readout] . dualReceiver) . eosVariation];

Exit[If[failed, 1, 0]];
