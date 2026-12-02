(* Wall 45 s including startup. Exact discrete Gaussian compression of the
   kinetic trial Gram. trial_functions_mod:162-189,359-409 and
   displacement_qnm_mod:319-331. Each positive measure is for one ray and
   one component, sampled at x=(r/r_e)^2. The Jacobi column normalisations
   and common r_e factor can be omitted: they only rescale trial columns
   or the radial measure. The angular factors below use mu=3/5. *)
$HistoryLength = 0;
polarFactor[k_] := -(4/5) (D[LegendreP[2 k, mu], mu] /. mu -> 3/5);
basis[jMax_, kMax_] := Module[{radial = {}, polar = {}, k, j, angular},
  Do[
    angular = LegendreP[2 k, 3/5];
    AppendTo[radial, angular x^k JacobiP[j, 0, 2 k + 3/2, 2 x - 1]];
    AppendTo[polar, 0],
    {k, 0, kMax}, {j, 0, jMax}];
  Do[
    AppendTo[radial, 0];
    AppendTo[polar, polarFactor[k] x^k JacobiP[j, 0, 2 k + 1/2, 2 x - 1]],
    {k, 1, kMax}, {j, 0, jMax}];
  Do[
    AppendTo[radial, 2 k LegendreP[2 k, 3/5] x^(k - 1)];
    AppendTo[polar, polarFactor[k] x^(k - 1)],
    {k, 1, kMax}];
  (* The physical radial column has the additional factor Sqrt[x]. *)
  {radial, polar}
];
degreeCheck[j_, k_] := Module[{radial, polar},
  {radial, polar} = basis[j, k];
  Max[Exponent[#, x] & /@ radial] == j + k &&
    Max[Exponent[#, x] & /@ polar] <= j + k
];

(* The monic and the symmetric Stieltjes Jacobi matrices are diagonally
   similar. m0 (J^k)_11 is the k-th compressed moment; this avoids
   algebraic Gaussian nodes in an exact rational test of the same rule. *)
gaussianMoments[nodes_, mass_, order_, top_] := Module[
  {jac = ConstantArray[0, {order, order}], curr = ConstantArray[1, Length[nodes]],
   prev = ConstantArray[0, Length[nodes]], oldNorm = 1, norm, center, ratio, next, i},
  Do[
    norm = mass . (curr^2);
    center = mass . (nodes curr^2)/norm;
    ratio = norm/oldNorm;
    jac[[i, i]] = center;
    If[i > 1, jac[[i - 1, i]] = ratio];
    If[i < order, jac[[i + 1, i]] = 1];
    next = (nodes - center) curr - If[i > 1, ratio, 0] prev;
    prev = curr; curr = next; oldNorm = norm,
    {i, order}];
  Table[Total[mass] MatrixPower[jac, p][[1, 1]], {p, 0, top}]
];
momentSum[0, moments_] := 0;
momentSum[poly_, moments_] := With[{coeffs = CoefficientList[Expand[poly], x]},
  coeffs . Take[moments, Length[coeffs]]
];

nodes = {1/13, 1/7, 1/4, 2/5, 4/7, 3/4, 7/8};
radialMass = {2, 1, 5, 7, 3, 6, 4};
polarMass = {3, 5, 2, 1, 4, 2, 3};
{radial, polar} = basis[2, 1];
order = 2 + 1 + 1;
top = 2 order - 1;
fullGram = Total[MapThread[
  Function[{node, wr, wt},
    wr node Outer[Times, radial /. x -> node, radial /. x -> node] +
    wt Outer[Times, polar /. x -> node, polar /. x -> node]],
  {nodes, radialMass, polarMass}]];
shortGram[n_] := Module[{mr, mt},
  mr = gaussianMoments[nodes, radialMass, n, top];
  mt = gaussianMoments[nodes, polarMass, n, top];
  Table[momentSum[x radial[[a]] radial[[b]], mr] +
    momentSum[polar[[a]] polar[[b]], mt], {a, Length[radial]}, {b, Length[radial]}]
];
(* A rule one order short fails for a highest-degree radial trial. *)
passed = degreeCheck[0, 0] && degreeCheck[8, 3] && degreeCheck[12, 2] &&
  fullGram === shortGram[order] && fullGram =!= shortGram[order - 1];
ClearSystemCache[];
If[TrueQ[passed], Print["PASS kinetic_gram"]; Exit[0],
  Print["FAIL kinetic_gram"]; Exit[1]];
