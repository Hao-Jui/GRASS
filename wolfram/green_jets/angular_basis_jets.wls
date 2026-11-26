(* green_jets W3 (2026-11-26, base 5178af0): the four angular bases of reconstruction_basis_at
   (src/theory/spin_workspace_mod.f90:150-178) as even polynomials in mu = cos(theta), the recurrences the scratch
   evaluator uses for their mu-derivatives, the theta conversion and the axis limits, for n = 1..LMAX = 10.
   rho: P_2n(mu); gama: sin((2n-1)th)/((2n-1) sin th) = U_(2n-2)(mu)/(2n-1);
   omega: -P^1_(2n-1)(mu)/(2n(2n-1) sin th) = P'_(2n-1)(mu)/(2n(2n-1)); psi: -(cos(2n th) - 1)/(pi n) = -(T_2n(mu) - 1)/(pi n).
   Wall: 60 s per section; run only through Formosa developer/wolfram_run.sh -m 4. *)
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

lmax = 10;
dom = 0 < th < Pi/2;

verifyIdentity["(1) closed polynomial forms of the gama, omega and psi bases", 60,
  Flatten[Table[{
    Simplify[TrigExpand[Sin[(2 n - 1) th]/((2 n - 1) Sin[th]) - ChebyshevU[2 n - 2, Cos[th]]/(2 n - 1)], dom],
    Simplify[-LegendreP[2 n - 1, 1, Cos[th]]/(2 n (2 n - 1) Sin[th]) -
      (D[LegendreP[2 n - 1, x], x] /. x -> Cos[th])/(2 n (2 n - 1)), dom],
    Simplify[TrigExpand[-(Cos[2 n th] - 1)/(Pi n) + (ChebyshevT[2 n, Cos[th]] - 1)/(Pi n)], dom]},
    {n, 1, lmax}]]];

verifyIdentity["(2) axis values used by the code: gama basis 1, omega basis 1/2, psi basis 0", 60,
  Flatten[Table[{ChebyshevU[2 n - 2, 1]/(2 n - 1) - 1,
    (D[LegendreP[2 n - 1, x], x] /. x -> 1)/(2 n (2 n - 1)) - 1/2,
    -(ChebyshevT[2 n, 1] - 1)/(Pi n)}, {n, 1, lmax}]]];

(* Derivative recurrences: P'_(l+1) = P'_(l-1) + (2l+1) P_l, P''_(l+1) = P''_(l-1) + (2l+1) P'_l;
   U_(k+1) = 2x U_k - U_(k-1) differentiated once and twice; T'_k = k U_(k-1), T''_k = k U'_(k-1). *)
verifyIdentity["(3) Legendre, Chebyshev derivative recurrences up to degree 2 LMAX + 1", 60,
  Flatten[{
    Table[Expand[D[LegendreP[l + 1, x], x] - D[LegendreP[l - 1, x], x] - (2 l + 1) LegendreP[l, x]], {l, 1, 2 lmax}],
    Table[Expand[D[LegendreP[l + 1, x], {x, 2}] - D[LegendreP[l - 1, x], {x, 2}] - (2 l + 1) D[LegendreP[l, x], x]],
      {l, 1, 2 lmax}],
    Table[Expand[D[ChebyshevU[k + 1, x], x] - (2 ChebyshevU[k, x] + 2 x D[ChebyshevU[k, x], x] -
      D[ChebyshevU[k - 1, x], x])], {k, 1, 2 lmax}],
    Table[Expand[D[ChebyshevU[k + 1, x], {x, 2}] - (4 D[ChebyshevU[k, x], x] + 2 x D[ChebyshevU[k, x], {x, 2}] -
      D[ChebyshevU[k - 1, x], {x, 2}])], {k, 1, 2 lmax}],
    Table[Expand[D[ChebyshevT[k, x], x] - k ChebyshevU[k - 1, x]], {k, 1, 2 lmax}],
    Table[Expand[D[ChebyshevT[k, x], {x, 2}] - k D[ChebyshevU[k - 1, x], x]], {k, 1, 2 lmax}]}]];

verifyIdentity["(4) theta conversion: f_th = -sin f', f_thth = sin^2 f'' - cos f'", 60,
  {Simplify[D[f[Cos[th]], th] + Sin[th] Derivative[1][f][Cos[th]]],
   Simplify[D[f[Cos[th]], {th, 2}] - (Sin[th]^2 Derivative[2][f][Cos[th]] - Cos[th] Derivative[1][f][Cos[th]])]}];

(* Each basis is an even polynomial in mu: its theta derivative vanishes on the axis and at the equator,
   so the evaluated fields are regular there with no 1/sin(theta) limit to take. *)
verifyIdentity["(5) all bases even in mu (parity of the theta jets)", 60,
  Flatten[Table[{
    Expand[LegendreP[2 n, x] - LegendreP[2 n, -x]],
    Expand[ChebyshevU[2 n - 2, x] - ChebyshevU[2 n - 2, -x]],
    Expand[D[LegendreP[2 n - 1, x], x] - (D[LegendreP[2 n - 1, y], y] /. y -> -x)],
    Expand[ChebyshevT[2 n, x] - ChebyshevT[2 n, -x]]}, {n, 1, lmax}]]];

Print["ALL PASS angular_basis_jets"];
