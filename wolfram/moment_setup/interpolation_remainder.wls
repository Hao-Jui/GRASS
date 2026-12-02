(* Wall 30 s including startup. Six GL nodes plus both endpoints. Check the
   monic interpolation-error polynomial on an arbitrary degree-eight input. *)
$HistoryLength = 0;
nodePolynomial = Expand[t (t - 1) LegendreP[6, 2 t - 1]/Binomial[12, 6]];
example = Sum[a[j] t^j, {j, 0, 8}];
interpolant = PolynomialRemainder[example, nodePolynomial, t];
residual = Expand[example - interpolant - a[8] nodePolynomial];
passed = Exponent[interpolant, t] <= 7 && Coefficient[nodePolynomial, t, 8] == 1 && residual === 0;
ClearSystemCache[];
If[TrueQ[passed], Print["PASS interpolation_remainder"]; Exit[0],
  Print["FAIL interpolation_remainder"]; Exit[1]];
