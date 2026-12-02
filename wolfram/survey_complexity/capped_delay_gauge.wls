(* 30 s. q is a formal nonzero exp(z); node phases are 1,3,30, cap 3, quadrature phase 2. *)
$HistoryLength = 0;
native = {{1+z^2+1/q, 2+z, 0, -(2+z) q},
          {1, 2+z+q, 1+z^2, -3 q^3},
          {0, 1, 3+z^2, 0},
          {q^-2, (1+z) q^-2, 0, 7+z^2}};
gauge = DiagonalMatrix[{q,q^3,q^3,1}];
expected = {{1+z^2+1/q, (2+z) q^2, 0, -(2+z)},
            {q^-2, 2+z+q, 1+z^2, -3},
            {0, 1, 3+z^2, 0},
            {q^-1, (1+z) q, 0, 7+z^2}};
transformed = Inverse[gauge].native.gauge;
zero[expr_] := Expand[Numerator[Together[expr]]] === 0;
uncapped = DiagonalMatrix[{q,q^3,q^30,1}];
uncappedEntry = (Inverse[uncapped].native.uncapped)[[2,3]];
checks = {AllTrue[Flatten[transformed-expected],zero],
  zero[Det[native]-Det[expected]],
  zero[Det[native[[1;;3,1;;3]]]-Det[expected[[1;;3,1;;3]]]],
  zero[uncappedEntry-(1+z^2) q^27], !zero[uncappedEntry-expected[[2,3]]],
  !zero[expected[[1,1]]-(1+z^2)],
  !zero[(gauge.native.Inverse[gauge])[[1,4]]-expected[[1,4]]]};
ClearSystemCache[];
If[And @@ checks, Print["PASS capped_delay_gauge"]; Exit[0],
  Print["FAIL capped_delay_gauge ",checks]; Exit[1]];
