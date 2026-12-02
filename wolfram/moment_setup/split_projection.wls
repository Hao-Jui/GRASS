(* Wall 45 s including startup. The fixed projection panels in EQ:509 move when
   CG:667 clips a piece. Degree-11 table surrogate includes f(H)=H^7 exactly.
   Summing both hats and all six cardinals tests the constant radial receiver. *)
$HistoryLength = 0;
enthalpy[s_] := (2 - s)^2;
panel[lo_, hi_] := Module[{a = enthalpy[hi], b = enthalpy[lo], z, polynomial},
  z = (2 enthalpy[s] - a - b)/(b - a);
  polynomial = Expand[enthalpy[s]^7 - (b - a)^7 LegendreP[7, z]/Binomial[14, 7]];
  Integrate[polynomial, {s, lo, hi}]
];
partition[n_] := Total[Table[panel[(j - 1)/n, j/n], {j, n}]];
difference = partition[4] - partition[8];
Print["whole_minus_halves = ", InputForm[difference]];
ClearSystemCache[];
If[TrueQ[Head[difference] === Rational && difference != 0],
  Print["PASS split_projection"]; Exit[0],
  Print["FAIL split_projection"]; Exit[1]];
