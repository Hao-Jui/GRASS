(* Wall 30 s, including startup. A spherical density-potential sum retains
   all its native modes. Certify equality of its rounded value at every
   receiver only when the bound for every non-monopole partial sum is
   strictly inside the monopole's nearest rounding boundary. *)
$HistoryLength = 0;

interior = Resolve[ForAll[{below, centre, above, bound, offset},
  Implies[below < centre < above && 0 <= bound &&
    2 bound < centre - below && 2 bound < above - centre &&
    -bound <= offset <= bound,
    (below + centre)/2 < centre + offset < (centre + above)/2]], Reals];

(* Round exact dyadics in the normal binary64 range, including ties to even.
   Only the normal values used below enter this discrete test. *)
roundNormal[0] = 0;
roundNormal[x_] := Module[{a = Abs[x], e, spacing, lower, fraction},
  e = IntegerLength[Numerator[a], 2] - IntegerLength[Denominator[a], 2];
  If[a < 2^e, e--];
  spacing = 2^(e - 52);
  lower = Floor[a/spacing];
  fraction = a/spacing - lower;
  Sign[x] spacing (lower + Boole[fraction > 1/2 || (fraction == 1/2 && OddQ[lower])])
];
roundedSum[a_, b_] := roundNormal[a + b];
treeSums[{x_}] := {x};
treeSums[x_List] /; Length[x] > 1 := DeleteDuplicates[Flatten[Table[
  Outer[roundedSum, treeSums[Take[x, i]], treeSums[Drop[x, i]]],
  {i, Length[x] - 1}]]];

ulp = 2^-52;
smallTerms = {2^-60, -3 2^-61, 5 2^-63};
(* Even at the binade boundary, the smaller neighbouring gap at 1 is
   ulp/2. The exact rational bound covers any grouping of the small terms. *)
partialBound = (1 + 2^-53)^Length[smallTerms] Total[Abs[smallTerms]];
strictControl = 2 partialBound < ulp/2 &&
  Union @@ (treeSums /@ Permutations[Prepend[smallTerms, 1]]) === {1};
odd = 1 + ulp;
tieControl = roundNormal[odd + ulp/2] === 1 + 2 ulp &&
  roundNormal[1 - ulp/4] === 1 &&
  Sort[treeSums[{odd, ulp/2, -ulp/2}]] === {odd, 1 + 2 ulp};

(* With a larger quadrupole, the same two admissible angles give different
   rounded density-potential sums. The branch must retain both rays. *)
angles = {1/2, 3/4};
quadrupole = LegendreP[2, #] & /@ angles;
rayControl = (roundedSum[odd, roundNormal[2 ulp #]] & /@ quadrupole) ===
  {odd, 1 + 2 ulp};

(* Even equal endpoints and equal four cubic-classifier samples cannot
   certify equal common-rule decisions. The second enthalpy increases at
   the first internal panel boundary by far more than the rounding guard
   in eos_product_quadrature_mod.f90:519. *)
classifierNodes = {0, 1/3, 2/3, 1};
bump[t_] := Times @@ (t - classifierNodes);
enthalpy[t_, mu_] := 2 - t + 3/8 (bump[t]/bump[1/4]) *
  (LegendreP[2, mu] - First[quadrupole])/(Last[quadrupole] - First[quadrupole]);
samples = Table[enthalpy[t, mu], {mu, angles}, {t, classifierNodes}];
panelHeights = (enthalpy[1/4, #] & /@ angles);
panelControl = SameQ @@ samples && panelHeights === {7/4, 17/8} &&
  Last[panelHeights] - 2 > 8 ulp Last[panelHeights];

checks = {interior, strictControl, tieControl, rayControl, panelControl};
Print["rounding interval, strict dyadics, ties, unequal rays, panel refusal = ", checks];
ClearSystemCache[];
If[TrueQ[And @@ checks], Print["PASS rounding_cell"]; Exit[0],
  Print["FAIL rounding_cell"]; Exit[1]];
