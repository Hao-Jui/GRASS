(* Shared definitions for the dispatcher checks. Native convention k0(x) = Exp[-x]/x. *)
$HistoryLength = 0;

SetAttributes[verify, HoldRest];
verify[label_String, seconds_Integer, expression_] := Module[{result, measured = $Failed, gap, passed},
  beginCase["initialization"];
  $checkEvidence = <||>;
  $checkHadMessage = False;
  result = TimeConstrained[Catch[Check[measured = expression,
    If[!$checkHadMessage, printCase[<|"available sides" -> $caseValues|>]];
    $checkHadMessage = True;
    measured], checkEvaluationFailed], seconds, $Aborted];
  If[(result === $Failed && !$checkHadMessage) || result === $Aborted,
    printCase[<|"available sides" -> $caseValues|>]];
  gap = If[MatchQ[result, {_?NumericQ, _}], First[result], Infinity];
  passed = MatchQ[result, {_?NumericQ, True}] && !$checkHadMessage;
  Print[If[passed, "PASS ", "FAIL "], label, " gap=", ToString[N[gap, 12], InputForm],
    If[Length[$checkEvidence] == 0, "", " evidence=" <> ToString[$checkEvidence, InputForm]],
    If[result === $Aborted, " (wall limit)",
      If[$checkHadMessage, " (evaluation message)", If[result === $Failed, " (evaluation failed)", ""]]]];
  ClearSystemCache[];
  Exit[If[passed, 0, 1]]
];

beginCase[parameters_] := ($caseParameters = parameters; $caseStage = "setup";
  $caseValues = <||>; $caseMessageStages = {});
printCase[details_] := Print["case=", ToString[$caseParameters, InputForm], " stage=", $caseStage,
  " ", ToString[details, InputForm]];

SetAttributes[caseValue, HoldRest];
caseValue[stage_String, expression_] := Module[{value = $Failed},
  $caseStage = stage;
  Check[value = expression,
    $checkHadMessage = True;
    AppendTo[$caseMessageStages, stage];
    printCase[<|"message side" -> stage, "returned value" -> value, "available sides" -> $caseValues|>]];
  If[value === $Failed, Throw[$Failed, checkEvaluationFailed]];
  AssociateTo[$caseValues, stage -> value];
  value
];

testComparison[computed_, reference_, gap_, condition_] := Module[{passed = TrueQ[condition]},
  If[!passed || $caseMessageStages =!= {},
    printCase[<|"computed" -> computed, "reference" -> reference, "gap" -> gap,
      "message stages" -> $caseMessageStages, "intermediate values" -> $caseValues|>]];
  passed
];

iRef[ell_, x_] := Sqrt[Pi/(2 x)] BesselI[ell + 1/2, x];
kRef[ell_, x_] := Sqrt[2/(Pi x)] BesselK[ell + 1/2, x];
kCoefficients[ell_Integer] := kCoefficients[ell] =
  Table[(ell + j)!/(2^j j! (ell - j)!), {j, 0, ell}];
polynomialAt[coefficients_, z_] := Fold[#1 z + #2 &, 0, Reverse[coefficients]];
iScaledLarge[ell_, x_] := With[{c = kCoefficients[ell],
    reflected = If[NumericQ[x] && x >= If[MachineNumberQ[x], 40, 80], 0, Exp[-2 x]]},
  (polynomialAt[c, -1/x] - (-1)^ell reflected polynomialAt[c, 1/x])/2];
iExact[ell_, x_] := Exp[x] iScaledLarge[ell, x]/x;
kExact[ell_, x_] := Exp[-x] polynomialAt[kCoefficients[ell], 1/x]/x;
iSwitch[ell_] := Max[2, ell (ell + 1)];

(* H = (2 ell+1)!! i_ell(x)/x^ell. Bound the remaining positive series geometrically. *)
iSeries[ell_, x_] := Module[{term = 1, sum = 1, ratio, j = 1,
    eps = If[MachineNumberQ[x], 2^-55, 10^-49]},
  While[True,
    ratio = x^2/(2 j (2 ell + 2 j + 1));
    If[ratio < 1 && term ratio <= eps (1 - ratio) sum, Break[]];
    term *= ratio;
    sum += term;
    ++j];
  sum
];
iScaled[ell_, x_] := If[x >= iSwitch[ell], iScaledLarge[ell, x],
  Exp[-x] iSeries[ell, x] x^(ell + 1)/(2 ell + 1)!!];

kWeights[ell_, x_] := Module[{terms, c = kCoefficients[ell]},
  terms = If[x < 1,
    Table[c[[j + 1]] x^(ell - j), {j, 0, ell}],
    Table[c[[j + 1]] (1/x)^j, {j, 0, ell}]];
  terms/Total[terms]
];

(* x <= y, and dx is computed from the interval coordinates when they are available. *)
iTransfer[ell_, x_, y_, dx_] := Which[
  dx == 0, 1,
  x == 0 && ell > 0, 0,
  y <= 1, If[ell == 0, 1, (x/y)^ell] iSeries[ell, x]/iSeries[ell, y],
  x >= 1, Exp[Log[1 + dx/x] - dx] iScaled[ell, x]/iScaled[ell, y],
  True, iTransfer[ell, x, 1, 1 - x] iTransfer[ell, 1, y, dx - (1 - x)]];
kTransfer[ell_, x_, y_, dx_] := Which[
  dx == 0, 1,
  x == 0, 0,
  True, Exp[-dx] (kWeights[ell, x] . Table[(x/y)^(j + 1), {j, 0, ell}])
];

logSlopes[ell_, x_] := Module[{iRatio, kPowers},
  iRatio = If[x >= iSwitch[ell + 1],
    iScaledLarge[ell + 1, x]/iScaledLarge[ell, x],
    x/(2 ell + 3) iSeries[ell + 1, x]/iSeries[ell, x]];
  kPowers = If[x == 0, ell + 1, kWeights[ell, x] . Range[1, ell + 1]];
  {ell + x iRatio, x + kPowers}
];
diagonal[ell_, x_] := 1/Total[logSlopes[ell, x]];

radius[s_, re_] := If[s == 1, Infinity, re s/(1 - s)];
cardinalCoefficients[stencil_List] := Module[{poly, z},
  Table[poly = Times @@ Table[If[j == k, 1, (z - stencil[[k]])/(stencil[[j]] - stencil[[k]])], {k, 4}];
    PadRight[CoefficientList[Expand[poly], z], 4], {j, 4}]
];
cardinalAt[coefficients_, s0_, width_, re_, anchor_, displacement_, point_:Automatic,
    fromCell_:Automatic] := Module[{r0, r, t},
  r0 = radius[s0, re];
  r = If[point === Automatic, anchor + displacement, point];
  t = If[fromCell === Automatic, (anchor - r0) + displacement, fromCell] re/((r + re) (r0 + re) width);
  polynomialAt[#, t] & /@ coefficients
];

(* mr' i_ell(m r_<) k_ell(m r_>) times r' or 1/r' for a radial integral. *)
momentWeight[ell_, m_, anchor_, displacement_, direction_, wet_, point_:Automatic] := Module[{r, y, x, dx, transfer},
  r = If[point === Automatic, anchor + displacement, point];
  y = m r;
  x = m anchor;
  dx = m Abs[displacement];
  transfer = If[direction == "in", kTransfer[ell, y, x, dx], iTransfer[ell, x, y, dx]];
  diagonal[ell, y] transfer If[wet, r, 1/r]
];

(* Independent special-function reference, with a scaled half-integer form for large arguments. *)
referenceWeight[ell_, m_, anchor_, displacement_, direction_, wet_] := Module[{r, x, y, lo, hi, product},
  r = anchor + displacement;
  x = m anchor;
  y = m r;
  {lo, hi} = If[direction == "in", {y, x}, {x, y}];
  product = Which[
    lo == 0 && ell > 0, 0,
    lo == 0, kRef[ell, hi],
    lo >= 32, Exp[-m Abs[displacement]] iScaledLarge[ell, lo] polynomialAt[kCoefficients[ell], 1/hi]/(lo hi),
    True, iRef[ell, lo] kRef[ell, hi]];
  m product If[wet, r^2, 1]
];

integral[function_, a_, b_, precision_:55, goal_:33] := Module[{t},
  NIntegrate[function[t], {t, a, b}, WorkingPrecision -> precision, PrecisionGoal -> goal,
    AccuracyGoal -> goal + 10, MaxRecursion -> 24, Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}]
];
