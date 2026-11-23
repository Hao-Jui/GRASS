(* W2 of records/qnm/il_surface_package_design.md, for the mixed jet.
   Run with run_il_mixed_coefficient.zsh. One in-memory stage, 1200 s wall,
   estimated <1 GiB RSS with zero retained kernel history. *)
$HistoryLength = 0;
Print["IL_MIXED_START PID=", $ProcessID, " VERSION=", $Version];

result = TimeConstrained[Check[
  (* Reuse the held-source setup of egal_fullgr_einstein.wl and the
     Lorenz and trace-reversal imports of egal_fullgr_pointwise.wl. *)
  proofRoot = DirectoryName[$InputFileName];
  ilSource = ReadList[FileNameJoin[{proofRoot, "egal_il92_full_gr.wl"}], HoldComplete[Expression]];
  einsteinSource = ReadList[FileNameJoin[{proofRoot, "egal_fullgr_einstein.wl"}], HoldComplete[Expression]];
  gaugeSource = ReadList[FileNameJoin[{proofRoot, "egal_fullgr_gauge.wl"}], HoldComplete[Expression]];
  pointwiseSource = ReadList[FileNameJoin[{proofRoot, "egal_fullgr_pointwise.wl"}], HoldComplete[Expression]];
  readingILSetup = False;
  (* Collect the IL92 registration guard's failures so it can inventory all
     held candidates before the stage preflight reports them together. *)
  registrationFailures = Flatten[Last[Reap[
    Do[
      If[!FreeQ[held, HoldPattern[Set[sourcePath, _]]], readingILSetup = True];
      If[!FreeQ[held, HoldPattern[Set[cachePath, _]]], Break[]];
      If[readingILSetup, ReleaseHold[If[FreeQ[held, "IL92_IMPORT=FAIL "], held,
        held /. {HoldPattern[Exit[2]] :> Null,
          HoldPattern[Print] :> (Sow[{"IL92 registration", #2, Length[heldBody]}, "IL92 registry"] &)}]]],
      {held, ilSource}], "IL92 registry"]], 1];
  einsteinImport = Cases[einsteinSource,
    definition : HoldPattern[SetDelayed[ilObject[__], _]] :> HoldComplete[definition], Infinity];
  stressImport = Cases[pointwiseSource,
    definition : HoldPattern[SetDelayed[traceReversedVariation[__], _]] :> HoldComplete[definition], Infinity];
  importCounts = <|"ilObject" -> Length[einsteinImport], "traceReversedVariation" -> Length[stressImport],
    "sourceAssignment" -> Length[DownValues[sourceAssignment]], "grad" -> Length[DownValues[grad]]|>;
  importsComplete = Values[importCounts] === {1, 1, 1, 1};
  Print["IL_MIXED_IMPORT=", If[importsComplete, "PASS", "FAIL"], " ", InputForm[importCounts]];
  If[!importsComplete, Exit[2]];
  ReleaseHold[First[einsteinImport]];
  ReleaseHold[First[stressImport]];

  (* Use the imported selector's owner rules and held matcher. Replace only
     its terminal guard and release while checking the stage inventories. *)
  heldSelectorRules = DownValues[sourceAssignment] /. {
    HoldPattern[If[Length[matches] != 1, _]] :> Null,
    HoldPattern[ReleaseHold[First[matches]]] :> matches};
  If[!FreeQ[heldSelectorRules, HoldPattern[ReleaseHold[___] | Exit[___]]],
    Print["IL_MIXED_PREFLIGHT=FAIL selector still executes bodies or exits"]; Exit[2]];
  lookupCounts = Block[{sourceAssignment},
    DownValues[sourceAssignment] = heldSelectorRules;
    heldCovUCov = sourceAssignment["covUCov"];
    (* ilObject temporarily gives nested lookups the gauge inventory.
       firstZ needs the covector derivative from the ordinary inventory. *)
    gaugeSource = Join[gaugeSource, heldCovUCov];
    Join[
      {{"six-field", "covUCov", Length[heldCovUCov]}},
      ({"six-field", #, Length[sourceAssignment[#]]} & /@ {
        "bg", "gPerturbed", "inversePerturbed", "connectionSeries", "connectionBackground", "connectionVariation",
        "ricciVariation", "covH", "metricVelocity", "covMetricVelocity", "scalarBackground",
        "raisedPerturbation", "scalarChange", "einsteinChange"}),
      ({"IL92", #, Length[ilObject[#]]} & /@ {
        "dh", "enthalpy", "huu", "dMetricVelocity", "forceUp", "force", "solvedSpatial", "density28",
        "pressure29", "velocity", "covVelocity", "einsteinChange", "einsteinBackground"}),
      ({"Lorenz", #, Length[ilObject[#, gaugeSource]]} & /@ {
        "gaugeConstraint", "firstZ", "gaugeSubtraction", "covUCov"})]];
  lookupFailures = GroupBy[Join[registrationFailures, Select[lookupCounts, Last[#] =!= 1 &]],
    #[[2]] &, #[[All, {1, 3}]] &];
  KeyValueMap[Print["IL_MIXED_LOOKUP=FAIL key=", #1, " inventory_counts=", InputForm[#2]] &, lookupFailures];
  Print["IL_MIXED_PREFLIGHT=", If[lookupFailures === <||>, "PASS", "FAIL"], " lookups=", Length[lookupCounts]];
  If[lookupFailures =!= <||>, Exit[2]];

  (* Here r and theta are local offsets. A pure mixed probe has h=dh=0
     at their origin, so all terms involving background derivatives drop.
     Keep g_rtheta symbolic in the same stage for both metric variants. *)
  coordinates = {t, r, theta, phi}; coords = coordinates;
  atOrigin = {r -> 0, theta -> 0, t -> 0, phi -> 0};
  pairs = Flatten[Table[{a, b}, {a, 4}, {b, a, 4}], 1];
  coordinateAmplitudes = Table[Unique["metricAmplitude"], {10}];
  coordinateTensor = Table[coordinateAmplitudes[[First[FirstPosition[pairs, Sort[{a, b}]]]]], {a, 4}, {b, 4}];
  sourceAssignment["bg"];
  gBackground = bg /. r -> nodeRadius;
  gBackground[[2, 3]] = gBackground[[3, 2]] = mixedMetric;
  gInverse = Map[Cancel, Inverse[gBackground], {2}];
  w2 = {aa -> Exp[gamma0 + rho0], bb -> Exp[gamma0 - rho0] nodeRadius^2 Sin[nodeTheta]^2,
    cc -> Exp[2 alpha0], om -> omega0};
  physicalMetric = Prepend[w2, mixedMetric -> 0];
  hPerturbation = r theta coordinateTensor;
  Scan[sourceAssignment, {"gPerturbed", "inversePerturbed", "connectionSeries", "connectionBackground",
    "connectionVariation"}];
  ricciChange = ConstantArray[0, {4, 4}];
  Do[
    {firstIndex, secondIndex} = pair;
    sourceAssignment["ricciVariation"];
    ricciChange[[firstIndex, secondIndex]] = ricciChange[[secondIndex, firstIndex]] = ricciVariation,
    {pair, pairs}];
  g = gBackground; h = hPerturbation; christoffel = connectionBackground;
  ilObject["dh"];
  sourceAssignment["covH"];
  covGauge = covH; hGauge = h;
  ilObject["gaugeConstraint", gaugeSource];
  zc = gaugeConstraint;
  ilObject["firstZ", gaugeSource];
  divZ = 0;
  ilObject["gaugeSubtraction", gaugeSource];
  reducedAtOrigin = (ricciChange - gaugeSubtraction) /. atOrigin;
  reducedCoefficients = Table[Cancel[Coefficient[Expand[reducedAtOrigin[[Sequence @@ pair]]], amplitude]],
    {pair, pairs}, {amplitude, coordinateAmplitudes}];
  Print["IL_MIXED_CURVATURE_STAGED"]; ClearSystemCache[];

  (* Cold admitted pointwise IL stress. Q and the acceleration are point
     coefficients. The probe of V adds the independent fluid-source column. *)
  u = fluidUt {1, 0, 0, fluidOmega}; uc = g.u;
  p = pressure0; rho = energy0; pg = pressureDerivative0; freq = fluidFrequency;
  AA = ConstantArray[0, 4]; accUp = Array[acceleration, 4];
  scalarQ = Array[closureInverse, {4, 4}];
  ilObject["enthalpy"];
  qUp = gInverse + Outer[Times, u, u];
  Scan[ilObject, {"huu", "dMetricVelocity"}];
  Scan[sourceAssignment, {"metricVelocity", "covMetricVelocity"}];
  Scan[ilObject, {"forceUp", "force"}];
  sourceCov = force;
  potential = potentialAmplitude r theta;
  Scan[ilObject, {"solvedSpatial", "density28", "pressure29"}];
  spatialVelocity = solvedSpatial; density = density28; pressure = pressure29;
  Scan[ilObject, {"velocity", "covVelocity", "einsteinChange", "einsteinBackground"}];
  stress = traceReversedVariation[einsteinChange, einsteinBackground];
  stressAtOrigin = (stress /. atOrigin) /. physicalMetric;
  matterCoefficients = Table[Cancel[Coefficient[Expand[stressAtOrigin[[Sequence @@ pair]]], amplitude]],
    {pair, pairs}, {amplitude, Append[coordinateAmplitudes, potentialAmplitude]}];
  Print["IL_MIXED_STRESS_STAGED"]; ClearSystemCache[];

  (* Actual chart, phase, and product rule of qnm_node_block and the
     derivative matrices. shape covers the helicity frame and axis factors. *)
  $Assumptions = nodeRadius > 0 && equatorialRadius > 0 && 0 < nodeTheta < Pi/2 && Element[mode, Integers];
  atNode = {r -> nodeRadius, theta -> nodeTheta, t -> 0, phi -> 0};
  sOfR = r/(r + equatorialRadius);
  zOfTheta = Cos[theta]^2;
  sAtNode = sOfR /. atNode;
  zAtNode = zOfTheta /. atNode;
  phaseArgument = equatorialRadius sOfR/(1 - sOfR) - 2 mass Log[1 - sOfR];
  chi = (1 - sOfR) Exp[-phaseRate phaseArgument];
  carrier = Exp[lambda t + I mode phi] chi/(chi /. atNode);
  chartProbe = shape[r, theta] carrier (sOfR - sAtNode) (zOfTheta - zAtNode);
  orders = {{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}};
  chartJets = Simplify[Table[D[chartProbe, {r, order[[1]]}, {theta, order[[2]]}] /. atNode, {order, orders}]];
  fourierHessian = Table[D[chartProbe, coordinates[[pair[[1]]]], coordinates[[pair[[2]]]]] /. atNode,
    {pair, Select[pairs, MemberQ[#, 1] || MemberQ[#, 4] &]}];
  radialScale = (1 - sAtNode)^2/equatorialRadius;
  angularScale = -2 Sin[nodeTheta] Cos[nodeTheta];
  phaseSlope = -(1 - sAtNode)/equatorialRadius - phaseRate (1 + 2 mass (1 - sAtNode)/equatorialRadius);
  chartChecks = Simplify[{D[sOfR, r] /. atNode, D[sOfR, {r, 2}] /. atNode,
    D[zOfTheta, theta] /. atNode, D[carrier, r] /. atNode, D[carrier, theta] /. atNode} -
    {radialScale, -2 (1 - sAtNode)^3/equatorialRadius^2, angularScale, phaseSlope, 0}];

  (* qnm_tensor_grid_mod.f90:19-20,52-132. The phi basis retains varpi;
     the existing orthonormal spin-two projection has those factors removed. *)
  sn0 = Sin[nodeTheta]; mu0 = Cos[nodeTheta]; varpi = nodeRadius sn0;
  spin = {0, 0, 0, 0, 1, -1, 1, -1, 2, -2};
  parity = {0, 1, 0, 0, 0, 0, 1, 1, 0, 0};
  angularPowers = Table[sn0^Abs[mode - spin[[k]]] mu0^parity[[k]], {k, 10}];
  mixedWeights = (chartJets[[5]] /. shape[nodeRadius, nodeTheta] -> 1) angularPowers;
  {cTT, cTZ, cZZ, cTrace, cTPlus, cTMinus, cZPlus, cZMinus, cPlus, cMinus} =
    helicityAmplitudes = Table[Unique["helicityAmplitude"], {10}];
  jacobian = {{1, 0, 0, 0}, {0, sn0, 0, mu0}, {0, nodeRadius mu0, 0, -nodeRadius sn0}, {0, 0, 1, 0}};
  inverseJacobian = {{1, 0, 0, 0}, {0, sn0, mu0/nodeRadius, 0}, {0, 0, 0, 1}, {0, mu0, -sn0/nodeRadius, 0}};
  cylindricalTensor = {
    {cTT, cTPlus + cTMinus, I varpi (cTPlus - cTMinus), cTZ},
    {cTPlus + cTMinus, 2 cTrace + cPlus + cMinus, I varpi (cPlus - cMinus), cZPlus + cZMinus},
    {I varpi (cTPlus - cTMinus), I varpi (cPlus - cMinus), varpi^2 (2 cTrace - cPlus - cMinus),
      I varpi (cZPlus - cZMinus)},
    {cTZ, cZPlus + cZMinus, I varpi (cZPlus - cZMinus), cZZ}};
  frameTensor = jacobian.cylindricalTensor.Transpose[jacobian];
  frame = Table[Coefficient[Expand[frameTensor[[Sequence @@ pair]]], amplitude],
    {pair, pairs}, {amplitude, helicityAmplitudes}];
  c = inverseJacobian.coordinateTensor.Transpose[inverseJacobian];
  projected = {c[[1, 1]], c[[1, 4]], c[[4, 4]], (c[[2, 2]] + c[[3, 3]]/varpi^2)/4,
    (c[[1, 2]] - I c[[1, 3]]/varpi)/2, (c[[1, 2]] + I c[[1, 3]]/varpi)/2,
    (c[[4, 2]] - I c[[4, 3]]/varpi)/2, (c[[4, 2]] + I c[[4, 3]]/varpi)/2,
    (c[[2, 2]] - c[[3, 3]]/varpi^2 - 2 I c[[2, 3]]/varpi)/4,
    (c[[2, 2]] - c[[3, 3]]/varpi^2 + 2 I c[[2, 3]]/varpi)/4};
  projection = Table[Coefficient[Expand[row], amplitude], {row, projected}, {amplitude, coordinateAmplitudes}];
  unknownMap = frame.DiagonalMatrix[mixedWeights];

  vacuumPhysical = projection.(reducedCoefficients /. physicalMetric).frame;
  vacuum = vacuumPhysical.DiagonalMatrix[mixedWeights];
  matterMetric = projection.matterCoefficients[[All, 1 ;; 10]].unknownMap;
  matterPotential = projection.matterCoefficients[[All, 11]];
  mixedInverse = gInverse[[2, 3]] /. w2;
  offDiagonal = projection.(reducedCoefficients /. w2).unknownMap;
  expectedControl = -mixedInverse DiagonalMatrix[mixedWeights];
  controlPoint = {mixedMetric -> 1/2, nodeRadius -> 1, equatorialRadius -> 1, nodeTheta -> Pi/4,
    gamma0 -> 0, rho0 -> 0, alpha0 -> 0, omega0 -> 0, mode -> 2};
  controlDiagonal = Simplify[Diagonal[offDiagonal] /. controlPoint];
  zeroRow = ConstantArray[0, 10];
  checks = <|
    "CHART_AND_PHASE" -> (chartChecks === ConstantArray[0, 5] && Simplify[fourierHessian] === ConstantArray[0, 7] &&
      Simplify[chartJets - {0, 0, 0, 0, shape[nodeRadius, nodeTheta] radialScale angularScale, 0}] ===
        ConstantArray[0, 6]),
    "HELICITY_FRAME_INVERSE" -> (Simplify[projection.frame - IdentityMatrix[10]] === ConstantArray[0, {10, 10}]),
    "STRESS_USES_METRIC_AND_POTENTIAL" -> (AnyTrue[coordinateAmplitudes, !FreeQ[stress, #] &] &&
      !FreeQ[stress, potentialAmplitude]),
    "W2_INVERSE_RT" -> ((gInverse[[2, 3]] /. physicalMetric) === 0),
    "CONTROL_INVERSE_RT" -> (Simplify[mixedInverse /. controlPoint] === -2/3)|>;
  rowNames = {"TT", "TZ", "ZZ", "TRACE", "TPLUS", "TMINUS", "ZPLUS", "ZMINUS", "PLUS", "MINUS"};
  Do[
    AssociateTo[checks, "VACUUM_" <> rowNames[[k]] ->
      (Simplify[vacuumPhysical[[k]]] === zeroRow && Simplify[vacuum[[k]]] === zeroRow)];
    AssociateTo[checks, "MATTER_" <> rowNames[[k]] -> (Simplify[vacuum[[k]] - 8 Pi matterMetric[[k]]] === zeroRow &&
      Simplify[matterPotential[[k]]] === 0)];
    AssociateTo[checks, "OFF_DIAGONAL_" <> rowNames[[k]] ->
      (Simplify[offDiagonal[[k]] - expectedControl[[k]]] === zeroRow && TrueQ[controlDiagonal[[k]] != 0])],
    {k, 10}];
  Print["CONTROL_DIAGONAL=", InputForm[controlDiagonal]];
  KeyValueMap[Print[#1, "=", If[TrueQ[#2], "PASS", "FAIL"]] &, checks];
  And @@ Values[checks], $Failed], 1200, $Aborted];

Which[
  TrueQ[result], Print["IL_MIXED=PASS"]; Exit[0],
  result === $Aborted, Print["IL_MIXED=FAIL TIMEOUT"]; Exit[124],
  True, Print["IL_MIXED=FAIL"]; Exit[1]];
