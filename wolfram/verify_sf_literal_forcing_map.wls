(* Evidence only: maps the printed SF (1998) Eq. 24 forcing (metric-gradient coefficient 1) onto the
   canonical Euler right-hand side used by stationary_response. Same construction as
   verify_sf_velocity_discriminator.wls (curved background, m = 2..5), reduced to the one identity:
   velocity(printed Eq. 24, Q path) = canonical solve with right-hand side
   canonicalRhs + phaseRows.(deltaForcePrinted - deltaForceCorrected).
   Run only through the RSS watchdog. Estimated RSS < 0.5 GiB. *)
$HistoryLength = 0;
ClearAll["Global`*"];
precision = 40;
tolerance = 10^-27;
coords = {tt, rr, theta, phi};
pointRules = {tt -> 0, rr -> 13/10, theta -> ArcCos[37/100], phi -> 0};
omegaFluid = 2/25;
identity = IdentityMatrix[4];
phaseColumns = DiagonalMatrix[{1, I, I, 1}];
phaseRows = DiagonalMatrix[{-I, -1, -1, -I}];
failures = 0;

numeric[expression_] := N[expression /. pointRules, precision];
maxNorm[expression_] := Max[Abs[Flatten[expression]]];
assert[name_, error_] := If[TrueQ[error < tolerance],
  Print[name, "=PASS error=", ScientificForm[N[error, 8]]],
  Print[name, "=FAIL error=", ScientificForm[N[error, 12]]]; failures++];

Do[
  potentialExpr = If[backgroundName === "flat", ConstantArray[0, 4],
    rr^2 ({2/100, -1/100, 1/100, 2/1000} +
      {5/1000, 3/1000, 4/1000, 8/10000} Cos[theta]^2) + {0, 0, 0, 1/100}];
  lapseSquaredExpr = Exp[potentialExpr[[1]] + potentialExpr[[2]]];
  azimuthSquaredExpr = Exp[potentialExpr[[1]] - potentialExpr[[2]]] rr^2 Sin[theta]^2;
  meridionalSquaredExpr = Exp[2 potentialExpr[[3]]];
  frameExpr = potentialExpr[[4]];
  metricExpr = {
    {-lapseSquaredExpr + frameExpr^2 azimuthSquaredExpr, 0, 0, -frameExpr azimuthSquaredExpr},
    {0, meridionalSquaredExpr, 0, 0},
    {0, 0, rr^2 meridionalSquaredExpr, 0},
    {-frameExpr azimuthSquaredExpr, 0, 0, azimuthSquaredExpr}};
  utExpr = 1/Sqrt[lapseSquaredExpr - azimuthSquaredExpr (omegaFluid - frameExpr)^2];
  uExpr = utExpr {1, 0, 0, omegaFluid};
  uCovExpr = metricExpr.uExpr;
  g = numeric[metricExpr];
  inverseG = Inverse[g];
  dg = numeric[Table[D[metricExpr[[a, b]], coords[[c]]], {a, 4}, {b, 4}, {c, 4}]];
  u = numeric[uExpr]; uCov = g.u;
  du = numeric[Table[D[uExpr[[a]], coords[[b]]], {a, 4}, {b, 4}]];
  duCov = numeric[Table[D[uCovExpr[[a]], coords[[b]]], {a, 4}, {b, 4}]];
  gradLogUt = numeric[Table[D[utExpr, coords[[a]]]/utExpr, {a, 4}]];
  christoffel = Table[Sum[inverseG[[a, d]] (dg[[d, c, b]] + dg[[d, b, c]] - dg[[b, c, d]])/2,
      {d, 4}], {a, 4}, {b, 4}, {c, 4}];
  epsilon4 = Table[Signature[{a, b, c, d}]/Sqrt[-Det[g]], {a, 4}, {b, 4}, {c, 4}, {d, 4}];
  qContravariant = inverseG + Outer[Times, u, u];
  qMixed = identity + Outer[Times, uCov, u];
  killingCovExpr = metricExpr.{1, 0, 0, omegaFluid};
  dKillingCov = numeric[Table[D[killingCovExpr[[a]], coords[[b]]], {a, 4}, {b, 4}]];
  (* Connections cancel from both antisymmetric epsilon contractions. *)
  vorticity = Table[Sum[epsilon4[[a, b, c, d]] uCov[[b]] duCov[[d, c]],
      {b, 4}, {c, 4}, {d, 4}], {a, 4}];
  generalizedOmega = Table[u[[1]] Sum[epsilon4[[a, b, c, d]] uCov[[b]] dKillingCov[[d, c]],
      {b, 4}, {c, 4}, {d, 4}]/2, {a, 4}];
  azimuthUnit = ({0, 0, 0, 1} + u uCov[[4]])/
    (u[[1]] numeric[Sqrt[lapseSquaredExpr azimuthSquaredExpr]]);
  azimuthUnitCov = g.azimuthUnit;
  epsilon2 = Table[Sum[epsilon4[[a, b, c, d]] azimuthUnitCov[[c]] uCov[[d]],
      {c, 4}, {d, 4}], {a, 4}, {b, 4}];
  displayedVorticity = numeric[{
    0,
    D[utExpr uCovExpr[[4]], theta]/(rr utExpr^2 Sqrt[lapseSquaredExpr azimuthSquaredExpr] meridionalSquaredExpr),
    -D[utExpr uCovExpr[[4]], rr]/(rr utExpr^2 Sqrt[lapseSquaredExpr azimuthSquaredExpr] meridionalSquaredExpr),
    0}];
  assert[backgroundName <> "_SF_VORTICITY_ORIENTATION", maxNorm[vorticity - displayedVorticity]];
  assert[backgroundName <> "_UNIFORM_ROTATION_VORTICITY", maxNorm[2 generalizedOmega - vorticity]];
  assert[backgroundName <> "_AZIMUTH_UNIT", Max[Abs[azimuthUnit.uCov], Abs[azimuthUnit.g.azimuthUnit - 1]]];

  Do[
    frequency = m omegaFluid u[[1]];
    determinantQ = frequency^3 - 2 frequency generalizedOmega.g.vorticity;
    (* SF Eq.26, with both epsilon2 indices raised and vector arguments lowered. *)
    qTensor = Table[(frequency^2 qContravariant[[a, b]] -
        2 vorticity[[a]] generalizedOmega[[b]] + I frequency (
          2 azimuthUnit[[b]] (epsilon2.(g.generalizedOmega))[[a]] -
          azimuthUnit[[a]] (epsilon2.(g.vorticity))[[b]]))/determinantQ,
      {a, 4}, {b, 4}];

    (* Nonconstant, independent U,h,L, all with nonzero radial/angular jets. *)
    harmonic = rr^m Sin[theta]^m Exp[I m phi];
    uTrialExpr = 7/100 harmonic (1 + 11/100 rr^2 + 9/100 Cos[theta]^2);
    hAmplitudeExpr = 3/100 harmonic (1 + 17/100 rr + 7/100 Cos[theta]^2);
    lAmplitudeExpr = 2/100 rr harmonic (1 + 5/100 rr^2 + 3/100 Cos[theta]^2);
    hExpr = -2 hAmplitudeExpr metricExpr;
    hExpr[[1, 1]] = -2 hAmplitudeExpr (lapseSquaredExpr + frameExpr^2 azimuthSquaredExpr);
    hExpr[[1, 2]] = I lAmplitudeExpr; hExpr[[2, 1]] = I lAmplitudeExpr;
    h = numeric[hExpr];
    dh = numeric[Table[D[hExpr[[a, b]], coords[[c]]], {a, 4}, {b, 4}, {c, 4}]];
    gradU = numeric[Table[D[uTrialExpr, coords[[a]]], {a, 4}]];
    trialU = numeric[uTrialExpr];
    hUU = u.h.u;
    gradHUU = Table[u.dh[[All, All, b]].u + 2 du[[All, b]].h.u, {b, 4}];
    pressureFraction = trialU + hUU/2;
    gradPressureFraction = gradU + gradHUU/2;
    metricVelocity = h.u;
    dMetricVelocity = Table[dh[[All, All, c]].u + h.du[[All, c]], {c, 4}];
    covMetricVelocity = Table[dMetricVelocity[[c, b]] -
        Sum[christoffel[[e, c, b]] metricVelocity[[e]], {e, 4}], {b, 4}, {c, 4}];
    covH = Table[dh[[c, d, b]] - Sum[
        christoffel[[e, b, c]] h[[e, d]] + christoffel[[e, b, d]] h[[c, e]], {e, 4}],
      {c, 4}, {d, 4}, {b, 4}];
    forceTransport = Table[-Sum[u[[c]] covMetricVelocity[[b, c]], {c, 4}], {b, 4}];
    forceMetricGradient = Table[Sum[u[[c]] u[[d]] covH[[c, d, b]], {c, 4}, {d, 4}], {b, 4}];
    forceEnthalpy = hUU gradLogUt;
    deltaForcePrinted = qMixed.(forceTransport + forceMetricGradient + forceEnthalpy);
    deltaForceCorrected = qMixed.(forceTransport + forceMetricGradient/2 + forceEnthalpy);
    deltaForceBothHalved = qMixed.(forceTransport + forceMetricGradient/2 + forceEnthalpy/2);
    velocitySFPrinted = I qTensor.(gradPressureFraction - deltaForcePrinted) + u hUU/2;
    velocitySFCorrected = I qTensor.(gradPressureFraction - deltaForceCorrected) + u hUU/2;
    velocitySFBothHalved = I qTensor.(gradPressureFraction - deltaForceBothHalved) + u hUU/2;

    (* Canonical Euler four rows; this path uses neither Q nor deltaForce. *)
    canonicalVorticity = Table[duCov[[a, b]] - duCov[[b, a]] +
        uCov[[a]] gradLogUt[[b]] - uCov[[b]] gradLogUt[[a]], {b, 4}, {a, 4}];
    canonicalMatrix = phaseRows.(I frequency g + Transpose[canonicalVorticity]).phaseColumns;
    canonicalRhs = phaseRows.(-gradU - I frequency (h.u + pressureFraction uCov));
    velocityCanonical = phaseColumns.LinearSolve[canonicalMatrix, canonicalRhs];
    velocityLiteralViaCanonical = phaseColumns.LinearSolve[canonicalMatrix,
      canonicalRhs + phaseRows.(deltaForcePrinted - deltaForceCorrected)];
    velocityLiteralWrongSign = phaseColumns.LinearSolve[canonicalMatrix,
      canonicalRhs - phaseRows.(deltaForcePrinted - deltaForceCorrected)];
    velocityScale = Max[1, maxNorm[velocityCanonical]];
    prefix = backgroundName <> "_M" <> ToString[m];
    Print[prefix, "_LITERAL_SF24_VELOCITY=", N[velocitySFPrinted, 16]];
    Print[prefix, "_LITERAL_VIA_CANONICAL_VELOCITY=", N[velocityLiteralViaCanonical, 16]];
    Print[prefix, "_WRONG_SIGN_DISAGREEMENT=", ScientificForm[N[maxNorm[velocityLiteralWrongSign - velocitySFPrinted]/velocityScale, 12]]];
    assert[prefix <> "_LITERAL_FORCING_MAP", maxNorm[velocityLiteralViaCanonical - velocitySFPrinted]/velocityScale];
    ClearSystemCache[],
    {m, {2, 3, 4, 5}}];
  ClearSystemCache[],
  {backgroundName, {"curved"}}];

If[failures == 0,
  Print["SF_LITERAL_FORCING_MAP=PASS"],
  Print["SF_LITERAL_FORCING_MAP=FAIL count=", failures]; Exit[1]];
