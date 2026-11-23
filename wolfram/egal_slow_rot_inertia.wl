(* GRASS 54af866. Run one section per Wolfram process with final argument S1..S5.
   Geometric units, Einstein-frame areal radius R, Jordan-frame e and p.
   Inputs are the DEF field equations, regular spherical backgrounds, uniform
   first-order rotation, asymptotic flatness in S3 and Hinderer's GR equation in S5.
   The dispatcher enforces the 120 s wall clock and 4 GiB process RSS limits. *)

$HistoryLength = 0;
ClearSystemCache[];

section = If[Length[$ScriptCommandLine] >= 2, Last[$ScriptCommandLine], ""];

zeroQ[expr_, assumptions_: True] :=
  TrueQ[FullSimplify[Together[expr] == 0, assumptions]];
nonzeroQ[expr_, assumptions_: True] :=
  TrueQ[FullSimplify[Factor[Together[expr]] != 0, assumptions]];

report[checks_List, controls_List] := Module[{checksOK, controlsOK},
  checksOK = And @@ checks[[All, 2]];
  controlsOK = And @@ controls[[All, 2]];
  Scan[If[!TrueQ[Last[#]], Print[section, " failed check: ", First[#]]] &,
    Join[checks, controls]];
  Print[section, If[checksOK, " PASS", " FAIL"]];
  Print[section, If[controlsOK, " CONTROL PASS", " CONTROL FAIL"]];
  If[checksOK && controlsOK, 0, 1]
];

coords = {t, R, th, azimuth};
arealMetric = DiagonalMatrix[{-Exp[2 phi[R]], Exp[2 lam[R]], R^2, R^2 Sin[th]^2}];
arealInverse = Inverse[arealMetric];
metricDomain = R > 0 && 0 < th < Pi && Element[{phi[R], lam[R]}, Reals];
ac4 = Exp[-coupling field[R]^2];
scalarPrime = field'[R];
dragSource = 16 Pi Exp[2 lam[R]] ac4 (e + p);
sumSlope = R (4 Pi Exp[2 lam[R]] ac4 (e + p) + scalarPrime^2);
inertiaFromX = R^3 x/(6 + 2 x);

(* Reuse wolfram/verify_st_alpha_equation.wls:15-19, restricted to selected
   components and truncated at the supplied rotation order after each product. *)
ricciComponents[metric_, inverse_, pairs_, truncate_] := Module[{gam, a, b, c, d},
  gam = Table[truncate[Total[Table[inverse[[a, d]] (
      D[metric[[d, b]], coords[[c]]] + D[metric[[d, c]], coords[[b]]] -
        D[metric[[b, c]], coords[[d]]]), {d, 4}]]/2], {a, 4}, {b, 4}, {c, 4}];
  Map[Function[pair, With[{i = pair[[1]], j = pair[[2]]}, truncate[
    Total[Table[D[gam[[a, i, j]], coords[[a]]] - D[gam[[a, i, a]], coords[[j]]], {a, 4}]] +
    Total[Flatten[Table[gam[[a, a, d]] gam[[d, i, j]] - gam[[a, j, d]] gam[[d, i, a]],
      {a, 4}, {d, 4}]]]]]], pairs]
];

(* S1. Form R^t_phi and R^R_R - R^t_t after subtracting the full RHS.
   Mixed components cancel all potential and fluid trace terms in both equations. *)
auditS1[] := Module[{spin, linearPart, metricPerturbation, metric, inverse, uCov,
    fluid, fluidTrace, fieldGradient, rhs, pairs, tt, rr, tphi, phiphi,
    sumResidual, dragResidual, dragExpected, sumExpected, relativeRules, jWeight,
    withoutA4, status},
  linearPart[expr_] := With[{poly = Expand[expr]},
    Coefficient[poly, spin, 0] + spin Coefficient[poly, spin, 1]];
  metricPerturbation = -omega[R] arealMetric[[4, 4]]
    (SparseArray[{{1, 4} -> 1, {4, 1} -> 1}, {4, 4}] // Normal);
  metric = arealMetric + spin metricPerturbation;
  inverse = arealInverse - spin (arealInverse . metricPerturbation . arealInverse);
  uCov = Map[linearPart, metric . (Exp[-phi[R]] {1, 0, 0, spin angularVelocity})];
  fluid = Map[linearPart, ac4 ((e + p) Outer[Times, uCov, uCov] + p metric), {2}];
  fluidTrace = linearPart[Tr[inverse . fluid]];
  fieldGradient = D[field[R], #] & /@ coords;
  rhs = 2 Outer[Times, fieldGradient, fieldGradient] + 2 potential metric +
    8 Pi (fluid - fluidTrace metric/2);
  pairs = {{1, 1}, {2, 2}, {1, 4}, {4, 4}};
  {tt, rr, tphi, phiphi} = ricciComponents[metric, inverse, pairs, linearPart] -
    (Extract[rhs, #] & /@ pairs);

  sumResidual = Together[R Exp[2 lam[R]]/2
    ((inverse[[2, 2]] rr - inverse[[1, 1]] tt) /. spin -> 0)];
  relativeRules = {omega[R] -> angularVelocity - wbar[R],
    omega'[R] -> -wbar'[R], omega''[R] -> -wbar''[R]};
  dragResidual = Together[2 Exp[2 phi[R] + 2 lam[R]]/(R^2 Sin[th]^2)
    (Coefficient[Expand[inverse[[1, 1]] tphi + inverse[[1, 4]] phiphi], spin, 1] /.
      relativeRules)];
  sumExpected = phi'[R] + lam'[R] - sumSlope;
  dragExpected = wbar''[R] + (4/R - phi'[R] - lam'[R]) wbar'[R] - dragSource wbar[R];
  jWeight = Exp[-phi[R] - lam[R]];
  withoutA4 = metricDomain && ac4 != 1 && e + p > 0 && wbar[R] > 0;
  status = report[{
    {"Phi' + Lam'", zeroQ[sumResidual - sumExpected, metricDomain]},
    {"linear frame dragging", zeroQ[dragResidual - dragExpected, metricDomain]},
    {"flux form", zeroQ[dragExpected -
       (D[R^4 jWeight wbar'[R], R]/(R^4 jWeight) - dragSource wbar[R]), metricDomain]}}, {
    {"omit A^4 in the static source", nonzeroQ[(sumResidual - (sumExpected /. coupling -> 0))/
       (4 Pi R Exp[2 lam[R]] (e + p)), withoutA4]},
    {"omit A^4 in the dragging source", nonzeroQ[(dragResidual - (dragExpected /. coupling -> 0))/
       ((dragSource /. coupling -> 0) wbar[R]), withoutA4]}}];
  If[status == 0,
    Print["S1 Phi'+Lam' = R (4 Pi exp(2 Lam) A^4 (e+p) + f'^2)."];
    Print["S1 (R^4 j wbar')' = 16 Pi R^4 j exp(2 Lam) A^4 (e+p) wbar, j = exp(-Phi-Lam)."]];
  status
];

(* S2. Differentiate I(x) using the two S1 identities. The Fortran derivative
   is with respect to isotropic radius, with an s-derivative for the scalar. *)
auditS2[] := Module[{xPrime, inverseX, inertiaPrime, fluidCode, scalarCode, analysisRhs,
    jac, s, rSurf, fS, scalarChain, status},
  xPrime = D[R wbar'[R]/wbar[R], R] /.
    wbar''[R] -> (-(4/R - sumSlope) wbar'[R] + dragSource wbar[R]);
  xPrime = xPrime /. wbar'[R] -> x wbar[R]/R;
  inverseX = 6 inertia/(R^3 - 2 inertia);
  inertiaPrime = Together[(D[inertiaFromX, R] + D[inertiaFromX, x] xPrime) /. x -> inverseX];

  (* src/core/analysis_mod.f90:586-599, with y(1)=R and y(2)=inertia. *)
  fluidCode = (8 Pi/3) R^4 (e + p) (1 - 5 inertia/(2 R^3) + inertia^2/R^6) Exp[2 lam[R]];
  scalarCode = inertia R (1 - 2 inertia/R^3) ((1 - s)^2 fS/rSurf)^2/jac^2;
  scalarChain = fS -> scalarPrime jac rSurf/(1 - s)^2;
  analysisRhs = jac (fluidCode + scalarCode);
  status = report[{
    {"invert I(x)", zeroQ[(inertiaFromX /. x -> inverseX) - inertia]},
    {"GR bracket and scalar term with A^4 on the fluid",
      zeroQ[(jac (ac4 fluidCode + scalarCode) /. scalarChain) - jac inertiaPrime]},
    {"literal code residual", zeroQ[(analysisRhs /. scalarChain) - jac inertiaPrime -
       jac (1 - ac4) fluidCode]}}, {
    {"omit A^4 from the fluid bracket", nonzeroQ[
       ((analysisRhs /. scalarChain) - jac inertiaPrime)/(jac fluidCode), ac4 != 1]}}];
  If[status == 0,
    Print["S2 analysis_mod.f90:587 needs A^4 multiplying both e and p in the fluid source."];
    Print["S2 The scalar kinetic term at :595-596 carries unit weight. The Jacobian at :599 agrees."];
    Print["S2 spin_integration_mod.f90:137-148,182-184 already weights the dragging matter source."]];
  status
];

(* S3. Source-free dragging conserves R^4 j wbar'. The tail fixes this
   flux to 6 J in the asymptotically flat normalization j -> 1. *)
auditS3[] := Module[{inertiaInW, exteriorEquation, exteriorPrime, exteriorExpected,
    jWeight, fluxEquation, tail, tailRules, fluxForm, asymptoticInertia,
    inverseRadius, flux, jValue, domain, status},
  inertiaInW = Together[inertiaFromX /. x -> R wbar'[R]/wbar[R]];
  exteriorEquation = wbar''[R] + (4/R - (sumSlope /. {e -> 0, p -> 0})) wbar'[R];
  exteriorPrime = D[inertiaInW, R] /. wbar''[R] -> -(exteriorEquation - wbar''[R]);
  exteriorPrime = Together[exteriorPrime /. wbar'[R] -> 6 inertia wbar[R]/(R (R^3 - 2 inertia))];
  exteriorExpected = inertia R (1 - 2 inertia/R^3) scalarPrime^2;
  jWeight = Exp[-phi[R] - lam[R]];
  fluxEquation = D[R^4 jWeight wbar'[R], R]/(R^4 jWeight) /.
    phi'[R] -> R scalarPrime^2 - lam'[R];
  tail = angularVelocity - 2 angularMomentum/R^3;
  tailRules = {wbar[R] -> tail, wbar'[R] -> D[tail, R], wbar''[R] -> D[tail, {R, 2}]};
  fluxForm = Together[inertiaInW /. wbar'[R] -> flux/(R^4 jValue)];
  asymptoticInertia = Limit[fluxForm /. {wbar[R] -> angularVelocity, jValue -> 1,
    R -> 1/inverseRadius, flux -> 6 angularMomentum}, inverseRadius -> 0,
    Assumptions -> angularVelocity != 0];
  domain = R > 0 && 0 < 2 inertia < R^3 && Element[scalarPrime, Reals] && scalarPrime != 0;
  status = report[{
    {"source-free flux", zeroQ[fluxEquation - exteriorEquation]},
    {"pure inverse-cube tail", zeroQ[(inertiaInW /. tailRules) - angularMomentum/angularVelocity]},
    {"asymptotic flux matching", zeroQ[asymptoticInertia - angularMomentum/angularVelocity]},
    {"matter-free I'", zeroQ[exteriorPrime - exteriorExpected]},
    {"scalar-free I'", zeroQ[exteriorPrime /. scalarPrime -> 0]},
    {"nonzero I' with scalar gradient on the rotating branch", nonzeroQ[exteriorPrime, domain]},
    {"pure inverse-cube tail residual with scalar gradient",
      zeroQ[(exteriorEquation /. tailRules) + 6 angularMomentum scalarPrime^2/R^3]}}, {
    {"reverse the sign of the scalar term", nonzeroQ[exteriorPrime + exteriorExpected, domain]}}];
  If[status == 0,
    Print["S3 The exterior scalar gradient contributes to I' on the rotating branch."];
    Print["S3 analysis_mod.f90:494-510,544 returns I at the matter surface. Asymptotic matching requires the exterior evolution."]];
  status
];

(* S4. Spherical coordinate map and regular centre jets. The mass is defined
   by exp(-2 Lam) = 1-2 m/R. The centre has finite e, p, f, V and wbar(0) != 0. *)
auditS4[] := Module[{isoR, rSurf, s, alpha, gama, rho, alphaS, logP, jacCode, elmCode,
    sOfR, jacExact, elmExact, tt, rr, thth, metricGtt, mixedFluid, mixedRicci,
    massRhs, ec, pc, e2, p2, fc, f2, vc, v2, lam2, alphaC, alpha2, ac4c,
    centreRules, m3, expectedM3, radiusTrial, radiusMatch, a2, radiusJet, expectedRadius,
    w0, w2, wSeries, wEquation, w2Rules, i5, expectedI5, radiusCode, massCode,
    inertiaCode, status},
  logP = (4 alpha[isoR] + gama - rho)/12;
  jacCode = Exp[2 logP] (1 + s (1 - s) alphaS);
  elmCode = 1/(1 + s (1 - s) alphaS)^2;
  sOfR = isoR/(isoR + rSurf);
  jacExact = D[isoR Exp[alpha[isoR]], isoR];
  elmExact = Exp[2 alpha[isoR]]/jacExact^2;

  {tt, rr, thth} = ricciComponents[arealMetric, arealInverse, {{1, 1}, {2, 2}, {3, 3}}, Identity];
  metricGtt = (arealInverse[[1, 1]] tt - arealInverse[[2, 2]] rr -
    2 arealInverse[[3, 3]] thth)/2;
  mixedFluid = ac4 {-e, p, p, p};
  mixedRicci = 2 Exp[-2 lam[R]] scalarPrime^2 {0, 1, 0, 0} +
    2 potential ConstantArray[1, 4] + 8 Pi (mixedFluid - Total[mixedFluid]/2 ConstantArray[1, 4]);
  massRhs = -R^2 (First[mixedRicci] - Total[mixedRicci]/2)/2;
  centreRules = {e -> ec + e2 R^2, p -> pc + p2 R^2, field[R] -> fc + f2 R^2,
    scalarPrime -> 2 f2 R, potential -> vc + v2 R^2, lam[R] -> lam2 R^2};
  ac4c = Exp[-coupling fc^2];
  m3 = Simplify[SeriesCoefficient[massRhs /. centreRules, {R, 0, 2}]/3];
  expectedM3 = (4 Pi ac4c ec + vc)/3;

  radiusTrial = isoR Exp[alphaC + alpha2 isoR^2];
  radiusMatch = 1 + 2 alpha2 isoR^2 - Sqrt[1 - 2 m3 radiusTrial^2];
  a2 = -SeriesCoefficient[radiusMatch /. alpha2 -> 0, {isoR, 0, 2}]/2;
  radiusJet = Normal[Series[radiusTrial /. alpha2 -> a2, {isoR, 0, 3}]];
  expectedRadius = Exp[alphaC] isoR - expectedM3 Exp[3 alphaC] isoR^3/2;

  wSeries = w0 + w2 R^2;
  wEquation = D[wSeries, {R, 2}] + (4/R - (sumSlope /. centreRules)) D[wSeries, R] -
    (dragSource /. centreRules) wSeries;
  w2Rules = First[Solve[SeriesCoefficient[wEquation, {R, 0, 0}] == 0, w2]];
  i5 = SeriesCoefficient[(inertiaFromX /. x -> R D[wSeries, R]/wSeries) /. w2Rules, {R, 0, 5}];
  expectedI5 = 8 Pi ac4c (ec + pc)/15;

  (* Literal seeds, analysis_mod.f90:500-502. For I, compare at fixed areal R
     as well as after substituting the code's isotropic-radius seed. *)
  radiusCode = isoR - Pi ec isoR^3;
  inertiaCode = 8 Pi (ec + pc) R^5/15;
  massCode = 4 Pi ec radiusCode^2 (1 + 4 Pi ec radiusCode^2/3);
  status = report[{
    {"exp(2 logP) = R/r", zeroQ[(Exp[2 logP] /. gama -> rho + 2 alpha[isoR]) - Exp[alpha[isoR]]]},
    {"dR/dr", zeroQ[(jacCode /. gama -> rho + 2 alpha[isoR] /.
       {s -> sOfR, alphaS -> alpha'[isoR]/D[sOfR, isoR]}) - jacExact]},
    {"exp(2 Lam)", zeroQ[(elmCode /. {s -> sOfR, alphaS -> alpha'[isoR]/D[sOfR, isoR]}) - elmExact]},
    {"geometric mass equation", zeroQ[metricGtt + D[R (1 - Exp[-2 lam[R]]), R]/R^2, metricDomain]},
    {"DEF mass source", zeroQ[massRhs - R^2 (4 Pi ac4 e + potential + Exp[-2 lam[R]] scalarPrime^2/2)]},
    {"leading mass", zeroQ[m3 - expectedM3]},
    {"radial metric matching", zeroQ[SeriesCoefficient[radiusMatch, {isoR, 0, 2}] /. alpha2 -> a2]},
    {"centre radius jet", zeroQ[radiusJet - expectedRadius]},
    {"leading inertia", zeroQ[i5 - expectedI5]},
    {"GR inertia seed at fixed R", zeroQ[Coefficient[inertiaCode, R, 5] - (i5 /. coupling -> 0)]}}, {
    {"code R seed at linear order", nonzeroQ[
       SeriesCoefficient[Coefficient[radiusCode - radiusJet, isoR, 1], {alphaC, 0, 1}]]},
    {"code R seed at cubic order in GR with alpha_c set to zero",
      nonzeroQ[Coefficient[(radiusCode - radiusJet) /. {coupling -> 0, vc -> 0, alphaC -> 0}, isoR, 3], ec > 0]},
    {"code mass seed starts at R^2", nonzeroQ[SeriesCoefficient[massCode - m3 radiusJet^3, {isoR, 0, 2}], ec > 0]},
    {"code inertia seed at fixed R in DEF", nonzeroQ[
       (Coefficient[inertiaCode, R, 5] - i5)/Coefficient[inertiaCode, R, 5], ac4c != 1]},
    {"code inertia seed after composing with its R seed in GR",
      nonzeroQ[SeriesCoefficient[Coefficient[(inertiaCode /. R -> radiusCode) -
       (i5 /. coupling -> 0) radiusJet^5, isoR, 5], {alphaC, 0, 1}], ec + pc > 0]}}];
  If[status == 0,
    Print["S4 R = exp(alpha_c) r - m3 exp(3 alpha_c) r^3/2 + O(r^5), m3 = (4 Pi A_c^4 e_c + V_c)/3."];
    Print["S4 m = m3 R^3 + O(R^5), I = (8 Pi/15) A_c^4 (e_c+p_c) R^5 + O(R^7)."];
    Print["S4 analysis_mod.f90:500 misses the centre scale, :502 uses the wrong mass power, :501 misses A_c^4 in DEF and inherits the radius error. Its GR coefficient at fixed R agrees."];
    Print["S4 analysis_mod.f90:588 uses the GR mass source. DEF also requires A^4 on e, V and scalar kinetic energy as checked above."]];
  status
];

(* S5. Input: Hinderer Eq. (15), https://arxiv.org/html/0711.2420v4 .
   The 2009 erratum corrects (20) and (23). The Eq. (15) form also appears in
   wolfram/verify_static_tide_limit.wls:51-53. Here nu = 2 Phi, lambda = 2 Lam.
   The comparison is for a GR, barotropic background where H and cs2 are nonzero. *)
auditS5[] := Module[{mass, isoR, y, cs2, grr, nuPrime, dpdr, response, hSecond,
    arealSlope, analysisSlope, sphereSlope, sphereJac, analysisJac, responseCode,
    analysisLiteral, expectedResidual, domain, status},
  grr = 1/(1 - 2 mass/R);
  nuPrime = 2 grr (mass + 4 Pi R^3 p)/R^2;
  response = (e + p)/cs2;
  hSecond = -hTide'[R] (2/R + grr (2 mass/R^2 + 4 Pi R (p - e))) -
    hTide[R] (-6 grr/R^2 + 4 Pi grr (5 e + 9 p + response) - nuPrime^2);
  arealSlope = Together[D[R hTide'[R]/hTide[R], R] /. hTide''[R] -> hSecond /.
    hTide'[R] -> y hTide[R]/R];

  (* analysis_mod.f90:583-592,601 and sphere_mod.f90:287-312 away from tov_rmin. *)
  dpdr = -(e + p) (mass + 4 Pi R^3 p)/(R (R - 2 mass));
  analysisSlope[gradient_, densityResponse_] := -y^2/R -
    y grr/R (1 + 4 Pi R^2 (p - e)) - R (-6 grr/R^2 - gradient^2 +
      4 Pi grr (5 e + 9 p + densityResponse));
  responseCode = Piecewise[{{response, cs2 > 1/10^6}}, 0];
  analysisLiteral = analysisJac analysisSlope[dpdr, responseCode];
  expectedResidual = analysisJac R (dpdr^2 - nuPrime^2 + 4 Pi grr (response - responseCode));
  sphereJac = R/isoR Sqrt[1 - 2 mass/R];
  sphereSlope = -(y^2 + y grr (1 + 4 Pi R^2 (p - e)) + grr (4 Pi R^2 (5 e + 9 p + response) - 6) -
    4 (grr (mass + 4 Pi R^3 p)/R)^2)/R sphereJac;
  domain = R > 0 && isoR > 0 && 0 <= 2 mass < R && analysisJac > 0 && cs2 > 0;
  status = report[{
    {"sphere_mod chain rule", zeroQ[sphereSlope - sphereJac arealSlope, domain]},
    {"analysis_mod with nu' and full EOS response",
      zeroQ[analysisJac (analysisSlope[nuPrime, response] - arealSlope), domain]},
    {"literal analysis_mod residual above cutoff",
      zeroQ[analysisLiteral - analysisJac arealSlope - expectedResidual, domain && cs2 > 1/10^6]},
    {"literal analysis_mod residual at and below cutoff",
      zeroQ[analysisLiteral - analysisJac arealSlope - expectedResidual, domain && cs2 <= 1/10^6]},
    {"TOV pressure gradient", zeroQ[dpdr + (e + p) nuPrime/2, domain]}}, {
    {"use dp/dR in place of nu'", zeroQ[Coefficient[Cancel[(analysisSlope[dpdr, response] -
       arealSlope)/(R nuPrime^2)], e, 2] - 1/4]},
    {"discard the finite positive-cs2 EOS response", nonzeroQ[
      analysisSlope[nuPrime, 0] - arealSlope, domain && cs2 <= 1/10^6 && e + p > 0]}}];
  If[status == 0,
    Print["S5 sphere_mod.f90:308-312 agrees after dR/dr on its main branch."];
    Print["S5 analysis_mod.f90:584,590 substitutes dp/dR = -(e+p) nu'/2, giving the wrong squared lapse-gradient term."];
    Print["S5 analysis_mod.f90:591 drops the EOS response even for positive cs2 <= 10^-6."];
    Print["S5 The GR tide identity gives no scalar-tide validation for analysis_mod.f90:356-361,590-592."]];
  status
];

exitCode = TimeConstrained[
  MemoryConstrained[Switch[section,
    "S1", auditS1[], "S2", auditS2[], "S3", auditS3[], "S4", auditS4[], "S5", auditS5[],
    _, Print["UNKNOWN ID FAIL. Expected S1, S2, S3, S4 or S5. Received: ", section]; 2],
    4*1024^3, Print[section, " FAIL (4 GiB allocation limit)"]; 3],
  120, Print[section, " FAIL (120 s time limit)"]; 4];
ClearSystemCache[];
Exit[exitCode];
