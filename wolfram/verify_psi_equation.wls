(* Elliptic alpha audit for GRASS at 371cb34 (src identical to f4fd601).
   The azimuthal leg is orthogonal to the Eulerian normal, even with omega nonzero.
   All checks are exact. The section wall budgets sum to 720 seconds. *)
$HistoryLength = 0;

SetAttributes[verifyIdentity, HoldRest];
verifyIdentity[label_String, wallSeconds_Integer, residuals_] := Module[{result},
  result = TimeConstrained[Check[residuals, $Failed], wallSeconds, $Aborted];
  ClearSystemCache[];
  Which[
    result === $Aborted, Print["FAIL ", label, " (timeout)"]; Exit[1],
    result === $Failed, Print["FAIL ", label, " (evaluation message)"]; Exit[1],
    VectorQ[result, Function[residual, residual === 0]], Print["PASS ", label],
    True, Print["FAIL ", label, " residuals: ", InputForm[Short[result, 5]]]; Exit[1]
  ]
];

(* (a) Einstein-frame equation and literal compact-coordinate source. *)
verifyIdentity["(a) projected Einstein equation and GRASS source", 300,
  coords = {t, r, th, ph};
  gama = gamaField[r, th]; rho = rhoField[r, th]; alpha = alphaField[r, th];
  omega = omegaField[r, th]; sphi = scalarField[r, th];
  psi = alpha + (gama + rho)/2;
  domain = r > 0 && re > 0 && 0 < th < Pi && -1 < frameSpeed < 1;
  azimuthMetric = Exp[gama - rho] r^2 Sin[th]^2;
  metric = {{-Exp[gama + rho] + azimuthMetric omega^2, 0, 0, -azimuthMetric omega},
    {0, Exp[2 alpha], 0, 0}, {0, 0, Exp[2 alpha] r^2, 0},
    {-azimuthMetric omega, 0, 0, azimuthMetric}};

  (* Metric-to-Ricci calculation as in verify_st_alpha_equation.wls:10-19.
     The full Ricci tensor is needed for the Einstein trace. *)
  inverseMetric = Simplify[Inverse[metric], domain];
  connection = Simplify[Table[Sum[inverseMetric[[a, d]] (
    D[metric[[d, b]], coords[[c]]] + D[metric[[d, c]], coords[[b]]] -
    D[metric[[b, c]], coords[[d]]]), {d, 4}]/2, {a, 4}, {b, 4}, {c, 4}], domain];
  ricci = Simplify[Table[
    Sum[D[connection[[a, b, c]], coords[[a]]] - D[connection[[a, b, a]], coords[[c]]], {a, 4}] +
    Sum[connection[[a, a, d]] connection[[d, b, c]] -
      connection[[a, c, d]] connection[[d, b, a]], {a, 4}, {d, 4}], {b, 4}, {c, 4}], domain];
  azimuthLeg = {0, 0, 0, 1} Exp[-(gama - rho)/2]/(r Sin[th]);
  normalLeg = {1, 0, 0, omega} Exp[-(gama + rho)/2];
  azimuthNorm = Simplify[azimuthLeg . metric . azimuthLeg, domain];
  scaledEinsteinPhi = FullSimplify[r^2 Exp[2 alpha] (
    azimuthLeg . ricci . azimuthLeg - azimuthNorm Tr[inverseMetric . ricci]/2), domain];

  (* G_ab = 8 pi T*_ab + 2 phi_a phi_b - g_ab ((grad phi)^2 + 2 V).
     T*_ab = A^4 ((energy + pressure) u_a u_b + pressure g_ab). *)
  fluidVelocity = (normalLeg + frameSpeed azimuthLeg)/Sqrt[1 - frameSpeed^2];
  fluidPhi = 8 Pi Exp[-couplingB sphi^2] ((energy + pressure)
    Simplify[(azimuthLeg . metric . fluidVelocity)^2, domain] + pressure azimuthNorm);
  scalarGradient = (D[sphi, #] & /@ coords);
  potential = mphiR sphi^2/2;
  scalarPhi = 2 (azimuthLeg . scalarGradient)^2 -
    azimuthNorm (scalarGradient . inverseMetric . scalarGradient + 2 potential);
  lap2[field_] := D[field, {r, 2}] + D[field, r]/r + D[field, {th, 2}]/r^2;
  derivedSource = FullSimplify[r^2 lap2[psi] + r^2 Exp[2 alpha] (fluidPhi + scalarPhi) -
    scaledEinsteinPhi, domain];

  (* spin_integration_mod.f90:66-75,90-96,129-152,162;
     spin_workspace_mod.f90:70-75; spin_updates_mod.f90:308-313.
     Exp is the continuum counterpart of the code's pade_exp cache. *)
  sv = r/(r + re); mu = Cos[th];
  ds[field_] := (r + re)^2 D[field, r]/re;
  dm[field_] := -D[field, th]/Sin[th];
  s1 = sv (1 - sv); s2 = (sv/(1 - sv))^2; m1 = 1 - mu^2;
  ww = re omega;
  gs = ds[gama]; gm = dm[gama]; rs = ds[rho]; rm = dm[rho];
  wws = ds[ww]; wwm = dm[ww]; ss = ds[sphi]; sm = dm[sphi];
  ac4 = Exp[-couplingB sphi^2]; esm = energy ac4; psm = pressure ac4;
  e2ar2 = Exp[2 alpha] re^2; vphi = sphi^2 mphiR e2ar2/2;
  e2alphaS2 = e2ar2 s2; srcCommon = 16 Pi e2alphaS2 psm - 4 vphi s2;
  eRsm2 = Exp[-rho]^2;
  omg = FullSimplify[re fluidVelocity[[4]]/fluidVelocity[[1]], domain];
  vsq = FullSimplify[((omg - ww) sv/(1 - sv) Sin[th] Exp[-rho])^2, domain];
  velFac = 1/(1 - vsq); matterSum = esm + psm;
  codeSource[dragCoefficient_, scalarCoefficient_] := srcCommon/2 +
    8 Pi e2alphaS2 matterSum vsq velFac +
    dragCoefficient s2 m1 eRsm2 (s1^2 wws^2 + m1 wwm^2) -
    (s1^2 (gs + rs)^2 + m1 (gm + rm)^2)/4 -
    scalarCoefficient (s1^2 ss^2 + m1 sm^2);
  FullSimplify[{azimuthNorm - 1, normalLeg . metric . normalLeg + 1,
    azimuthLeg . metric . normalLeg, vsq - frameSpeed^2,
    derivedSource - codeSource[3/4, 1]}, domain]
];

(* (b) Exact witnesses for each mutation and for both together. *)
verifyIdentity["(b) frame-dragging and scalar-gradient mutations", 60,
  witnessFields = {gamaField -> Function[{radius, angle}, 0],
    rhoField -> Function[{radius, angle}, 0], alphaField -> Function[{radius, angle}, 0],
    omegaField -> Function[{radius, angle}, radius], scalarField -> Function[{radius, angle}, radius]};
  witnessPoint = {r -> 2, re -> 3, th -> Pi/4, energy -> 0, pressure -> 0,
    frameSpeed -> 0, mphiR -> 0};
  mutations = {codeSource[1/2, 1], codeSource[3/4, 0], codeSource[1/2, 0]} -
    ConstantArray[derivedSource, 3];
  FullSimplify[(mutations /. witnessFields /. witnessPoint) - {-2, 4, 2}]
];

(* (c) Cosine normalization and Green jump in x = Log[r], dx = dr/r. *)
verifyIdentity["(c) cosine projection and Green kernel", 180,
  modeDomain = Element[mode, Integers] && Element[otherMode, Integers] &&
    mode > 0 && otherMode > 0 && mode != otherMode;
  cosinePrimitive[frequency_] := Sin[2 frequency th]/(2 frequency);
  cosineDefinite[primitive_] := (primitive /. th -> Pi/2) - (primitive /. th -> 0);
  modeCosine = Cos[2 mode th]; otherCosine = Cos[2 otherMode th];
  diagonalPrimitive = th/2 + cosinePrimitive[2 mode]/2;
  offDiagonalPrimitive = (cosinePrimitive[mode + otherMode] + cosinePrimitive[mode - otherMode])/2;
  wavenumber = 2 mode;
  angularResiduals = FullSimplify[{
    D[modeCosine, {th, 2}] + wavenumber^2 modeCosine,
    D[modeCosine, th] /. th -> 0, D[modeCosine, th] /. th -> Pi/2,
    D[cosinePrimitive[mode], th] - modeCosine,
    TrigReduce[D[diagonalPrimitive, th] - modeCosine^2],
    TrigReduce[D[offDiagonalPrimitive, th] - modeCosine otherCosine],
    (2/Pi) cosineDefinite[th] - 1, cosineDefinite[cosinePrimitive[mode]],
    (4/Pi) cosineDefinite[diagonalPrimitive] - 1, (4/Pi) cosineDefinite[offDiagonalPrimitive]}, modeDomain];
  kernelInside = -Exp[wavenumber (logRadius - logSource)]/(2 wavenumber);
  kernelOutside = -Exp[-wavenumber (logRadius - logSource)]/(2 wavenumber);
  jump = (D[kernelOutside, logRadius] - D[kernelInside, logRadius]) /. logRadius -> logSource;
  logDomain = modeDomain && Element[logRadius, Reals] && Element[logSource, Reals];
  kernelResiduals = FullSimplify[{
    D[kernelInside, {logRadius, 2}] - wavenumber^2 kernelInside,
    D[kernelOutside, {logRadius, 2}] - wavenumber^2 kernelOutside,
    (kernelInside - kernelOutside) /. logRadius -> logSource, jump - 1,
    kernelInside + (Exp[logRadius]/Exp[logSource])^(2 mode)/(4 mode),
    kernelOutside + (Exp[logSource]/Exp[logRadius])^(2 mode)/(4 mode),
    Limit[Simplify[kernelInside /. logRadius -> logSource - distance/wavenumber, modeDomain],
      distance -> Infinity],
    Limit[Simplify[kernelOutside /. logRadius -> logSource + distance/wavenumber, modeDomain],
      distance -> Infinity]}, logDomain];
  radiusFromS = re compactS/(1 - compactS);
  radialResiduals = FullSimplify[{
    r D[r D[radialMode[Log[r]], r], r] - (radialMode''[logRadius] /. logRadius -> Log[r]),
    D[Log[r], r] - 1/r, D[radiusFromS, compactS]/radiusFromS - 1/(compactS (1 - compactS))},
    r > 0 && re > 0 && 0 < compactS < 1];
  Join[angularResiduals, kernelResiduals, radialResiduals]
];

(* (d) Elementary flatness and the axis subtraction, checked mode by mode. *)
verifyIdentity["(d) elementary flatness and axis elimination", 60,
  openingRatio = Simplify[metric[[4, 4]]/(metric[[3, 3]] Sin[th]^2), domain];
  axisGama = gama /. th -> 0;
  alphaFromAxis = axisGama - (gama + rho)/2 + amplitude[r] (Cos[2 mode th] - 1);
  FullSimplify[{openingRatio - Exp[2 (gama - psi)],
    ((alphaFromAxis + (gama + rho)/2) /. th -> 0) - axisGama,
    ((openingRatio /. alphaField -> Function[{radius, angle},
      gamaField[radius, 0] - (gamaField[radius, angle] + rhoField[radius, angle])/2 +
      amplitude[radius] (Cos[2 mode angle] - 1)]) /. th -> 0) - 1}, domain]
];

(* (e) Exterior isotropic Schwarzschild, r > M/2. psi = Log[1 - (M/(2 r))^2]. *)
verifyIdentity["(e) exterior isotropic Schwarzschild", 120,
  schwarzschildFields = {
    gamaField -> Function[{radius, angle}, Log[1 - (mass/(2 radius))^2]],
    rhoField -> Function[{radius, angle}, Log[(1 - mass/(2 radius))/(1 + mass/(2 radius))^3]],
    alphaField -> Function[{radius, angle}, 2 Log[1 + mass/(2 radius)]],
    omegaField -> Function[{radius, angle}, 0], scalarField -> Function[{radius, angle}, 0]};
  vacuum = {energy -> 0, pressure -> 0, frameSpeed -> 0, mphiR -> 0};
  schwarzschildDomain = mass > 0 && r > mass/2 && re > 0 && 0 < th < Pi;
  schwarzschildPsi = Log[1 - (mass/(2 r))^2];
  schwarzschildSource = -4 (mass/(2 r))^2/(1 - (mass/(2 r))^2)^2;
  FullSimplify[{
    (scaledEinsteinPhi /. schwarzschildFields),
    (r^2 lap2[psi] /. schwarzschildFields) - schwarzschildSource,
    (codeSource[3/4, 1] /. schwarzschildFields /. vacuum) - schwarzschildSource,
    r^2 lap2[schwarzschildPsi] - schwarzschildSource}, schwarzschildDomain]
];

Exit[0];
