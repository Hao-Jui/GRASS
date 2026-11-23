(* IL setup identities: vacuum degree, source pole form, weak pole form. Run through run_il_setup_guards.zsh. *)

(* Section 1: vacuum degree *)
(* Exact degree of the outgoing, reduced metric block with frozen nodal data.
   Run through run_il_setup_guards.zsh. *)

ilOutgoingTransform[lambda_, x_, radius_, mass_] := Module[{slope, slopeDerivative, transform},
  (* qnm_tensor_grid_mod.f90:146-157 *)
  slope = -(1-x)/radius-lambda*(1+2*mass*(1-x)/radius);
  slopeDerivative = (1-x)^2*(1+2*lambda*mass)/radius^2;
  transform = IdentityMatrix[6];
  transform[[2,1]] = slope;
  transform[[4,1]] = slope^2+slopeDerivative;
  transform[[4,2]] = 2*slope;
  transform[[5,3]] = slope;
  transform
]

ilJetProduct[{a0_,ar_,at_,arr_,art_,att_}, {b0_,br_,bt_,brr_,brt_,btt_}] := {
  (* qnm_tensor_grid_mod.f90:209-221,667-678. The second factor is scalar times I. *)
  a0*b0, ar*b0+a0*br, at*b0+a0*bt,
  arr*b0+2*ar*br+a0*brr, art*b0+ar*bt+at*br+a0*brt, att*b0+2*at*bt+a0*btt
}

ilFourierJets[lambda_, azimuth_, {h_,hr_,ht_,hrr_,hrt_,htt_}] := Module[{gradient, hessian},
  (* qnm_metric_rows_mod.f90:132-140 *)
  gradient = {lambda*h, hr, ht, azimuth*h};
  hessian = {{lambda*gradient[[1]], lambda*hr, lambda*ht, lambda*gradient[[4]]},
    {lambda*hr, hrr, hrt, azimuth*hr}, {lambda*ht, hrt, htt, azimuth*ht},
    {lambda*gradient[[4]], azimuth*hr, azimuth*ht, azimuth*gradient[[4]]}};
  {h, gradient, hessian}
]

ilDegreeAtMost[entries_, lambda_, degree_] := AllTrue[Flatten[{entries}], Function[entry,
  With[{polynomial = Expand[entry]},
    PolynomialQ[polynomial, lambda] && TrueQ[Exponent[polynomial, lambda] <= degree]]]]

ilMetricUnitJets[lambda_, x_, radius_, mass_, m_] := Module[{frame, transform},
  transform = ilOutgoingTransform[lambda, x, radius, mass];
  frame = Array[frameEntry, 6];
  (ilFourierJets[lambda, I*m, ilJetProduct[frame, #]]& /@ Transpose[transform])
]

ilFluidJetDegrees[lambda_] := Module[{x, radius, mass, m},
  AllTrue[Take[ilMetricUnitJets[lambda, x, radius, mass, m], 3],
    ilDegreeAtMost[#[[1]], lambda, 0] && ilDegreeAtMost[#[[2]], lambda, 1]&]
]

ilVacuumFit[block_, lambda_] := Module[{nodes, samples, weights, coefficients},
  (* qnm_tensor_grid_mod.f90:602-605,624-626,662 *)
  nodes = {1, -1, 2};
  samples = (block /. lambda -> #)& /@ nodes;
  weights = {{1, 1/3, -1/3}, {1/2, -1/2, 0}, {-1/2, 1/6, 1/3}};
  coefficients = weights . samples;
  coefficients[[1]]+lambda*(coefficients[[2]]+lambda*coefficients[[3]])
]

ilVacuumDegree[] := Module[
  {lambda, x, radius, mass, m, jets, degrees, weight, rows, held, fastSamples,
    fixedMatter, centreStencil, scatter, independentStencil, wrongRow, wrongDifference},
  jets = ilMetricUnitJets[lambda, x, radius, mass, m];
  degrees = {2, 1, 1, 0, 0, 0};
  (* The Ricci change, Lorenz correction and helicity output are frozen linear contractions:
     stationary_metric_mod.f90:503-522,534-538, qnm_metric_rows_mod.f90:55-82,
     qnm_tensor_grid_mod.f90:123-132. An arbitrary contraction covers each component. *)
  weight = Array[rowWeight, 21];
  rows = (weight . Flatten[#])& /@ jets;
  (* potential_qnm_mod.f90:1459-1465 skips constant jets and extrapolates the linear ones. *)
  fastSamples = Join[Take[rows, 1] /. lambda -> 2,
    (3/2*(# /. lambda -> 1)-1/2*(# /. lambda -> -1))& /@ Take[rows, {2,3}],
    Drop[rows, 3] /. lambda -> 1];
  (* qnm_tensor_grid_mod.f90:447-468,472-504. Displacement adds fixedMatter in the value jet
     before scatter (displacement_qnm_mod.f90:297-332,363-381). Centre and outer are separate rows. *)
  scatter = Array[stencilWeight, 6] . (rows+{fixedMatter,0,0,0,0,0});
  centreStencil = independentStencil+(ilOutgoingTransform[lambda, 0, radius, mass])[[2,1]];
  (* qnm_tensor_grid_mod.f90:602,631-641 and test_qnm_block_sweep.f90:141-146. *)
  held = (1+I)/2;
  wrongRow = rows[[1]]+lambda^3/100;
  wrongDifference = Expand[(wrongRow-ilVacuumFit[wrongRow, lambda]) /. lambda -> held];
  <|
    "jet-degrees" -> And @@ MapThread[ilDegreeAtMost[#1, lambda, #2]&, {jets, degrees}],
    "reused-samples" -> (Expand /@ (fastSamples-(rows /. lambda -> 2)) === ConstantArray[0, 6]),
    "fixed-scatter-and-boundaries" -> (ilDegreeAtMost[scatter, lambda, 2] &&
      ilDegreeAtMost[centreStencil, lambda, 1] && ilDegreeAtMost[independentStencil, lambda, 0]),
    "lagrange-and-holdout" -> AllTrue[Join[rows, {scatter, centreStencil, independentStencil}],
      Expand[#-ilVacuumFit[#, lambda]] === 0&],
    "wrong-cubic-rejected" -> (!ilDegreeAtMost[wrongRow, lambda, 2] && wrongDifference =!= 0)
  |>
]

(* Section 2: source pole form *)
(* Exact unphased discrete matter and trial-RHS pole form, at a native or product point. *)
ilCodedInverse[] := Module[{s, rotationDot, sigma, q, vA, rB, phiA, phiB, epsilonVLowB,
    epsilonRLowA, linear, numerator, determinant, projectors, direct, fractions},
  (* One arbitrary (a,b) entry. The contractions with epsilon and the lower vectors are frozen.
     potential_closure_mod.f90:101-118,126-131. RotationDot is distinct from kappa2. *)
  linear = phiA*epsilonVLowB-2*phiB*epsilonRLowA;
  numerator = s^2*q-2*vA*rB-I*s*linear;
  determinant = s^3-2*s*rotationDot;
  projectors = {vA*rB/rotationDot, (q-vA*rB/rotationDot-I*linear/sigma)/2,
    (q-vA*rB/rotationDot+I*linear/sigma)/2};
  direct = numerator/determinant;
  fractions = Total[projectors/{s, s-sigma, s+sigma}];
  (* The three distinct poles have sigma^2 = 2 rotationDot > 0. In the exact-zero branch both
     vectors vanish so both epsilon contractions vanish as well. *)
  <|
    "rotating-inverse" -> (Together[(direct-fractions) /. rotationDot -> sigma^2/2] === 0),
    "zero-rotation-inverse" ->
      (Together[(direct /. {rotationDot -> 0, vA -> 0, rB -> 0, epsilonVLowB -> 0, epsilonRLowA -> 0})-q/s] === 0)
  |>
]

ilFluidForce[lambda_, m_, vJets_, h_, u_, uc_, gradLogUt_, velocityUp_, gradient_] := Module[
  {huu, transport, shear, bracket, force},
  (* potential_closure_mod.f90:169-187. velocityUp already holds the frozen product gi.grad(u_cov). *)
  huu = u . h . u;
  transport = Table[Total[Table[u[[c]]*(gradient[[b, All, c]] . u+h[[b]] . velocityUp[[All, c]]),
    {c, 4}]], {b, 4}];
  shear = Table[Total[Table[u[[c]]*(gradient[[c, All, b]] . u), {c, 4}]], {b, 4}];
  bracket = -transport+shear/2;
  force = bracket+uc*(u . bracket)+huu*gradLogUt;
  {lambda*vJets[[1]], vJets[[2]], vJets[[3]], I*m*vJets[[1]]}-force
]

ilResponseDegrees[entries_, response_, lambda_, freeDegree_, couplingDegree_] := Module[
  {free, coupling, zero, flat = Flatten[{entries}]},
  zero = Thread[response -> ConstantArray[0, Length[response]]];
  free = flat /. zero;
  coupling = Table[Coefficient[Expand[entry], z], {entry, flat}, {z, response}];
  (* Full affine identity, including absence of products of response entries. *)
  (Expand /@ (flat-free-coupling . response)) === ConstantArray[0, Length[flat]] &&
    ilDegreeAtMost[free, lambda, freeDegree] && ilDegreeAtMost[coupling, lambda, couplingDegree]
]

ilSamplePoleForm[regularDegree_, numeratorDegree_] := Module[
  {lambda, pole, timeVelocity, shift, c, s, lambdaAt, poleLambda, samples, free, numerator,
    map, residue, regular, fit, difference, mutant, mutantDifference, heldOut},
  (* potential_closure_mod.f90:69 and potential_qnm_mod.f90:1372,1481,1495-1499.
     timeVelocity = u^t, shift = m Omega, c = max(1,sqrt(kappa2)). *)
  s = -I*timeVelocity*(lambda+I*shift);
  lambdaAt = (I*#/timeVelocity-I*shift)&;
  poleLambda = lambdaAt[pole];
  samples = lambdaAt /@ (c*{I, -I, 2 I});
  free = Sum[freeCoefficient[j]*lambda^j, {j, 0, regularDegree}];
  numerator = Sum[poleCoefficient[j]*lambda^j, {j, 0, numeratorDegree}];
  (* The response map is affine in Q, so Q=P_k minus Q=0 at lambda_k yields N(lambda_k).
     This is a residue in s. potential_qnm_mod.f90:1531-1543,1553-1556,1605-1615,1625-1627. *)
  map = Function[{l, z}, (free /. lambda -> l)+z];
  residue = Function[n, Expand[map[poleLambda, n /. lambda -> poleLambda]-map[poleLambda, 0]]];
  regular = Function[n, Together[map[lambda, n/(s-pole)]-residue[n]/(s-pole)]];
  (* potential_qnm_mod.f90:1558-1563,1631-1635 uses the constant or the two-point line. *)
  fit = Function[part, With[{values = (part /. lambda -> #)& /@ samples},
    If[regularDegree == 0, values[[1]],
      values[[1]]+(lambda-samples[[1]])*(values[[2]]-values[[1]])/(samples[[2]]-samples[[1]])]]];
  difference = Together[regular[numerator]-fit[regular[numerator]]];
  mutant = numerator+lambda^(numeratorDegree+1);
  mutantDifference = Together[regular[mutant]-fit[regular[mutant]]];
  heldOut = If[regularDegree == 0, Rest[samples], Take[samples, -1]];
  <|
    "pole-frequency-and-scale" -> (Together[(s /. lambda -> poleLambda)-pole] === 0 &&
      Together[s-pole+I*timeVelocity*(lambda-poleLambda)] === 0),
    "residue-subtraction-and-fit" -> (ilDegreeAtMost[regular[numerator], lambda, regularDegree] && difference === 0),
    "wrong-numerator-rejected" -> (!ilDegreeAtMost[regular[mutant], lambda, regularDegree] &&
      AllTrue[heldOut, Together[mutantDifference /. lambda -> #] =!= 0&])
  |>
]

ilSourcePoleForm[] := Module[
  {lambda, m, e, p, vJets, h, u, uc, gi, g, gradLogUt, velocityGradient, gradient, w, response,
    z1, z2, z3, z4, velocity, duCov, pressure, density, stress},
  (* The shared jet calculation supplies constant h and at-most-affine partial first jets.
     The connection-only gradient is a fixed linear map of those jets (qnm_metric_rows_mod.f90:50,74-82,
     stationary_metric_mod.f90:503,514-517). Use a generic such gradient to cover every metric and V column. *)
  h = Array[valueJet, {4, 4}];
  gradient = Array[gradientValue, {4, 4, 4}]+lambda*Array[gradientSlope, {4, 4, 4}];
  vJets = Array[trialJet, 3];
  {u, uc, gradLogUt} = (Array[#, 4]& /@ {fourVelocity, lowerVelocity, logUtGradient});
  {g, gi, velocityGradient} = (Array[#, {4, 4}]& /@ {metric, inverseMetric, lowerVelocityGradient});
  w = ilFluidForce[lambda, m, vJets, h, u, uc, gradLogUt, gi . velocityGradient, gradient];
  response = {z1, z2, z3, z4};  (* Q.W, with W checked above. *)
  (* potential_closure_mod.f90:172,188-193. The real/imaginary split of de and dp recombines
     by linearity of trace_reversed_stress. The density response is zero at both source point types
     (potential_qnm_mod.f90:1266-1268,1284-1288). *)
  velocity = I*response+u*(u . h . u)/2;
  density = 0;
  pressure = (e+p)*vJets[[1]];
  (* stationary_metric_mod.f90:467-472. Arbitrary fixed helicity contractions and signs preserve
     the result (qnm_tensor_grid_mod.f90:123-132, potential_qnm_mod.f90:1322-1336). *)
  duCov = g . velocity+h . u;
  stress = (density+pressure)*Outer[Times, uc, uc]+(e+p)*(Outer[Times, duCov, uc]+
    Outer[Times, uc, duCov])+(density-pressure)*g/2+(e-p)*h/2;
  Join[<|"first-jet-degrees" -> ilFluidJetDegrees[lambda],
    "force-and-stress-degrees" -> (ilDegreeAtMost[w, lambda, 1] &&
      ilResponseDegrees[stress, response, lambda, 0, 0])|>, ilCodedInverse[], ilSamplePoleForm[0, 1]]
]

(* Section 3: weak pole form *)
(* Exact unphased weak pole form of the 3 by 33 discrete quadrature map. *)
ilWeakPoleForm[] := Module[
  {lambda, m, enthalpy, densityResponse, vJets, h, u, uc, gi, gradLogUt, velocityGradient, gradient,
    w, z1, z2, z3, z4, response, s, timeVelocity, omega, flux, source1, source2, terms},
  (* The 30 metric columns use first jets only and zero V jets. The other three use a unit V jet
     and zero metric jets (potential_qnm_mod.f90:1646-1655,1667-1676). A general h, gradient and
     V jet contain both classes. Their degree bounds follow from the shared coded jet calculation. *)
  h = Array[valueJet, {4, 4}];
  gradient = Array[gradientValue, {4, 4, 4}]+lambda*Array[gradientSlope, {4, 4, 4}];
  vJets = Array[trialJet, 3];
  {u, uc, gradLogUt} = (Array[#, 4]& /@ {fourVelocity, lowerVelocity, logUtGradient});
  {gi, velocityGradient} = (Array[#, {4, 4}]& /@ {inverseMetric, lowerVelocityGradient});
  w = ilFluidForce[lambda, m, vJets, h, u, uc, gradLogUt, gi . velocityGradient, gradient];
  response = {z1, z2, z3, z4};  (* Q.W *)
  (* potential_closure_mod.f90:63,69,75,190,194-196. Fixed enthalpy, e+p over cs2,
     and pressure gradient H grad(log u^t) are the values used by the coded map. *)
  s = -I*timeVelocity*(lambda+I*m*omega);
  flux = enthalpy*response;
  source1 = s*(densityResponse*vJets[[1]]+enthalpy*Total[Flatten[(gi+Outer[Times, u, u])*h]]/2);
  source2 = -(enthalpy*gradLogUt) . response;
  (* potential_qnm_mod.f90:1353,1670,1676 *)
  terms = {lambda*flux[[1]]+I*m*flux[[4]]+source1+source2, flux[[2]], flux[[3]]};
  Join[<|"first-jet-degrees" -> ilFluidJetDegrees[lambda],
    "force-and-weak-map-degrees" -> (ilDegreeAtMost[w, lambda, 1] &&
      ilResponseDegrees[terms, response, lambda, 1, 1])|>, ilCodedInverse[], ilSamplePoleForm[1, 2]]
]
