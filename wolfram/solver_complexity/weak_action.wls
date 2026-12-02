(* Wall 45 s including startup. Weak projection and its first two lambda jets
   in displacement_qnm_mod:779-824,881-895,966-997,1024-1039,1323-1342.
   One arbitrary test row, helicity and quadrature point suffice by linearity.
   Two stencil entries have independent value and radial-derivative weights.
   Dot here is bilinear, as in the complex matrix product of projection and
   field. The conjugated TT readout comes after this action. *)
$HistoryLength = 0;
trial = Array[xi, 4];
radial = UnitVector[4, 1]; polar = UnitVector[4, 2]; radialSlope = UnitVector[4, 3];
bMap = -Array[massRow, 4]/density;
jMap = -Array[angularRow, 4];
bTest = bMap . trial;
jTest = jMap . trial;
c0 = weight (bTest pressure + (jTest - jc bTest) rotation);
c1 = weight (trial[[1]] momentumR + trial[[2]] momentumTheta);
lapseTest1 = eWeight trial[[1]];
lapseTest2 = eWeight (trial[[3]] + logBetaR trial[[1]]);
lapseLambda = logPhaseR lapse;
chi = (1 - s) Exp[-phase z];
valueWeights = Array[vw, 2]; slopeWeights = Array[sw, 2];
field = Array[u0, 2] + z Array[u1, 2] + (z^2/2) Array[u2, 2];

(* Original scatter of the explicitly programmed carrier derivatives. *)
scatter[order_] := Module[{col = c0 + z c1, lv = lapse, ls = lapseR + z lapseLambda},
  Switch[order,
    1, col = c1 - phase col; ls = lapseLambda - phase ls; lv = -phase lv,
    2, col = phase (phase col - 2 c1); ls = phase (phase ls - 2 lapseLambda);
       lv = phase^2 lv];
  chi (valueWeights (col + lv lapseTest2 + ls lapseTest1) +
    slopeWeights lv lapseTest1)
];
scatteredJet[order_] := Total[Table[
  Binomial[order, j] scatter[j] . D[field, {z, order - j}], {j, 0, order}]];

(* Interpolate field and slope, then apply the four local trial coordinates. *)
valueMap = weight (bMap pressure + (jMap - jc bMap) rotation +
    z (radial momentumR + polar momentumTheta)) +
  eWeight ((radialSlope + logBetaR radial) lapse + radial (lapseR + z lapseLambda));
slopeMap = eWeight radial lapse;
gathered = chi (trial . (valueMap (valueWeights . field) + slopeMap (slopeWeights . field)));
matches = Table[
  Expand[Exp[phase z] (scatteredJet[k] - D[gathered, {z, k}])] === 0, {k, 0, 2}];
(* Keep the value stencil but discard its radial-slope partner. A nonzero
   lapse and field must detect the lost term, including in the directional case. *)
atNode = {z -> 0, s -> 1/2, xi[1] -> 1, eWeight -> 1, lapse -> 1,
  sw[1] -> 2, sw[2] -> -1, u0[1] -> 2, u0[2] -> 1};
lostSlope = Expand[scatteredJet[0] - (gathered /. sw[_] -> 0)] /. atNode;
ClearSystemCache[];
If[TrueQ[matches === {True, True, True} && lostSlope === 3/2],
  Print["PASS weak_action"]; Exit[0],
  Print["FAIL weak_action ", InputForm[{matches, lostSlope}]]; Exit[1]];
