$HistoryLength = 0;

(* ::Section:: *)
(* Conservative energy and Hermitianisation across metric elimination. *)
$Assumptions = Element[{omega, omega0, gyro, defect, defectSlope, ttWork, imagSlope}, Reals] &&
  omega0 > 0 && defect > 0 && defectSlope > 0 && ttWork > 0;
stiffness = DiagonalMatrix[{(1 + gyro^2) omega0^2, 1, -1}];
inertia = DiagonalMatrix[{1, 0, 0}];
gyroscopic = {{0, gyro, 0}, {-gyro, 0, 0}, {0, 0, 0}};
conservative = stiffness - omega^2 inertia + I omega gyroscopic;
otherDefect = defect + defectSlope (omega - omega0);
native = conservative + I {{0, defect, otherDefect}, {defect, 0, 0}, {otherDefect, 0, 0}};

metricBlock = conservative[[2 ;; 3, 2 ;; 3]];
conservativeLift = Join[{{1}}, -Inverse[metricBlock].conservative[[2 ;; 3, {1}]]];
nativeLift = Join[{{1}}, -Inverse[native[[2 ;; 3, 2 ;; 3]]].native[[2 ;; 3, {1}]]];
conservativeReduced = FullSimplify[(ConjugateTranspose[conservativeLift].conservative.conservativeLift)[[1, 1]]];
nativeReduced = FullSimplify[(ConjugateTranspose[nativeLift].native.nativeLift)[[1, 1]]];
liftChange = (nativeLift - conservativeLift)[[2 ;; 3, All]];
reactiveCorrection = (ConjugateTranspose[liftChange].metricBlock.liftChange)[[1, 1]];
mode = conservativeLift /. omega -> omega0;
modeEnergy = (ConjugateTranspose[mode].(stiffness + omega0^2 inertia).mode)[[1, 1]]/4;
conservativeSlope = D[conservativeReduced, omega] /. omega -> omega0;
nativeSlope = D[FullSimplify[Re[nativeReduced]], omega] /. omega -> omega0;

checks = {
  {"gyroscopic conservative energy includes the eliminated response",
    FullSimplify[modeEnergy == -omega0 conservativeSlope/4 && modeEnergy > 0]},
  {"Hermitian part after condensation includes the lift correction",
    FullSimplify[Re[nativeReduced] == conservativeReduced + reactiveCorrection]},
  {"zero reduced anti-Hermitian work and a common real root allow different slopes",
    FullSimplify[Im[nativeReduced] == 0 &&
      ((nativeReduced == 0 && conservativeReduced == 0) /. omega -> omega0) &&
      nativeSlope - conservativeSlope == -2 defect defectSlope && nativeSlope < conservativeSlope]},
  {"zero defect removes the lift correction",
    FullSimplify[(nativeReduced /. {defect -> 0, defectSlope -> 0}) == conservativeReduced]},
  {"right-field complex slope adds an imaginary-slope multiplier",
    FullSimplify[-Re[ttWork/(conservativeSlope + I imagSlope)] ==
      (-ttWork/conservativeSlope) conservativeSlope^2/(conservativeSlope^2 + imagSlope^2)]}
};
Scan[(Print[If[TrueQ[Last[#]], "PASS ", "FAIL "], First[#]]) &, checks];
If[!AllTrue[checks[[All, 2]], TrueQ], Exit[1]];
Print["CHECKS ", Length[checks]];
Exit[0];
