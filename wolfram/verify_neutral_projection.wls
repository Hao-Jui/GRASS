(* SF gr-qc/9705056, Eq. C33: real Fourier amplitudes and basis changes. *)
$HistoryLength = 0;
ClearAll[ui, uj, ur, uth, vr, vth, vphi, ut, uphi, hh, tr, cs2, sig, m, ph, t];
assumptions = Element[{ui, uj, ur, uth, vr, vth, vphi, ut, uphi,
  hh, tr, cs2, sig, m, ph}, Reals] && ut > 0 && cs2 > 0 && sig > 0;
velocity = {0, I vr, I vth, vphi};
backgroundVelocity = {ut, 0, 0, uphi};
xi = (velocity - hh backgroundVelocity/2)/(I sig ut);
testGradient = {0, ur, uth, -I m uj};
compression = uj (ui/cs2 + (1 + 1/cs2) hh/2 + tr/2);
projected = compression - xi.testGradient;
realAmplitude = compression - (vr ur + vth uth)/(sig ut) +
  m (vphi - hh uphi/2) uj/(sig ut);
phaseCheck = FullSimplify[projected - realAmplitude, assumptions];
azimuthCheck = FullSimplify[
  Integrate[compression Cos[m ph]^2 -
    (vr ur + vth uth) Cos[m ph]^2/(sig ut) +
    m (vphi - hh uphi/2) uj Sin[m ph]^2/(sig ut), {ph, 0, 2 Pi},
    Assumptions -> Element[m, Integers] && m > 0] - Pi realAmplitude,
  assumptions && Element[m, Integers] && m > 0];

a = {{t, 3}, {0, 2}};
b = {{2, 1}, {0, 3}};
gram = Transpose[b].b;
basisCheck = Expand[Det[Transpose[b].a.b - t0 gram] -
  Det[b]^2 Det[a - t0 IdentityMatrix[2]]];
If[And[phaseCheck === 0, azimuthCheck === 0, basisCheck === 0],
  Print["NEUTRAL_PROJECTION=PASS"],
  Print["NEUTRAL_PROJECTION=FAIL"];
  Print[{phaseCheck, azimuthCheck, basisCheck}]; Exit[1]];
ClearSystemCache[];
