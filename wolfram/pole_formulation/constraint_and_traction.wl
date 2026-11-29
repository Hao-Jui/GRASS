$HistoryLength = 0;
checkCount = 0;
check[label_, test_] := (
  If[TrueQ[FullSimplify[test]], Print["PASS ", label], Print["FAIL ", label]; Exit[1]];
  checkCount++; ClearSystemCache[]);
work[m_] := (m - ConjugateTranspose[m])/(2 I);
zeroArray[m_] := And @@ ((# == 0 &) /@ Flatten[m]);

(* Off-shell tensor and projected constraint on a circular rotating geometry. *)
$Assumptions = lapse > 0 && radial > 0 && polar > 0 && azimuth > 0 && Element[shift, Reals];
metric = {{-lapse^2+azimuth shift^2, 0, 0, azimuth shift}, {0, radial, 0, 0},
  {0, 0, polar, 0}, {azimuth shift, 0, 0, azimuth}};
inverseMetric = FullSimplify[Inverse[metric]];
residual = {{ett, 0, 0, etp}, {0, err, ert, 0}, {0, ert, ethth, 0}, {etp, 0, 0, epp}};
unit = IdentityMatrix[4];
slicingShift = Outer[Times, unit[[1]], unit[[2]]];
tubeShift = Outer[Times, unit[[2]], unit[[3]]];
lieAtZero[tensor_, jet_] := Transpose[jet].tensor + tensor.jet;
inverseVariation[jet_] := -inverseMetric.lieAtZero[metric, jet].inverseMetric;
(* ::Section:: *)
(* inverse Lie variation *)
check["inverse Lie variation", zeroArray[inverseVariation[slicingShift] +
  slicingShift.inverseMetric + inverseMetric.Transpose[slicingShift]]];
(* ::Section:: *)
(* Lie variation of scalar curvature at a zero of the generator *)
check["Lie variation of scalar curvature at a zero of the generator",
  Tr[inverseMetric.lieAtZero[residual, slicingShift] + inverseVariation[slicingShift].residual] == 0];
timeNormal = -lapse inverseMetric[[All, 1]];
timeNormalVariation = -lapse (inverseVariation[slicingShift][[All, 1]] -
  inverseMetric[[All, 1]] inverseVariation[slicingShift][[1, 1]]/(2 inverseMetric[[1, 1]]));
(* ::Section:: *)
(* raw time-slice radial momentum changes with time gauge *)
check["raw time-slice radial momentum changes with time gauge",
  timeNormalVariation.residual[[All, 2]] + timeNormal.lieAtZero[residual, slicingShift][[All, 2]] ==
  lapse err/radial + timeNormal.residual[[All, 1]]];
tubeNormal = Sqrt[radial] inverseMetric[[All, 2]];
tubeNormalVariation = Sqrt[radial] (inverseVariation[tubeShift][[All, 2]] -
  inverseMetric[[All, 2]] inverseVariation[tubeShift][[2, 2]]/(2 inverseMetric[[2, 2]]));
(* ::Section:: *)
(* fixed-tube polar momentum changes with radial gauge *)
check["fixed-tube polar momentum changes with radial gauge",
  tubeNormalVariation.residual[[All, 3]] + tubeNormal.lieAtZero[residual, tubeShift][[All, 3]] ==
  err/Sqrt[radial] - Sqrt[radial] ethth/polar];
(* ::Section:: *)
(* off-shell tensor changes even for a gauge vector vanishing along the tube *)
check["off-shell tensor changes even for a gauge vector vanishing along the tube",
  lieAtZero[residual, Outer[Times, unit[[2]], unit[[2]]]][[2, 2]] == 2 err];
$Assumptions = True;

(* Gauge-fixed section, compensation and the distinction from trial feasibility. *)
gauge = {{1, 0}, {I, 1}, {0, 1}, {2, 1-I}};
anchor = {{1, 1, 0, 0}, {0, 0, 1, 1}};
compensator = Inverse[anchor.gauge].anchor;
section = IdentityMatrix[4]-gauge.compensator;
(* ::Section:: *)
(* compensator and section projector *)
check["compensator and section projector", compensator.gauge == IdentityMatrix[2] &&
  section.section == section && zeroArray[section.gauge] && zeroArray[anchor.section]];
rawConstraint = {{1, 2, 0, 0}, {0, 0, 1, -1}};
(* ::Section:: *)
(* raw constraint changes and completed constraint descends *)
check["raw constraint changes and completed constraint descends", !zeroArray[rawConstraint.gauge] &&
  zeroArray[rawConstraint.section.gauge]];
constraintOnMetric = {{1, 1}, {2, 2}};
leftNull = First[NullSpace[ConjugateTranspose[constraintOnMetric]]];
(* ::Section:: *)
(* range compatibility tests the prescribed column independently *)
check["range compatibility tests the prescribed column independently",
  zeroArray[leftNull.constraintOnMetric] && leftNull.{1, 2} == 0 && leftNull.{1, 3} != 0];

(* Preservation of the canonical Green current by a midpoint shell step. *)
two = IdentityMatrix[2];
blank = ConstantArray[0, {2, 2}];
canonical = ArrayFlatten[{{blank, two}, {-two, blank}}];
shellEnergy = {{5, I, 1, 0}, {-I, 8, 0, -I}, {1, 0, 4, 2}, {0, I, 2, 7}};
generator = canonical.shellEnergy;
(* ::Section:: *)
(* Hamiltonian generator preserves current *)
check["Hamiltonian generator preserves current", zeroArray[ConjugateTranspose[generator].canonical + canonical.generator]];
shellStep = Inverse[IdentityMatrix[4]-generator/30].(IdentityMatrix[4]+generator/30);
(* ::Section:: *)
(* midpoint shell step preserves current *)
check["midpoint shell step preserves current", ConjugateTranspose[shellStep].canonical.shellStep == canonical];
wrongStep = IdentityMatrix[4]+generator/15;
(* ::Section:: *)
(* forward Euler control changes current *)
check["forward Euler control changes current", ConjugateTranspose[wrongStep].canonical.wrongStep != canonical];

(* Value-to-traction map and exact physical work on the response graph. *)
values = {{2, 1-I}, {I, 3}};
news = {{1-I, 2}, {1, I}};
weights = DiagonalMatrix[{2, 3}];
reactiveWork = {{3, I}, {-I, 2}};
terminalWork = ConjugateTranspose[news].weights.news;
traction = Inverse[ConjugateTranspose[values]].(reactiveWork + I terminalWork);
retarded = traction.Inverse[values];
transfer = news.Inverse[values];
(* ::Section:: *)
(* tube current equals outgoing flux *)
check["tube current equals outgoing flux", work[ConjugateTranspose[values].traction] == terminalWork];
(* ::Section:: *)
(* passive outgoing map *)
check["passive outgoing map", work[retarded] == ConjugateTranspose[transfer].weights.transfer];
(* ::Section:: *)
(* adjoint radiation reverses work *)
check["adjoint radiation reverses work", work[ConjugateTranspose[retarded]] == -work[retarded]];
trace = {{1, 0, 2}, {1, I, -1}};
bulk = {{5, I, 2}, {-I, 7, 1-I}, {2, 1+I, 4}};
loaded = bulk + ConjugateTranspose[trace].retarded.trace;
graph = Join[{{1}}, -Inverse[loaded[[2;;3, 2;;3]]].loaded[[2;;3, {1}]]];
condensed = ConjugateTranspose[graph].loaded.graph;
(* ::Section:: *)
(* canonical elimination graph solves the metric rows *)
check["canonical elimination graph solves the metric rows", zeroArray[(loaded.graph)[[2;;3]]]];
(* ::Section:: *)
(* condensed anti-Hermitian work is physical *)
check["condensed anti-Hermitian work is physical", work[condensed] ==
  ConjugateTranspose[transfer.trace.graph].weights.(transfer.trace.graph)];

(* The full-load pole Taylor identity and simple Hermitian-root sensitivity. *)
$Assumptions = Element[{w, w0, damping, slope, imagSlope, u, v, cross, gap}, Reals] && slope != 0 && gap != 0;
(* ::Section:: *)
(* imaginary part of right-field Taylor equation uses real slope *)
check["imaginary part of right-field Taylor equation uses real slope",
  Im[u+I v+I damping (slope+I imagSlope)] == v+damping slope];
reactivePencil = {{slope (w-w0), 0}, {0, gap}};
radiation = Outer[Times, {u, v+I cross}, {u, v-I cross}];
homotopyDet = Expand[Det[reactivePencil+I epsilon radiation]];
(* ::Section:: *)
(* first-order Hermitian-root shift is right-field work over slope *)
check["first-order Hermitian-root shift is right-field work over slope",
  (-D[homotopyDet, epsilon]/D[homotopyDet, w] /. {w -> w0, epsilon -> 0}) == -I u^2/slope];
$Assumptions = True;

(* Sphere monopole and first-order axial dipole have no spin-two trace. *)
(* ::Section:: *)
(* spin-two angular derivative kills degrees zero and one *)
check["spin-two angular derivative kills degrees zero and one",
  Table[(1-mu^2) D[LegendreP[l, mu], {mu, 2}], {l, 0, 1}] == {0, 0}];
(* ::Section:: *)
(* physical quadrupole is retained *)
check["physical quadrupole is retained",
  Expand[(1-mu^2) D[LegendreP[2, mu], {mu, 2}]] == 3 (1-mu^2)];
Print["CHECKS ", checkCount];
Exit[0];
