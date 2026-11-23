(* Source commit eef039a (wolfram/rotating_dirac/).
   Rotating Dirac identities for records/qnm/qnm_rotating_dirac_design.md.
   From repository root:
   /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m <GiB> wolfram/egal_rotating_dirac.wl <ID>
   Use one fresh kernel per identity. Runner wall / RSS cap / internal limit:
   W1-W4 and W6-W10: 15 min / 4 GiB / 840 s.
   W5: 25 min / 6 GiB / 1440 s.
   R1-R4: 15 min / 4 GiB / 780 s.
   R5: 30 min / 6 GiB / 1500 s.
   R6-R8: 15 min / 4 GiB / 780 s.
   D1-D5: 15 min / 4 GiB / 780 s.
   D3 non-frozen check: locally flat, with lapse and shift gradients.
   Curvature terms are covered by covariance of the Bianchi identity.
   W5 v1: the witness reduction left Abs[kth]^2 - kth^2 unresolved for real kth.
   W8 v1: a newline without explicit multiplication dropped the quadrupole tensor from its assignment.
   W10 v1: Simplify left the positive norm unproved, and the wrong-weight control depended on it.
   R1 v1: the pure-function map over harmonic families left j unbound.
   D1 v1: the cone-rank check failed with the default nonzero-minor guard.
   D4 v1: the boundary-work check failed with the default cylindrical-weight guard. *)
$HistoryLength = 0;
ClearAll["Global`*"];
identity = Last[$ScriptCommandLine];
If[! MemberQ[{"W1", "W2", "W3", "W4", "W5", "W6", "W7", "W8", "W9", "W10",
    "R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8", "D1", "D2", "D3", "D4", "D5"}, identity],
  Print["USAGE: egal_rotating_dirac.wl W1|W2|W3|W4|W5|W6|W7|W8|W9|W10|R1|R2|R3|R4|R5|R6|R7|R8|D1|D2|D3|D4|D5"]; Exit[2]];

(* Shared stage-I tensors for records/qnm/qnm_rotating_dirac_design.md:19-28,96.
   Import the existing six-field geometry bodies without executing their driver.
   Coordinates and all covariant tensor indices are ordered (t,r,theta,phi). *)
rdRoot = DirectoryName[$InputFileName];
rdDonor = FileNameJoin[{rdRoot, "egal_six_field.wl"}];
rdStageDirectory = FileNameJoin[{rdRoot, "stage"}];
rdSourceHash = FileHash[$InputFileName, "SHA256"];
rdStageKey = IntegerString[Hash[{$SystemID, $VersionNumber, FileHash[rdDonor, "SHA256"],
    rdSourceHash}, "SHA256"], 16];
rdStage = FileNameJoin[{rdStageDirectory, "stage-I-" <> rdStageKey <> ".mx"}];

rdN = lapseF[r, theta];
rdA = radialScaleF[r, theta];
rdB = azimuthScaleF[r, theta] r^2 Sin[theta]^2;
rdDrag = dragF[r, theta];
rdC = conformalF[r, theta];
rdLapseChange = lapseChangeF[r, theta];
rdW = dragChangeF[r, theta];
rdShiftHeads = {radialShiftF, thetaShiftF};
rdShift = {radialShiftF[r, theta], thetaShiftF[r, theta], 0};
rdFields = {conformalF, lapseChangeF, dragChangeF, thetaShiftF, radialShiftF};
rdXi = {radialDisplacementF[r, theta], thetaDisplacementF[r, theta]};
rdNumber = numberF[r, theta];
rdEnthalpy = enthalpyF[r, theta];
rdPressure = pressureF[r, theta];
rdEnergy = rdNumber rdEnthalpy - rdPressure;
rdSoundSquared = soundSquaredF[r, theta];
rdFluidRotation = fluidRotationF[r, theta];
rdAssumptions = r > 0 && 0 < theta < Pi && rdN > 0 && rdA > 0 && rdB > 0;

rdReduce[value_, assumptions_:rdAssumptions] := Simplify[Together[value], assumptions];
rdZero[value_] := And @@ ((rdReduce[#] === 0 &) /@ Flatten[{value}]);
rdContract[left_, right_] := Total[Flatten[left right]];

rdUseDonor[name_String] := Module[{target, matches},
  target = ToExpression[name, InputForm, HoldComplete];
  matches = Cases[rdHeld,
    assignment : (HoldPattern[Set[left_, right_]] | HoldPattern[SetDelayed[left_, right_]]) /;
      HoldComplete[left] === target :> HoldComplete[assignment], Infinity];
  If[name === "ricciVariation",
    matches = Select[matches, ! FreeQ[#, HoldPattern[connectionVariation]] &]];
  If[Length[matches] =!= 1,
    Print["Donor assignment ", name, " matches ", Length[matches]]; Exit[2]];
  ReleaseHold[First[matches]]
];

rdFieldRules[heads_, expressions_] := Thread[
  Flatten[jets /@ (#[r, theta] & /@ heads)] -> Flatten[jets /@ expressions]];

rdFinish[id_String, checks_List] := Module[{results},
  results = TrueQ /@ checks[[All, 2]];
  MapThread[Print[#1, " ", #2] &, {checks[[All, 1]], results}];
  Print[id, " ", results];
  Exit[If[And @@ results, 0, 1]]
];

(* Variation of Q projections, including the off-shell background tensors.
   The spatial inverse is embedded with zero time row and column. *)
rdProject[background_, change_, perturbation_] := Module[
  {normalChange, inverseChange, normalNormal, spaceTrace, normalSpace},
  normalChange = -gInverse.perturbation.rdNormal -
    (rdNormal.perturbation.rdNormal) rdNormal/2;
  inverseChange = -rdInverseSpatial.perturbation.rdInverseSpatial;
  normalNormal = rdNormal.change.rdNormal + 2 normalChange.background.rdNormal;
  spaceTrace = rdContract[rdInverseSpatial, change] + rdContract[inverseChange, background];
  normalSpace = rdNormal.change + normalChange.background;
  {(normalNormal + spaceTrace)/2, normalNormal, 0, normalSpace[[3]], normalSpace[[4]]}
];

(* Local displacement closure from axisymmetric_fluid_rows_mod.f90:55-92
   and displacement_qnm_mod.f90:1151-1183. Divide the angular-momentum row by
   h_specific u^t before solving it, keeping all contractions rational in u^t^2.
   densityRatio is delta(number)/number, valid in the fluid interior. *)
rdFluidStress[perturbation_, frequency_] := Module[
  {line, covLine, invUtSquared, utLogGradient, volume, compression, flow, rotationChange,
    covChange, densityRatio, angularRow, energyChange, pressureChange, meridional},
  line = {1, 0, 0, rdFluidRotation};
  covLine = gBackground.line;
  invUtSquared = rdReduce[-line.covLine];
  meridional = {r, theta};
  utLogGradient = (-D[invUtSquared, #]/(2 invUtSquared) &) /@ meridional;
  volume = rdNumber rdN rdVolume;
  compression = -rdContract[gInverse, perturbation]/2 -
    Total[Table[D[rdXi[[i]], meridional[[i]]] + rdXi[[i]]
      (D[volume, meridional[[i]]]/volume + utLogGradient[[i]]), {i, 2}]];
  flow = (line.perturbation.line/2 + covLine[[4]] rotationChange)/invUtSquared;
  covChange = covLine flow + gBackground.{0, frequency rdXi[[1]], frequency rdXi[[2]], rotationChange} +
    perturbation.line;
  densityRatio = compression - flow;
  angularRow = Expand[covChange[[4]] + rdSoundSquared densityRatio covLine[[4]] +
    Total[Table[rdXi[[i]] (D[covLine[[4]], meridional[[i]]] + covLine[[4]]
      (utLogGradient[[i]] + D[rdEnthalpy, meridional[[i]]]/rdEnthalpy)), {i, 2}]]];
  angularRow = rdReduce[-(angularRow /. rotationChange -> 0)/Coefficient[angularRow, rotationChange]];
  covChange = covChange /. rotationChange -> angularRow;
  energyChange = rdNumber rdEnthalpy (densityRatio /. rotationChange -> angularRow);
  pressureChange = rdSoundSquared energyChange;
  {(rdEnergy + rdPressure) Outer[Times, covLine, covLine]/invUtSquared +
      (rdEnergy - rdPressure) gBackground/2,
    ((energyChange + pressureChange) Outer[Times, covLine, covLine] +
      (rdEnergy + rdPressure) (Outer[Times, covChange, covLine] + Outer[Times, covLine, covChange]))/
      invUtSquared + (energyChange - pressureChange) gBackground/2 +
      (rdEnergy - rdPressure) perturbation/2}
];

rdBuildStage[] := Module[{temporaryStage, fluidStress, shiftUp, tracePerLambda, phase},
  coordinates = {t, r, theta, phi};
  rdUseDonor["bg"];
  gBackground = bg /. {aa -> rdN^2, bb -> rdB, cc -> rdA, om -> rdDrag};
  gInverse = {{-1/rdN^2, 0, 0, -rdDrag/rdN^2}, {0, 1/rdA, 0, 0},
    {0, 0, 1/(r^2 rdA), 0}, {-rdDrag/rdN^2, 0, 0, 1/rdB - rdDrag^2/rdN^2}};
  rdNormal = {1, 0, 0, rdDrag}/rdN;
  rdInverseSpatial = DiagonalMatrix[{0, 1/rdA, 1/(r^2 rdA), 1/rdB}];
  rdVolume = rdA r^2 Sin[theta] Sqrt[azimuthScaleF[r, theta]];
  rdPerturbation = {{-rdLapseChange rdN^2 + rdC rdB rdDrag^2 + 2 rdB rdDrag rdW,
      rdLambda rdShift[[1]], rdLambda rdShift[[2]], -rdB (rdC rdDrag + rdW)},
    {rdLambda rdShift[[1]], rdC rdA, 0, 0}, {rdLambda rdShift[[2]], 0, rdC r^2 rdA, 0},
    {-rdB (rdC rdDrag + rdW), 0, 0, rdC rdB}};
  (* K = [div(beta) - Tr(gamma^-1 d_t gamma)/2]/N. The circular
     part of div(beta) vanishes by axisymmetry even after variation. *)
  shiftUp = rdInverseSpatial[[2 ;; 4, 2 ;; 4]].rdShift;
  tracePerLambda = ((D[rdVolume shiftUp[[1]], r] + D[rdVolume shiftUp[[2]], theta])/rdVolume -
    3 rdC/2)/rdN;
  rdTrace = rdReduce[tracePerLambda];
  phase = Exp[rdLambda t];
  hPerturbation = rdPerturbation phase;
  Scan[rdUseDonor, {"gPerturbed", "inversePerturbed", "connectionSeries",
    "connectionBackground", "connectionVariation", "ricciBackground"}];
  rdRawRicci = ConstantArray[0, {4, 4}];
  Do[Block[{firstIndex = i, secondIndex = j},
    rdUseDonor["ricciVariation"];
    rdRawRicci[[i, j]] = rdRawRicci[[j, i]] = Expand[ricciVariation/phase]], {i, 4}, {j, i, 4}];
  rdRawProjections = rdProject[ricciBackground, rdRawRicci, rdPerturbation];
  rdCurvature = rdRawProjections +
    {0, -rdLambda^2 rdTrace/rdN, rdTrace, -rdLambda rdKappa D[rdTrace, theta], 0};
  rdCurvature = Map[rdReduce, ReplacePart[rdCurvature, 4 -> rdCurvature[[4]]/rdLambda]];
  ClearSystemCache[];
  fluidStress = rdFluidStress[rdPerturbation, rdLambda];
  rdMatter = -8 Pi rdProject[fluidStress[[1]], fluidStress[[2]], rdPerturbation];
  rdMatter = Map[rdReduce, ReplacePart[rdMatter, 4 -> rdMatter[[4]]/rdLambda]];
  ClearSystemCache[];
  If[! DirectoryQ[rdStageDirectory], Quiet[CreateDirectory[rdStageDirectory]]];
  temporaryStage = FileNameJoin[{rdStageDirectory, "writing-" <> ToString[$ProcessID] <> ".mx"}];
  If[Check[DumpSave[temporaryStage, {gBackground, gInverse, rdNormal, rdInverseSpatial,
      rdPerturbation, connectionBackground, ricciBackground, rdRawRicci, rdRawProjections,
      rdTrace, rdCurvature, rdMatter}], $Failed] === $Failed ||
      Check[RenameFile[temporaryStage, rdStage, OverwriteTarget -> True], $Failed] === $Failed,
    Print["Cannot save stage at ", rdStage]; Exit[2]]
];

rdLoadStage[] := (
  rdHeld = ReadList[rdDonor, HoldComplete[Expression]];
  rdUseDonor["jets[value_]"];
  If[FileExistsQ[rdStage], Print["Loading stage-I tensors"]; Get[rdStage],
    Print["Building stage-I tensors"]; rdBuildStage[]];
  If[Dimensions[rdRawRicci] =!= {4, 4} || Length[rdCurvature] =!= 5 || Length[rdMatter] =!= 5,
    Print["Invalid tensor stage at ", rdStage]; Exit[2]];
  ClearSystemCache[]
);

(* Shared geometry for W4-W7. The donor already supplies the spacetime
   connection, Ricci variation and covariant divergence (egal_six_field.wl:
   190-212,721-723). Work with amplitudes after stripping Exp[rdLambda t]. *)
rdStageIIKey = IntegerString[Hash[{rdStageKey, rdSourceHash}, "SHA256"], 16];
rdStageIIFile = FileNameJoin[{rdStageDirectory, "stage-II-" <> rdStageIIKey <> ".mx"}];

rdSpatialMetric = DiagonalMatrix[{rdA, r^2 rdA, rdB}];
rdSpatialInverse = Inverse[rdSpatialMetric];
rdFlatSpatial = DiagonalMatrix[{1, r^2, r^2 Sin[theta]^2}];
rdScale = (Det[rdSpatialMetric]/Det[rdFlatSpatial])^(1/3);
rdSpatialCoordinates = {r, theta, phi};

rdTF[tensor_, metric_, inverse_] := tensor - metric rdContract[inverse, tensor]/3;

(* The existing Lorenz row is not a spatial Dirac operator. The representative
   of G used here takes H = flatDiv[delta tildeGamma] and
   G_ij = -D_(i (gamma_(j)k H^k / rdScale)), with D the spatial Levi-Civita
   derivative. Its principal term cancels the divergence term in delta R_ij.
   The design specifies the subtraction up to this choice of operator. *)
rdSpatialGauge[gradient_, metric_, scale_] :=
  -(gradient.metric + Transpose[gradient.metric])/(2 scale);

(* Freeze in an orthonormal normal frame. The raw symbol in
   egal_m0_general_omega.wl:157-159 is the trace-reversed Ricci symbol.
   Use the same raw terms with the Einstein trace term removed, because the
   rows here act on Q = R - 8 Pi S. derivative includes the Fourier i. *)
rdFrozenRicci[tensor_, derivative_, inverse_] := Module[{raised = inverse.derivative, contracted},
  contracted = tensor.raised;
  (-(derivative.raised) tensor - rdContract[inverse, tensor] Outer[Times, derivative, derivative] +
    Outer[Times, derivative, contracted] + Outer[Times, contracted, derivative])/2
];

rdNormalToCoordinate = {{rdN, 0, 0, -rdDrag}, {0, 1, 0, 0},
  {0, 0, 1, 0}, {0, 0, 0, 1}};
rdResidualCoordinates[normalNormal_, normalSpatial_, spatial_] :=
  rdNormalToCoordinate.ArrayFlatten[{{{{normalNormal}}, {normalSpatial}},
    {Transpose[{normalSpatial}], spatial}}].Transpose[rdNormalToCoordinate];

rdGaugeAmplitudes = {rdHrF[r, theta], rdHtF[r, theta], rdHpF[r, theta]};
rdImposedHamilton = rdRH2F[r, theta];
rdImposedLapse = rdRL2F[r, theta];
rdImposedTrace = rdK2F[r, theta];
rdImposedTheta = rdRT2F[r, theta];
rdImposedPhi = rdRP2F[r, theta];
rdRadialMomentum = rdMr2F[r, theta];
rdFreeSpatial = Table[rdE2F[Min[i, j], Max[i, j]][r, theta], {i, 3}, {j, 3}];
rdImposedSpatial = rdTF[rdFreeSpatial, rdSpatialMetric, rdSpatialInverse];
rdResidualNormal = rdImposedLapse + rdLambda rdImposedTrace/rdN;
rdResidualTrace = 2 rdImposedHamilton - rdResidualNormal;

(* Parameterize and reuse the donor divergence. On an Einstein-matter
   background the connection-variation terms multiplying Q0 vanish. *)
rdTraceReversedDivergence[tensor_] := Block[
  {coordinates = {t, r, theta, phi}, einsteinChange, divergenceChange, b},
  einsteinChange = (tensor - gBackground rdContract[gInverse, tensor]/2) Exp[rdLambda t];
  Table[rdUseDonor["divergenceChange"]; rdReduce[Expand[divergenceChange Exp[-rdLambda t]]], {b, 4}]
];

rdLoadStageII[] := Module[{temporary, gradient, spatialConnection, loweredGauge},
  rdLoadStage[];
  If[FileExistsQ[rdStageIIFile],
    Print["Loading stage-II tensors"]; Get[rdStageIIFile],
    (* The spacetime connection with three spatial indices equals the
       slice connection here except for the rotation contributions. Use
       the donor connection at zero shift and unit lapse for the slice. *)
    spatialConnection = connectionBackground[[2 ;; 4, 2 ;; 4, 2 ;; 4]] /.
      rdFieldRules[{dragF, lapseF}, {0, 1}];
    loweredGauge = rdSpatialMetric.rdGaugeAmplitudes/rdScale;
    gradient = Table[D[loweredGauge[[j]], rdSpatialCoordinates[[i]]] -
      Sum[spatialConnection[[a, i, j]] loweredGauge[[a]], {a, 3}], {i, 3}, {j, 3}];
    rdGaugeTF = rdTF[-(gradient + Transpose[gradient])/2, rdSpatialMetric, rdSpatialInverse];
    rdBianchiImposed = rdTraceReversedDivergence[rdResidualCoordinates[rdResidualNormal,
      {0, rdLambda rdImposedTheta + rdKappa D[rdImposedTrace, theta], rdImposedPhi},
      rdImposedSpatial + rdSpatialMetric rdResidualTrace/3]];
    ClearSystemCache[];
    rdBianchiGauge = rdTraceReversedDivergence[rdResidualCoordinates[0, {0, 0, 0}, rdGaugeTF]];
    rdBianchiRadial = rdTraceReversedDivergence[rdResidualCoordinates[0,
      {rdRadialMomentum, 0, 0}, ConstantArray[0, {3, 3}]]];
    ClearSystemCache[];
    temporary = FileNameJoin[{rdStageDirectory, "stage-II-writing-" <> ToString[$ProcessID] <> ".mx"}];
    If[Check[DumpSave[temporary, {rdGaugeTF, rdBianchiImposed, rdBianchiGauge, rdBianchiRadial}],
        $Failed] === $Failed ||
        Check[RenameFile[temporary, rdStageIIFile, OverwriteTarget -> True], $Failed] === $Failed,
      Print["Cannot save stage at ", rdStageIIFile]; Exit[2]]];
  If[Dimensions[rdGaugeTF] =!= {3, 3} ||
      ! AllTrue[{rdBianchiImposed, rdBianchiGauge, rdBianchiRadial}, Length[#] === 4 &],
    Print["Invalid tensor stage at ", rdStageIIFile]; Exit[2]];
  ClearSystemCache[]
];

(* classify_qnm_root, qnm_mode_mod.f90:2543-2554, in its orthonormal frame. *)
rdScreenTT[tensor_, normal_] := Module[{projector, spatial},
  projector = IdentityMatrix[3] - Outer[Times, normal, normal];
  spatial = projector.tensor.projector;
  spatial - projector Tr[spatial]/2
];

(* helicity_components, qnm_tensor_grid_mod.f90:127-130, with the phi
   component rescaled into an orthonormal frame so the rho factors are one. *)
rdSpinTwo[tensor_, first_, second_] := With[
  {difference = first.tensor.first - second.tensor.second, mixed = first.tensor.second},
  {difference - 2 I mixed, difference + 2 I mixed}/4
];

(* Reuse the validated W geometry and take the needed held assignment
   blocks from the W certificates without executing their drivers. *)
r2Cache = FileNameJoin[{rdStageDirectory, "r2-" <>
  IntegerString[Hash[{rdStageIIKey, rdSourceHash}, "SHA256"], 16] <> ".mx"}];

r2Reuse[file_, first_, last_] := Module[{body, locate, start, stop},
  body = If[file === "../egal_six_field.wl",
    ReadList[rdDonor, HoldComplete[Expression]],
    Cases[Extract[rdSections[First[StringSplit[file, "_"]]], {1, 1}, HoldComplete],
      statement_ :> HoldComplete[statement], {2}]];
  locate[name_] := With[{target = ToExpression[name, InputForm, HoldComplete]},
    FirstPosition[body, expr_HoldComplete /;
      ! FreeQ[expr, HoldPattern[Set[left_, _]] /; HoldComplete[left] === target],
      Missing[], {1}]];
  {start, stop} = locate /@ {first, last};
  If[! MatchQ[{start, stop}, {{_Integer}, {_Integer}}] || First[start] > First[stop],
    Print["Cannot locate the reused assignments in ", file]; Exit[2]];
  Scan[ReleaseHold, Take[body, {First[start], First[stop]}]]
];

(* Parameterize the W7 upper-index tensor divergence (lines 32-35).
   The same derivative with one free index yields D_i W^j, and its
   scalar counterpart is the covariant Hessian used in trace recovery. *)
r2Divergence[tensor_, connection_] := Table[Sum[
  D[tensor[[i, j]], rdSpatialCoordinates[[j]]] +
    Sum[connection[[i, j, k]] tensor[[k, j]] + connection[[j, j, k]] tensor[[i, k]], {k, 3}],
  {j, 3}], {i, 3}];
r2Gradient[vector_, connection_] := Table[D[vector[[j]], rdSpatialCoordinates[[i]]] +
  Sum[connection[[j, i, k]] vector[[k]], {k, 3}], {i, 3}, {j, 3}];
r2Hessian[scalar_, connection_] := Table[
  D[scalar, rdSpatialCoordinates[[i]], rdSpatialCoordinates[[j]]] -
    Sum[connection[[k, i, j]] D[scalar, rdSpatialCoordinates[[k]]], {k, 3}], {i, 3}, {j, 3}];
r2Longitudinal[vector_, metric_, connection_] := With[{gradient = r2Gradient[vector, connection].metric},
  rdTF[gradient + Transpose[gradient], metric, Inverse[metric]]];

(* Unit-sphere harmonics from the angular block of the flat connection.
   The generic harmonic jets obey the Legendre equation; explicit
   Legendre polynomials supply the low- and high-parity witnesses. *)
r2Harmonics[y_, l2_] := Module[{q, qInverse, v, x, hessian, axial},
  q = DiagonalMatrix[{1, Sin[theta]^2}];
  qInverse = Inverse[q];
  v = {D[y, theta], 0};
  x = {0, -D[y, theta]/Sin[theta]};
  hessian = r2Hessian[y, r2FlatConnection][[2 ;; 3, 2 ;; 3]] + l2 q y/2;
  axial = r2Longitudinal[Prepend[x, 0], rdFlatSpatial, r2FlatConnection][[2 ;; 3, 2 ;; 3]]/(2 r^2);
  {y, v, x, qInverse.hessian.qInverse, qInverse.axial.qInverse}
];
r2Synthesize[harmonics_, radial_] := Module[{y, v, x, y2, x2, a, b, c, f, g, j, mixed},
  {y, v, x, y2, x2} = harmonics;
  {a, b, c, f, g, j} = radial;
  mixed = (b v + c x)/r;
  ArrayFlatten[{{{{a y}}, {mixed}}, {Transpose[{mixed}],
    (f y Inverse[rdFlatSpatial[[2 ;; 3, 2 ;; 3]]] r^2 + g y2 + j x2)/r^2}}]
];

(* Coordinate generator with general positive lapse and spatial scales.
   rdFrozenRicci is the existing raw symbol, here evaluated BEFORE the
   change to the physical normal frame. Shift terms in K^0 h are lower
   order at a frozen point. The transport by beta is included in s_n. *)
r2Eta = DiagonalMatrix[{-1, 1, 1, 1}];
r2Eye = IdentityMatrix[3];
r2Wave = {kr, kth, 0};
r2K2 = r2Wave.r2Wave;
r2STF = {{tRR, tRT, tRP}, {tRT, tTT, tTP}, {tRP, tTP, -tRR - tTT}};
r2Shift = {vR, vT, vP};
r2MetricVariables = {cMode, aMode, vR, vT, vP, tRR, tRT, tRP, tTT, tTP};
r2AuxVariables = {uMode, wR, wT, wP};
r2FrameChange = {{nLapse, 0, 0, 0}, {0, Sqrt[dScale], 0, 0}, {0, 0, Sqrt[dScale], 0},
  {betaPhi Sqrt[eScale], 0, 0, Sqrt[eScale]}};
r2MetricAssumptions = nLapse > 0 && dScale > 0 && eScale > 0;
r2Hamilton := (r2NormalRicci[[1, 1]] + Tr[r2NormalRicci[[2 ;; 4, 2 ;; 4]]])/2;
r2Lapse := r2NormalRicci[[1, 1]] - sNormal r2K;
r2Momenta := r2NormalRicci[[1, 2 ;; 4]];
r2E := rdTF[r2NormalRicci[[2 ;; 4, 2 ;; 4]], r2Eye, r2Eye];
r2MomentumRows := r2Momenta - I r2Wave uMode;
r2SpatialRows := r2E - rdTF[I (Outer[Times, r2Wave, {wR, wT, wP}] +
  Outer[Times, {wR, wT, wP}, r2Wave]), r2Eye, r2Eye];

r2LoadStage[] := Module[
  {temp, frameInverse, metricInverse, spatialFrame, h, coordinateH, derivative, waveCoordinate,
    velocity, traceShift, physicalSTF, gamma, gammaInverse, spatialH, gaugeCoordinate, shiftGradient,
    shiftLie, variedShiftLie},
  rdLoadStage[];
  If[FileExistsQ[r2Cache], Get[r2Cache]; Return[]];
  r2FlatConnection = connectionBackground[[2 ;; 4, 2 ;; 4, 2 ;; 4]] /.
    rdFieldRules[{lapseF, radialScaleF, azimuthScaleF, dragF}, {1, 1, 1, 0}];
  frameInverse = Inverse[r2FrameChange];
  metricInverse = frameInverse.r2Eta.Transpose[frameInverse];
  h = ArrayFlatten[{{{{-aMode}}, {r2Shift}}, {Transpose[{r2Shift}], cMode r2Eye + r2STF}}];
  coordinateH = Transpose[r2FrameChange].h.r2FrameChange;
  derivative = Transpose[r2FrameChange].Prepend[I r2Wave, sNormal];
  r2NormalRicci = Map[rdReduce[#, r2MetricAssumptions] &, Transpose[frameInverse].
    rdFrozenRicci[coordinateH, derivative, metricInverse].frameInverse, {2}];
  ClearSystemCache[];
  spatialFrame = r2FrameChange[[2 ;; 4, 2 ;; 4]];
  gamma = Transpose[spatialFrame].spatialFrame;
  gammaInverse = Inverse[gamma];
  spatialH = coordinateH[[2 ;; 4, 2 ;; 4]];
  waveCoordinate = derivative[[2 ;; 4]];
  velocity = coordinateH[[1, 2 ;; 4]] -
    betaPhi coordinateH[[4, 2 ;; 4]];
  traceShift = gammaInverse.velocity;
  (* Keep the background-shift Lie derivative in both contractions of
     delta K. Its gradient terms cancel in the trace at m=0, including
     the contribution delta(gamma^-1):K0. *)
  shiftGradient = {{0, 0, betaRadialJet}, {0, 0, betaThetaJet}, {0, 0, 0}};
  shiftLie = shiftGradient.gamma + gamma.Transpose[shiftGradient];
  variedShiftLie = shiftGradient.spatialH + spatialH.Transpose[shiftGradient];
  r2BackgroundTraceTerms = rdReduce[rdContract[gammaInverse, variedShiftLie] -
    rdContract[gammaInverse.spatialH.gammaInverse, shiftLie], r2MetricAssumptions];
  r2K = rdReduce[(waveCoordinate.traceShift -
    (derivative[[1]] - betaPhi derivative[[4]]) rdContract[gammaInverse, spatialH]/2 +
    r2BackgroundTraceTerms/2)/nLapse, r2MetricAssumptions];
  physicalSTF = rdTF[spatialH, gamma, gammaInverse];
  gaugeCoordinate = -sigma gammaInverse.physicalSTF.gammaInverse.waveCoordinate;
  r2H = Map[rdReduce[#, r2MetricAssumptions] &, spatialFrame.gaugeCoordinate];
  ClearSystemCache[];
  temp = FileNameJoin[{rdStageDirectory, "r2-writing-" <> ToString[$ProcessID] <> ".mx"}];
  If[Check[DumpSave[temp, {r2FlatConnection, r2NormalRicci, r2K, r2H, r2BackgroundTraceTerms}], $Failed] === $Failed ||
    Check[RenameFile[temp, r2Cache, OverwriteTarget -> True], $Failed] === $Failed,
    Print["Cannot save R2 tensors at ", r2Cache]; Exit[2]]
];

(* Flat separated vacuum Cauchy data for R5. The nearest indicial tests
   (egal_six_field.wl:414-451) use the Lorenz system. Here the R2 Dirac,
   trace and momentum equations eliminate the same raw geometry in a
   different order. Construct the complete mixed columns below, then
   test them with the donor's uneliminated Ricci body. *)

r2RadialVectorDiv[mode_, l2_] := D[mode[[1]], r] + (2 mode[[1]] - l2 mode[[2]])/r;
r2MasterLap[seed_, l2_, shift_] := With[{y = r^shift seed},
  (D[y, {r, 2}] + 2 D[y, r]/r - l2 y/r^2)/r^shift];

(* Flat scalar Helmholtz partial wave, multiplied by r^-2 (polar P)
   or r^-1 (axial C). Reversing the sign of frequency gives incoming. *)
r2RadialWave[ell_, frequency_] := Exp[-frequency r]/r Sum[
  Factorial[ell + j]/(Factorial[j] Factorial[ell - j] (2 frequency r)^j), {j, 0, ell}];

(* For a scalar harmonic r^m Y, p=m+1 is the power of the driven polar
   vector. This is the flat gradient/longitudinal operator applied in
   the split harmonic basis, with physical tangential components. *)
r2PolarShift[ell_, m_, cAmplitude_, uAmplitude_, frequency_] := Module[{l2, tangential},
  l2 = ell (ell + 1);
  tangential = (m + 1) (m + 2) - l2;
  r^(m + 1) LinearSolve[{{m + 3, -l2}, {2, tangential}},
    {3 frequency cAmplitude/2, -2 uAmplitude - frequency cAmplitude/2}]
];
r2PolarWKernel[ell_, m_] := With[{l2 = ell (ell + 1)},
  {r^(m - 1) {m, 1}, r^(m + 1) {l2/3 - ((m + 1) (m + 2) - l2), 2 + (m + 3)/3}}];

(* Each row of data supplies {c,a,vR,vE,vB,P_h,C_h,u,WR,WE,WB}.
   h^TF = -U in flat space; P_h,C_h here are radial entries of h^TF.
   The finite auxiliary endpoint replaces its asymptotic condition.
   Its growing companions and their driven metric response are kept. *)
r2ExteriorData[ell_, frequency_, endpoint_, radialBranch_:"MatchedExterior"] := Module[
  {l2, amplitudes, c, a, v, w, u, f, p, m, growing, wP, growingWeights, regular, matched},
  l2 = ell (ell + 1);
  regular = radialBranch === "Regular";
  matched = radialBranch === "MatchedExterior";
  m = If[regular, ell, -ell - 1];
  If[EvenQ[ell],
    If[ell == 0,
      amplitudes = {clockData, conformalData, shiftData, longitudinalData};
      {a, c} = {clockData, conformalData}/r;
      v = {3 frequency conformalData/4 + shiftData/r^2, 0};
      u = -frequency conformalData (1/r - 1/endpoint);
      wP = -3 frequency^2 conformalData/8 + longitudinalData/r^2;
      w = {wP - r (wP /. r -> endpoint)/endpoint, 0},
      amplitudes = {clockData, conformalData, shiftData, scalarData,
        longitudinalData, angularData, waveData};
      {a, c} = {clockData, conformalData} r^m;
      u = scalarData r^m;
      v = r2PolarShift[ell, m, conformalData, scalarData, frequency] +
        shiftData First[r2PolarWKernel[ell, m]];
      w = 3 frequency scalarData r^(m + 1)/(m + 9) {1, 0} +
        {longitudinalData, angularData}.r2PolarWKernel[ell, m];
      If[matched,
        u -= scalarData endpoint^(m - ell) r^ell;
        v += r2PolarShift[ell, ell, 0, -scalarData endpoint^(m - ell), frequency];
        wP = w - 3 frequency scalarData endpoint^(m - ell) r^(ell + 1)/(ell + 9) {1, 0};
        growing = r2PolarWKernel[ell, ell];
        growingWeights = LinearSolve[Transpose[growing /. r -> endpoint], wP /. r -> endpoint];
        w = wP - growingWeights.growing]];
    f = D[a + c, {r, 2}] + frequency (2 D[v[[1]], r] - 2 r2RadialVectorDiv[v, l2]/3) +
      2 (2 D[w[[1]], r] - 2 r2RadialVectorDiv[w, l2]/3);
    p = Expand[f/frequency^2 + r2MasterLap[f, l2, 2]/frequency^4];
    If[ell >= 2, p += waveData (r2RadialWave[ell, frequency] -
      If[regular, r2RadialWave[ell, -frequency], 0])/r^2];
    {amplitudes, {c, a, v[[1]], v[[2]], 0, p, 0, u, w[[1]], w[[2]], 0}},
    amplitudes = If[ell == 1, {shiftData, longitudinalData}, {shiftData, longitudinalData, waveData}];
    v = shiftData r^m;
    w = longitudinalData (r^m - endpoint^(m - ell) r^ell);
    f = frequency (D[v, r] - v/r) + 2 (D[w, r] - w/r);
    p = Expand[f/frequency^2 + r2MasterLap[f, l2, 1]/frequency^4];
    If[ell >= 2, p += waveData r2RadialWave[ell, frequency]/r];
    {amplitudes, {0, 0, 0, 0, v, 0, p, 0, 0, 0, w}}]
];

(* The unconstrained raw check uses the original connection and Ricci
   assignments (egal_six_field.wl:188-194,31-37), as in rdBuildStage.
   Apply them once per sector to an entire symbolic linear combination. *)
r2FlatRicci[h_, frequency_, connectionOnly_:False] := Block[{gBackground, gInverse, hPerturbation, gPerturbed,
    inversePerturbed, connectionSeries, connectionBackground, connectionVariation, ricciVariation,
    coordinates = {t, r, theta, phi}, firstIndex, secondIndex, eps, components},
  gBackground = DiagonalMatrix[{-1, 1, r^2, r^2 Sin[theta]^2}];
  gInverse = Inverse[gBackground];
  hPerturbation = h Exp[frequency t];
  Scan[rdUseDonor, {"gPerturbed", "inversePerturbed", "connectionSeries",
    "connectionBackground", "connectionVariation"}];
  If[connectionOnly, Return[connectionBackground]];
  components = ConstantArray[0, {4, 4}];
  Do[Block[{firstIndex = i, secondIndex = j},
    rdUseDonor["ricciVariation"];
    components[[i, j]] = components[[j, i]] =
      rdReduce[Expand[ricciVariation Exp[-frequency t]]]], {i, 4}, {j, i, 4}];
  components
];

(* Implement the spherical TT reconstruction from R1. Check the
   uneliminated vacuum Q and each imposed residual equation. *)
r2ExteriorRows[ell_, frequency_, data_, polarTangential_:Automatic, angularBasis_:Automatic] := Module[
  {l2, c, a, vr, ve, vb, p, axial, u, wr, we, wb, y, grad, curl, harmonics,
    b, g, j, tt, shift, w, h, ricci, flatInverse, k},
  {c, a, vr, ve, vb, p, axial, u, wr, we, wb} = data;
  l2 = ell (ell + 1);
  y = LegendreP[ell, Cos[theta]];
  If[angularBasis =!= Automatic, {y, l2} = angularBasis];
  harmonics = r2Harmonics[y, l2];
  grad = harmonics[[2]];
  curl = harmonics[[3]];
  If[polarTangential === Automatic,
    b = If[ell >= 2, (r D[p, r] + 3 p)/l2, 0];
    g = If[ell >= 2, 2 (r D[b, r] + 3 b - p/2)/(l2 - 2), 0],
    {b, g} = polarTangential];
  j = If[ell >= 2, 2 (r D[axial, r] + 3 axial)/(l2 - 2), 0];
  tt = r2Synthesize[harmonics, {p, b, axial, -p/2, g, j}];
  shift = Prepend[(ve grad + vb curl)/r, vr y];
  w = Prepend[(we grad + wb curl)/r, wr y];
  h = Block[{rdNormalToCoordinate = IdentityMatrix[4]},
    rdResidualCoordinates[-a y, rdFlatSpatial.shift, c y rdFlatSpatial + rdFlatSpatial.tt.rdFlatSpatial]];
  ricci = r2FlatRicci[h, frequency];
  flatInverse = Inverse[rdFlatSpatial];
  k = Tr[r2Gradient[shift, r2FlatConnection]] - 3 frequency c y/2;
  {(ricci[[1, 1]] + rdContract[flatInverse, ricci[[2 ;; 4, 2 ;; 4]]])/2, k,
    ricci[[1, 1]] - frequency k,
    ricci[[1, 2 ;; 4]] - (D[u y, #] & /@ rdSpatialCoordinates),
    rdTF[ricci[[2 ;; 4, 2 ;; 4]], rdFlatSpatial, flatInverse] -
      r2Longitudinal[w, rdFlatSpatial, r2FlatConnection],
    r2Divergence[tt, r2FlatConnection]}
];

(* Independent polar Cauchy columns, with the held R1 TT reconstruction. *)
r8PolarColumns[ell_, frequency_, branch_] := Module[{amplitudes, data, tensor},
  {amplitudes, data} = r2ExteriorData[ell, frequency, 1, branch];
  tensor = Block[{p, c, bT, gT, l2 = ell (ell + 1),
      polarSeed = Function[radialArgument, Evaluate[data[[6]] /. r -> radialArgument]]},
    r2Reuse["R1_counts", "p", "gT"];
    {p, bT, gT}];
  {amplitudes, Join[data[[1 ;; 4]], tensor, data[[8 ;; 10]]]}
];

(* Lift a diagonal-block eigenvector through the derived lower triangular
   envelope system. The shape multiplies r^exponent in the scaled fields. *)
r8EnvelopeModes[generator_, blocks_] := Module[{diagonal, start, target, exponent, vector,
    shape, forcing, powers = Range[-1, 1], lifted},
  diagonal = (generator[[#, #]] &) /@ blocks;
  Flatten[Table[
    Table[
      {exponent, vector} = eigenpair;
      shape = ConstantArray[0, {3, 2}];
      shape[[start]] = vector;
      Do[
        forcing = Expand[r Total[Table[generator[[blocks[[target]], blocks[[source]]]].shape[[source]],
          {source, start, target - 1}]]];
        lifted = Table[
          With[{coefficient = Map[Coefficient[#, r, power + 1] &, forcing]},
            If[rdZero[coefficient], {0, 0},
              r^power LinearSolve[(exponent + power) IdentityMatrix[2] - diagonal[[target]],
                coefficient]]], {power, powers}];
        shape[[target]] = Map[Factor, Total[lifted]],
        {target, start + 1, 3}];
      {exponent, Flatten[shape]},
      {eigenpair, SortBy[Transpose[Eigensystem[diagonal[[start]]]], N[First[#], 30] &]}],
    {start, 3}], 1]
];

(* Equilibrate downward only, preserving small determinants as small.
   The 80/110-digit agreement guards the reported precision margin. *)
r8RankWitness[matrix_] := Module[{determinants, raw, scaled, lo, hi, error, floor = 10^-55},
  determinants = Table[
    raw = N[matrix, digits];
    scaled = Map[#/Max[1, Max[Abs[#]]] &, raw];
    scaled = Transpose[Map[#/Max[1, Max[Abs[#]]] &, Transpose[scaled]]];
    Det[scaled], {digits, {80, 110}}];
  {lo, hi} = determinants;
  error = Max[floor, Abs[hi - lo]];
  {Which[Abs[hi] > 10^-45 && Abs[hi] > 10^10 error, True,
     Abs[hi] < 10^-50 && Abs[lo] < 10^-50, False, True, $Failed],
    N[Abs[hi], 8], If[Abs[hi] > 10^-45, N[Log[10, Abs[hi]/error], 5], 0]}
];

(* Keep the W assignments held for the R sections that reuse them. *)
rdSections = <|
  "W1" -> HoldComplete[TimeConstrained[
    rdLoadStage[];

    (* The one-form change of basis is d(varpi) = sin(theta) dr +
       r cos(theta) dtheta, dz = cos(theta) dr - r sin(theta) dtheta. *)
    shiftFrame = {{Sin[theta], Cos[theta]}, {r Cos[theta], -r Sin[theta]}};
    cylindricalShift = {varpiShiftF[r, theta], verticalShiftF[r, theta]};
    frameRules = rdFieldRules[rdShiftHeads, shiftFrame.cylindricalShift];
    curvature = rdCurvature /. frameRules;
    matter = rdMatter /. frameRules;
    labels = {"H", "L", "K", "theta", "phi"};

    checks = Join[{{"W1_frame_determinant", rdZero[Det[shiftFrame] + r]}},
      Table[{"W1_" <> labels[[i]] <> "_curvature_lambda",
        rdZero[curvature[[i]] - (curvature[[i]] /. rdLambda -> 1)]}, {i, 5}],
      Table[{"W1_" <> labels[[i]] <> "_matter_lambda",
        rdZero[matter[[i]] - (matter[[i]] /. rdLambda -> 1)]}, {i, 5}]];
    ClearSystemCache[];

    noShift = rdFieldRules[{varpiShiftF, verticalShiftF}, {0, 0}];
    noDragChange = rdFieldRules[{dragChangeF}, {0}];
    Do[
      AppendTo[checks, {"W1_" <> labels[[i]] <> "_no_b",
        rdZero[{curvature[[i]], matter[[i]]} - ({curvature[[i]], matter[[i]]} /. noShift)]}],
      {i, {1, 2, 5}}];
    Do[
      AppendTo[checks, {"W1_" <> labels[[i]] <> "_no_w",
        rdZero[{curvature[[i]], matter[[i]]} - ({curvature[[i]], matter[[i]]} /. noDragChange)]}],
      {i, {3, 4}}];
    ClearSystemCache[];

    (* Keep the full raw lapse but omit -lambda delta K/N. An exact flat
       witness with c = 1 and lambda = 2 must give -6 in place of zero. *)
    flat = rdFieldRules[Join[{lapseF, radialScaleF, azimuthScaleF, dragF}, rdFields],
      {1, 1, 1, 0, 1, 0, 0, 0, 0}];
    wrongLapse = (rdRawProjections[[2]] - (rdRawProjections[[2]] /. rdLambda -> 0)) /.
      flat /. {r -> 2, theta -> Pi/3, rdLambda -> 2};
    AppendTo[checks, {"CONTROL_W1_missing_lapse_subtraction", rdZero[wrongLapse + 6]}];
    rdFinish["W1", checks];
    , 840, (Print["W1 internal time limit"]; Exit[124])]],

  "W2" -> HoldComplete[TimeConstrained[
    rdLoadStage[];

    (* Dispatcher ruling: omega = Omega = 0, gamma - rho = 2 alpha.
       Keep all radial jets, including fluid and displacement, independent.
       No background Einstein equation, Euler equation or EOS gradient is used. *)
    sphereHeads = Join[{lapseF, radialScaleF, azimuthScaleF, dragF}, rdFields,
      {radialDisplacementF, thetaDisplacementF, numberF, enthalpyF, pressureF,
        soundSquaredF, fluidRotationF}];
    sphereValues = {sphereLapseF[r], sphereScaleF[r], sphereScaleF[r], 0,
      sphereCF[r], sphereAF[r], 0, 0, sphereBF[r], sphereXiF[r], 0,
      sphereNumberF[r], sphereEnthalpyF[r], spherePressureF[r], sphereSoundF[r], 0};
    sphereRules = rdFieldRules[sphereHeads, sphereValues];

    (* stationary_metric_mod.f90:139,152,162-181,188-200.
       v = [q(1,1)+q(2,1), q(1,1)-q(2,1)+2._wp*log(r)+2._wp*log(sn), 2._wp*q(3,1)]
       f = exp(v)
       point%g(1,1) = -f(1)+w*w*f(2)
       point%g(1,4) = -w*f(2)
       point%g(2,2) = f(3); point%g(3,3) = r*r*f(3); point%g(4,4) = f(2)
       point%gi(1,1) = -1._wp/f(1); point%gi(1,4) = -w/f(1)
       point%gi(4,4) = 1._wp/f(2)-w*w/f(1)
       point%gi(2,2) = 1._wp/f(3); point%gi(3,3) = 1._wp/(r*r*f(3))
       point%dgi(:,:,c) = -matmul(point%gi, matmul(point%dg(:,:,c), point%gi))
       Below, the derivatives of these exact products implement the spherical
       specialisation of the df, ddf and dg, ddg product rules. *)
    lapse = sphereLapseF[r];
    scale = sphereScaleF[r];
    sphereAssumptions = r > 0 && 0 < theta < Pi && lapse > 0 && scale > 0;
    sn = Sin[theta];
    q = {Log[lapse] + Log[scale]/2, Log[lapse] - Log[scale]/2, Log[scale]/2, 0};
    v = {q[[1]] + q[[2]], q[[1]] - q[[2]] + 2 Log[r] + 2 Log[sn], 2 q[[3]]};
    (* All log arguments are positive on the regular chart. *)
    f = PowerExpand[Exp /@ v];
    drag = q[[4]];
    g = {{-f[[1]] + drag^2 f[[2]], 0, 0, -drag f[[2]]}, {0, f[[3]], 0, 0},
      {0, 0, r^2 f[[3]], 0}, {-drag f[[2]], 0, 0, f[[2]]}};
    gi = {{-1/f[[1]], 0, 0, -drag/f[[1]]}, {0, 1/f[[3]], 0, 0},
      {0, 0, 1/(r^2 f[[3]]), 0}, {-drag/f[[1]], 0, 0, 1/f[[2]] - drag^2/f[[1]]}};
    coordinates = {t, r, theta, phi};
    dg = Table[D[g, coordinates[[c]]], {c, 4}];
    ddg = Table[D[dg[[k]], coordinates[[l]]], {k, 4}, {l, 4}];
    dgi = Table[-gi.dg[[k]].gi, {k, 4}];

    (* qnm_metric_rows_mod.f90:11-12,44-53,125-141, including column symmetry.
       value = jet(1)
       gradient = [lambda*jet(1), jet(2), jet(3), azimuth*jet(1)]
       hessian(2,2) = jet(4); hessian(2,3) = jet(5); hessian(3,2) = jet(5); hessian(3,3) = jet(6)
       hessian(:,1) = lambda*gradient
       hessian(1,:) = hessian(:,1)
       hessian(2:4,4) = azimuth*gradient(2:4)
       hessian(4,2:4) = hessian(2:4,4)
       dirac_qnm_mod.f90:349-362: the circular potential columns have delta gamma
       = (a+c)/2, delta rho = (a-c)/2, delta alpha = c/2; jet column 2 carries b.
       The potential metric basis at omega = 0 is the corresponding diagonal
       derivative (axisymmetric_fluid_rows_mod.f90:113-128,130-173). *)
    potentialChanges = {(sphereAF[r] + sphereCF[r])/2, (sphereAF[r] - sphereCF[r])/2,
      sphereCF[r]/2};
    scalarH = DiagonalMatrix[{-f[[1]] (potentialChanges[[1]] + potentialChanges[[2]]),
      2 f[[3]] potentialChanges[[3]], 2 r^2 f[[3]] potentialChanges[[3]],
      f[[2]] (potentialChanges[[1]] - potentialChanges[[2]])}];
    pairs = Transpose[{{1, 1, 1, 1, 2, 2, 2, 3, 3, 4}, {1, 2, 3, 4, 2, 3, 4, 3, 4, 4}}];
    scalarJets = Transpose[(jets[scalarH[[Sequence @@ #]]] &) /@ pairs];
    traceJets = scalarJets;
    traceJets[[{1, 2, 4}, 2]] = {sphereBF[r], D[sphereBF[r], r], D[sphereBF[r], {r, 2}]};

    (* dirac_qnm_mod.f90:204 uses lambda=0 and scalar jets, so tr is zero here.
       qnm_metric_rows_mod.f90:55 calls linearized_ricci before Lorenz reduction. *)
    frequency = 0;
    azimuth = 0;
    h = ConstantArray[0, {4, 4}];
    dh = ConstantArray[0, {4, 4, 4}];
    ddh = ConstantArray[0, {4, 4, 4, 4}];
    Do[
      {i, j} = pairs[[column]];
      jet = scalarJets[[All, column]];
      h[[i, j]] = h[[j, i]] = jet[[1]];
      grad = {frequency jet[[1]], jet[[2]], jet[[3]], azimuth jet[[1]]};
      hessian = {{frequency grad[[1]], frequency grad[[2]], frequency grad[[3]], frequency grad[[4]]},
        {frequency grad[[2]], jet[[4]], jet[[5]], azimuth grad[[2]]},
        {frequency grad[[3]], jet[[5]], jet[[6]], azimuth grad[[3]]},
        {frequency grad[[4]], azimuth grad[[2]], azimuth grad[[3]], azimuth grad[[4]]}};
      dh[[All, i, j]] = dh[[All, j, i]] = grad;
      ddh[[All, All, i, j]] = ddh[[All, All, j, i]] = hessian,
      {column, 10}];

    (* Literal linearized_ricci contraction from stationary_metric_mod.f90:498-538.
       Derivative axes lead in these WL arrays. The background-only path passes
       gi and dgi as their changes, then halves change_connection (line 528). *)
    connection = Table[Total[Table[gi[[a, d]]
        (dg[[b, d, c]] + dg[[c, d, b]] - dg[[d, b, c]])/2, {d, 4}]], {a, 4}, {b, 4}, {c, 4}];
    changeGi = -gi.h.gi;
    changeDgi = Table[-dgi[[k]].h.gi - gi.dh[[k]].gi - gi.h.dgi[[k]], {k, 4}];
    change = Table[Total[Table[
        (gi[[a, d]] (dh[[b, d, c]] + dh[[c, d, b]] - dh[[d, b, c]]) +
          changeGi[[a, d]] (dg[[b, d, c]] + dg[[c, d, b]] - dg[[d, b, c]]))/2, {d, 4}]],
      {a, 4}, {b, 4}, {c, 4}];
    changeGradient = Table[Total[Table[
        (dgi[[k, a, d]] (dh[[b, d, c]] + dh[[c, d, b]] - dh[[d, b, c]]) +
          gi[[a, d]] (ddh[[k, b, d, c]] + ddh[[k, c, d, b]] - ddh[[k, d, b, c]]) +
          changeDgi[[k, a, d]] (dg[[b, d, c]] + dg[[c, d, b]] - dg[[d, b, c]]) +
          changeGi[[a, d]] (ddg[[k, b, d, c]] + ddg[[k, c, d, b]] - ddg[[k, d, b, c]]))/2, {d, 4}]],
      {k, 4}, {a, 4}, {b, 4}, {c, 4}];
    w2RicciContraction[connectionChange_, gradient_] := Table[Total[Table[
        gradient[[c, c, a, b]] - gradient[[b, c, a, c]] + Total[Table[
          connectionChange[[c, c, d]] connection[[d, a, b]] +
          connection[[c, c, d]] connectionChange[[d, a, b]] -
          connectionChange[[c, b, d]] connection[[d, a, c]] -
          connection[[c, b, d]] connectionChange[[d, a, c]], {d, 4}]], {c, 4}]], {a, 4}, {b, 4}];
    ricci = Map[rdReduce[#, sphereAssumptions] &, w2RicciContraction[change, changeGradient], {2}];
    background = Map[rdReduce[#, sphereAssumptions] &, w2RicciContraction[connection/2,
        Table[D[connection, coordinates[[k]]], {k, 4}]], {2}];
    ClearSystemCache[];

    (* qnm_metric_rows_mod.f90:56-82. The proof uses ricci, not rows.
       traced(c) = sum(point%gi*change(c,:,:))
       traced_gradient(c,k) = sum(point%dgi(:,:,k)*change(c,:,:)+point%gi*change_gradient(c,:,:,k))
       lorenz = matmul(point%g, traced)
       lorenz_partial(:,k) = matmul(point%dg(:,:,k), traced)+matmul(point%g, traced_gradient(:,k))
       lorenz_gradient(a,b) = 0.5_wp*(lorenz_partial(b,a)+lorenz_partial(a,b))-sum(point%connection(:,a,b)*lorenz)
       rows = ricci-lorenz_gradient
       lowered(:,:,c) = matmul(point%g, change(:,:,c))
       metric_gradient(:,:,c) = lowered(:,c,:)+transpose(lowered(:,c,:))
       The last two lines return a gradient that project_dirac_rows does not use. *)
    traced = Table[rdContract[gi, change[[c]]], {c, 4}];
    tracedGradient = Table[rdContract[dgi[[k]], change[[c]]] + rdContract[gi, changeGradient[[k, c]]],
      {c, 4}, {k, 4}];
    lorenz = g.traced;
    lorenzPartial = Table[dg[[k]].traced + g.tracedGradient[[All, k]], {k, 4}];
    lorenzGradient = Table[(lorenzPartial[[a, b]] + lorenzPartial[[b, a]])/2 - connection[[All, a, b]].lorenz,
      {a, 4}, {b, 4}];
    rows = ricci - lorenzGradient;

    (* dirac_qnm_mod.f90:313-329. Coordinate circular velocity is (1,0,0,0)/N.
       lapse0 = sqrt(-point%g(1,1))
       n = [1._wp/lapse0, 0._wp, 0._wp, 0._wp]
       inv = point%gi(2:4,2:4)
       dn(1) = h(1,1)/(2._wp*lapse0**3)
       dn(2:4) = -matmul(inv, h(2:4,1))/lapse0
       dinv = -matmul(inv, matmul(h(2:4,2:4), inv))
       p(:,1,2) = n*n(1)
       dp(:,1,2) = dn*n(1)
       dp(1,:,2) = dp(1,:,2)+n(1)*dn
       p(:,:,1) = 0.5_wp*p(:,:,2)
       dp(:,:,1) = 0.5_wp*dp(:,:,2)
       p(2:4,2:4,1) = 0.5_wp*inv
       dp(2:4,2:4,1) = 0.5_wp*dinv
       matter = 0.5_wp*(point%e-point%p)*point%g+(point%e+point%p)*spread(point%uc,2,4)*spread(point%uc,1,4) *)
    lapse0 = Simplify[Sqrt[-g[[1, 1]]], sphereAssumptions];
    n = {1/lapse0, 0, 0, 0};
    inv = gi[[2 ;; 4, 2 ;; 4]];
    dn = Join[{h[[1, 1]]/(2 lapse0^3)}, -inv.h[[2 ;; 4, 1]]/lapse0];
    dinv = -inv.h[[2 ;; 4, 2 ;; 4]].inv;
    p = ConstantArray[0, {2, 4, 4}];
    dp = p;
    p[[2, All, 1]] = n n[[1]];
    dp[[2, All, 1]] = dn n[[1]];
    dp[[2, 1, All]] = dp[[2, 1, All]] + n[[1]] dn;
    p[[1]] = p[[2]]/2;
    dp[[1]] = dp[[2]]/2;
    p[[1, 2 ;; 4, 2 ;; 4]] = inv/2;
    dp[[1, 2 ;; 4, 2 ;; 4]] = dinv/2;
    number = sphereNumberF[r];
    enthalpy = sphereEnthalpyF[r];
    pressure = spherePressureF[r];
    energy = number enthalpy - pressure;
    u = n;
    uc = g.u;
    matter = (energy - pressure) g/2 + (energy + pressure) Outer[Times, uc, uc];

    (* Spherical specialised displacement_qnm_mod.f90:1151-1183 and
       axisymmetric_fluid_rows_mod.f90:73-92. The two stress calls are linear:
       scalar columns at lambda=0, displacement at lambda=1 (dirac_qnm_mod.f90:
       200-215). Their projections add using the same background normal. *)
    flow = u.h.u/2;
    rootG = lapse0 scale^(3/2) r^2 sn;
    weight = u[[1]] rootG;
    numberChange = -number (flow + rdContract[gi, h]/2) - D[number weight sphereXiF[r], r]/weight;
    energyChange = enthalpy numberChange;
    pressureChange = sphereSoundF[r] energyChange;
    velocity = {u[[1]] flow, u[[1]] sphereXiF[r], 0, 0};
    (* stationary_metric_mod.f90:466-471, trace_reversed_stress. *)
    duCov = g.velocity + h.u;
    stress = (energyChange + pressureChange) Outer[Times, uc, uc] +
      (energy + pressure) (Outer[Times, duCov, uc] + Outer[Times, uc, duCov]) +
      (energyChange - pressureChange) g/2 + (energy - pressure) h/2;

    (* dirac_qnm_mod.f90:331-335. F90 p(:,:,k) and term(:,:,j) correspond
       to the WL arrays p[[k]] and term[[j]].
       term(:,:,1) = p(:,:,k)*ricci
       term(:,:,2) = -eight_pi*p(:,:,k)*stress
       term(:,:,3) = dp(:,:,k)*background
       term(:,:,4) = -eight_pi*dp(:,:,k)*matter
       projected(k) = sum(term) *)
    projectedCurvature = Table[Total[Flatten[{p[[k]] ricci, dp[[k]] background}]], {k, 2}];
    projectedMatter = Table[Total[Flatten[{-8 Pi p[[k]] stress, -8 Pi dp[[k]] matter}]], {k, 2}];

    (* dirac_qnm_mod.f90:373-376. The jet order is value,r,theta,rr,rtheta,thetatheta.
       log_slope(a) = point%dg(a+1,a+1,2)/point%g(a+1,a+1)
       measure_slope = 0.5_wp*sum(log_slope)-log_slope(1)
       k = ((jets(2,2)+measure_slope*jets(1,2))/point%g(2,2)-1.5_wp*(jets(1,5)/point%g(2,2)))/sqrt(-point%g(1,1)) *)
    logSlope = Table[dg[[2, a + 1, a + 1]]/g[[a + 1, a + 1]], {a, 3}];
    measureSlope = Total[logSlope]/2 - logSlope[[1]];
    landedTrace = ((traceJets[[2, 2]] + measureSlope traceJets[[1, 2]])/g[[2, 2]] -
      3 (traceJets[[1, 5]]/g[[2, 2]])/2)/lapse0;

    designCurvature = rdCurvature /. sphereRules;
    designMatter = rdMatter /. sphereRules;
    checks = {{"W2_spherical_metric", rdZero[{g - (gBackground /. sphereRules), gi - (gInverse /. sphereRules)}]},
      {"W2_spherical_raw_Ricci", rdZero[ricci - (rdRawRicci /. sphereRules /. rdLambda -> 0)]},
      {"W2_spherical_RH", rdZero[{designCurvature[[1]] - projectedCurvature[[1]],
        designMatter[[1]] - projectedMatter[[1]]}]},
      {"W2_spherical_RL", rdZero[{designCurvature[[2]] - projectedCurvature[[2]],
        designMatter[[2]] - projectedMatter[[2]]}]},
      {"W2_spherical_RK", rdZero[designCurvature[[3]] - landedTrace]},
      {"W2_spherical_Rtheta", rdZero[{designCurvature[[4]], designMatter[[4]]}]},
      {"W2_spherical_Rphi", rdZero[{designCurvature[[5]], designMatter[[5]]}]} };
    ClearSystemCache[];

    (* General (r,theta) columns. Test zero frame dragging literally, allowing
       independent fluid rotation off shell. Also print the static-fluid limit
       so a contribution from the rotating matter is distinguishable. *)
    dragOff = rdFieldRules[{dragF}, {0}];
    rotationOff = rdFieldRules[{fluidRotationF}, {0}];
    noW = rdFieldRules[{dragChangeF}, {0}];
    columns = {rdCurvature, rdMatter} /. dragOff;
    labels = {"RH", "RL", "RK", "Rtheta"};
    Do[
      column = columns[[All, j]];
      AppendTo[checks, {"W2_general_" <> labels[[j]] <> "_w", rdZero[column - (column /. noW)]}],
      {j, 4}];
    phiLabels = {"c", "a", "b"};
    phiHeads = {{conformalF}, {lapseChangeF}, rdShiftHeads};
    Do[
      noField = rdFieldRules[phiHeads[[j]], ConstantArray[0, Length[phiHeads[[j]]]]];
      column = columns[[All, 5]] - (columns[[All, 5]] /. noField);
      AppendTo[checks, {"W2_general_Rphi_" <> phiLabels[[j]], rdZero[column]}];
      AppendTo[checks, {"W2_static_matter_Rphi_" <> phiLabels[[j]], rdZero[column /. rotationOff]}],
      {j, 3}];
    ClearSystemCache[];

    (* Independent exact witness for the c column at omega=0, Omega=1/2.
       The point is timelike (1 - g_phiphi Omega^2 = 3/4). *)
    cOnly = rdFieldRules[Join[{lapseF, radialScaleF, azimuthScaleF}, rdFields,
        {radialDisplacementF, thetaDisplacementF, numberF, enthalpyF, pressureF,
          soundSquaredF, fluidRotationF}],
      {1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1/8, 1/3, 1/2}];
    phiWitness = Total[columns[[All, 5]]] /. cOnly /. {r -> 1, theta -> Pi/2, rdLambda -> 1};
    Print["DETAIL W2 Rphi at zero dragging with rotating matter ", InputForm[rdReduce[phiWitness]]];
    AppendTo[checks, {"W2_offshell_Rphi_c_witness", rdZero[phiWitness + 8 Pi]}];

    (* Wrong variant: feed the Lorenz-reduced tensor to the Hamiltonian
       projector. In flat space c=r^2 gives a nonzero difference of 3/2. *)
    wrongHamiltonian = rdContract[p[[1]], rows - ricci] /.
      {sphereLapseF -> (1 &), sphereScaleF -> (1 &), sphereAF -> (0 &), sphereCF -> (#^2 &)};
    AppendTo[checks, {"CONTROL_W2_used_Lorenz_reduced_Ricci", rdZero[wrongHamiltonian - 3/2]}];
    rdFinish["W2", checks];
    , 840, (Print["W2 internal time limit"]; Exit[124])]],

  "W3" -> HoldComplete[TimeConstrained[
    rdLoadStage[];

    (* Use D_r -> kr and D_theta -> kth, with the common Fourier i suppressed.
       Field order (c,a,w,b_theta,b_r) puts the first-order row last. Matter has
       at most first spatial displacement jets and no derivative of a metric field. *)
    jetOrders = {{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}};
    amplitudes = {cHat, aHat, wHat, bThetaHat, bRadialHat};
    fieldJets = Flatten[jets /@ (#[r, theta] & /@ rdFields)];
    w3Principal[order_, expression_] := Module[{weights, substituted},
      weights = (If[Total[#] === order, kr^#[[1]] kth^#[[2]], 0] &) /@ jetOrders;
      substituted = expression /. Thread[fieldJets -> Flatten[Outer[Times, amplitudes, weights]]];
      If[ListQ[substituted], Expand /@ substituted, Expand[substituted]]
    ];

    thetaSymbol = w3Principal[2, rdCurvature[[4]]];
    radialColumn = rdReduce[Coefficient[thetaSymbol, bRadialHat]];
    thetaTraceGradient = w3Principal[2, D[rdTrace, theta]];
    codazziSymbol = -w3Principal[2, rdRawProjections[[4]]/rdLambda] -
      codazziKappa thetaTraceGradient;
    codazziColumn = rdReduce[Coefficient[codazziSymbol, bRadialHat]];
    physicalSolve = Solve[(radialColumn // Together // Numerator) == 0, rdKappa];
    codazziSolve = Solve[(codazziColumn // Together // Numerator) == 0, codazziKappa];
    (* Compare polynomial coefficients in the arbitrary covector, equivalently
       solve on kr kth != 0, then test the resulting cancellation for all k. *)
    physicalExpected = {{rdKappa -> 1/2}};
    codazziExpected = {{codazziKappa -> -1/2}};
    Print["DETAIL W3 kappa in normal Ricci row ", InputForm[physicalSolve],
      "; kappa in Codazzi row ", InputForm[codazziSolve]];
    ClearSystemCache[];

    spatialSymbol = (kr^2 + kth^2/r^2)/rdA;
    symbols = Join[w3Principal[2, rdCurvature[[{1, 2, 5, 4}]] /. First[physicalExpected]],
      {w3Principal[1, rdCurvature[[3]]]}];
    matrix = Table[Coefficient[symbols[[i]], amplitudes[[j]]], {i, 5}, {j, 5}];
    target = DiagonalMatrix[{-spatialSymbol, spatialSymbol/2, rdB spatialSymbol/(2 rdN),
      -spatialSymbol/(2 rdN), kr/(rdN rdA)}];
    target[[5, 4]] = kth/(rdN rdA r^2);
    metricMatter = rdMatter /. rdFieldRules[{radialDisplacementF, thetaDisplacementF}, {0, 0}];
    wrongVariant = codazziColumn /. rdFieldRules[{lapseF, radialScaleF}, {1, 1}] /.
      {codazziKappa -> 2/3, kr -> 1, kth -> 1, r -> 2, theta -> Pi/3};
    (* The last position is a transport row. Its symbol is evaluated where
       kr != 0; a pure angular covector has a zero radial transport coefficient. *)
    rdFinish["W3", {{"W3_kappa_normal_Ricci", physicalSolve === physicalExpected},
      {"W3_kappa_Codazzi", codazziSolve === codazziExpected},
      {"W3_theta_no_second_b_r", rdZero[radialColumn /. First[physicalExpected]]},
      {"W3_trace_no_second_order", rdZero[w3Principal[2, rdCurvature[[3]]]]},
      {"W3_matter_no_metric_principal", rdZero[w3Principal[2, metricMatter]]},
      {"W3_block_triangular", rdZero[matrix - target]},
      {"W3_radial_transport_nonzero", TrueQ[Simplify[matrix[[5, 5]] != 0,
        rdAssumptions && Element[kr, Reals] && kr != 0]]},
      {"CONTROL_W3_Codazzi_kappa_two_thirds", rdZero[wrongVariant + 7/6]}}];
    , 840, (Print["W3 internal time limit"]; Exit[124])]],

  "W4" -> HoldComplete[TimeConstrained[
    rdLoadStageII[];

    (* Design section 3: "E'_ij = [δR_ij − 8π δS_ij − G_ij(δH)]^TF,
       where G is a gauge-gradient subtraction analogous to the Lorenz one".
       W4: "On {k = 0, δH = 0}, the ten linearised Einstein-matter equations
       are equivalent to {stage-I rows, E'} together with δ[n^a Q_ar] = 0,
       and λ δ[n^a Q_ar] is a combination of the imposed rows and their
       first derivatives (contracted Bianchi identity)."
       Section 6 assumes no background field equations unless stated.
       Matter conservation here is δ[∇^a T_ab] = 0. The donor's full variation
       (egal_six_field.wl:721-729) also contains variations multiplying Q0. *)

    (* Variation of det(tilde gamma^ij) = det(f^ij) inside the TF block. *)
    metricChange = rdFreeSpatial;
    conformalInverse = rdScale rdSpatialInverse;
    conformalInverseChange = rdScale (-rdSpatialInverse.metricChange.rdSpatialInverse +
      rdSpatialInverse rdContract[rdSpatialInverse, metricChange]/3);
    detChange = Det[conformalInverse] Tr[Inverse[conformalInverse].conformalInverseChange];
    gaugeDifference = rdTF[metricChange - rdGaugeTF, rdSpatialMetric, rdSpatialInverse] -
      rdTF[metricChange, rdSpatialMetric, rdSpatialInverse];
    gaugeJets = DeleteDuplicates[Flatten[jets /@ rdGaugeAmplitudes]];
    gaugeLinear = rdZero[(gaugeDifference /. Thread[gaugeJets -> testScale gaugeJets]) -
      testScale gaugeDifference] && rdZero[gaugeDifference + rdGaugeTF] &&
      rdZero[gaugeDifference /. Thread[gaugeJets -> 0]];

    (* Reconstruct all ten components from unscaled physical projections. The
       scaled theta row is equivalent at nonzero lambda; the trace row sets k=0. *)
    mixedRows = {rdRadialMomentum, rdLambda rdImposedTheta, rdImposedPhi};
    frameTensor = rdResidualCoordinates[rdImposedLapse, mixedRows,
      rdImposedSpatial + rdSpatialMetric (2 rdImposedHamilton - rdImposedLapse)/3];
    frameSpatial = frameTensor[[2 ;; 4, 2 ;; 4]];
    frameNormalNormal = rdNormal.frameTensor.rdNormal;
    frameHamilton = (frameNormalNormal + rdContract[rdSpatialInverse, frameSpatial])/2;
    frameRoundTrip = rdZero[{frameHamilton - rdImposedHamilton,
      frameNormalNormal - rdImposedLapse, (rdNormal.frameTensor)[[2 ;; 4]] - mixedRows,
      rdTF[frameSpatial, rdSpatialMetric, rdSpatialInverse] - rdImposedSpatial}];
    zeroImposedRows = Join[{rdImposedHamilton -> 0, rdImposedLapse -> 0,
      rdImposedTheta -> 0, rdImposedPhi -> 0}, Thread[Flatten[rdFreeSpatial] -> 0]];
    missingRow = rdZero[(frameTensor /. zeroImposedRows /. rdRadialMomentum -> 0)] &&
      ! rdZero[frameTensor /. zeroImposedRows /. rdRadialMomentum -> 1];
    radialBianchi = rdZero[rdBianchiRadial[[2]] + rdLambda rdRadialMomentum/rdN] &&
      FreeQ[rdBianchiImposed[[2]], HoldPattern[Derivative[i_Integer, j_Integer][_][r, theta]] /; i + j > 1];
    ClearSystemCache[];

    (* Flat spacetime with a uniform static perfect fluid is conserved off shell.
       Its pullback by xi^t = Exp[lambda t]/r is still conserved. The fluid
       displacement, Delta(h u_phi), and Delta(p) all vanish. The metric and Q
       variations are Lie derivatives, since the backgrounds are time independent. *)
    flatMetric = DiagonalMatrix[{-1, 1, r^2, r^2 Sin[theta]^2}];
    flatNormal = {1, 0, 0, 0};
    flatSpatial = flatMetric[[2 ;; 4, 2 ;; 4]];
    flatStress = (energy + pressure) Outer[Times, flatNormal, flatNormal] +
      pressure flatMetric;
    flatQ = -8 Pi (flatStress - flatMetric rdContract[Inverse[flatMetric], flatStress]/2);
    generatorDerivative = {{rdLambda/r, -1/r^2, 0, 0}, {0, 0, 0, 0},
      {0, 0, 0, 0}, {0, 0, 0, 0}};
    h = Transpose[generatorDerivative].flatMetric + flatMetric.generatorDerivative;
    qChange = Transpose[generatorDerivative].flatQ + flatQ.generatorDerivative;
    normalChange = -Inverse[flatMetric].h.flatNormal -
      (flatNormal.h.flatNormal) flatNormal/2;
    normalProjection = flatNormal.qChange + normalChange.flatQ;
    lapseProjection = normalProjection.flatNormal + flatNormal.flatQ.normalChange;
    traceProjection = rdContract[Inverse[flatSpatial], qChange[[2 ;; 4, 2 ;; 4]]];
    kChange = D[r^2 h[[1, 2]], r]/r^2;
    offShellWitness = rdZero[{kChange, h[[2 ;; 4, 2 ;; 4]], lapseProjection, traceProjection,
      normalProjection[[3 ;; 4]], qChange[[2 ;; 4, 2 ;; 4]],
      normalProjection[[2]] - 8 Pi (energy + pressure)/r^2}];
    literalBianchi = offShellWitness && rdZero[rdLambda normalProjection[[2]]];
    (* The spatially constant time reparametrization also has M=0. Its
       projected rows still vanish, but its raw delta Q_tt is nonzero. *)
    timeChange = DiagonalMatrix[{rdLambda, 0, 0, 0}];
    timeMetricChange = Transpose[timeChange].flatMetric + flatMetric.timeChange;
    timeQChange = Transpose[timeChange].flatQ + flatQ.timeChange;
    timeNormalChange = -Inverse[flatMetric].timeMetricChange.flatNormal -
      (flatNormal.timeMetricChange.flatNormal) flatNormal/2;
    timeProjection = flatNormal.timeQChange + timeNormalChange.flatQ;
    timeRowsZero = rdZero[{timeProjection.flatNormal + flatNormal.flatQ.timeNormalChange,
      timeProjection[[2 ;; 4]], timeQChange[[2 ;; 4, 2 ;; 4]], timeMetricChange[[2 ;; 4, 1]]}];
    literalEquivalence = timeRowsZero && rdZero[timeQChange];
    Print["W4_off_shell_radial_amplitude ", InputForm[rdReduce[normalProjection[[2]]]]];
    rdFinish["W4", {{"W4_conformal_determinant", rdZero[detChange]},
      {"W4_gauge_difference_linear", gaugeLinear},
      {"W4_complete_projection_equivalence_on_einstein_background", frameRoundTrip && missingRow},
      {"W4_conserved_off_shell_all_rows_zero", timeRowsZero},
      {"W4_projection_equivalence_without_background_equations", literalEquivalence},
      {"W4_radial_bianchi_on_einstein_background", radialBianchi},
      {"W4_conserved_off_shell_witness", offShellWitness},
      {"W4_radial_bianchi_without_background_equations", literalBianchi},
      {"CONTROL_W4_missing_radial_equation", missingRow}}];
    , 840, (Print["W4 internal time limit"]; Exit[124])]],

  "W5" -> HoldComplete[TimeConstrained[
    rdLoadStageII[];

    (* Design section 3: "E'_ij = [δR_ij − 8π δS_ij − G_ij(δH)]^TF,
       where G is a gauge-gradient subtraction analogous to the Lorenz one".
       W4 asserts that "λ δ[n^a Q_ar] is a combination of the imposed rows and
       their first derivatives (contracted Bianchi identity)". Test that step
       with δ[∇^a T_ab] = 0 and Q0 = 0. Off shell the omitted Q0 terms need not
       vanish (W4). Section 3 replaces the low polar and axial rows by the Dirac
       rows. In the full projected differential equation the remaining low
       projection of E' contributes the corresponding rdBianchiImposed
       divergence, and the low projection of H is imposed. For the local
       principal-symbol claim, test even the stronger E'=0 system. Removing
       finitely many angular harmonics does not remove this local symbol defect. *)
    Print["W5_local_homogeneous_operator div_g(trace_reverse(Q[H,M])) = 0 with Eprime = 0, Q_0 = 0 and delta(div_g T) = 0"];
    ClearSystemCache[];

    (* Normal orthonormal frame, with lambdaNormal = lambda/N and q_phi = 0.
       Take the divergence of the tensor with spatial part G^TF and sole
       nonzero time component Q_{0r} = Q_{r0} = M. *)
    wave = {kr, kth, 0};
    spaceDerivative = I wave;
    normalDerivative = I omegaNormal;
    variables = {gaugeR, gaugeTheta, gaugePhi, momentum};
    gauge = variables[[1 ;; 3]];
    unitRadial = {1, 0, 0};
    spaceMetric = IdentityMatrix[3];
    spacetimeInverse = DiagonalMatrix[{-1, 1, 1, 1}];
    gaugeTF = rdTF[rdSpatialGauge[Outer[Times, spaceDerivative, gauge], spaceMetric, sigma],
      spaceMetric, spaceMetric];
    rawSymbol = Join[{spaceDerivative.(momentum unitRadial)},
      spaceDerivative.gaugeTF - normalDerivative momentum unitRadial];
    symbol = Table[Coefficient[Expand[rawSymbol[[i]]], variables[[j]]], {i, 4}, {j, 4}];
    symbolDeterminant = Factor[Det[symbol]];
    normSquared = wave.wave;
    symbolTarget = Join[{I kr momentum},
      (normSquared gauge + wave (wave.gauge)/3)/(2 sigma) -
        normalDerivative momentum unitRadial];
    determinantCheck = rdZero[symbolDeterminant + I kr normSquared^3/(6 sigma^3)];
    meridionalFailure = rdZero[symbolDeterminant /. kr -> 0] &&
      ! rdZero[wave /. {kr -> 0, kth -> 1}];

    (* Check the order-two H and order-one M coefficients against the staged
       differential operator at a flat spherical point with an orthonormal chart. *)
    phase = Exp[I eps (kr (r - 1) + kth (theta - Pi/2))];
    modeRules = Join[rdFieldRules[{rdHrF, rdHtF, rdHpF, rdMr2F},
        phase variables], rdFieldRules[{lapseF, radialScaleF, azimuthScaleF, dragF}, {1, 1, 1, 0}]];
    flatPoint = {r -> 1, theta -> Pi/2, rdLambda -> eps normalDerivative};
    frozenFromStage = (Coefficient[Expand[#], eps, 2] & /@
        ((rdBianchiGauge /. modeRules) /. flatPoint)) +
      (Coefficient[Expand[#], eps, 1] & /@ ((rdBianchiRadial /. modeRules) /. flatPoint));
    ClearSystemCache[];

    (* Independent flat-vacuum witness: q=(0,kth,0), omegaNormal=Abs[kth].
       The h_{r theta} shear is the sole nonzero perturbation. *)
    rdAssumptions = rdAssumptions && Element[kth, Reals];
    shear = {{0, shearAmplitude, 0}, {shearAmplitude, 0, 0}, {0, 0, 0}};
    witnessH = ArrayFlatten[{{{{0}}, {{0, 0, 0}}}, {ConstantArray[0, {3, 1}], shear}}];
    witnessDerivative = {I Abs[kth], 0, I kth, 0};
    witnessRicci = rdFrozenRicci[witnessH, witnessDerivative, spacetimeInverse];
    witnessGauge = -witnessDerivative[[2 ;; 4]].shear;
    witnessGaugeTF = rdTF[rdSpatialGauge[
        Outer[Times, witnessDerivative[[2 ;; 4]], witnessGauge], spaceMetric, 1], spaceMetric, spaceMetric];
    witnessSpatial = witnessRicci[[2 ;; 4, 2 ;; 4]];
    witnessMomentum = witnessRicci[[1, 2]];
    witnessImposed = {witnessRicci[[1, 1]], Tr[witnessSpatial], Tr[shear],
      witnessRicci[[1, 3 ;; 4]], rdTF[witnessSpatial, spaceMetric, spaceMetric] - witnessGaugeTF};
    witnessVector = Join[witnessGauge, {witnessMomentum}];
    witnessRules = {kr -> 0, omegaNormal -> Abs[kth], sigma -> 1};
    witnessNames = {"symbol_vector", "Qnn", "spatial_trace", "K_trace",
      "Qn_theta_phi", "Eprime", "H_component_match", "M_component_match"};
    witnessResiduals = Join[{(symbol /. witnessRules).witnessVector}, witnessImposed,
      {witnessGauge + {I kth shearAmplitude, 0, 0},
        witnessMomentum + Abs[kth] kth shearAmplitude/2}];

    (* Show the original reduction per conjunct. At real nonzero kth, the
       symbol and Eprime residuals can only contain the factor Abs[kth]^2-kth^2.
       Evaluate the same residuals on both branches kth = +/- waveMagnitude,
       Abs[kth] = waveMagnitude, with waveMagnitude > 0. This leaves polynomials
       and preserves the frequency and every component of the original witness. *)
    MapThread[
      Print["DETAIL W5 witness ", #1, " original zero check ", rdZero[#2],
        " reduced components ", InputForm[rdReduce /@ Flatten[{#2}]]] &,
      {witnessNames, witnessResiduals}];
    signedResiduals = Table[
      witnessResiduals /. {Abs[kth] -> waveMagnitude, kth -> sign waveMagnitude},
      {sign, {-1, 1}}];
    witnessChecks = MapThread[{"W5_witness_" <> #1, rdZero[#2] && rdZero[#3]} &,
      {witnessNames, signedResiduals[[1]], signedResiduals[[2]]}];
    nonzeroWitness = And @@ Table[
      ! rdZero[witnessVector /. {Abs[kth] -> 1, kth -> sign, shearAmplitude -> 1}],
      {sign, {-1, 1}}];
    witnessKernel = And @@ Append[witnessChecks[[All, 2]], nonzeroWitness];
    Print["W5_symbol_determinant ", InputForm[symbolDeterminant]];
    Print["W5_flat_witness_H_M ", InputForm[witnessVector]];
    rdFinish["W5", Join[{{"W5_frozen_system", rdZero[rawSymbol - symbolTarget] &&
        rdZero[frozenFromStage - (rawSymbol /. sigma -> 1)]},
      {"W5_determinant", determinantCheck},
      {"W5_invertible_for_all_nonzero_real_covectors", determinantCheck && ! meridionalFailure}},
      witnessChecks, {{"W5_witness_nonzero", nonzeroWitness},
      {"W5_flat_r_theta_counterexample", witnessKernel},
      {"CONTROL_W5_omit_gauge_subtraction",
        ! rdZero[rdTF[witnessSpatial, spaceMetric, spaceMetric] /. {kth -> 1, shearAmplitude -> 1}]}}]];
    , 1440, (Print["W5 internal time limit"]; Exit[124])]],

  "W6" -> HoldComplete[TimeConstrained[

    (* In the normal orthonormal frame, tensor block means h_0a = 0 and
       tr(h_ij) = 0. Perfect-fluid stress contains no two-derivative contribution
       in h. The transformation from tilde gamma^ij to h_ij is nonsingular. *)
    spatial = IdentityMatrix[3];
    spacetime = DiagonalMatrix[{-1, 1, 1, 1}];
    wave = {kr, kth, 0};
    normSquared = wave.wave;
    derivative = Prepend[I wave, lambdaNormal];
    tensor = {{a, b, c}, {b, d, e}, {c, e, -a - d}};
    perturbation = ArrayFlatten[{{{{0}}, {{0, 0, 0}}}, {ConstantArray[0, {3, 1}], tensor}}];
    raw = rdFrozenRicci[perturbation, derivative, spacetime];
    gauge = -sigma I tensor.wave;
    gaugeTerm = rdSpatialGauge[Outer[Times, I wave, gauge], spatial, sigma];
    block = rdTF[raw[[2 ;; 4, 2 ;; 4]] - gaugeTerm, spatial, spatial];
    characteristic = lambdaNormal^2 + normSquared;
    blockCheck = rdZero[block - characteristic tensor/2];
    ClearSystemCache[];

    (* The Dirac map from the five STF entries onto three components is
       surjective for q != 0. Construct an explicit right inverse and give two
       independent real basis tensors in its kernel. *)
    v = {vR, vTheta, vPhi};
    transverse = spatial - Outer[Times, wave, wave]/normSquared;
    rightInverse = (Outer[Times, v, wave] + Outer[Times, wave, v])/normSquared -
      (v.wave) Outer[Times, wave, wave]/normSquared^2;
    rightInverse -= Tr[rightInverse] transverse/2;
    onto = rdZero[{Tr[rightInverse], rightInverse.wave - v}];
    eTransverse = {-kth, kr, 0};
    ePhi = {0, 0, 1};
    plus = Outer[Times, eTransverse, eTransverse] - normSquared Outer[Times, ePhi, ePhi];
    cross = Outer[Times, eTransverse, ePhi] + Outer[Times, ePhi, eTransverse];
    polarisationBasis = rdZero[{Tr[plus], Tr[cross], plus.wave, cross.wave,
      rdContract[plus, cross], rdContract[plus, plus] - 2 normSquared^2,
      rdContract[cross, cross] - 2 normSquared}];
    ttTensor = pPlus plus + pCross cross;
    ttRules = Thread[{a, b, c, d, e} -> Extract[ttTensor, {{1, 1}, {1, 2}, {1, 3}, {2, 2}, {2, 3}}]];
    ttRaw = raw /. ttRules;
    constraintRows = rdZero[{ttRaw[[1]], Tr[ttRaw[[2 ;; 4, 2 ;; 4]]]}];
    longitudinal = Outer[Times, wave, wave] - normSquared spatial/3;
    longitudinalRules = Thread[{a, b, c, d, e} ->
      Extract[longitudinal, {{1, 1}, {1, 2}, {1, 3}, {2, 2}, {2, 3}}]];
    nullRule = lambdaNormal -> I Sqrt[normSquared];
    rdFinish["W6", {{"W6_wave_block", blockCheck},
      {"W6_dirac_rank_three", onto},
      {"W6_two_null_polarisations", onto && polarisationBasis && rdZero[(block /. ttRules) /. nullRule]},
      {"W6_TT_constraint_rows", constraintRows},
      {"CONTROL_W6_drop_transversality", rdZero[(block /. longitudinalRules) /. nullRule] &&
        rdZero[(gauge /. longitudinalRules) + 2 I sigma normSquared wave/3] &&
        ! rdZero[(gauge /. longitudinalRules) /. {kr -> 1, kth -> 0, sigma -> 1}]}}];
    , 840, (Print["W6 internal time limit"]; Exit[124])]],

  "W7" -> HoldComplete[TimeConstrained[
    rdLoadStage[];

    (* At zero spin a spherical meridional displacement changes no product
       u_i u_j at first order. S_ij is therefore a scalar times gamma_ij, and
       both terms of its variation are pure trace for the spherical stage-I h. *)
    sphereRules = Join[rdFieldRules[{lapseF, radialScaleF, azimuthScaleF, dragF},
        {sphereLapse[r], sphereScale[r], sphereScale[r], 0}],
      rdFieldRules[rdFields, {sphereC[r], sphereA[r], 0, 0, sphereBR[r]}]];
    sphereSpatial = rdSpatialMetric /. sphereRules;
    sphereInverse = Inverse[sphereSpatial];
    sphereR = Map[rdReduce, rdRawRicci[[2 ;; 4, 2 ;; 4]] /. sphereRules, {2}];
    sphereMatter = (deltaEnergy[r] - deltaPressure[r]) sphereSpatial/2 +
      (energy[r] - pressure[r]) sphereC[r] sphereSpatial/2;
    sphereSource = rdTF[sphereR - 8 Pi sphereMatter, sphereSpatial, sphereInverse];
    orthonormalScale = DiagonalMatrix[{1, 1/r, 1/(r Sin[theta])}];
    orthonormalSource = orthonormalScale.sphereSource.orthonormalScale;
    sphericalBasis = DiagonalMatrix[{2/3, -1/3, -1/3}];
    radialSource = rdReduce[3 orthonormalSource[[1, 1]]/2];
    zeroHighSource = rdZero[{orthonormalSource - radialSource sphericalBasis, D[radialSource, theta]}];
    ClearSystemCache[];

    (* Coordinate components of the flat conformal inverse perturbation.
       X^phi_10 = -csc(theta) D_theta P_1(cos(theta)) = 1. *)
    axialFactor = rdReduce[-D[LegendreP[1, Cos[theta]], theta]/Sin[theta]];
    polar = polarAmplitude[r] (DiagonalMatrix[{1, 0, 0}] - Inverse[rdFlatSpatial]/3);
    axial = axialAmplitude[r] axialFactor {{0, 0, 1}, {0, 0, 0}, {1, 0, 0}};
    flatRules = rdFieldRules[{lapseF, radialScaleF, azimuthScaleF, dragF}, {1, 1, 1, 0}];
    flatConnection = connectionBackground[[2 ;; 4, 2 ;; 4, 2 ;; 4]] /. flatRules;
    tensor = polar + axial;
    divergence = Table[rdReduce[Sum[
        D[tensor[[i, j]], rdSpatialCoordinates[[j]]] +
        Sum[flatConnection[[i, j, k]] tensor[[k, j]] +
          flatConnection[[j, j, k]] tensor[[i, k]], {k, 3}], {j, 3}]], {i, 3}];
    firstIntegrals = {2 D[r^3 polarAmplitude[r], r]/(3 r^3), 0,
      D[r^4 axialAmplitude[r], r]/r^4};
    singularRules = {polarAmplitude -> Function[{rad}, polarConstant/rad^3],
      axialAmplitude -> Function[{rad}, axialConstant/rad^4]};
    (* For an upper-index r-phi component the physical component has the
       additional factor r sin(theta). Both nonzero branches scale as r^-3. *)
    orthonormalTensor = Inverse[orthonormalScale].tensor.Inverse[orthonormalScale];
    branchPowers = rdZero[(r^3 orthonormalTensor /. singularRules) -
      (polarConstant sphericalBasis + axialConstant Sin[theta] {{0, 0, 1}, {0, 0, 0}, {1, 0, 0}})];
    boundedOnlyAtZero = TrueQ[Resolve[
      ForAll[{p0, a0}, Implies[2 p0^2/3 + 2 a0^2 == 0, p0 == 0 && a0 == 0]], Reals]];
    regularGauge = rdZero[divergence - firstIntegrals] && branchPowers && boundedOnlyAtZero;
    ClearSystemCache[];

    (* On the regular spherical trial the retained tensor RHS vanishes; the
       stage-II elimination at an invertible tensor block has zero feedback.
       The first-order root formula requires a simple, isolated stage-I root. *)
    removedLowSource = orthonormalSource - radialSource sphericalBasis;
    tensorRHS = Extract[removedLowSource, {{1, 1}, {1, 2}, {1, 3}, {2, 2}, {2, 3}}];
    feedback = Array[response, {2, 5}].tensorRHS;
    rootCorrection = -{leftR, leftTheta}.feedback/rootSlope;
    rdFinish["W7", {{"W7_spherical_matter_trace", rdZero[rdTF[sphereMatter, sphereSpatial, sphereInverse]]},
      {"W7_zero_l_ge_2_source", zeroHighSource},
      {"W7_polar_and_axial_first_integrals", rdZero[divergence - firstIntegrals]},
      {"W7_only_regular_solution_zero", regularGauge},
      {"W7_zero_feedback_and_first_order_shift", regularGauge && rdZero[{feedback, rootCorrection}]},
      {"CONTROL_W7_singular_branches", rdZero[divergence /. singularRules] &&
        Limit[(orthonormalTensor[[1, 1]] /. singularRules /. polarConstant -> 1), r -> 0,
          Direction -> "FromAbove"] === Infinity &&
        Limit[(orthonormalTensor[[1, 3]] /. singularRules /. {axialConstant -> 1, theta -> Pi/2}),
          r -> 0, Direction -> "FromAbove"] === Infinity}}];
    , 840, (Print["W7 internal time limit"]; Exit[124])]],

  "W8" -> HoldComplete[TimeConstrained[
    rdAssumptions = -1 < mu < 1;

    (* The polar rr coefficient has scalar angular dependence P_l(mu).
       The axial r-phi coefficient has angular dependence P_l'(mu) in
       coordinates and Sqrt[1-mu^2] P_l'(mu) in the orthonormal frame.
       For every regular harmonic y=P_l use L[y]=-l(l+1)y. *)
    weight = 1 - mu^2;
    y = harmonic[mu];
    low = {LegendreP[0, mu], LegendreP[1, mu]};
    eigenvalues = {0, 2};
    ly = D[weight D[y, mu], mu];
    greenForms = Table[weight (low[[i]] D[y, mu] - D[low[[i]], mu] y), {i, 2}];
    greenCheck = rdZero[Table[low[[i]] ly + eigenvalues[[i]] low[[i]] y -
      D[greenForms[[i]], mu], {i, 2}]];
    boundaryCheck = rdZero[{greenForms /. mu -> 1, greenForms /. mu -> -1}];
    axialCheck = rdZero[weight D[low[[2]], mu] D[y, mu] - 2 mu y - D[weight y, mu]];
    axialBoundary = rdZero[{weight y /. mu -> 1, weight y /. mu -> -1}];
    distinct = TrueQ[Resolve[ForAll[{ell}, Implies[ell >= 2, ell (ell + 1) > 2]], Reals]];
    lowNorms = {Integrate[low[[1]]^2, {mu, -1, 1}],
      Integrate[weight D[low[[2]], mu]^2, {mu, -1, 1}]};
    ClearSystemCache[];

    normal = {Sqrt[weight], 0, mu};
    screenTheta = {mu, 0, -Sqrt[weight]};
    screenPhi = {0, 1, 0};
    nativeRho = {1, 0, 0};
    spherical = a (Outer[Times, normal, normal] - IdentityMatrix[3]/3);
    axialLow = Sqrt[weight] (Outer[Times, normal, screenPhi] + Outer[Times, screenPhi, normal]);
    oppositeSectors = rdZero[{normal.axialLow.normal, normal.spherical.screenPhi}];
    sphericalTT = rdScreenTT[spherical, normal];
    axialTT = rdScreenTT[axialLow, normal];
    (* The m=0 spin-two l=2 trace-free Hessian has a screen plus component
       proportional to (1-mu^2) P_2''. Keep the explicit multiplication at the
       end of the line so the file reader includes the tensor in the assignment
       (see egal_six_field.wl:1182-1196 for the parser discriminator). *)
    quadrupole = weight D[LegendreP[2, mu], {mu, 2}] *
      (Outer[Times, screenTheta, screenTheta] - Outer[Times, screenPhi, screenPhi]);
    quadrupoleDifference = rdScreenTT[quadrupole, normal] - quadrupole;
    quadrupoleTrace = Tr[quadrupole];
    quadrupoleTransversality = quadrupole.normal;
    Print["DETAIL W8 quadrupole projected difference ", InputForm[rdReduce[quadrupoleDifference]]];
    Print["DETAIL W8 quadrupole trace ", InputForm[rdReduce[quadrupoleTrace]]];
    Print["DETAIL W8 quadrupole transversality ", InputForm[rdReduce[quadrupoleTransversality]]];
    falseTT = rdSpinTwo[spherical, nativeRho, screenPhi];
    rdFinish["W8", {{"W8_polar_and_axial_projection_selectivity",
        greenCheck && boundaryCheck && axialCheck && axialBoundary && distinct &&
        oppositeSectors && rdZero[lowNorms - {2, 4/3}]},
      {"W8_spherical_and_low_axial_TT_zero", rdZero[{sphericalTT, axialTT}]},
      {"W8_quadrupole_TT_retained", Dimensions[quadrupole] === {3, 3} &&
        rdZero[{quadrupoleTrace, quadrupoleTransversality, quadrupoleDifference}] &&
        ! rdZero[quadrupole /. mu -> 0]},
      {"CONTROL_W8_native_helicities_as_TT",
        rdZero[falseTT - {a weight/4, a weight/4}] && ! rdZero[falseTT /. {mu -> 0, a -> 1}]}}];
    , 840, (Print["W8 internal time limit"]; Exit[124])]],

  "W9" -> HoldComplete[TimeConstrained[

    (* Re[A exp(i omega (t-rStar))]/r: the cycle average in the Isaacson
       stress tensor supplies a factor 1/2. Work in the far-zone orthonormal
       screen; the derivative is at fixed r and theta. *)
    screenPlus = DiagonalMatrix[{1, -1, 0}];
    screenCross = {{0, 1, 0}, {1, 0, 0}, {0, 0, 0}};
    amplitude = (plusR + I plusI) screenPlus + (crossR + I crossI) screenCross;
    realDerivative = omega ComplexExpand[Re[I Exp[I phaseAngle] amplitude]]/radius;
    derivativeSquare = rdContract[realDerivative, realDerivative];
    averagedSquare = Integrate[Expand[derivativeSquare], {phaseAngle, 0, 2 Pi}]/(2 Pi);
    amplitudeNorm = ComplexExpand[rdContract[amplitude, Conjugate[amplitude]]];
    fluxDensity = radius^2 averagedSquare/(32 Pi);
    fluxCheck = rdZero[fluxDensity - omega^2 amplitudeNorm/(64 Pi)];
    ClearSystemCache[];

    (* outgoing_factor / outgoing_phase_argument, qnm_tensor_grid_mod.f90:158-170. *)
    compactRadius = rE compactS/(1 - compactS);
    tortoise = compactRadius - 2 mass Log[1 - compactS];
    chi = (1 - compactS) Exp[-I omega tortoise];
    farAmplitudeFactor = Limit[rdReduce[compactRadius chi Exp[I omega tortoise]], compactS -> 1,
      Direction -> "FromBelow"];
    helicities = rdSpinTwo[amplitude, {1, 0, 0}, {0, 1, 0}];
    helicityNorm = ComplexExpand[helicities.Conjugate[helicities]];
    (* The coefficients above can be amplitudes at the endpoint before chi;
       A = rE times their dimensionless tensor, and dOmega = 2 Pi dmu. *)
    helicityFlux = omega^2 rE^2 helicityNorm/(16 Pi);
    helicityCheck = rdZero[{amplitudeNorm - 4 helicityNorm,
      rE^2 fluxDensity - helicityFlux}];
    Print["W9_flux_helicities ", InputForm[HoldForm[
      PInfinity == omega^2 rE^2/(16 Pi) Integrate[Abs[uPP[mu]]^2 + Abs[uMM[mu]]^2, solidAngle]]]];
    ClearSystemCache[];

    (* displacement_qnm_mod.f90:283-290 uses beta = n u^t sqrt(-g), so the
       Euler work has the physical fluid normalization. dirac_qnm_mod.f90:
       269-295 adds the lambda=1 shift response to G. Take M = G + M_beta
       in this work normalization. C=1 follows when the reduced conservative
       pencil is the physical action Hessian, or equivalently its residual
       supplies the physical quadratic work. The rotating pencil's action
       identification is additional to its eigenvalue equation and is not
       established by this calculation. *)
    modalInertia = gramNorm + shiftNorm;
    modalStiffness = stiffnessNorm;
    modalCoordinate = Cos[omega0 t];
    modalVelocity = D[modalCoordinate, t];
    lagrangian = (modalInertia velocity^2 - modalStiffness coordinate^2)/2;
    noetherEnergy = (velocity D[lagrangian, velocity] - lagrangian) /.
      {velocity -> modalVelocity, coordinate -> modalCoordinate, modalStiffness -> omega0^2 modalInertia};
    energyCheck = rdZero[2 noetherEnergy - omega0^2 modalInertia];
    Print["W9_C 1 (physical work normalization)"];
    ClearSystemCache[];

    (* First-order feedback on an isolated real conservative mode. The
       imaginary feedback does cycle-averaged outgoing work P = omega0 Im[F]/2
       for a peak real displacement when the outgoing TT flux is the sole
       energy loss. For exp(i (omega0 + deltaOmega)t), canonical energy
       decays at twice the amplitude rate. *)
    feedbackForce = -feedbackR Cos[omega0 t] + feedbackI Sin[omega0 t];
    meanLoss = -Integrate[Expand[(modalVelocity feedbackForce) /. omega0 t -> phaseAngle],
      {phaseAngle, 0, 2 Pi}]/(2 Pi);
    firstOrderRow = Coefficient[Expand[omega0^2 modalInertia -
      (omega0 + eps deltaOmega)^2 modalInertia + eps (feedbackR + I feedbackI)], eps];
    rootShift = deltaOmega /. First[Solve[firstOrderRow == 0, deltaOmega]];
    omegaShiftImaginary = ComplexExpand[Im[rootShift]];
    energyBalanceCheck = rdZero[{firstOrderRow /. deltaOmega -> rootShift,
      meanLoss - omega0 feedbackI/2,
      omegaShiftImaginary - meanLoss/(2 noetherEnergy)}];
    dampedEnvelope = Expand[(I (omega0 + shiftReal + I shiftImaginary) -
      I (omega0 + shiftReal - I shiftImaginary)) t];
    dampingSign = rdZero[dampedEnvelope + 2 shiftImaginary t];
    wrongFlux = omega^2 amplitudeNorm/(32 Pi);
    unitPlus = {plusR -> 1, plusI -> 0, crossR -> 0, crossI -> 0, omega -> 1};
    rdFinish["W9", {{"W9_isaacson_real_strain_flux", fluxCheck},
      {"W9_outgoing_chi", rdZero[farAmplitudeFactor - rE]},
      {"W9_helicity_flux", helicityCheck},
      {"W9_C_in_physical_work_normalization", energyCheck},
      {"W9_first_order_flux_over_two_energy", energyBalanceCheck && dampingSign},
      {"CONTROL_W9_double_isaacson_flux",
        rdZero[(wrongFlux - 2 fluxDensity) /. unitPlus] && ! rdZero[(wrongFlux - fluxDensity) /. unitPlus]}}];
    , 840, (Print["W9 internal time limit"]; Exit[124])]],

  "W10" -> HoldComplete[TimeConstrained[

    (* Freeze the metric at a regular point. The actual spatial metric is
       DiagonalMatrix[{rdA, r^2 rdA, rdB}] (stationary_metric_mod.f90:174-181).
       Write its entries as independent positive symbols and det(f) as a positive
       scalar. This proves the result for every regular donor point at each of the
       probed axis ratios, with no expansion in spin. Axis coordinate singularities
       use a regular frame. Flat connection terms are of lower differential order. *)
    cov = DiagonalMatrix[{gRadial, gTheta, gPhi}];
    inv = Inverse[cov];
    metricAssumptions = gRadial > 0 && gTheta > 0 && gPhi > 0 && flatDet > 0;
    covector = {kr, kth, kphi};
    generator = {xiR, xiTheta, xiPhi};
    covChange = Outer[Times, covector, cov.generator] + Outer[Times, cov.generator, covector];
    detRatio = Expand[D[Det[cov + eps covChange], eps] /. eps -> 0]/Det[cov];

    (* Differentiate (det(gamma)/det(f))^(1/3) gamma^-1, keeping f fixed. *)
    conformalScale = (Det[cov]/flatDet)^(1/3);
    tilde = conformalScale inv;
    tildeChange = conformalScale (-inv.covChange.inv + inv detRatio/3);
    matrix = Table[Coefficient[Expand[(tildeChange.covector)[[i]]], generator[[j]]], {i, 3}, {j, 3}];
    raised = tilde.covector;
    normSquared = covector.raised;
    target = -normSquared IdentityMatrix[3] - Outer[Times, raised, covector]/3;
    determinant = Factor[Det[matrix]];
    (* Prove positivity over the reals after clearing positive denominators.
       The cube-root factor is positive because its argument is positive. *)
    diagonal = {gRadial, gTheta, gPhi};
    normNumerator = kr^2 gTheta gPhi + kth^2 gRadial gPhi + kphi^2 gRadial gTheta;
    positiveScaleArgument = TrueQ[Simplify[Det[cov]/flatDet > 0, metricAssumptions]];
    (* Each product is nonnegative and vanishes exactly when its square
       vanishes. At least one summand is strictly positive. *)
    positiveProduct = TrueQ[Resolve[ForAll[{u, weightU},
      Implies[u >= 0 && weightU > 0, weightU u >= 0 && Equivalent[weightU u == 0, u == 0]]],
      Reals]];
    positiveSum = TrueQ[Resolve[ForAll[{u, v, w},
      Implies[u > 0 && v >= 0 && w >= 0, u + v + w > 0]], Reals]];
    positiveNorm = positiveScaleArgument && positiveProduct && positiveSum &&
      rdZero[normSquared Det[cov] - conformalScale normNumerator];
    ClearSystemCache[];

    (* Incorrect determinant weight 1 instead of 1/3 kills the symbol on tilde.k. *)
    wrongChange = conformalScale (-inv.covChange.inv + inv detRatio);
    wrongMatrix = Table[Coefficient[Expand[(wrongChange.covector)[[i]]], generator[[j]]], {i, 3}, {j, 3}];
    sample = Join[Thread[diagonal -> {1, 1, 1}], {flatDet -> 1},
      Thread[covector -> {1, 2, 3}]];
    rdFinish["W10", {{"W10_symbol", rdZero[matrix - target]},
      {"W10_determinant", rdZero[determinant + 4 normSquared^3/3]},
      {"W10_positive_covector_norm", positiveNorm},
      {"W10_condition_on_meridional_covectors",
        rdZero[(determinant + 4 normSquared^3/3) /. kphi -> 0] &&
        positiveNorm},
      {"CONTROL_W10_wrong_determinant_weight",
        rdZero[wrongMatrix.raised] && rdZero[Det[wrongMatrix]] &&
        (raised /. sample) === {1, 2, 3} && MatrixRank[wrongMatrix /. sample] === 2}}];
    , 840, (Print["W10 internal time limit"]; Exit[124])]],

  "R1" -> HoldComplete[TimeConstrained[
    r2LoadStage[];

    (* The Legendre equation and its first two derivatives suffice for
       the general harmonic identities, without sampling high ell. *)
    angular = y[theta];
    angularEquation = -Cot[theta] D[angular, theta] - l2 angular;
    angularJets = Table[Derivative[j][y][theta] -> D[angularEquation, {theta, j - 2}], {j, 2, 4}];
    radial = {aa[r], bb[r], cc[r], ff[r], gg[r], jj[r]};
    harmonics = r2Harmonics[angular, l2];
    gradient = harmonics[[2]];
    curlGradient = harmonics[[3]];
    tensor = r2Synthesize[harmonics, radial];
    {ampA, ampB, ampC, ampF, ampG, ampJ} = radial;
    hR = D[ampA, r] + (2 ampA - 2 ampF - l2 ampB)/r;
    hE = D[ampB, r] + (3 ampB + ampF - (l2 - 2) ampG/2)/r;
    hB = D[ampC, r] + (3 ampC - (l2 - 2) ampJ/2)/r;
    diracDifference = r2Divergence[tensor, r2FlatConnection] -
      Prepend[(hE gradient + hB curlGradient)/r, hR angular];
    diracCheck = rdZero[diracDifference //. angularJets];
    unitAxialCurl = D[Sin[theta]^2 curlGradient[[2]], theta]/Sin[theta];
    curlCheck = rdZero[(unitAxialCurl - l2 angular) //. angularJets];
    ClearSystemCache[];

    p = polarSeed[r];
    c = axialSeed[r];
    bT = (r D[p, r] + 3 p)/l2;
    gT = 2 (r D[bT, r] + 3 bT - p/2)/(l2 - 2);
    jT = 2 (r D[c, r] + 3 c)/(l2 - 2);
    ttRules = Thread[radial -> {p, bT, c, -p/2, gT, jT}];
    ttRows = {hR, hE, hB} /. Thread[Join[D[radial, r], radial] ->
      Join[D[ttRules[[All, 2]], r], ttRules[[All, 2]]]];
    tt = r2Synthesize[harmonics, ttRules[[All, 2]]];
    flatInverse = Inverse[rdFlatSpatial];
    potential = phiSeed[r] angular;
    hessian = r2Hessian[potential, r2FlatConnection];
    laplacian = rdContract[flatInverse, hessian];
    scalarPiece = flatInverse laplacian - flatInverse.hessian.flatInverse;
    u = tt + scalarPiece;
    ttCheck = diracCheck && rdZero[{ttRows, rdContract[rdFlatSpatial, tt]} //. angularJets];
    recoveryCheck = rdZero[{rdContract[rdFlatSpatial, u] - 2 laplacian,
      r2Divergence[scalarPiece, r2FlatConnection],
      u[[1, 1]] - (p + 2 D[phiSeed[r], r]/r - l2 phiSeed[r]/r^2) angular} //. angularJets];
    ClearSystemCache[];

    ortho = DiagonalMatrix[{1, r, r Sin[theta]}];
    conformal = DiagonalMatrix[{dScale, dScale, eScale}];
    base = ortho.r2Synthesize[harmonics, {ampA, ampB, ampC, 0, ampG, ampJ}].ortho;
    eliminated = -(dScale ampA angular + (dScale - eScale) base[[2, 2]])/(dScale + eScale);
    determinant = rdContract[conformal, base + DiagonalMatrix[{0, eliminated, eliminated}]];
    wrongDet = rdContract[conformal, base - DiagonalMatrix[{0, ampA angular/2, ampA angular/2}]];
    laplaceCoefficient = Tr[conformal] r2Eye - conformal;
    phiContraction = rdContract[conformal, ortho.u.ortho];
    determinantEquation = rdContract[conformal, ortho.tt.ortho] +
      rdContract[laplaceCoefficient, Inverse[ortho].hessian.Inverse[ortho]];
    determinantCheck = rdZero[{determinant, phiContraction - determinantEquation} //. angularJets] &&
      TrueQ[Simplify[And @@ Thread[Diagonal[laplaceCoefficient] > 0], dScale > 0 && eScale > 0]];
    wrongTrace = ((wrongDet /. {dScale -> 2, eScale -> 1, aa[r] -> 0, gg[r] -> 1,
      l2 -> 6} /. Table[Derivative[j][y][theta] -> D[LegendreP[2, Cos[theta]], {theta, j}],
        {j, 1, 2}]) /. y[theta] -> LegendreP[2, Cos[theta]]) /. theta -> Pi/2;
    ClearSystemCache[];

    (* Check actual radial symbol determinants on the four harmonically
       allowed row/column sets. The angular harmonics decide which sets
       are present; angular derivative terms have lower radial order. *)
    modes = Table[r2Harmonics[LegendreP[ell, Cos[theta]], ell (ell + 1)], {ell, 0, 3}];
    families = Table[! rdZero[modes[[ell + 1, j]]], {ell, 0, 3}, {j, 5}];
    variableSets = {{cMode, aMode, vR, tRR, uMode, wR}, {vP, tRP, wP},
      {cMode, aMode, vR, vT, tRR, tRT, tTT, uMode, wR, wT}, {vP, tRP, tTP, wP}};
    rowSets = {{r2Hamilton, r2Lapse, r2K, r2MomentumRows[[1]], r2H[[1]], r2SpatialRows[[1, 1]]},
      {r2MomentumRows[[3]], r2H[[3]], r2SpatialRows[[1, 3]]},
      {r2Hamilton, r2Lapse, r2K, r2MomentumRows[[1]], r2MomentumRows[[2]], r2H[[1]], r2H[[2]],
        r2SpatialRows[[1, 1]], r2SpatialRows[[1, 2]], r2SpatialRows[[2, 2]]},
      {r2MomentumRows[[3]], r2H[[3]], r2SpatialRows[[1, 3]], r2SpatialRows[[2, 3]]}};
    rowSets[[1]] = rowSets[[1]] /. tTT -> -tRR/2;
    orders = MapThread[Function[{rows, vars},
      Exponent[Expand[Det[Outer[Coefficient, Expand[rows /. {kth -> 0, sigma -> 1}], vars]]], kr]],
      {rowSets, variableSets}];
    Print["DETAIL R1 radial determinant degrees ", InputForm[orders]];
    (* The record splits the radial order equally between the two ends. *)
    sectorCounts = Transpose[{Length /@ rowSets, Length /@ variableSets, orders/2}];
    expectedCounts = {{6, 6, 4}, {3, 3, 2}, {10, 10, 7}, {4, 4, 3}};
    MapThread[Print["DETAIL R1 ", #1, " rows/columns/conditions per end ",
      InputForm[#2], " expected ", InputForm[#3]] &,
      {{"polar ell=0", "axial ell=1", "polar ell=2", "axial ell=3"}, sectorCounts, expectedCounts}];
    rdFinish["R1", {{"R1_Dirac_rows_and_axial_curl", diracCheck && curlCheck},
      {"R1_arbitrary_TT_seeds", ttCheck}, {"R1_scalar_trace_and_radial_potential", recoveryCheck},
      {"R1_pointwise_determinant", determinantCheck},
      {"R1_harmonics_and_counts", families === {{True, False, False, False, False},
        {True, True, True, False, False}, {True, True, True, True, True}, {True, True, True, True, True}} &&
        sectorCounts === expectedCounts && orders === {8, 4, 14, 6}},
      {"CONTROL_R1_keep_dipole_axial_tensor", rdZero[modes[[2, 5]]] && ! rdZero[modes[[4, 5]]]},
      {"CONTROL_R1_spherical_trace_on_anisotropic_donor", rdZero[wrongTrace - 3/2] && ! rdZero[wrongTrace]}}],
    780, (Print["R1 internal time limit"]; Exit[124])]],

  "R2" -> HoldComplete[TimeConstrained[
    r2LoadStage[];
    wave = r2Wave;
    normSquared = r2K2;
    spatial = r2Eye;
    transverse = spatial - Outer[Times, wave, wave]/normSquared;
    triangular = rdZero[{r2BackgroundTraceTerms, r2H + I sigma r2STF.wave,
      r2Hamilton - normSquared cMode + wave.r2STF.wave/2,
      r2K - I wave.r2Shift + 3 sNormal cMode/2,
      r2Lapse + normSquared aMode/2,
      2 transverse.r2Momenta - normSquared transverse.r2Shift - I sNormal transverse.r2STF.wave,
      rdScreenTT[r2E, wave/Sqrt[normSquared]] -
        (sNormal^2 + normSquared) rdScreenTT[r2STF, wave/Sqrt[normSquared]]/2}];
    ClearSystemCache[];

    (* The W6 right inverse and polarisation norms prove the generic rank
       for every real nonzero k, including the axes. *)
    r2Reuse["W6_two_null_polarisations.wls", "v", "polarisationBasis"];
    divergenceL = normSquared spatial + Outer[Times, wave, wave]/3;
    injective = rdZero[{Det[divergenceL] - 4 normSquared^3/3,
      wave.(I wave uMode) - I normSquared uMode}];
    auxiliary = {wR, wT, wP};
    longitudinal = r2E - r2SpatialRows;
    injective = injective && rdZero[I wave.longitudinal + divergenceL.auxiliary];
    projectedRows = Join[r2H, {r2Hamilton, r2K, r2Lapse}, transverse.r2Momenta];
    allRows = Join[r2H, {r2Hamilton, r2K, r2Lapse}, r2MomentumRows, Flatten[r2SpatialRows]];
    variables = Join[r2MetricVariables, r2AuxVariables];
    constraintMatrix = Outer[Coefficient, Expand[projectedRows /. sigma -> 1], r2MetricVariables];
    fullMatrix = Outer[Coefficient, Expand[allRows /. sigma -> 1], variables];
    directions = {{1, 0}, {0, 1}, {3, 4}};
    staticRules = (Join[Thread[{kr, kth} -> #], {sNormal -> 0}] &) /@ directions;
    offConeRules = (Join[#, {sNormal -> 1}] &) /@ (DeleteCases[#, sNormal -> _] & /@ staticRules);
    coneRules = Flatten[Table[Join[Thread[{kr, kth} -> q], {sNormal -> sign I Sqrt[q.q]}],
      {q, directions}, {sign, {-1, 1}}], 1];
    constraintRanks = MatrixRank[constraintMatrix /. #] & /@ Join[staticRules, coneRules];
    coneRanks = MatrixRank[fullMatrix /. #] & /@ coneRules;
    offConeRanks = MatrixRank[fullMatrix /. #] & /@ Join[staticRules, offConeRules];
    polarisations = ({0, 0, 0, 0, 0, #[[1, 1]], #[[1, 2]], #[[1, 3]],
      #[[2, 2]], #[[2, 3]], 0, 0, 0, 0} &) /@ {plus, cross};
    nullBasis = polarisationBasis && And @@ Flatten[Table[
      rdZero[(fullMatrix.basis) /. rules], {rules, coneRules}, {basis, polarisations}]];
    ClearSystemCache[];

    (* Leave the old theta/phi momentum rows and retain the TT wave
       equation. The radial shift is invisible on the angular covector. *)
    oldRows = Join[r2H, {r2Hamilton, r2K, r2Lapse}, r2Momenta[[2 ;; 3]],
      Flatten[rdScreenTT[r2E, {0, 1, 0}]]];
    freeShift = Thread[variables -> UnitVector[Length[variables], 3]];
    shiftPoint = {kr -> 0, kth -> 1, sNormal -> 0, sigma -> 1};
    Print["DETAIL R2 constraints, cone and off-cone ranks ", InputForm[{constraintRanks, coneRanks, offConeRanks}]];
    rdFinish["R2", {{"R2_triangular_raw_symbol", triangular},
      {"R2_eight_nonphysical_metric_amplitudes", triangular && onto &&
        constraintRanks === ConstantArray[8, Length[constraintRanks]]},
      {"R2_auxiliary_injectivity", injective},
      {"R2_exactly_two_null_polarisations", nullBasis &&
        coneRanks === ConstantArray[12, Length[coneRanks]]},
      {"R2_off_cone_and_static_invertible", triangular && onto && injective &&
        offConeRanks === ConstantArray[14, Length[offConeRanks]]},
      {"CONTROL_R2_old_tangential_momenta", rdZero[(oldRows /. freeShift) /. shiftPoint] &&
        ! rdZero[(r2MomentumRows[[1]] /. freeShift) /. shiftPoint]}}],
    780, (Print["R2 internal time limit"]; Exit[124])]],

  "R3" -> HoldComplete[TimeConstrained[
    r2LoadStage[];
    spaceMetric = r2Eye;
    spacetimeInverse = r2Eta;
    r2Reuse["W5_subsidiary_symbol_v2.wls", "shear", "witnessVector"];
    variables = Join[r2MetricVariables, r2AuxVariables];
    polar = Thread[variables -> shearAmplitude UnitVector[Length[variables], 7]];
    axialLong = Thread[variables -> shearAmplitude UnitVector[Length[variables], 10]];
    axialTT = Thread[variables -> UnitVector[Length[variables], 8]];
    nullRules = Table[{kr -> 0, kth -> sign waveMagnitude, sNormal -> I waveMagnitude}, {sign, {-1, 1}}];
    polarGauge = Table[(r2H /. polar) /. rules, {rules, nullRules}];
    axialGauge = Table[(r2H /. axialLong) /. rules, {rules, nullRules}];
    expected = {I sigma waveMagnitude shearAmplitude, -I sigma waveMagnitude shearAmplitude};
    gaugeValues = rdZero[{polarGauge - Outer[Times, expected, {1, 0, 0}],
      axialGauge - Outer[Times, expected, {0, 0, 1}]}];
    nonzeroGauge = And @@ ((! rdZero[# /. {waveMagnitude -> 1, sigma -> 1, shearAmplitude -> 1}]) & /@
      Join[polarGauge, axialGauge]);
    oldAxial = Table[(r2Momenta[[3]] /. axialLong) /. rules, {rules, nullRules}];
    oldAxialCheck = rdZero[oldAxial - {1, -1} waveMagnitude^2 shearAmplitude/2] &&
      And @@ ((! rdZero[# /. {waveMagnitude -> 1, shearAmplitude -> 1}]) & /@ oldAxial);
    oldPolarCheck = And @@ Table[
      rdZero[witnessImposed /. {Abs[kth] -> waveMagnitude, kth -> sign waveMagnitude}] &&
        rdZero[(witnessVector - {-I kth shearAmplitude, 0, 0, -Abs[kth] kth shearAmplitude/2}) /.
          {Abs[kth] -> waveMagnitude, kth -> sign waveMagnitude}],
      {sign, {-1, 1}}] && ! rdZero[witnessVector /. {kth -> 1, shearAmplitude -> 1}];
    ClearSystemCache[];

    rows = Join[{r2Hamilton, r2Lapse, r2K}, r2MomentumRows, r2H, Flatten[r2SpatialRows]];
    keepPhysical = rdZero[(rows /. axialTT) /. {kr -> 0, kth -> 1, sNormal -> I}];
    offCone = (r2SpatialRows /. axialTT) /. {kr -> 0, kth -> 1, sNormal -> 2 I};
    waveCurl = -I offCone[[1, 3]];
    Print["DETAIL R3 polar and axial Dirac defects ", InputForm[{polarGauge, axialGauge}]];
    rdFinish["R3", {{"R3_both_shears_violate_imposed_Dirac_rows", gaugeValues && nonzeroGauge},
      {"R3_axial_shear_violates_old_azimuthal_momentum", oldAxialCheck},
      {"R3_physical_axial_TT_mode", keepPhysical},
      {"CONTROL_R3_restore_W5_rows", oldPolarCheck},
      {"CONTROL_R3_drop_tested_Dirac_component", nonzeroGauge &&
        rdZero[{polarGauge[[All, {2, 3}]], axialGauge[[All, {1, 2}]]}]},
      {"CONTROL_R3_one_axial_wave_component", rdZero[offCone[[2, 3]]] && ! rdZero[waveCurl]}}],
    780, (Print["R3 internal time limit"]; Exit[124])]],

  "R4" -> HoldComplete[TimeConstrained[
    r2LoadStage[];
    (* Reuse W2's landed Fortran transcriptions and arbitrary radial jets.
       The unscaled shift is rdLambda times the landed b_r. *)
    r2Reuse["W2_landed_spherical_rows.wls", "sphereHeads", "designMatter"];
    sameMonopole = rdZero[{designCurvature[[1 ;; 2]] - projectedCurvature,
      designMatter[[1 ;; 2]] - projectedMatter, designCurvature[[3]] - landedTrace}];
    ClearSystemCache[];
    r2Reuse["W7_spherical_sources_regular_gauge.wls", "sphereRules", "zeroHighSource"];
    r2Reuse["W7_spherical_sources_regular_gauge.wls", "axialFactor", "regularGauge"];
    lowPhysicalRadial = {2 polarAmplitude[r]/3, r axialAmplitude[r]};
    lowDirac = {divergence[[1]], r divergence[[3]]};
    lowODE = rdZero[lowDirac - D[lowPhysicalRadial, r] - 3 lowPhysicalRadial/r];
    sphereTilde = rdScale rdSpatialInverse /. sphereRules;
    scaleMatrix = Inverse[orthonormalScale];
    sphereDeterminant = rdZero[Map[rdReduce[#, r > 0 && 0 < theta < Pi && sphereScale[r] > 0] &,
      scaleMatrix.sphereTilde.scaleMatrix - IdentityMatrix[3], {2}]];
    noPhiSource = sphereDeterminant && rdZero[rdContract[rdFlatSpatial, polar + axial]];
    ClearSystemCache[];

    (* Contract the full spherical tensor, not a pre-zeroed high-mode
       column. The six upper-index trial amplitudes remain independent.
       The radial scalar/vector/normal tensor boundary rows use the same
       angular overlaps with independent radial jet weights. *)
    yGeneric = testHarmonic[theta];
    generalHarmonics = r2Harmonics[yGeneric, l2];
    generalTensor = r2Synthesize[generalHarmonics, Array[amp, 6]];
    orthoGeneral = scaleMatrix.generalTensor.scaleMatrix;
    tensorPair = rdContract[orthoGeneral, orthonormalSource];
    volumeOverlap = rdReduce[radialSource (2 amp[1] - 2 amp[4]) yGeneric/3];
    jetRule = Derivative[2][testHarmonic][theta] ->
      -Cot[theta] Derivative[1][testHarmonic][theta] - l2 yGeneric;
    volumeContraction = rdZero[(tensorPair - volumeOverlap) /. jetRule];
    normal = {1, 0, 0};
    surfaceReadout = Join[{surfaceScalar yGeneric}, {normal.Prepend[generalHarmonics[[2]], amp[1] yGeneric]},
      {normal.orthoGeneral.normal}];
    outerReadout = {outerScalar yGeneric, outerShift normal.orthoGeneral.normal,
      outerTensor rdContract[sphericalBasis, orthoGeneral]};
    surfaceOuter = rdZero[{surfaceReadout - yGeneric {surfaceScalar, amp[1], amp[1]},
      outerReadout - yGeneric {outerScalar, outerShift amp[1], 2 outerTensor (amp[1] - amp[4])/3}} /. jetRule];
    r2Reuse["W8_low_projections_and_TT_v2.wls", "weight", "lowNorms"];
    highIntegrals = Table[Integrate[LegendreP[ell, mu], {mu, -1, 1}], {ell, 2, 15}];
    orthogonality = greenCheck && boundaryCheck && distinct && rdZero[highIntegrals];
    offDiagonal = zeroHighSource && volumeContraction && surfaceOuter && orthogonality;
    ClearSystemCache[];

    (* Fit the generic monopole residuals without entering the H/K/L
       operator. The radial CKV freedom and pressure constant are fixed
       by the auxiliary boundary values. *)
    sphereConnection = connectionBackground[[2 ;; 4, 2 ;; 4, 2 ;; 4]] /.
      rdFieldRules[{dragF, lapseF}, {0, 1}] /. sphereRules;
    radialW = {auxR[r], 0, 0};
    radialL = r2Longitudinal[radialW, sphereSpatial, sphereConnection];
    (* The rr orthonormal residual is 2 radialSource/3. Use that rr
       amplitude in the first-order auxiliary equation. *)
    absorbRule = Derivative[1][auxR][r] -> auxR[r]/r +
      radialSource/(2 sphereSpatial[[1, 1]]);
    absorbTensor = rdZero[(orthonormalScale.radialL.orthonormalScale /. absorbRule) - orthonormalSource];
    absorbMomentum = rdZero[(rawMr[r] - D[auxU[r], r]) /. Derivative[1][auxU][r] -> rawMr[r]];
    noAuxFeedback = FreeQ[{rdCurvature[[1 ;; 3]], rdMatter[[1 ;; 3]]}, auxR | auxU | uMode | wR];
    (* The block is selected after angular contraction and before any
       complementary inverse. Pole data therefore never enter the radial
       scalar projection or its simple-root first-order correction. *)
    sourceCoupling = Total[highIntegrals];
    radialPencil = {{stageIRoot + correctionSlope deltaOmega, sourceCoupling}, {sourceCoupling, ttPole}};
    radialRow = First[radialPencil].{1, arbitraryComplement};
    correction = deltaOmega /. First[Solve[(radialRow /. stageIRoot -> 0) == 0, deltaOmega]];
    reciprocal = {{0, highCoupling}, {highCoupling, highDiagonal}};
    quad = scaleMatrix.r2Synthesize[r2Harmonics[LegendreP[2, Cos[theta]], 6],
      r^2 {1, 5/6, 0, -1/2, 11/6, 0}].scaleMatrix;
    quadNorm = Integrate[rdReduce[rdContract[quad, quad] Sin[theta] /. r -> 1], {theta, 0, Pi}];
    feedbackControl = rdZero[reciprocal[[1, 1]] - reciprocal[[1, 2]] reciprocal[[2, 1]]/reciprocal[[2, 2]] +
      highCoupling^2/highDiagonal] && TrueQ[quadNorm > 0] &&
      ! rdZero[highCoupling^2/highDiagonal /. {highCoupling -> quadNorm, highDiagonal -> 2}];
    singularControl = rdZero[lowDirac /. singularRules] &&
      (Limit[#, r -> 0, Direction -> "FromAbove"] & /@
        ((lowPhysicalRadial /. singularRules) /. {polarConstant -> 1, axialConstant -> 1})) === {Infinity, Infinity};
    rdFinish["R4", {{"R4_spherical_trace_recovery_zero", noPhiSource},
      {"R4_unrestricted_volume_surface_outer_contractions", offDiagonal},
      {"R4_low_TT_regular_centre", lowODE && regularGauge},
      {"R4_auxiliaries_absorb_residuals", absorbTensor && absorbMomentum && noAuxFeedback},
      {"R4_landed_monopole_and_zero_shift_at_TT_pole",
        sameMonopole && offDiagonal && rdZero[{(radialRow /. deltaOmega -> 0) - stageIRoot, correction}]},
      {"CONTROL_R4_remove_centre_regularity", singularControl},
      {"CONTROL_R4_reciprocal_quadrupole_feedback", feedbackControl}}],
    780, (Print["R4 internal time limit"]; Exit[124])]],

  "R5" -> HoldComplete[TimeConstrained[
    r2LoadStage[];

    (* Use the exact donor connection and the W4 reconstructed residual on
       an Einstein background with distributionally conserved matter.
       The auxiliary current has no phase derivative because Z^t{}_K=0. *)
    connection = connectionBackground[[2 ;; 4, 2 ;; 4, 2 ;; 4]] /.
      rdFieldRules[{dragF, lapseF}, {0, 1}];
    volume = rdA r^2 Sin[theta] Sqrt[azimuthScaleF[r, theta]];
    scalar = auxScalar[r, theta];
    vector = {auxRadial[r, theta], auxTheta[r, theta], auxPhi[r, theta]};
    scalarGradient = (D[scalar, #] &) /@ rdSpatialCoordinates;
    eTensor = r2Longitudinal[vector, rdSpatialMetric, connection];
    residual = rdResidualCoordinates[0, scalarGradient, eTensor];
    mixedResidual = gInverse.residual;
    expectedAxial = rdB rdSpatialInverse.((D[vector[[3]], #] &) /@ rdSpatialCoordinates);
    expectedTime = rdN rdSpatialInverse.scalarGradient - rdDrag expectedAxial;
    currentComponents = rdZero[{mixedResidual[[1, {1, 4}]], mixedResidual[[{2, 3}, 4]] -
      expectedAxial[[1 ;; 2]], mixedResidual[[{2, 3}, 1]] - expectedTime[[1 ;; 2]],
      rdContract[gInverse, residual]}];
    actualDivergence = rdTraceReversedDivergence[residual];
    axialCurrent = rdN volume expectedAxial;
    scalarCurrent = rdN^2 volume rdSpatialInverse.scalarGradient;
    timeCurrent = scalarCurrent - rdDrag axialCurrent;
    currentDivergences = Table[Sum[D[current[[j]], rdSpatialCoordinates[[j]]], {j, 2}],
      {current, {axialCurrent, timeCurrent}}]/(rdN volume);
    currentCheck = currentComponents &&
      rdZero[actualDivergence[[{4, 1}]] - currentDivergences] &&
      rdZero[(currentDivergences[[2]] - Sum[D[scalarCurrent[[j]], rdSpatialCoordinates[[j]]], {j, 2}]/
        (rdN volume)) /. rdFieldRules[{auxPhi}, {0}]];
    ClearSystemCache[];

    secondVector = {testRadial[r, theta], testTheta[r, theta], testPhi[r, theta]};
    secondE = r2Longitudinal[secondVector, rdSpatialMetric, connection];
    weightedUp = rdN rdSpatialInverse.eTensor.rdSpatialInverse;
    spatialDivergence = rdSpatialMetric.r2Divergence[weightedUp, connection];
    spatialBianchi = rdZero[(actualDivergence[[2 ;; 4]] /. rdFieldRules[{auxScalar}, {0}]) -
      spatialDivergence/rdN];
    boundaryWork = volume weightedUp.rdSpatialMetric.secondVector;
    weightedIdentity = rdZero[Sum[D[boundaryWork[[j]], rdSpatialCoordinates[[j]]], {j, 2}] -
      volume secondVector.spatialDivergence - volume rdContract[weightedUp, secondE]/2];
    (* The scalar current tests use the same product rule with the conjugate
       test scalar. Positive weights and zero boundary work give their zeros. *)
    currentTests = {testPhi[r, theta], testScalar[r, theta]};
    scalarWork = And @@ MapThread[Function[{field, current},
      rdZero[Sum[D[field current[[j]], rdSpatialCoordinates[[j]]] -
        field D[current[[j]], rdSpatialCoordinates[[j]]] -
        D[field, rdSpatialCoordinates[[j]]] current[[j]], {j, 2}]]],
      {currentTests, {axialCurrent, scalarCurrent}}];
    rigid = eTensor /. rdFieldRules[{auxRadial, auxTheta, auxPhi}, {0, 0, 1}];
    rigidControl = rdZero[rigid] && ! rdZero[expectedAxial /.
      rdFieldRules[{auxPhi}, {r}] /. r -> 1];
    ClearSystemCache[];

    (* Retain the full off-shell terms from the existing six-field donor,
       including inverse metric, connection and trace reversal variations.
       W4 supplies the conserved fluid pullback and its varied momentum. *)
    r2Reuse["W4_gauge_subtraction_bianchi.wls", "flatMetric", "offShellWitness"];
    variedQ = Block[{rdNormalToCoordinate = IdentityMatrix[4]},
      rdResidualCoordinates[0, normalProjection[[2 ;; 4]], qChange[[2 ;; 4, 2 ;; 4]]]];
    offShellForcing = Block[{gBackground = flatMetric, gInverse = Inverse[flatMetric],
        hPerturbation = h Exp[rdLambda t], gPerturbed, inversePerturbed, connectionSeries,
        connectionBackground, connectionVariation, coordinates = {t, r, theta, phi},
        qResidual = flatQ, qTrace, hRaised, hQ, zCorrection, backgroundResidual, backgroundCorrection,
        eps, reconstructedForcing},
      Scan[rdUseDonor, {"gPerturbed", "inversePerturbed", "connectionSeries",
        "connectionBackground", "connectionVariation"}];
      r2Reuse["../egal_six_field.wl", "qTrace", "backgroundCorrection"];
      (* delta(div T) is the independent conservation forcing. W4's
         pullback sets it to zero. Add the change from the varied
         projections when passing from raw delta Q to the mixed residual. *)
      reconstructedForcing = backgroundCorrection Exp[-rdLambda t] -
        8 Pi Array[deltaMatterDivergence, 4] + rdTraceReversedDivergence[variedQ - qChange];
      rdZero[rdTraceReversedDivergence[variedQ] -
        (reconstructedForcing /. Thread[Array[deltaMatterDivergence, 4] -> ConstantArray[0, 4]])]];
    offShellValue = rdReduce[rdLambda normalProjection[[2]]];
    Print["DETAIL R5 W4 off-shell lambda Mr ", InputForm[offShellValue]];
    ClearSystemCache[];

    (* Full flat exterior at a regular point in Re(lambda)>0. Match at r=1
       and fix the homogeneous auxiliary freedoms at r=2. Keep all driven
       companion data. A rank loss on this branch decides the flat test. *)
    exterior = Table[r2ExteriorData[ell, 1, 2], {ell, 0, 3}];
    matchedRanks = Table[With[{d = sector[[2]], vars = sector[[1]]},
      MatrixRank[Outer[Coefficient, Expand[Join[d, D[d, r]] /. r -> 1], vars]]], {sector, exterior}];
    auxiliaryConditions = And @@ (rdZero[#[[2, 8 ;; 11]] /. r -> 2] & /@ exterior);
    rawExteriorRows = Table[With[{rows = r2ExteriorRows[ell, 1, exterior[[ell + 1, 2]]]},
      ClearSystemCache[]; rows], {ell, 0, 3}];
    rawVacuum = rdZero /@ rawExteriorRows;
    Print["DETAIL R5 flat exterior matching ranks ", InputForm[matchedRanks]];
    Print["DETAIL R5 full mixed vacuum rows by sector ", InputForm[rawVacuum]];
    ClearSystemCache[];

    incomingOutgoing = Table[
      With[{out = r2RadialWave[ell, 1], incoming = r2RadialWave[ell, -1]},
        With[{trace = {{out, incoming}, {D[out, r], D[incoming, r]}} /. r -> 1},
          rdZero[{Det[trace] - 2, LinearSolve[trace, trace[[All, 1]]] - {1, 0},
            LinearSolve[trace, trace[[All, 2]]] - {0, 1},
            r2MasterLap[out, ell (ell + 1), 0] - out,
            r2MasterLap[incoming, ell (ell + 1), 0] - incoming}]]], {ell, {2, 3}}];
    r2Reuse["W9_flux_energy_damping.wls", "screenPlus", "fluxCheck"];
    ttAmplitude = rdScreenTT[amplitude, {0, 0, 1}];
    radialDerivatives = {-realDerivative, realDerivative};
    signedFlux = Table[-radius^2 Integrate[
      Expand[rdContract[realDerivative, radialDerivative]], {phaseAngle, 0, 2 Pi}]/(64 Pi^2),
      {radialDerivative, radialDerivatives}];
    fluxSign = fluxCheck && rdZero[ttAmplitude - amplitude] && rdZero[signedFlux - {fluxDensity, -fluxDensity}];
    unitAmplitude = {plusR -> 1, plusI -> 0, crossR -> 0, crossI -> 0, omega -> 1};
    nonzeroFlux = TrueQ[(First[signedFlux] /. unitAmplitude) > 0];
    ClearSystemCache[];

    (* ADM surface integrals on the entire mixed low-mode space. TT has
       zero trace and divergence for the mass integral. For axial ell=1,
       X^phi=1 and integral sin(theta)^2 dOmega = 8 Pi/3. The physical
       completed residual requires M=E=0 as well as the mixed rows. *)
    mono = exterior[[1, 2]];
    dipole = exterior[[2, 2]];
    massVariation = rdReduce[-r^2 D[mono[[1]], r]/2];
    angularIntegral = 2 Pi Integrate[Sin[theta]^3, {theta, 0, Pi}];
    spinVariation = rdReduce[angularIntegral r^3 (D[dipole[[5]], r] - dipole[[5]]/r - dipole[[7]])/(16 Pi)];
    massMode = {clockData -> 1, conformalData -> 1, shiftData -> 0, longitudinalData -> 0};
    spinMode = {shiftData -> 1, longitudinalData -> 1};
    clockGauge = {clockData -> 1, conformalData -> 0, shiftData -> 0, longitudinalData -> 0};
    spinGauge = {shiftData -> 1, longitudinalData -> 0};
    chargeFalloff = Limit[mono[[3]] /. massMode, r -> Infinity];
    axialAuxShear = D[dipole[[11]], r] - dipole[[11]]/r;
    physicalChargeControl = ! rdZero[massVariation /. massMode] && ! rdZero[spinVariation /. spinMode] &&
      ! rdZero[D[mono[[8]] /. massMode, r]] && ! rdZero[axialAuxShear /. spinMode] &&
      rdZero[{massVariation /. clockGauge, spinVariation /. spinGauge,
        (mono[[2]] /. massMode) - (mono[[2]] /. clockGauge),
        (dipole[[5]] /. spinMode) - (dipole[[5]] /. spinGauge),
        (mono[[2]] /. clockGauge) - 1/r, (dipole[[5]] /. spinGauge) - 1/r^2,
        mono[[8 ;; 11]] /. clockGauge, dipole[[8 ;; 11]] /. spinGauge,
        rawExteriorRows[[1]] /. clockGauge, rawExteriorRows[[2]] /. spinGauge}];
    Print["DETAIL R5 completed-mode ADM mass and spin ", InputForm[{massVariation, spinVariation}]];
    Print["DETAIL R5 formal mass column radial shift at true infinity ", InputForm[chargeFalloff]];
    rdFinish["R5", {{"R5_Killing_currents", currentCheck && scalarWork},
      {"R5_weighted_longitudinal_identity", spatialBianchi && weightedIdentity},
      {"R5_full_off_shell_terms_and_W4_witness", offShellForcing && offShellWitness &&
        rdZero[offShellValue - 8 Pi rdLambda (energy + pressure)/r^2]},
      {"R5_full_flat_retarded_algebraic_boundary_rank",
        auxiliaryConditions && And @@ rawVacuum && matchedRanks === {4, 2, 7, 3}},
      {"R5_manufactured_incoming_outgoing_rank", And @@ incomingOutgoing},
      {"R5_signed_retarded_flux", fluxSign && nonzeroFlux},
      {"CONTROL_R5_rigid_outer_axial_vector", rigidControl},
      {"CONTROL_R5_incoming_reverses_flux", rdZero[Total[signedFlux]] && nonzeroFlux},
      {"CONTROL_R5_double_cycle_average", ! rdZero[(2 fluxDensity - First[signedFlux]) /. unitAmplitude]},
      {"CONTROL_R5_oscillatory_ADM_charges_and_decaying_gauge", physicalChargeControl}}],
    1500, (Print["R5 internal time limit"]; Exit[124])]],

  "R6" -> HoldComplete[TimeConstrained[

    (* Use dual seed coordinates with identity overlap for the eigenvalue
       problem. In these coordinates a = y^T S x, b = y^T S X_c,
       c = Y_c^T S x, C = Y_c^T S X_c. For overlap y^T H x = n, divide
       the seed left row by n, and normalize the complementary duals
       against H in the same way. Eliminating the complement gives
       F(mu,w) = a - mu - b (C - mu I)^(-1) c. Thus with R = C^(-1),
       q = b R c and n_c = b R^2 c, F = a - q - mu (1 + n_c) + O(mu^2 b c).
       The slope is -F_w/F_mu, with -F_mu = 1 + b (C - mu I)^(-2) c.
       At fixed mu = 0, q' = b' R c + b R c' - b R C' R c. In the
       diagonal stage-I complement the convention is gap_k = mu_k - mu_0.
       With unnormalized left vectors the kth term of q is
       (y^T Delta x_k)(y_k^T Delta x)/(n n_k gap_k), n_k = y_k^T H x_k.
       It contributes +q/a' to the step difference, with a' = y^T S' x/n.
       Use the full C in q. *)
    schurEigenvalue = (seedValue - couplingOrder^2 mixing)/(1 + couplingOrder^2 overlapChange);
    schurSlope = (seedSlope - mixingSlope)/(1 + couplingOrder^2 overlapChange);
    frozenStep = -seedValue/seedSlope;
    stepDifference = -schurEigenvalue/schurSlope - frozenStep;
    generalOrders = {seedValue -> couplingOrder diagonalFeedback,
      mixingSlope -> couplingOrder crossSlope + couplingOrder^2 innerSlope};
    generalDifference = Normal[Series[stepDifference /. generalOrders, {couplingOrder, 0, 2}]];
    generalCheck = rdZero[generalDifference -
      couplingOrder^2 (mixing/seedSlope - diagonalFeedback crossSlope/seedSlope^2)];

    (* K X = M X diag(nu), M = G + M_beta, Y^T M X = I. Therefore
       Y^T S_I X = diag(nu - w^2), and Y^T S_I' X = -2 w I.
       Check both in a real basis with a nonidentity inertia and rescaled
       trial vectors. This is the eigenvalue convention in these seed
       coordinates, with M as the overlap in the original coordinates. *)
    stageIRight = {{1, 2}, {3, 1}};
    stageIInertia = {{2, 1}, {1, 3}};
    stageILeft = Inverse[stageIInertia.stageIRight];
    stageISpectrum = DiagonalMatrix[{seedFrequency^2, otherFrequency^2}];
    stageIStiffness = stageIInertia.stageIRight.stageISpectrum.Inverse[stageIRight];
    stageIPencil = stageIStiffness - frequency^2 stageIInertia;
    stageIBasisCheck = rdZero[{stageILeft.stageIInertia.stageIRight - IdentityMatrix[2],
      stageILeft.stageIPencil.stageIRight - stageISpectrum + frequency^2 IdentityMatrix[2],
      stageILeft.D[stageIPencil, frequency].stageIRight + 2 frequency IdentityMatrix[2]}];

    (* couplingOrder = eps^2. Take bounded C^(-1), C', and a' with
       nonzero limiting slope. Now b,c,b',c' are O(eps^2). Both q' and n_c are
       O(eps^4), as are a and mu. Evaluating the resolvent at mu instead
       of zero changes q and q' at O(eps^8). The slope changes at O(eps^4),
       including the overlap change, and changes the Newton step at O(eps^8). *)
    stageIOrders = {seedValue -> couplingOrder^2 diagonalFeedback,
      mixingSlope -> couplingOrder^2 innerSlope};
    stageIDifference = Normal[Series[stepDifference /. stageIOrders, {couplingOrder, 0, 3}]];
    stageISlopeChange = Normal[Series[(schurSlope - seedSlope) /. stageIOrders, {couplingOrder, 0, 3}]];
    stageISlopeEffect = Normal[Series[(-schurEigenvalue/schurSlope + schurEigenvalue/seedSlope) /.
      stageIOrders, {couplingOrder, 0, 4}]];
    stageIOrderCheck = rdZero[{stageIDifference - couplingOrder^2 mixing/seedSlope,
      stageISlopeChange + couplingOrder^2 (innerSlope + seedSlope overlapChange),
      stageISlopeEffect + couplingOrder^4 (diagonalFeedback - mixing) *
        (innerSlope + seedSlope overlapChange)/seedSlope^2}];

    (* Exact branches for the two symmetric radiating examples, with
       offset = w - w0 in the first and an affine frequency coordinate
       in the second. The square root is normalized at zero coupling.
       The second example also tests the stage-I gaps and zero coupling. *)
    exampleStageI = {{-offset, 0}, {0, 1}};
    examplePencils = {
      {{-offset + I eps, offset + eps}, {offset + eps, 1 + I eps}},
      exampleStageI + {{I eps^4, eps^2}, {eps^2, I}},
      exampleStageI + DiagonalMatrix[{I eps^4, I}]};
    exampleResults = Table[
      gap = pencil[[2, 2]] - pencil[[1, 1]];
      exactEigenvalue = pencil[[1, 1]] +
        gap (1 - Sqrt[1 + 4 pencil[[1, 2]] pencil[[2, 1]]/gap^2])/2;
      exactSlope = D[exactEigenvalue, offset] /. offset -> 0;
      exactStep = -(exactEigenvalue /. offset -> 0)/exactSlope;
      projectedSlope = D[pencil[[1, 1]], offset] /. offset -> 0;
      projectedStep = -(pencil[[1, 1]] /. offset -> 0)/projectedSlope;
      {Normal[Series[exactStep - projectedStep, {eps, 0, 4}]],
        Normal[Series[exactSlope - projectedSlope, {eps, 0, 4}]],
        rdZero[(Det[pencil - exactEigenvalue IdentityMatrix[2]] /. offset -> 0)]},
      {pencil, examplePencils}];
    generalExampleCheck = rdZero[Normal[Series[exampleResults[[1, 1]], {eps, 0, 2}]] + (1 + 2 I) eps^2] &&
      rdZero[Coefficient[exampleResults[[1, 2]], eps, 1] + 2] && exampleResults[[1, 3]];
    complementCoefficient = Coefficient[exampleResults[[2, 1]], eps, 4];
    fullComplement = examplePencils[[2, 2, 2]];
    stageIGap = exampleStageI[[2, 2]] - (exampleStageI[[1, 1]] /. offset -> 0);
    complementCheck = rdZero[{exampleResults[[2, 1]] + eps^4/fullComplement,
      exampleResults[[2, 2]] - eps^4/fullComplement^2}] && exampleResults[[2, 3]];
    Print["DETAIL R6 stage-I slope change O(eps^4), effect on Newton step O(eps^8)"];
    Print["DETAIL R6 leading step differences ", InputForm[
      {Coefficient[exampleResults[[1, 1]], eps, 2], complementCoefficient}]];
    rdFinish["R6", {{"R6_schur_mixing_and_slope", generalCheck && generalExampleCheck},
      {"R6_stage_I_basis_and_orders", stageIBasisCheck && stageIOrderCheck},
      {"R6_full_complement_and_exact_slope", complementCheck},
      {"CONTROL_R6_equate_steps_through_eps4",
        ! rdZero[Re[complementCoefficient]] && ! rdZero[Im[complementCoefficient]]},
      {"CONTROL_R6_stage_I_gap", rdZero[complementCoefficient + 1/fullComplement] &&
        ! rdZero[complementCoefficient + 1/stageIGap]},
      {"CONTROL_R6_zero_couplings", rdZero[exampleResults[[3, 1 ;; 2]]] && exampleResults[[3, 3]]}}],
    780, (Print["R6 internal time limit"]; Exit[124])]],

  "R7" -> HoldComplete[TimeConstrained[

    (* spectral_hub_mod.f90:48-52,78-81 gives paired, equal weights on
       (0,1) of total one. perturbation_grid_mod.f90:548-550 retains
       the upper half and maps it to 0 < mu < 1 with Jacobian two.
       surface_fitted_quadrature at :105-106 supplies 2 Pi from azimuth.
       displacement_qnm_mod.f90:252-253,273-279 uses this volume in G.
       The odd shift response uses the same weight in the projection
       column at :475-476, summed in dirac_qnm_mod.f90:435-475,488-491. *)
    mappedMu = 2 unitNode - 1;
    halfRule = First[Solve[2 upperWeight == 1, upperWeight]];
    halfWeight = D[mappedMu, unitNode] upperWeight /. halfRule;
    hemisphereSolidAngle = Integrate[2 Pi, {mu, 0, 1}];
    fullSolidAngle = Integrate[2 Pi, {mu, -1, 1}];
    reflectionFactor = fullSolidAngle/hemisphereSolidAngle;
    hemisphereCheck = rdZero[{mappedMu /. unitNode -> 1/2, (mappedMu /. unitNode -> 1) - 1,
      mappedMu + (mappedMu /. unitNode -> 1 - unitNode), halfWeight - 1,
      hemisphereSolidAngle halfWeight - 2 Pi, reflectionFactor - 2}];
    testDisplacement = {testRadial, testPolar};
    trialDisplacement = {trialRadial, trialPolar};
    angularReflection = DiagonalMatrix[{1, -1}];
    meridionalMetric = DiagonalMatrix[{radialMetric, polarMetric}];
    gramWork = testDisplacement.meridionalMetric.trialDisplacement;
    shiftWork = testDisplacement.{shiftRadial, shiftPolar} +
      densityTest (shiftEnergy + angularMomentum shiftAngularVelocity) + angularMomentumTest shiftAngularVelocity;
    reflectionCheck = rdZero[{gramWork -
      (gramWork /. {testPolar -> -testPolar, trialPolar -> -trialPolar}),
      shiftWork - (shiftWork /. {testPolar -> -testPolar, shiftPolar -> -shiftPolar}),
      angularReflection.meridionalMetric.angularReflection - meridionalMetric}];

    r2Reuse["W9_flux_energy_damping.wls", "screenPlus", "fluxCheck"];
    r2Reuse["W9_flux_energy_damping.wls", "modalInertia", "energyCheck"];
    r2Reuse["W9_flux_energy_damping.wls", "dampedEnvelope", "dampingSign"];
    Print["DETAIL R7 W9 premise: the reduced conservative residual supplies the physical quadratic work. This identification remains open for the rotating pencil."];
    (* In W9, gramNorm and shiftNorm are x^T G x and x^T M_beta x. Its
       noetherEnergy is the hemisphere energy for peak real amplitude.
       Reflect the even work integrand and even TT flux. northFluxIntegral
       is the integral of W9's flux density over 0 < mu < 1. The azimuth
       and reflection complete the Isaacson integral over the sphere. *)
    fullEnergy = reflectionFactor noetherEnergy;
    fullFlux = reflectionFactor hemisphereSolidAngle northFluxIntegral;
    fullDamping = fullFlux/(2 fullEnergy);
    hemisphereDamping = fullFlux/(omega0^2 modalInertia);
    energyLoss = -D[fullEnergy Exp[dampedEnvelope], t] /. {t -> 0, shiftImaginary -> fullDamping};
    fullEnergyCheck = energyCheck && rdZero[2 fullEnergy - 2 omega0^2 modalInertia];
    fullBalanceCheck = fluxCheck && dampingSign && rdZero[{fullFlux - 4 Pi northFluxIntegral,
      energyLoss - fullFlux, fullDamping - fullFlux/(2 omega0^2 modalInertia)}];
    (* A constant flux density from the unit plus-polarization witness. *)
    unitMode = {omega -> 1, omega0 -> 1, gramNorm -> 3/4, shiftNorm -> 1/4,
      plusR -> 1, plusI -> 0, crossR -> 0, crossI -> 0};
    unitDamping = {fullDamping, hemisphereDamping} /. northFluxIntegral -> fluxDensity;
    factorControl = rdZero[hemisphereDamping - 2 fullDamping] &&
      rdZero[(unitDamping /. unitMode) - {1/16, 1/8}] &&
      ! rdZero[(Subtract @@ unitDamping) /. unitMode];
    rdFinish["R7", {{"R7_hemisphere_gram_and_shift_weights", hemisphereCheck && reflectionCheck},
      {"R7_full_sphere_work_normalization", fullEnergyCheck},
      {"R7_full_sphere_isaacson_balance", fullBalanceCheck},
      {"CONTROL_R7_use_factor_one", factorControl}}],
    780, (Print["R7 internal time limit"]; Exit[124])]],

  "R8" -> HoldComplete[TimeConstrained[
    Print["DETAIL R8 part 1 raw rows, order and centre"];
    rdHeld = ReadList[rdDonor, HoldComplete[Expression]];
    r2FlatConnection = r2FlatRicci[ConstantArray[0, {4, 4}], 0, True][[2 ;; 4, 2 ;; 4, 2 ;; 4]];
    r2Reuse["R1_counts", "angular", "angularJets"];
    jetFields = (#[r] &) /@ {r8C, r8A, r8VR, r8VE, r8TensorA, r8B, r8G, r8U, r8WR, r8WE};
    {c, a, vr, ve, tensorA, b, g, u, wr, we} = jetFields;
    raw = r2ExteriorRows[0, edgeFrequency, {c, a, vr, ve, 0, tensorA, 0, u, wr, we, 0},
      {b, g}, {angular, l2}];
    projection = {
      raw[[1]]/angular, raw[[2]]/angular, raw[[3]]/angular,
      raw[[4, 1]]/angular, raw[[4, 2]]/(r D[angular, theta]),
      raw[[6, 1]]/angular, r raw[[6, 2]]/D[angular, theta],
      raw[[5, 1, 1]]/angular, raw[[5, 1, 2]]/(r D[angular, theta]),
      (raw[[5, 2, 2]]/r^2 + raw[[5, 1, 1]]/2)/(D[angular, {theta, 2}] + l2 angular/2)};
    projection = (rdReduce[# //. angularJets] &) /@ projection;
    projectedRows = Block[{r2Hamilton = projection[[1]], r2K = projection[[2]],
        r2Lapse = projection[[3]], r2MomentumRows = Join[projection[[4 ;; 5]], {0}],
        r2H = Join[projection[[6 ;; 7]], {0}], rowSets,
        r2SpatialRows = {{projection[[8]], projection[[9]], 0}, {projection[[9]], projection[[10]], 0},
          {0, 0, 0}}},
      r2Reuse["R1_counts", "rowSets", "rowSets"];
      rowSets[[3]]];
    jets = Table[Array[Unique["edgeJet"] &, 10], {3}];
    jetRules = Thread[Flatten[Table[D[jetFields, {r, order}], {order, 0, 2}]] -> Flatten[jets]];
    projectedRows = Expand[projectedRows /. jetRules];
    {valueRows, firstRows, secondRows} = (Outer[Coefficient, projectedRows, #] &) /@ jets;
    coordinates = IdentityMatrix[10];
    stiffRows = {1, 2, 5, 10};
    stiffFields = {1, 2, 4, 7};
    envelopeRows = Complement[Range[10], stiffRows];
    envelopeFields = {5, 6, 3, 8, 9, 10};
    stiff = secondRows[[stiffRows, stiffFields]];
    kernel = Transpose[coordinates[[envelopeFields]] -
      Transpose[LinearSolve[stiff, secondRows[[stiffRows, envelopeFields]]]].coordinates[[stiffFields]]];
    elimination = coordinates[[envelopeRows]] -
      secondRows[[envelopeRows, stiffFields]].Inverse[stiff].coordinates[[stiffRows]];
    envelopeDerivative = Map[rdReduce, elimination.firstRows.kernel, {2}];
    envelopeValue = Map[rdReduce, elimination.valueRows.kernel, {2}];
    closures = {{3, 6, 7}, {3, 6, 9}, {4, 6, 9}};
    valueSlots = {1, 2, 4, 7, 8, 9, 10};
    degrees = {2, 4, 6};
    orderCheck = Length[projectedRows] === 10 && Length[valueSlots] === 7 &&
      rdZero[{elimination.secondRows, secondRows.kernel,
        projectedRows - Total[MapThread[Dot, {{valueRows, firstRows, secondRows}, jets}]]}] &&
      And @@ (TrueQ[Simplify[# != 0, r > 0]] & /@ {Det[stiff], Det[envelopeDerivative]}) &&
      And @@ (Length[#] === 3 && Sort[Join[#, Complement[Range[10], #]]] === Range[10] & /@ closures);
    Print["DETAIL R8 radial order ", 2 Length[stiffRows] + Length[envelopeRows], ", edge conditions ", Length[valueSlots]];
    regularColumns = Table[r8PolarColumns[ell, edgeFrequency, "Regular"], {ell, degrees}];
    centreChecks = Table[
      Module[{ell = degrees[[index]], regular, singular, regularRows, singularRows,
          powers, poleOrders, witnesses, regularMatrix, poleMatrix, localRows, residuals},
        regular = regularColumns[[index]];
        singular = r8PolarColumns[ell, edgeFrequency, "Singular"];
        regularRows = regular[[2]];
        singularRows = singular[[2]];
        If[ell === 2,
          regularRows = ReplacePart[regularRows, {5 -> D[regular[[2, 5]], r],
            6 -> regular[[2, 6]] - regular[[2, 5]]/2, 7 -> regular[[2, 7]] - regular[[2, 5]]/2}];
          singularRows[[5]] = D[singular[[2, 5]], r]];
        witnesses = {1, 2, 4, 8, 10, 10, 5};
        powers = {ell, ell, ell - 1, ell, ell - 1, ell + 1, ell - 2};
        poleOrders = {-ell - 1, -ell - 1, -ell - 2, -ell - 1, -ell - 2, -ell,
          -ell - If[ell === 2, 4, 3]};
        regularMatrix = Outer[Coefficient, Expand[MapThread[SeriesCoefficient[#1, {r, 0, #2}] &,
          {regular[[2, witnesses]], powers}]], regular[[1]]];
        poleMatrix = Outer[Coefficient, Expand[MapThread[SeriesCoefficient[#1, {r, 0, #2}] &,
          {singularRows[[witnesses]], poleOrders}]], singular[[1]]];
        localRows = {valueRows, firstRows, secondRows} /. l2 -> ell (ell + 1);
        residuals = Table[
          Together[Expand[Total[MapThread[#1[[row]].#2 &,
            {localRows, Table[D[data[[2]], {r, order}], {order, 0, 2}]}]]]],
          {data, {regular, singular}}, {row, 10}];
        Print["DETAIL R8 centre ell ", ell, " regular and singular witness determinants ",
          InputForm[Factor /@ (Det /@ {regularMatrix, poleMatrix})]];
        Length[regular[[1]]] === 7 && rdZero[residuals] &&
          rdZero[Normal[Series[#, {r, 0, 0}]] & /@ regularRows] &&
          And @@ (TrueQ[Simplify[# != 0, edgeFrequency != 0]] & /@ (Det /@ {regularMatrix, poleMatrix}))
      ], {index, 2}];
    Print["DETAIL R8 part 1 complete ", InputForm[{orderCheck, centreChecks}]];
    ClearSystemCache[];

    Print["DETAIL R8 part 2 continuum edge jets and stencil"];
    equatorRadius = 25650976149782345/10^17;
    fixtureFrequency = I 72532622350237363/10^17;
    provisionalValues = DiagonalMatrix[{degree + 1, degree + 1, degree,
      edgeFrequency + 1/(r + equatorRadius), 1, 1, 1}].coordinates[[valueSlots]];
    provisionalJets = DiagonalMatrix[{r, r, r, 1, 0, 0, 0}].coordinates[[valueSlots]];
    continuumCheck = And @@ Table[
      Module[{collocated, derivatives, minorD1, minorD2},
        collocated = closures[[index]];
        derivatives = {If[index === 2, 3, 8], 5, 10};
        minorD1 = Join[Join[coordinates[[valueSlots]], ConstantArray[0, {7, 10}], 2],
          Join[valueRows[[collocated]], firstRows[[collocated]], 2]][[All,
            Join[valueSlots, 10 + derivatives]]];
        minorD2 = Join[Join[provisionalValues, provisionalJets, 2],
          Join[valueRows[[collocated]], firstRows[[collocated]], 2]][[All,
            Join[valueSlots[[5 ;; 7]], 10 + valueSlots[[1 ;; 4]], 10 + derivatives]]];
        rdZero[secondRows[[collocated]]] &&
          And @@ (TrueQ[Simplify[# != 0, r > 0]] & /@
            {Det[firstRows[[collocated, derivatives]]], Det[minorD1], Det[minorD2]})
      ], {index, 2, 3}];
    (* ope_eq_mod.f90:250-255,273-276; the right rows are indexed by inward distance. *)
    offsets = Range[-3, 3];
    centered = {-1, 9, -45, 0, 45, -9, 1}/60;
    centeredSecond = {2, -27, 270, -490, 270, -27, 2}/180;
    rightRows = {{-2, 24, 35, -80, 30, -8, 1}, {10, 77, -150, 100, -50, 15, -2},
      {147, -360, 450, -400, 225, -72, 10}}/60;
    alternating = (-1)^offsets;
    nyquist = centered.(offsets alternating);
    quartic = root^4 - 9 root^3 + 46 root^2 - 9 root + 1;
    rootSumFactor = 22 + 3 Sqrt[55];
    layerProduct = (rootSumFactor - Sqrt[rootSumFactor^2 - 4])/2;
    layerSum = 9 layerProduct/(1 + layerProduct);
    inwardQuadratic = root^2 - layerSum root + layerProduct;
    layerBasis = NestList[{#[[2]], layerSum #[[2]] - layerProduct #[[1]]} &, {1, 0}, 6][[All, 1]];
    layerBasis = Transpose[{layerBasis,
      NestList[{#[[2]], layerSum #[[2]] - layerProduct #[[1]]} &, {0, 1}, 6][[All, 1]]}];
    collarFit = Map[RootReduce, rightRows[[1 ;; 2]].layerBasis, {2}];
    initialLayer = RootReduce /@ LinearSolve[collarFit, -rightRows[[1 ;; 2]].((-1)^Range[0, 6])];
    fitted = RootReduce /@ (((-1)^Range[0, 6]) + layerBasis.initialLayer);
    edgeSigma = RootReduce[rightRows[[3]].fitted];
    edgeValue = First[fitted];
    stencilCheck = rdZero[{centered.alternating, nyquist + 11/5,
      60 centered.(root^Range[0, 6]) - (root^2 - 1) quartic,
      RootReduce /@ CoefficientList[PolynomialRemainder[quartic, inwardQuadratic, root], root],
      RootReduce /@ (rightRows[[1 ;; 2]].fitted)}] &&
      centeredSecond.alternating != 0 &&
      TrueQ[0 < layerProduct < 1 && layerSum^2 < 4 layerProduct] &&
      RootReduce[Det[collarFit]] != 0 && edgeSigma != 0;
    wrongStencil = ReplacePart[centered, 7 -> centered[[7]] + 1/60];
    stencilControl = ! rdZero[{wrongStencil.alternating, wrongStencil.(offsets alternating) + 11/5}];
    Print["DETAIL R8 stencil Nyquist slope, sigma (D_s), endpoint value ",
      InputForm[{nyquist, edgeSigma, edgeValue}]];
    Print["DETAIL R8 part 2 complete ", InputForm[{continuumCheck, stencilCheck, stencilControl}]];
    ClearSystemCache[];

    Print["DETAIL R8 part 3 envelope elimination and modes"];
    generator = Map[rdReduce, -Inverse[envelopeDerivative].envelopeValue/nyquist, {2}];
    (* (A,B,vR,r(u+lambda A/2),WR,WE); W and shift still have driven terms. *)
    scaling = ReplacePart[IdentityMatrix[6], {{4, 4} -> r, {4, 1} -> r edgeFrequency/2}];
    inverseScaling = Inverse[scaling];
    euler = Map[rdReduce, r (D[scaling, r] + scaling.generator).inverseScaling, {2}];
    blocks = {{1, 2}, {3, 4}, {5, 6}};
    expectedBlocks = {{{3, -l2}, {-1/2, 3}}, {{2, 0}, {-l2/2, 11/5}}, {{-1, l2/2}, {1, -1}}};
    identitySix = IdentityMatrix[6];
    firstTraces = firstRows.kernel;
    blockCheck = rdZero[{((euler[[#, #]] &) /@ blocks) - (5/11) expectedBlocks,
      euler[[1 ;; 2, 3 ;; 6]], euler[[3 ;; 4, 5 ;; 6]],
      kernel[[1]] - identitySix[[1]]/2, kernel[[{2, 4, 7}]],
      firstTraces[[{3, 4, 6, 7, 9}]] - {
        identitySix[[3]], -identitySix[[4]], identitySix[[1]], identitySix[[2]], -identitySix[[6]]}}];
    modes = Table[r8EnvelopeModes[euler /. l2 -> ell (ell + 1), blocks], {ell, degrees}];
    shapes = Table[kernel.inverseScaling.Transpose[modes[[index, All, 2]]], {index, Length[degrees]}];
    modeCheck = And @@ Table[rdZero[Table[
      r D[mode[[2]], r] + mode[[1]] mode[[2]] -
        (euler /. l2 -> degrees[[index]] (degrees[[index]] + 1)).mode[[2]],
      {mode, modes[[index]]}]], {index, Length[degrees]}];
    names = {"tensor-", "tensor+", "shift-radial", "shift-u", "W-", "W+"};
    Print["DETAIL R8 scaled Euler generator ", InputForm[euler]];
    Do[Print["DETAIL R8 ell ", degrees[[index]], " exponents and raw shapes (shape times r^exponent) ",
      InputForm[Transpose[{names, modes[[index, All, 1]], Transpose[shapes[[index]]]}]]],
      {index, Length[degrees]}];
    Print["DETAIL R8 retention OPEN"];
    triples = Subsets[Range[6], {3}];
    Print["DETAIL R8 candidate triples ", InputForm[(names[[#]] &) /@ triples]];
    landedControl = rdZero[(firstRows.shapes[[1]])[[closures[[1]], 5 ;; 6]]] &&
      rdZero[Det[(firstRows.shapes[[1]])[[closures[[1]], {1, 3, 5}]]]];
    zeroRadialControl = rdZero[shapes[[1, 3, 4]]] &&
      rdZero[Det[(firstRows.shapes[[1]])[[closures[[2]], {1, 4, 5}]]]];
    Print["DETAIL R8 part 3 complete ", InputForm[{blockCheck, modeCheck, landedControl, zeroRadialControl}]];
    ClearSystemCache[];

    Print["DETAIL R8 part 4 measured discriminator at ell=2"];
    Print["DETAIL R8 edge amplitudes absorb the nonzero r^exponent factors; rank witnesses use 80 and 110 digits"];
    replacementSets = {{}, {1}, {2}, {3}, {1, 2, 3}};
    known = {False, False, True, True, True};
    labels = {"landed", "exact vR", "exact A", "exact B", "all ten values"};
    offsetsInRadius = {9, 19};
    matches = Table[
      Module[{at, columns, amplitudes, regularAt, envelopeAt, derivativeAt, base, smoothRank,
          mask, bottom, fits, candidates = {}},
        at = {l2 -> 6, degree -> 2, r -> multiple equatorRadius, edgeFrequency -> fixtureFrequency};
        {amplitudes, columns} = First[regularColumns];
        regularAt = Outer[Coefficient, Expand[columns], amplitudes] /. at;
        envelopeAt = edgeValue First[shapes] /. at;
        derivativeAt = (edgeSigma equatorRadius/(r + equatorRadius)^2 firstRows.First[shapes]) /. at;
        smoothRank = r8RankWitness[regularAt[[valueSlots]]];
        Print["DETAIL R8 D1 smooth det at ", multiple, " r_e (state, scaled magnitude, margin digits) ",
          InputForm[smoothRank]];
        If[smoothRank[[1]] =!= True, Exit[1]];
        Do[
          base = Join[regularAt[[valueSlots]], envelopeAt[[valueSlots, triple]], 2];
          fits = Table[
            bottom = Table[If[MemberQ[mask, slot],
              Join[regularAt[[{3, 5, 6}[[slot]]]], envelopeAt[[{3, 5, 6}[[slot]], triple]]],
              Join[ConstantArray[0, 7], derivativeAt[[closures[[1, slot]], triple]]]], {slot, 3}];
            r8RankWitness[Join[base, bottom]], {mask, replacementSets}];
          Print["DETAIL R8 D1 at ", multiple, " r_e ", InputForm[names[[triple]]],
            " (state, scaled magnitude, margin digits) ", InputForm[Transpose[{labels, fits}]]];
          If[MemberQ[fits[[All, 1]], $Failed], Exit[1]];
          If[fits[[All, 1]] === known, AppendTo[candidates, triple]], {triple, triples}];
        candidates
      ], {multiple, offsetsInRadius}];
    retained = Intersection @@ matches;
    patternCheck = Length[retained] > 0;
    Print["DETAIL R8 qualifying triples at each radius ", InputForm[Map[names[[#]] &, matches, {2}]]];
    Print["DETAIL R8 part 4 complete ", patternCheck];
    ClearSystemCache[];

    Print["DETAIL R8 part 5 exact A1/A2 conditions and D2 power"];
    exactConditions = Table[
      Module[{ell = degrees[[index]], shape = shapes[[index]], traces, minors, wColumns, formulation},
        traces = (firstRows.shape) /. l2 -> ell (ell + 1);
        minors = Table[Factor[Det[traces[[closure, triple]]]], {closure, closures[[2 ;; 3]]}];
        wColumns = Intersection[triple, {5, 6}];
        formulation = If[Length[wColumns] === 1,
          With[{w = First[wColumns], other = Complement[triple, wColumns]},
            {-shape[[10, w]] Det[shape[[{3, 5}, other]]],
              shape[[10, w]] Det[shape[[{8, 5}, other]]]}],
          minors];
        Print["DETAIL R8 exact D1 A1/A2 minors (multiply by det(C_p) and (sigma ds/dr)^3) ell ",
          ell, " ", InputForm[names[[triple]]], " ", InputForm[minors]];
        Print["DETAIL R8 condition ",
          If[Length[wColumns] === 1,
            If[MemberQ[triple, 3], "one tensor, radial shift and W: vR A WE / u A WE",
              "two-column (vR,A) / (u,A) minor times WE"],
            "full three-column trace minor"]];
        rdZero[minors - formulation] &&
          And @@ (TrueQ[Simplify[# != 0, r > 0 && edgeFrequency != 0]] & /@ minors)
      ], {index, Length[degrees]}, {triple, retained}];
    Print["DETAIL R8 exact nonvanishing for lambda != 0 at ell 2,4,6 ", InputForm[exactConditions]];
    edgeChecks = Table[
      Module[{ell = degrees[[degreeIndex]], at, amplitudes, columns, columnMatrix, cpD1, cpD2, smooth,
          rough, strength, leadingD2, lower, d1, d2, d2Matrix, d2Coefficient},
        at = {l2 -> ell (ell + 1), degree -> ell, r -> multiple equatorRadius, edgeFrequency -> fixtureFrequency};
        {amplitudes, columns} = regularColumns[[degreeIndex]];
        columnMatrix = Outer[Coefficient, Expand[columns], amplitudes];
        cpD1 = columnMatrix[[valueSlots]] /. at;
        cpD2 = (provisionalValues.columnMatrix + provisionalJets.D[columnMatrix, r]) /. at;
        rough = shapes[[degreeIndex]];
        strength = edgeSigma equatorRadius/(r + equatorRadius)^2;
        leadingD2 = strength provisionalJets.rough /. at;
        lower = strength firstRows.rough /. at;
        smooth = r8RankWitness /@ {cpD1, cpD2};
        Print["DETAIL R8 D2 c,a,vE,G,u,WR,WE envelope derivative rows / (sigma ds/dr) ",
          InputForm[Map[Factor, provisionalJets.rough, {2}]]];
        Print["DETAIL R8 ell ", ell, " D1/D2 smooth det at ", multiple,
          " r_e (state, scaled magnitude, margin digits) ", InputForm[smooth]];
        Table[
          d1 = r8RankWitness[Join[Join[cpD1, ConstantArray[0, {7, 3}], 2],
            Join[ConstantArray[0, {3, 7}], lower[[closures[[index]], triple]], 2]]];
          d2Matrix = Join[Join[cpD2, leadingD2[[All, triple]], 2],
            Join[ConstantArray[0, {3, 7}], lower[[closures[[index]], triple]], 2]];
          d2 = r8RankWitness[d2Matrix];
          d2Coefficient = N[Det[N[d2Matrix, 110]], 45];
          Print["DETAIL R8 ell ", ell, " A", index - 1, " at ", multiple, " r_e ", InputForm[names[[triple]]],
            " D1 and D2 (state, scaled magnitude, margin digits) ", InputForm[{d1, d2}],
            " D2 ", If[d2[[1]] === True, "power -3 coefficient ", "power -3 coefficient unresolved or zero "],
            InputForm[d2Coefficient]];
          smooth[[All, 1]] === {True, True} && d1[[1]] === True && d2[[1]] === True,
          {triple, retained}, {index, 2, 3}]
      ], {degreeIndex, Length[degrees]}, {multiple, offsetsInRadius}];
    alternativesCheck = patternCheck && And @@ Flatten[exactConditions] && And @@ Flatten[edgeChecks];
    Print["DETAIL R8 part 5 complete ", alternativesCheck];
    ClearSystemCache[];
    rdFinish["R8", {{"R8_radial_order_and_boundary_count", orderCheck},
      {"R8_centre_regular_and_singular", And @@ Flatten[centreChecks]},
      {"R8_continuum_edge_rank", continuumCheck},
      {"R8_stencil_and_fitted_outer_transfer", stencilCheck},
      {"R8_raw_envelope_blocks_and_modes", blockCheck && modeCheck},
      {"R8_two_scale_measured_pattern", patternCheck},
      {"R8_alternative_edge_determinants", alternativesCheck},
      {"CONTROL_R8_landed_W_invisible", landedControl},
      {"CONTROL_R8_A1_zero_radial_shift", zeroRadialControl},
      {"CONTROL_R8_wrong_stencil_coefficient", stencilControl}}],
    780, (Print["R8 internal time limit"]; Exit[124])]]

  , "D1" -> HoldComplete[TimeConstrained[
    Print["DETAIL D1 part 1 frozen rows, determinant and polarizations"];
    frozenWave = {kr, kth, kph};
    frozenSquared = frozenWave.frozenWave;
    frozenH = Block[{rdNormalToCoordinate = IdentityMatrix[4]},
      rdResidualCoordinates[-aMode, r2Shift, cMode r2Eye + r2STF]];
    frozenRicci = rdFrozenRicci[frozenH, Prepend[I frozenWave, sNormal], r2Eta];
    frozenTrace = I frozenWave.r2Shift - sNormal Tr[frozenH[[2 ;; 4, 2 ;; 4]]]/2;
    flatToPhysical = DiagonalMatrix[Sqrt[sigma {dScale, dScale, eScale}]];
    frozenU = -sigma Inverse[flatToPhysical].r2STF.Inverse[flatToPhysical];
    flatGauge = frozenU.(I flatToPhysical.frozenWave);
    frozenGauge = flatToPhysical.flatGauge;
    frozenW = -frozenGauge/(2 sigma);
    frozenScalarRows = Block[{r2NormalRicci = frozenRicci, r2K = frozenTrace},
      {r2Hamilton, r2Lapse}];
    frozenMomentum = Block[{r2Wave = frozenWave, r2NormalRicci = frozenRicci},
      r2MomentumRows /. uMode -> frozenTrace/2];
    frozenSpatialTemplate = Block[{r2Wave = frozenWave, r2NormalRicci = frozenRicci}, r2SpatialRows];
    frozenSpatial = frozenSpatialTemplate /. Thread[{wR, wT, wP} -> frozenW];
    stfSlots = {{1, 1}, {1, 2}, {1, 3}, {2, 2}, {2, 3}};
    frozenRows = Join[frozenScalarRows, frozenMomentum, Extract[frozenSpatial, stfSlots]];

    waveFactor = sNormal^2 + frozenSquared;
    offDiagonal = Map[rdReduce, frozenSpatial - waveFactor r2STF/2, {2}];
    expectedOffDiagonal = rdTF[(aMode + cMode) Outer[Times, frozenWave, frozenWave] -
      I sNormal (Outer[Times, frozenWave, r2Shift] + Outer[Times, r2Shift, frozenWave]), r2Eye, r2Eye]/2;
    diagonalClaim = rdZero[offDiagonal];
    Print["D1_Eprime_is_the_diagonal_wave_operator ", diagonalClaim];
    Print["DETAIL D1 Eprime scalar/shift block ", InputForm[offDiagonal]];
    (* These tensor identities permit aligning any nonzero real k by a
       spatial rotation. The vector and STF representations of SO(3) have
       determinant one, so the rotation preserves the normalized determinant. *)
    covariantRows = Block[{rdAssumptions = sigma > 0 && dScale > 0 && eScale > 0},
      rdZero[{frozenGauge + I sigma r2STF.frozenWave,
        frozenScalarRows - {frozenSquared cMode - frozenWave.r2STF.frozenWave/2, -frozenSquared aMode/2},
        2 frozenMomentum - frozenSquared r2Shift - I sNormal (r2STF.frozenWave - cMode frozenWave/2),
        offDiagonal - expectedOffDiagonal}]];
    frozenMatrix = Outer[Coefficient, Expand[frozenRows], r2MetricVariables];
    alongWave = {kr -> waveNumber, kth -> 0, kph -> 0};
    alignedMatrix = Map[rdReduce, frozenMatrix /. alongWave, {2}];
    qSquared = waveNumber^2;
    alignedWaveFactor = sNormal^2 + qSquared;
    (* The normal-frame U columns are normalized by sigma, so U/sigma = -h^TF. *)
    normalizedMatrix = alignedMatrix.DiagonalMatrix[Join[ConstantArray[1, 5], ConstantArray[-1, 5]]];
    frozenDet = Factor[Det[normalizedMatrix]];
    constraintBlock = alignedMatrix[[1 ;; 5, 1 ;; 5]];
    schur = Map[rdReduce, alignedMatrix[[6 ;; 10, 6 ;; 10]] - alignedMatrix[[6 ;; 10, 1 ;; 5]].
      LinearSolve[constraintBlock, alignedMatrix[[1 ;; 5, 6 ;; 10]]], {2}];
    expectedSchur = DiagonalMatrix[{2 qSquared/3, qSquared/2, qSquared/2,
      alignedWaveFactor/2, alignedWaveFactor/2}];
    expectedSchur[[4, 1]] = alignedWaveFactor/4 - qSquared/3;
    coneRules = {sNormal -> # I waveNumber} & /@ {-1, 1};
    ttTraceGauge = Outer[Coefficient, Expand[Prepend[frozenGauge, frozenTrace]], r2MetricVariables];
    schurDifference = Map[rdReduce, schur - expectedSchur, {2}];
    schurCheck = rdZero[schurDifference];
    ttRowsCheck = Table[rdZero[(alignedMatrix /. rule)[[All, 9 ;; 10]]], {rule, coneRules}];
    ttTraceCheck = Table[rdZero[((ttTraceGauge /. alongWave) /. rule)[[1, 9 ;; 10]]], {rule, coneRules}];
    ttGaugeCheck = Table[rdZero[((ttTraceGauge /. alongWave) /. rule)[[2 ;; 4, 9 ;; 10]]], {rule, coneRules}];
    coneMinors = Factor /@ {Det[constraintBlock], Det[schur[[1 ;; 3, 1 ;; 3]]]};
    legacyMinorCheck = Block[{rdAssumptions = waveNumber > 0}, TrueQ[rdReduce[(Times @@ coneMinors) != 0]]];
    minorChecks = (TrueQ[Simplify[# != 0, waveNumber > 0]] &) /@ coneMinors;
    Print["DETAIL D1 cone covariance ", covariantRows];
    Print["DETAIL D1 cone Schur equality ", schurCheck, " difference ", InputForm[schurDifference]];
    Print["DETAIL D1 cone TT metric rows (minus, plus) ", ttRowsCheck];
    Print["DETAIL D1 cone TT trace K (minus, plus) ", ttTraceCheck];
    Print["DETAIL D1 cone TT flat divergence (minus, plus) ", ttGaugeCheck];
    Print["DETAIL D1 cone minors (constraint, longitudinal) ", InputForm[coneMinors],
      " nonzero ", minorChecks, " default guard ", legacyMinorCheck];
    coneRank = covariantRows && schurCheck && And @@ Join[ttRowsCheck, ttTraceCheck, ttGaugeCheck, minorChecks];
    radialStatic = MatrixRank[frozenMatrix /. {kr -> 1, kth -> 0, kph -> 0, sNormal -> 0, sigma -> 1,
      dScale -> 1, eScale -> 1}];
    angularStatic = MatrixRank[frozenMatrix /. {kr -> 0, kth -> 1, kph -> 0, sNormal -> 0, sigma -> 1,
      dScale -> 1, eScale -> 1}];
    zeroWave = frozenMatrix /. {kr -> 0, kth -> 0, kph -> 0};
    zeroWaveRank = MatrixRank[zeroWave /. sNormal -> 1];
    monopoleRows = frozenRows[[{1, 2, 3, 6}]] /. {kth -> 0, kph -> 0,
      tRT -> 0, tRP -> 0, tTT -> -tRR/2, tTP -> 0, vT -> 0, vP -> 0};
    monopoleMatrix = Outer[Coefficient, Expand[monopoleRows], {cMode, aMode, vR, tRR}].DiagonalMatrix[{1, 1, 1, -1}];
    monopoleDet = Factor[rdReduce[Det[monopoleMatrix]]];
    Print["DETAIL D1 normalized determinant ", InputForm[frozenDet]];
    Print["DETAIL D1 k=0, s!=0 rank ", zeroWaveRank];
    Print["DETAIL D1 monopole frozen determinant ", InputForm[monopoleDet]];
    Print["DETAIL D1 part 1 symbol and controls"];
    controlPoint = {kr -> 0, kth -> 1, kph -> 0, sNormal -> 0, sigma -> 3, dScale -> 2, eScale -> 1/4};
    controlFields = Thread[r2MetricVariables -> UnitVector[10, 7]];
    wrongVectors = {-frozenW, sigma frozenW, DiagonalMatrix[1/{dScale, dScale, eScale}].frozenW};
    controlValues = Map[rdReduce, Join[{frozenSpatial[[1, 2]]}, Table[
      frozenSpatialTemplate[[1, 2]] /. Thread[{wR, wT, wP} -> vector], {vector, wrongVectors}]] /.
      controlFields /. controlPoint];
    Print["DETAIL D1 Eprime_rtheta correct, sign, sigma, anisotropy ", InputForm[controlValues]];
    ClearSystemCache[];

    Print["DETAIL D1 part 2 R2 comparison and flat harmonic matrices"];
    r2LoadStage[];
    r2Comparison = Block[{rdAssumptions = sigma > 0 && dScale > 0 && eScale > 0}, rdZero[
      ({frozenRicci - r2NormalRicci, frozenTrace - r2K, frozenGauge - r2H} /. kph -> 0)]];
    r2Reuse["R1_counts", "angular", "angularJets"];
    sectorSlots = {{1, 2, 3, 6}, {5, 8}, {1, 2, 3, 4, 6, 7, 9}, {5, 8, 10}};
    orbitalDegrees = {{0, 0, 1, 2}, {1, 2}, {ell - 2, ell - 1, ell, ell, ell, ell + 1, ell + 2},
      {ell - 1, ell, ell + 1}};
    expectedLeading = {1/6, -1/4, -1/48, -1/8};
    harmonicDeterminants = {};
    harmonicChecks = {};
    flatInverse = Inverse[rdFlatSpatial];
    flatRules = rdFieldRules[{lapseF, radialScaleF, azimuthScaleF, dragF}, {1, 1, 1, 0}];
    Do[
      slots = sectorSlots[[sector]];
      radialFields = (#[r] &) /@ {d10C, d10A, d10VR, d10VE, d10VB, d10TensorA, d10B, d10AxialC,
        d10G, d10J}[[slots]];
      {c, a, vr, ve, vb, tensorA, tensorB, axialC, tensorG, axialJ} =
        ReplacePart[ConstantArray[0, 10], Thread[slots -> radialFields]];
      {harmonicY, harmonicL} = {{1, 0}, {Cos[theta], 2}, {angular, l2}, {angular, l2}}[[sector]];
      harmonics = r2Harmonics[harmonicY, harmonicL];
      gradient = harmonics[[2]];
      curlGradient = harmonics[[3]];
      upperU = r2Synthesize[harmonics, {tensorA, tensorB, axialC, -tensorA/2, tensorG, axialJ}];
      shift = Prepend[(ve gradient + vb curlGradient)/r, vr harmonicY];
      loweredShift = rdFlatSpatial.shift;
      h = Block[{rdNormalToCoordinate = IdentityMatrix[4]}, rdResidualCoordinates[-a harmonicY,
        loweredShift, c harmonicY rdFlatSpatial - rdFlatSpatial.upperU.rdFlatSpatial]];
      ricci = r2FlatRicci[h, rdLambda];
      projections = Block[{gInverse = DiagonalMatrix[Prepend[Diagonal[flatInverse], -1]],
          rdNormal = {1, 0, 0, 0}, rdInverseSpatial = DiagonalMatrix[Prepend[Diagonal[flatInverse], 0]]},
        rdProject[ConstantArray[0, {4, 4}], ricci, h]];
      (* The stage-I trace expression takes covariant shift amplitudes before
         its overall lambda; substitute N v_i and lambda c to unscale it. *)
      trace = (rdTrace /. flatRules) /. rdFieldRules[{conformalF, radialShiftF, thetaShiftF},
        {rdLambda c harmonicY, loweredShift[[1]], loweredShift[[2]]}];
      momentum = ricci[[1, 2 ;; 4]] - (D[trace, #] & /@ rdSpatialCoordinates)/2;
      spatial = rdTF[ricci[[2 ;; 4, 2 ;; 4]], rdFlatSpatial, flatInverse] -
        r2Longitudinal[-r2Divergence[upperU, r2FlatConnection]/2, rdFlatSpatial, r2FlatConnection];
      scalarRows = {projections[[1]], projections[[2]] - rdLambda trace}/harmonicY;
      projection = Switch[sector,
        1, Join[scalarRows, {momentum[[1]], spatial[[1, 1]]}/harmonicY],
        2, {momentum[[3]], spatial[[1, 3]]}/(r Sin[theta]^2 curlGradient[[2]]),
        3, Join[scalarRows, {momentum[[1]]/harmonicY, momentum[[2]]/(r gradient[[1]]),
          spatial[[1, 1]]/harmonicY, spatial[[1, 2]]/(r gradient[[1]]),
          (spatial[[2, 2]]/r^2 + spatial[[1, 1]]/2)/(D[harmonicY, {theta, 2}] + harmonicL harmonicY/2)}],
        4, Join[{momentum[[3]], spatial[[1, 3]]}/(r Sin[theta]^2 curlGradient[[2]]),
          {spatial[[2, 3]]/(r^2 Sin[theta]^2 harmonics[[5, 1, 2]])}]];
      projection = (rdReduce[# //. angularJets] &) /@ projection;
      radialJets = Table[Table[Unique["d10Jet"], {Length[slots]}], {3}];
      jetRules = Thread[Flatten[Table[D[radialFields, {r, order}], {order, 0, 2}]] -> Flatten[radialJets]];
      coefficientRows = Expand[projection /. jetRules];
      leadingMatrix = Outer[Coefficient, coefficientRows, Last[radialJets]];
      leading = rdReduce[Det[leadingMatrix]];
      amplitudes = Table[Unique["d10Power"], {Length[slots]}];
      powerRules = Thread[Flatten[radialJets] -> Flatten[Table[
        D[amplitudes r^power, {r, order}], {order, 0, 2}]]];
      powerRows = Map[rdReduce, coefficientRows /. powerRules /. {r -> 1, rdLambda -> 0, l2 -> ell (ell + 1)}];
      indicialMatrix = Outer[Coefficient, Expand[powerRows], amplitudes];
      indicial = Factor[Det[indicialMatrix]];
      expectedIndicial = expectedLeading[[sector]] (Times @@ ((power - #) (power + # + 1) & /@ orbitalDegrees[[sector]]));
      componentCheck = FreeQ[coefficientRows, Alternatives @@ radialFields] &&
        FreeQ[coefficientRows, HoldPattern[Derivative[_][_][r]]] &&
        FreeQ[{coefficientRows, indicial}, theta | y[_] | Derivative[_][y][_]];
      AppendTo[harmonicDeterminants, leading];
      AppendTo[harmonicChecks, componentCheck && rdZero[{leading - expectedLeading[[sector]], indicial - expectedIndicial}]];
      Print["DETAIL D1 harmonic sector ", sector, " radial order ", 2 Length[slots],
        " leading determinant ", InputForm[leading], " static determinant ", InputForm[indicial],
        " check ", Last[harmonicChecks]];
      If[sector == 3,
        regularPowers = {0, 1, 2, 2, 2, 3, 4};
        decayingPowers = {-5, -4, -3, -3, -3, -2, -1};
        ell2Powers = Join[regularPowers, decayingPowers];
        ell2Check = rdZero[(indicial /. ell -> 2) - leading (Times @@ (power - ell2Powers))] &&
          And @@ Table[Length[NullSpace[indicialMatrix /. {ell -> 2, power -> exponent}]] ==
            Count[ell2Powers, exponent], {exponent, DeleteDuplicates[ell2Powers]}];
        Print["DETAIL D1 polar ell=2 regular and decaying powers ", InputForm[{regularPowers, decayingPowers}],
          " check ", ell2Check]];
      ClearSystemCache[],
      {sector, Length[sectorSlots]}];
    rdFinish["D1", {{"D1_raw_symbol_and_R2_overlap", covariantRows && r2Comparison},
      {"D1_determinant_and_off_cone_rank", covariantRows && rdZero[frozenDet - qSquared^8 alignedWaveFactor^2/384] &&
        radialStatic == 10 && angularStatic == 10},
      {"D1_cone_rank_and_TT_kernel", coneRank},
      {"D1_zero_wave_rank", zeroWaveRank == 5 && rdZero[zeroWave - sNormal^2 (zeroWave /. sNormal -> 1)]},
      {"D1_Eprime_off_diagonal_block", ! diagonalClaim && rdZero[offDiagonal - expectedOffDiagonal]},
      {"D1_harmonic_leading_matrices_and_static_exponents", And @@ harmonicChecks && ell2Check},
      {"D1_monopole_lambda_free_determinant", FreeQ[monopoleDet, sNormal] &&
        rdZero[{monopoleDet - kr^8/6, monopoleDet - First[harmonicDeterminants] kr^8}]},
      {"CONTROL_D1_reverse_W_sign", controlValues[[1 ;; 2]] === {1/2, -1/2}},
      {"CONTROL_D1_omit_sigma_at_row_level", controlValues[[{1, 3}]] === {1/2, 3/2}},
      {"CONTROL_D1_omit_anisotropy_at_row_level", controlValues[[{1, 4}]] === {1/2, 1/4}}}],
    780, (Print["D1 internal time limit"]; Exit[124])]],

  "D2" -> HoldComplete[TimeConstrained[
    Print["DETAIL D2 part 1 two shears and the axial TT mode"];
    r2Reuse["D1_frozen", "frozenWave", "frozenRows"];
    r2Reuse["R3_witnesses", "variables", "axialTT"];
    branches = Tuples[{-1, 1}, 2];
    nullRules = ({kr -> 0, kth -> #[[1]] waveMagnitude, kph -> 0, sNormal -> I #[[2]] waveMagnitude,
      sigma -> 1, dScale -> 1, eScale -> 1} &) /@ branches;
    polarRows = (frozenRows /. polar /. # &) /@ nullRules;
    axialRows = (frozenRows /. axialLong /. # &) /@ nullRules;
    expectedShear = (-(Times @@ #) waveMagnitude^2 shearAmplitude/2 &) /@ branches;
    witnessCheck = rdZero[{polarRows - Outer[Times, expectedShear, UnitVector[10, 3]],
      axialRows - Outer[Times, expectedShear, UnitVector[10, 5]]}] &&
      And @@ ((! rdZero[#]) & /@ (expectedShear /. {waveMagnitude -> 1, shearAmplitude -> 1}));
    ttRows = (Join[frozenRows, {frozenTrace}, frozenGauge] /. axialTT /. # &) /@ nullRules;
    Print["DETAIL D2 Mt_r and Mt_phi at the two signed angular and frequency branches ",
      InputForm[{polarRows[[All, 3]], axialRows[[All, 5]]}]];
    ClearSystemCache[];

    Print["DETAIL D2 part 2 original W5 rows"];
    spaceMetric = r2Eye;
    spacetimeInverse = r2Eta;
    r2Reuse["W5_subsidiary_symbol_v2.wls", "shear", "witnessVector"];
    oldRows = (witnessImposed /. {Abs[kth] -> waveMagnitude, kth -> # waveMagnitude} &) /@ {-1, 1};
    oldMomentum = (witnessMomentum /. {Abs[kth] -> waveMagnitude, kth -> # waveMagnitude} &) /@ {-1, 1};
    oldCheck = rdZero[{oldRows, oldMomentum - {1, -1} waveMagnitude^2 shearAmplitude/2}];
    Print["DETAIL D2 original W5 untested radial momentum ", InputForm[oldMomentum]];
    ClearSystemCache[];
    rdFinish["D2", {{"D2_longitudinal_shears_violate_named_momenta", witnessCheck},
      {"D2_axial_TT_kernel_and_zero_gauge", rdZero[ttRows]},
      {"CONTROL_D2_restore_W5_rows", oldCheck && ! rdZero[oldMomentum /. {waveMagnitude -> 1, shearAmplitude -> 1}]}}],
    780, (Print["D2 internal time limit"]; Exit[124])]],

  "D3" -> HoldComplete[TimeConstrained[
    Print["DETAIL D3 part 1 trace reversal and frozen subsidiary symbol"];
    rdHeld = ReadList[rdDonor, HoldComplete[Expression]];
    wave = {kr, kth, kph};
    qSquared = wave.wave;
    spatialPhase = Exp[I wave.rdSpatialCoordinates];
    zeroSliceConnection = ConstantArray[0, {3, 3, 3}];
    scalar = traceAmplitude spatialPhase;
    vector = {wrAmplitude, wtAmplitude, wpAmplitude} spatialPhase;
    scalarGradient = (D[scalar, #] &) /@ rdSpatialCoordinates;
    eTensor = r2Longitudinal[vector, r2Eye, zeroSliceConnection];
    frozenQ = Block[{rdNormalToCoordinate = IdentityMatrix[4]}, rdResidualCoordinates[
      sNormal scalar, scalarGradient/2, eTensor - r2Eye sNormal scalar/3]];
    frozenG = frozenQ - r2Eta rdContract[r2Eta, frozenQ]/2;
    frozenProjections = Block[{gInverse = r2Eta, rdNormal = {1, 0, 0, 0},
        rdInverseSpatial = DiagonalMatrix[{0, 1, 1, 1}]},
      rdProject[ConstantArray[0, {4, 4}], frozenQ, ConstantArray[0, {4, 4}]]];
    residualCheck = rdZero[{frozenProjections[[1]], frozenProjections[[2]] - sNormal scalar,
      frozenQ[[1, 2 ;; 4]] - scalarGradient/2,
      rdTF[frozenQ[[2 ;; 4, 2 ;; 4]], r2Eye, r2Eye] - eTensor,
      frozenG[[1, 1]], frozenG[[1, 2 ;; 4]] - scalarGradient/2,
      frozenG[[2 ;; 4, 2 ;; 4]] - eTensor - r2Eye 2 sNormal scalar/3}];
    frozenDivergence = Block[{gBackground = r2Eta, gInverse = r2Eta, rdLambda = sNormal,
        connectionBackground = ConstantArray[0, {4, 4, 4}]}, rdTraceReversedDivergence[frozenQ]];
    frozenDivergence = Map[rdReduce, frozenDivergence/spatialPhase];
    frozenSymbol = Outer[Coefficient, Expand[frozenDivergence], {traceAmplitude, wrAmplitude, wtAmplitude, wpAmplitude}];
    expectedFrozen = ArrayFlatten[{{{{-qSquared/2}}, {{0, 0, 0}}},
      {Transpose[{I sNormal wave/6}], -qSquared r2Eye - Outer[Times, wave, wave]/3}}];
    frozenDet = Factor[Det[frozenSymbol]];
    frozenCheck = rdZero[{frozenSymbol - expectedFrozen, frozenDet - 2 qSquared^4/3}] && FreeQ[frozenDet, sNormal];
    Print["DETAIL D3 frozen symbol and determinant ", InputForm[{frozenSymbol, frozenDet}], " check ", frozenCheck];
    ClearSystemCache[];

    Print["DETAIL D3 part 2 non-frozen Bianchi rows in twisted Minkowski coordinates"];
    (* Here r is cylindrical rho and theta is z. Locally dT = dt + dphi.
       The t slices are spacelike for r > 1. This chart tests the shift
       and lapse gradients in vacuum without requiring curvature jets. *)
    localAssumptions = r > 1;
    localPhiMetric = r^2 - 1;
    localLapse = r/Sqrt[localPhiMetric];
    localShift = -1/localPhiMetric;
    localVolume = Sqrt[localPhiMetric];
    localMetric = {{-1, 0, 0, -1}, {0, 1, 0, 0}, {0, 0, 1, 0}, {-1, 0, 0, localPhiMetric}};
    localInverse = Simplify[Inverse[localMetric], localAssumptions];
    localSpatial = localMetric[[2 ;; 4, 2 ;; 4]];
    localSpatialInverse = Inverse[localSpatial];
    localFrame = rdNormalToCoordinate /. {rdN -> localLapse, rdDrag -> -localShift};
    localSpacetimeConnection = Block[{gBackground = localMetric, gInverse = localInverse,
        hPerturbation = ConstantArray[0, {4, 4}], coordinates = {t, r, theta, phi},
        gPerturbed, inversePerturbed, connectionSeries, connectionBackground, eps},
      Scan[rdUseDonor, {"gPerturbed", "inversePerturbed", "connectionSeries", "connectionBackground"}];
      connectionBackground];
    localSliceConnection = Simplify[localSpacetimeConnection[[2 ;; 4, 2 ;; 4, 2 ;; 4]] +
      Outer[Times, {0, 0, localShift}, localSpacetimeConnection[[1, 2 ;; 4, 2 ;; 4]]], localAssumptions];
    localScalar = d10Trace[r, theta];
    localVector = {d10Wr[r, theta], d10Wt[r, theta], d10Wp[r, theta]};
    localGradient = (D[localScalar, #] &) /@ rdSpatialCoordinates;
    localLongitudinal = r2Longitudinal[localVector, localSpatial, localSliceConnection];
    localQ = Block[{rdNormalToCoordinate = localFrame}, rdResidualCoordinates[rdLambda localScalar/localLapse,
      localGradient/2, localLongitudinal - localSpatial rdLambda localScalar/(3 localLapse)]];
    localDivergence = Block[{gBackground = localMetric, gInverse = localInverse,
        connectionBackground = localSpacetimeConnection, rdAssumptions = localAssumptions},
      rdTraceReversedDivergence[localQ]];

    (* For any stationary circular donor, the two Killing columns have
       Z^t_t = Z^t_phi = 0 and meridional currents N D^i K/2 + beta^phi Z^i_phi
       and Z^i_phi = gamma_phiphi D^i W^phi. In the spatial divergence,
       Z^ti = -D^i K/(2N). The shift derivative contracts with D_phi K = 0.
       The isotropic stress contributes 2 lambda D_i K/(3N) and the time
       derivative contributes -lambda D_i K/(2N). *)
    localAxialCurrent = localLapse localVolume localPhiMetric localSpatialInverse.
      ((D[localVector[[3]], #] &) /@ rdSpatialCoordinates);
    localScalarCurrent = localLapse^2 localVolume localSpatialInverse.localGradient/2;
    localAxialOperator = Sum[D[localAxialCurrent[[j]], rdSpatialCoordinates[[j]]], {j, 3}]/(localLapse localVolume);
    localScalarOperator = Sum[D[localScalarCurrent[[j]], rdSpatialCoordinates[[j]]], {j, 3}]/(localLapse localVolume);
    localShiftCoupling = ((D[localShift, #] &) /@ rdSpatialCoordinates).localAxialCurrent/(localLapse localVolume);
    localVectorOperator = localSpatial.r2Divergence[
      localLapse localSpatialInverse.localLongitudinal.localSpatialInverse, localSliceConnection];
    localPredicted = Join[{localScalarOperator + localShift localAxialOperator + localShiftCoupling},
      (localVectorOperator[[1 ;; 2]] + rdLambda localGradient[[1 ;; 2]]/6)/localLapse, {localAxialOperator}];

    rdUseDonor["jets[value_]"];
    noTrace = rdFieldRules[{d10Trace}, {0}];
    noAxial = rdFieldRules[{d10Wp}, {0}];
    onlyAxial = rdFieldRules[{d10Trace, d10Wr, d10Wt}, {0, 0, 0}];
    nonFrozenCheck = Block[{rdAssumptions = localAssumptions}, rdZero[localDivergence - localPredicted]];
    scalarEquation = localDivergence[[1]] - localShift localDivergence[[4]];
    axialCoupling = Block[{rdAssumptions = localAssumptions}, rdReduce[scalarEquation - (scalarEquation /. noAxial)]];
    meridionalRows = localLapse localDivergence[[2 ;; 3]];
    lambdaCoupling = Block[{rdAssumptions = localAssumptions},
      Map[rdReduce, meridionalRows - (meridionalRows /. rdLambda -> 0)]];
    phiFreeClaim = rdZero[axialCoupling];
    lambdaFreeClaim = rdZero[lambdaCoupling];
    couplingWitnesses = {(axialCoupling /. rdFieldRules[{d10Wp}, {r}]) /. r -> 2,
      (lambdaCoupling /. rdFieldRules[{d10Trace}, {r + theta}]) /. rdLambda -> 1};
    Print["D3_K_equation_is_free_of_W_phi ", phiFreeClaim];
    Print["D3_meridional_rows_are_lambda_free ", lambdaFreeClaim];
    Print["DETAIL D3 K and meridional couplings ", InputForm[{axialCoupling, lambdaCoupling}]];
    triangular = Block[{rdAssumptions = localAssumptions}, rdZero[{
      localDivergence[[4]] - (localDivergence[[4]] /. onlyAxial),
      (scalarEquation /. noAxial) - localScalarOperator,
      axialCoupling - localShiftCoupling,
      (meridionalRows /. noTrace) - localVectorOperator[[1 ;; 2]],
      meridionalRows - (meridionalRows /. noAxial),
      lambdaCoupling - rdLambda localGradient[[1 ;; 2]]/6}]];
    Print["DETAIL D3 non-frozen divergence and triangular order ", {nonFrozenCheck, triangular}];
    ClearSystemCache[];

    Print["DETAIL D3 part 3 varied ADM trace and off-shell projection controls"];
    localExtrinsic = Simplify[-localLapse localSpacetimeConnection[[1, 2 ;; 4, 2 ;; 4]], localAssumptions];
    Print["DETAIL D3 background slice K_rphi and trace ",
      InputForm[{localExtrinsic[[1, 3]], rdContract[localSpatialInverse, localExtrinsic]}]];
    spatialChange = {{0, 0, 1}, {0, 0, 0}, {1, 0, 0}};
    localMetricChange = Block[{rdNormalToCoordinate = localFrame}, rdResidualCoordinates[0, {1, 0, 0}, spatialChange]];
    localConnectionChange = Block[{gBackground = localMetric, gInverse = localInverse,
        hPerturbation = localMetricChange Exp[rdLambda t], coordinates = {t, r, theta, phi},
        gPerturbed, inversePerturbed, connectionSeries, connectionVariation, eps},
      Scan[rdUseDonor, {"gPerturbed", "inversePerturbed", "connectionSeries", "connectionVariation"}];
      connectionVariation[[1, 2 ;; 4, 2 ;; 4]] Exp[-rdLambda t]];
    fullTrace = rdContract[localSpatialInverse, -localLapse localConnectionChange] -
      rdContract[localSpatialInverse.spatialChange.localSpatialInverse, localExtrinsic];
    traceWithoutLapseGradient = Tr[r2Gradient[{1, 0, 0}, localSliceConnection]];
    lapseGradient = D[localLapse, r]/localLapse;
    lapseCheck = Block[{rdAssumptions = localAssumptions},
      rdZero[{localExtrinsic[[1, 3]] - 1/Sqrt[localPhiMetric], rdContract[localSpatialInverse, localExtrinsic],
        fullTrace - 1/r, fullTrace - traceWithoutLapseGradient - lapseGradient,
        lapseGradient + 1/(r localPhiMetric)}] && ! rdZero[lapseGradient /. r -> 2]];
    Print["DETAIL D3 K with and without lapse gradient ",
      InputForm[Simplify[{fullTrace, traceWithoutLapseGradient}, localAssumptions]]];
    r2Reuse["W4_gauge_subtraction_bianchi.wls", "flatMetric", "offShellWitness"];
    rawOffShellMomentum = (flatNormal.qChange)[[2]];
    offShellDifference = normalProjection[[2]] - rawOffShellMomentum;
    projectionControl = offShellWitness && rdZero[offShellDifference - 4 Pi (energy - pressure)/r^2] &&
      ! rdZero[offShellDifference /. {energy -> 2, pressure -> 1, r -> 1}];
    Print["DETAIL D3 W4 omitted delta n . Q0 contribution ", InputForm[rdReduce[offShellDifference]]];
    ClearSystemCache[];
    rdFinish["D3", {{"D3_trace_reversed_residual_components", residualCheck},
      {"D3_frozen_subsidiary_determinant", frozenCheck},
      {"D3_nonfrozen_divergence_and_triangular_order", nonFrozenCheck && triangular},
      {"D3_proposed_decoupled_rows_refuted", ! phiFreeClaim && ! lambdaFreeClaim &&
        rdZero[{couplingWitnesses[[1]] - 4/3, couplingWitnesses[[2]] - {1/6, 1/6}}]},
      {"CONTROL_D3_omit_delta_n_Q0_off_shell", projectionControl},
      {"CONTROL_D3_omit_lapse_gradient_from_K", lapseCheck}}],
    780, (Print["D3 internal time limit"]; Exit[124])]],

  "D4" -> HoldComplete[TimeConstrained[
    Print["DETAIL D4 part 1 forced Bianchi coefficients"];
    rdHeld = ReadList[rdDonor, HoldComplete[Expression]];
    rdUseDonor["jets[value_]"];
    r2Reuse["D3_nonfrozen", "localAssumptions", "localPredicted"];
    (* Take the source term from R5's held off-shell identity. Q0 = 0
       removes the connection and varied-projection corrections. *)
    sourceAssignments = Cases[rdSections["R5"], HoldPattern[Set[reconstructedForcing, expression_]] :>
      HoldComplete[expression], Infinity];
    If[Length[sourceAssignments] =!= 1, Print["Cannot isolate the R5 conservation forcing"]; Exit[2]];
    j = {sourceTime, sourceRadial, sourceTheta, sourcePhi};
    forcing = ReleaseHold[First[sourceAssignments] /. {HoldPattern[backgroundCorrection] -> 0,
      HoldPattern[rdTraceReversedDivergence[_]] -> 0}] /. Thread[Array[deltaMatterDivergence, 4] -> j];
    forcedTransform = {{0, 0, 0, 1}, {1, 0, 0, -localShift}, {0, localLapse, 0, 0}, {0, 0, localLapse, 0}};
    forcedRows = forcedTransform.(localDivergence - forcing);
    predictedForced = Join[{localAxialOperator + 8 Pi sourcePhi,
      localScalarOperator + localShiftCoupling + 8 Pi (sourceTime - localShift sourcePhi)},
      localVectorOperator[[1 ;; 2]] + rdLambda localGradient[[1 ;; 2]]/6 + 8 Pi localLapse j[[2 ;; 3]]];
    forcedChecks = Block[{rdAssumptions = localAssumptions}, rdZero /@ (forcedRows - predictedForced)];
    sourceMatrix = Outer[Coefficient, Expand[forcedRows], j];
    sourceCheck = Block[{rdAssumptions = localAssumptions},
      rdZero[sourceMatrix - 8 Pi forcedTransform] &&
      TrueQ[rdReduce[Det[sourceMatrix] != 0]]];
    sourceControl = sourceCheck && rdZero[(sourceMatrix[[2, 4]] + 8 Pi localShift)] &&
      ! rdZero[sourceMatrix[[2, 4]] /. r -> 2];
    Print["DETAIL D4 N^(-1) D_i(N gamma_phiphi D^i W^phi) = -8 Pi J_phi ", forcedChecks[[1]]];
    Print["DETAIL D4 (2 N)^(-1) D_i(N^2 D^i K) = -8 Pi (J_t - beta^phi J_phi) - gamma_phiphi D_i beta^phi D^i W^phi ",
      forcedChecks[[2]]];
    Print["DETAIL D4 D^j(N (L W)_jr) + (lambda/6) D_r K = -8 Pi N J_r ", forcedChecks[[3]]];
    Print["DETAIL D4 D^j(N (L W)_jtheta) + (lambda/6) D_theta K = -8 Pi N J_theta ", forcedChecks[[4]]];
    ClearSystemCache[];

    Print["DETAIL D4 part 2 homogeneous boundary identities and reverse implication"];
    zeroTrace = rdFieldRules[{d10Trace}, {0}];
    zeroGauge = rdFieldRules[{d10Trace, d10Wr, d10Wt, d10Wp}, {0, 0, 0, 0}];
    onlyLongitudinal = localDivergence /. zeroTrace;
    workChecks = Block[{rdAssumptions = localAssumptions, rdN = localLapse, rdSpatialMetric = localSpatial,
        rdSpatialInverse = localSpatialInverse, volume = localVolume, connection = localSliceConnection,
        eTensor = localLongitudinal, actualDivergence = onlyLongitudinal,
        axialCurrent = localAxialCurrent, scalarCurrent = localScalarCurrent},
      r2Reuse["R5_auxiliaries", "secondVector", "weightedIdentity"];
      r2Reuse["R5_auxiliaries", "currentTests", "scalarWork"];
      {spatialBianchi, weightedIdentity, scalarWork}];
    legacyWeightCheck = Block[{rdAssumptions = localAssumptions},
      TrueQ[rdReduce[localLapse > 0 && localVolume > 0 && localPhiMetric > 0]]];
    weightChecks = (TrueQ[Simplify[# > 0, localAssumptions]] &) /@
      {localLapse, localVolume, localPhiMetric};
    Print["DETAIL D4 spatial Bianchi at K=0 ", workChecks[[1]]];
    Print["DETAIL D4 weighted longitudinal work identity ", workChecks[[2]]];
    Print["DETAIL D4 scalar current work identities ", workChecks[[3]]];
    Print["DETAIL D4 positive lapse ", weightChecks[[1]]];
    Print["DETAIL D4 positive volume ", weightChecks[[2]]];
    Print["DETAIL D4 positive axial metric ", weightChecks[[3]]];
    Print["DETAIL D4 default weight guard ", legacyWeightCheck];
    boundaryCheck = And @@ Join[workChecks, weightChecks];
    (* Apply the two scalar work identities in order, then the tensor
       identity. Regularity and homogeneous Dirichlet data remove the
       surface work, constant fields and conformal Killing kernel. The
       recovery W = 0 is equivalent to deltaH = 0 for sigma > 0. *)
    reverseCheck = Block[{rdAssumptions = localAssumptions},
      rdZero[(forcedRows /. zeroGauge) - sourceMatrix.j] && sourceCheck];
    Print["DETAIL D4 weighted work and zero-defect converse ", {boundaryCheck, reverseCheck}];
    ClearSystemCache[];
    rdFinish["D4", {{"D4_axial_J_phi", forcedChecks[[1]]},
      {"D4_scalar_J_t_and_J_phi", forcedChecks[[2]]},
      {"D4_meridional_J_r_and_J_theta", And @@ forcedChecks[[3 ;; 4]]},
      {"D4_homogeneous_Dirichlet_zero_defect_iff_J_zero", And @@ forcedChecks && boundaryCheck && reverseCheck},
      {"CONTROL_D4_omit_shift_from_scalar_source", sourceControl}}],
    780, (Print["D4 internal time limit"]; Exit[124])]]

  , "D5" -> HoldComplete[TimeConstrained[
    Print["DETAIL D5 part 1 D1 polar rows and flat subsidiary modes"];
    flatDomain = r > 0;
    frequencyDomain = flatDomain && rdLambda != 0;
    degree = 2;
    angularEigenvalue = degree (degree + 1);
    r2LoadStage[];
    r2Reuse["R1_counts", "angular", "angularJets"];
    r2Reuse["D1_harmonics", "sectorSlots", "sectorSlots"];
    r2Reuse["D1_harmonics", "flatInverse", "flatRules"];
    (* Expose the held harmonic loop body to r2Reuse and run just the
       sector-3 assignments through radial coefficient extraction. *)
    polarBodies = Cases[rdSections["D1"],
      HoldPattern[Do[body_, {sector, Length[sectorSlots]}]] :> HoldComplete[body], Infinity];
    If[Length[polarBodies] =!= 1, Print["Cannot isolate the D1 harmonic loop"]; Exit[2]];
    polarSection = First[polarBodies] /. HoldPattern[HoldComplete[body_]] :> HoldComplete[TimeConstrained[body]];
    Block[{rdSections = Append[rdSections, "D5PolarRows" -> polarSection], sector = 3},
      r2Reuse["D5PolarRows", "slots", "coefficientRows"]];
    polarRows = coefficientRows /. l2 -> angularEigenvalue;
    harmonicRules = Join[angularJets, {l2 -> angularEigenvalue}];
    upperDivergence = r2Divergence[upperU, r2FlatConnection];
    defectRows = {trace/harmonicY, upperDivergence[[1]]/harmonicY, r upperDivergence[[2]]/gradient[[1]]};
    defectRows = Map[rdReduce[# //. harmonicRules, flatDomain] &, defectRows] /. jetRules;

    (* D3 gives Delta K=0 and div L W=-(lambda/6) grad K. Obtain the
       polar longitudinal pencil and vector Laplacian from the R2 geometry. *)
    vectorFields = {d5VectorR[r], d5VectorE[r]};
    vectorJets = Flatten[Table[D[vectorFields, {r, order}], {order, 0, 2}]];
    vectorLongitudinal = r2Longitudinal[shift /. Thread[{vr, ve} -> vectorFields], rdFlatSpatial, r2FlatConnection];
    vectorTensorRows = Block[{rdSections = Append[rdSections, "D5PolarRows" -> polarSection], sector = 3,
        spatial = vectorLongitudinal, projection},
      r2Reuse["D5PolarRows", "projection", "projection"];
      Map[rdReduce[# //. harmonicRules, flatDomain] &, projection[[5 ;; 7]]]];
    vectorDivTensor = r2Divergence[flatInverse.vectorLongitudinal.flatInverse, r2FlatConnection];
    longitudinalRows = Map[rdReduce[# //. harmonicRules, flatDomain] &,
      {vectorDivTensor[[1]]/harmonicY, r vectorDivTensor[[2]]/gradient[[1]]}];
    divergenceRow = r2RadialVectorDiv[vectorFields, angularEigenvalue];
    laplaceRows = longitudinalRows - {D[divergenceRow, r], divergenceRow/r}/3;
    powerAmplitudes = {radialAmplitude, tangentialAmplitude};
    vectorPowerRules = Thread[vectorJets -> Flatten[Table[D[r^vectorPower powerAmplitudes, {r, order}], {order, 0, 2}]]];
    {longitudinalPencil, laplacePencil, divergencePencil} =
      (Outer[Coefficient, Expand[(# /. vectorPowerRules) /. r -> 1], powerAmplitudes] &) /@
      {longitudinalRows, laplaceRows, {divergenceRow}};
    longitudinalDet = Factor[Det[longitudinalPencil]];
    pencilCheck = rdZero[longitudinalDet - (4/3) (vectorPower - 3) (vectorPower - 1) *
      (vectorPower + 2) (vectorPower + 4)];
    scalarSeed = r^-3;
    scalarGradient = {D[scalarSeed, r], scalarSeed/r};
    {wFast, wSlow} = r2PolarWKernel[degree, -3];
    (* The radial trial r^-2 e_R has divergence zero. The particular
       coefficient is set by the radial subsidiary row and tested in both. *)
    forcingPivot = (longitudinalPencil /. vectorPower -> -2)[[1, 1]];
    laplaceZero = laplacePencil /. vectorPower -> 0;
    shiftConstraint = {(laplacePencil /. vectorPower -> -2)[[2]],
      First[divergencePencil /. vectorPower -> -2]};
    conformalPivot = r2MasterLap[1/r, angularEigenvalue, 0] /. r -> 1;
    If[!(And @@ (TrueQ[Simplify[# != 0, True]] & /@
        {forcingPivot, conformalPivot, Det[laplaceZero], Det[shiftConstraint]})),
      Print["D5 singular subsidiary lift pivots"]; Exit[1]];
    wTrace = -((r^4 scalarGradient[[1]]) /. r -> 1) r^-2 {1, 0}/(6 forcingPivot);
    conformalSlow = (r2RadialVectorDiv[wSlow, angularEigenvalue] /. r -> 1)/(r conformalPivot);
    shiftFast = r^-2 LinearSolve[shiftConstraint, {2, 0}];
    shiftSlow = LinearSolve[laplaceZero,
      r^2 (2 wSlow - {D[conformalSlow, r], conformalSlow/r}/2) /. r -> 1];
    shiftTrace = LinearSolve[laplaceZero, 2 wTrace /. r -> 1];
    shiftStaticTrace = r^-2 LinearSolve[shiftConstraint, {0, 1}];
    subsidiarySeeds = {wFast, wSlow, rdLambda wTrace};
    subsidiaryChecks = MapThread[Function[{seed, kSeed},
      With[{seedRules = Thread[vectorJets -> Flatten[Table[D[seed, {r, order}], {order, 0, 2}]]]},
        rdZero[{r2MasterLap[kSeed, angularEigenvalue, 0],
          (longitudinalRows /. seedRules) + rdLambda {D[kSeed, r], kSeed/r}/6}]]],
      {subsidiarySeeds, {0, 0, scalarSeed}}];
    metricTensorLifts = Table[With[{seedRules = Thread[vectorJets -> Flatten[Table[D[seed, {r, order}], {order, 0, 2}]]]},
      Map[rdReduce[#, flatDomain] &, vectorTensorRows /. seedRules]], {seed, {shiftFast, shiftSlow, shiftTrace}}];
    Print["DETAIL D5 polar div L determinant ", InputForm[longitudinalDet], " subsidiary checks ", subsidiaryChecks];
    ClearSystemCache[];

    Print["DETAIL D5 part 2 bounded exterior lifts, static limits and raw rows"];
    (* r8PolarColumns maps R5's P_h to {P_h,B_h,G_h} via the held R1
       reconstruction. Keep c,a,v_R,v_E and reverse the tensor signs for U. *)
    {physicalAmplitudes, physicalFields} = r8PolarColumns[degree, rdLambda, "Singular"];
    tensorSign = DiagonalMatrix[{1, 1, 1, 1, -1, -1, -1}];
    {rawClock, conformalColumn, rawShift, rawWave} = Table[
      tensorSign.(physicalFields[[1 ;; 7]] /. Thread[physicalAmplitudes -> UnitVector[7, index]]), {index, {1, 2, 3, 7}}];
    waveColumn = rdLambda^2 rawWave/3;
    clockColumn = rawClock - 12 waveColumn/rdLambda^2;
    shiftColumn = rawShift - 2 rdLambda rawClock;
    clockTensor = -clockColumn[[5 ;; 7]];
    clockStatic = Map[Limit[#, rdLambda -> 0, Assumptions -> flatDomain] &, clockTensor];
    (* Cancel the harmonic Hessian poles by adding the R5 clock made regular at lambda=0.
       The first lift has t=L shiftFast, Delta t=4 TF Hess(r^-3 Y).
       The other two require the common analytic TT clock remainder R:
       (lambda^2-Delta) R=-t_clock(0). For the W_slow source, 2 L W_slow
       equals -16 t_clock(0). For the K source, L(v_static+2 W_K/lambda)
       equals (2/3) t_clock(0). The three metric lifts are elementary. *)
    clockRemainder = (clockTensor - clockStatic)/rdLambda^2;
    fastColumn = Join[{0, -4 scalarSeed}, rdLambda shiftFast, -metricTensorLifts[[1]]];
    slowColumn = Join[{conformalSlow, 0}, rdLambda shiftSlow, -metricTensorLifts[[2]] - 16 clockRemainder];
    traceColumn = Join[{0, 0}, shiftStaticTrace + rdLambda^2 shiftTrace,
      -rdLambda (metricTensorLifts[[3]] - 2 clockRemainder/3)];
    columnNames = {"clock", "conformal", "shift", "outgoing", "W_fast", "W_slow", "K"};
    columns = Map[Expand, {clockColumn, conformalColumn, shiftColumn, waveColumn, fastColumn, slowColumn, traceColumn}, {2}];
    staticColumns = Map[rdReduce[Limit[#, rdLambda -> 0, Assumptions -> flatDomain], flatDomain] &, columns, {2}];
    MapThread[Print["DETAIL D5 column ", #1, " ", InputForm[#2]] &, {columnNames, columns}];
    Print["DETAIL D5 lambda=0 values in column order ", InputForm[staticColumns]];
    staticPowers = {-3, -3, -4, -5, -3, -1, -2};
    staticChecks = MapThread[Function[{column, exponent},
      rdZero[column - r^exponent (column /. r -> 1)] &&
        (Or @@ (TrueQ[Simplify[# != 0, flatDomain]] & /@ column))], {staticColumns, staticPowers}];

    {regularAmplitudes, regularFields} = r8PolarColumns[degree, rdLambda, "Regular"];
    growingColumn = tensorSign.(regularFields[[1 ;; 7]] /. Thread[regularAmplitudes -> UnitVector[7, 1]]);
    alteredColumn = ReplacePart[fastColumn, 5 -> 2 fastColumn[[5]]];
    testedColumns = Join[columns, staticColumns, {alteredColumn, growingColumn}];
    testedJetRules = Table[Thread[Flatten[radialJets] -> Flatten[Table[D[column, {r, order}], {order, 0, 2}]]],
      {column, testedColumns}];
    rowResiduals = Table[With[{at = If[8 <= index <= 14, {rdLambda -> 0}, {}],
        domain = If[8 <= index <= 14, flatDomain, frequencyDomain]},
      Map[rdReduce[#, domain] &, (polarRows /. testedJetRules[[index]]) /. at]], {index, Length[testedColumns]}];
    zeroRowChecks = rdZero /@ rowResiduals;
    defectValues = Table[With[{at = If[index <= 7, {}, {rdLambda -> 0}],
        domain = If[index <= 7, frequencyDomain, flatDomain]},
      Map[rdReduce[#, domain] &, (defectRows /. testedJetRules[[index]]) /. at]], {index, 14}];
    defectTargets = Join[ConstantArray[{0, 0, 0}, 4], MapThread[Prepend[-2 #1, #2] &,
      {subsidiarySeeds, {0, 0, scalarSeed}}]];
    defectCheck = rdZero[{defectValues[[1 ;; 7]] - defectTargets,
      defectValues[[8 ;; 14]] - (defectTargets /. rdLambda -> 0)}] &&
      And @@ (Or @@ (TrueQ[Simplify[# != 0, flatDomain]] & /@ #) & /@ defectTargets[[5 ;; 7]]);
    MapThread[Print["DETAIL D5 defects ", #1, " {K,deltaH_R,deltaH_E} ", InputForm[#2]] &,
      {columnNames[[5 ;; 7]], defectValues[[5 ;; 7]]}];
    Print["DETAIL D5 seven raw row checks by column, nonzero and zero lambda ", {zeroRowChecks[[1 ;; 7]], zeroRowChecks[[8 ;; 14]]}];
    Print["DETAIL D5 static powers in column order ", staticPowers, " checks ", staticChecks];
    ClearSystemCache[];

    Print["DETAIL D5 part 3 decay obstruction and exact Cauchy rank"];
    (* Split off the outgoing phase. Its modulus is at most one for
       Re(lambda)>=0. Every term with a positive power of 1/r then decays. *)
    inverseRadiusColumns = Map[Expand, (Join[columns, {growingColumn}] /.
      Exp[-rdLambda r] -> outgoingPhase) /. r -> 1/inverseRadius, {2}];
    boundedChecks = (AllTrue[#, PolynomialQ[#, {inverseRadius, outgoingPhase}] &] &) /@ inverseRadiusColumns;
    tails = MapThread[If[#2, #1 /. inverseRadius -> 0, ConstantArray[Indeterminate, 7]] &,
      {inverseRadiusColumns, boundedChecks}];
    decayChecks = MapThread[#2 && rdZero[#1] &, {tails, boundedChecks}];
    staticDecayChecks = Map[Function[column, rdZero[Map[Limit[#, r -> Infinity] &, column]]], staticColumns];
    shiftTails = Transpose[tails[[{6, 7}, 3 ;; 4]]];
    tailDet = Factor[Det[shiftTails]];
    (* A growing harmonic K forces growth of v_R by integrating the trace
       definition. Once K is bounded, a growing Euler mode of W forces
       growth of a tensor amplitude by integrating its divergence definition.
       The nonzero determinant excludes cancellation of the two constant
       shift tails. The R5 columns span the outgoing-class K=W=0 complement. *)
    obstructionCheck = decayChecks[[1 ;; 7]] === {True, True, True, True, True, False, False} &&
      rdZero[tails[[{6, 7}, {1, 2, 5, 6, 7}]]] && FreeQ[shiftTails, outgoingPhase] &&
      rdZero[tailDet - rdLambda^3/48] && TrueQ[Simplify[tailDet != 0, rdLambda != 0]];
    Print["D5_all_seven_outgoing_class_columns_decay_at_nonzero_lambda ", And @@ decayChecks[[1 ;; 7]]];
    Print["DETAIL D5 constant shifts {v_R,v_E}, columns W_slow and K ", InputForm[shiftTails],
      " determinant ", InputForm[tailDet]];
    Print["DETAIL D5 strictly decaying column flags, nonzero and zero lambda ", {decayChecks[[1 ;; 7]], staticDecayChecks}];
    alteredRows = rowResiduals[[15]] /. {r -> 1, rdLambda -> 1};
    Print["DETAIL D5 changed coefficient rows at r=lambda=1 ", InputForm[alteredRows]];
    Print["DETAIL D5 growing control satisfies rows and decays ", {zeroRowChecks[[16]], decayChecks[[8]]}];

    (* Form the full 14x7 traces. Project to {a,c,v_E,t_RR,K,W_R,W_E}
       via D1's first jets. A nonzero projected determinant certifies the
       full column rank with an exact margin and keeps the zeros explicit. *)
    edgeProjection = Outer[Coefficient, Expand[Join[radialFields[[{2, 1, 4}]], {-radialFields[[5]]}] /. jetRules],
      Flatten[radialJets[[1 ;; 2]]]];
    edgeProjection = Join[edgeProjection, Outer[Coefficient, Expand[DiagonalMatrix[{1, -1/2, -1/2}].defectRows],
      Flatten[radialJets[[1 ;; 2]]]]];
    edgeTrace = Transpose[(Join[#, D[#, r]] &) /@ columns] /. r -> 1;
    staticTrace = Transpose[(Join[#, D[#, r]] &) /@ staticColumns] /. r -> 1;
    edgeWitness = Map[rdReduce[#, rdLambda != 0] &, (edgeProjection /. r -> 1).edgeTrace, {2}];
    staticWitness = Map[rdReduce[#, True] &, (edgeProjection /. {r -> 1, rdLambda -> 0}).staticTrace, {2}];
    edgeDet = rdReduce[Det[edgeWitness], rdLambda != 0];
    staticDet = rdReduce[Det[staticWitness], True];
    exactDetCheck = Dimensions[edgeTrace] === {14, 7} && Dimensions[staticTrace] === {14, 7} &&
      rdZero[{edgeDet + 12 Exp[-rdLambda] (1 + rdLambda + rdLambda^2/3), staticDet + 12}];
    rankChecks = Table[With[{det = If[frequency == 0, staticDet, edgeDet /. rdLambda -> I frequency],
        marginSquared = 144 (1 + frequency^2/3 + frequency^4/9)},
      With[{nonzero = rdZero[rdReduce[det Conjugate[det] - marginSquared, True]] &&
          TrueQ[Simplify[marginSquared > 0, True]]},
        Print["DETAIL D5 lambda ", InputForm[I frequency], " bounded rank ", If[nonzero, 7, $Failed],
          " decaying rank ", If[nonzero && obstructionCheck && And @@ staticDecayChecks, If[frequency == 0, 7, 5], $Failed],
          " exact projected determinant modulus ", InputForm[Sqrt[marginSquared]]];
        nonzero]], {frequency, {29/40, 3/10, 0}}];
    ClearSystemCache[];
    rdFinish["D5", {{"D5_subsidiary_modes_and_raw_gauge_defects", pencilCheck && And @@ subsidiaryChecks && defectCheck},
      {"D5_seven_bounded_columns_satisfy_all_raw_rows", And @@ zeroRowChecks[[1 ;; 14]] && And @@ boundedChecks[[1 ;; 7]]},
      {"D5_five_decaying_outgoing_class_columns_at_nonzero_lambda", obstructionCheck},
      {"D5_seven_static_decaying_columns_with_D1_powers", And @@ staticChecks && And @@ staticDecayChecks},
      {"D5_exact_Cauchy_rank_at_three_frequencies", exactDetCheck && And @@ rankChecks},
      {"CONTROL_D5_change_one_tensor_coefficient", ! rdZero[alteredRows]},
      {"CONTROL_D5_replace_decaying_column_with_growing_solution", zeroRowChecks[[16]] && ! decayChecks[[8]]}}],
    780, (Print["D5 internal time limit"]; Exit[124])]]
|>;

ReleaseHold[rdSections[identity]];
