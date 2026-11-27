(* Dispatcher wall: at most 120 s including startup and shutdown. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "form.wl"}]];

gtt = -((1+mass/(2 r))/(1-mass/(2 r)))^2;
grr = (1+mass/(2 r))^-4;
a = (1-mass/(2 r))/(1+mass/(2 r));
b = (1+mass/(2 r))^2;
rOfEpsilon = re (1-eps)/eps;
assumptions = re>0 && mass>=0 && eps>0 && frequency != 0;
series[expression_, order_] := FullSimplify[Normal[Series[expression /. r -> rOfEpsilon,{eps,0,order}]],assumptions];

checkIdentity["A(d) compactified code phase includes the finite re contribution to the null cancellation",
  series[gtt+grr D[phase[r,re,mass],r]^2,2] + (7 mass^2/2+4 mass re) eps^2/re^2 // Expand];
checkIdentity["A(d) carrier and volume have finite pairing at the far endpoint",
  {series[a b^3 r^2 re,0] - (re^3/eps^2 + (2 mass re^2-2 re^3)/eps + re^3-2 mass re^2+5 mass^2 re/4),
    series[1/(r+re),1]-eps/re,
    FullSimplify[(D[rOfEpsilon,eps]+re/eps^2),assumptions]} // Expand];

(* A regular outgoing envelope has bounded derivatives in the radial
   interpolation coordinate. Real carrier slope cancels from the skew cross
   terms; the combined square, time/radial connections and angular products
   determine the endpoint orders of the first-derivative form. *)
chart = centreCoordinate[r,re];
logAmplitudeSlope = -1/(r+re);
derivativeCoefficient = D[chart,r];
connectionScales = {D[a,r]/a,D[b,r]/b};
checkIdentity["A(d) radial envelope and radial/time connection coefficients are O(eps^2)",
  Join[{series[derivativeCoefficient,1],series[logAmplitudeSlope^2,1]},
    (series[#,1] & /@ connectionScales)]];
checkIdentity["A(d) real carrier slope cancels in the skew cross terms",
  Expand[(leftSlope+(realSlope+I frequency phaseSlope) leftValue)
      (rightSlope+(realSlope-I frequency phaseSlope) rightValue) -
    (leftSlope+realSlope leftValue) (rightSlope+realSlope rightValue) -
    frequency^2 phaseSlope^2 leftValue rightValue -
    I frequency phaseSlope (leftValue rightSlope-leftSlope rightValue)]];
checkIdentity["A(d) angular-gradient products and vacuum curvature have finite weighted limits",
  {series[1/(r b)^2,1],series[mass/(r b)^3,2],
    series[a b^3 r^2 re/(r b)^2,0]-re,
    series[a b^3 r^2 re mass/(r b)^3,0]} // Expand];

(* Spherical covariant tr includes a Cartesian l=1 vector. This exact flat
   outgoing wave disproves an exact finite-cut scalar Robin. *)
flatOutgoing = Exp[-I frequency r] (1-I/(frequency r))/r;
robinDefect = Together[(D[flatOutgoing,r]+(I frequency+1/r) flatOutgoing)/flatOutgoing];
checkIdentity["A(d) outgoing vacuum vector has a nonzero second-order finite-cut Robin defect",
  {FullSimplify[D[flatOutgoing,{r,2}]+2 D[flatOutgoing,r]/r+(frequency^2-2/r^2) flatOutgoing,
      r>0 && frequency!=0],
    series[robinDefect,2]-I eps^2/(frequency re^2),
    If[robinDefect === 0,1,0]} // Expand];

(* Leading gauge/constraint flux in the flat asymptotic frame. *)
etaMinkowski = DiagonalMatrix[{-1,1,1,1}];
null = {1,1,0,0};
vector = {z0,z1,0,0};
wave = sphereTensor[{u0,u1,u2,u3},1];
gaugeWave = Outer[Times,null,vector]+Outer[Times,vector,null];
traceReversedWave = wave-etaMinkowski Tr[etaMinkowski.wave]/2;
checkIdentity["A(d) outgoing gauge flux is a pairing with the Lorenz trace",
  Expand[tracePair[gaugeWave,wave,etaMinkowski]-2 vector.etaMinkowski.traceReversedWave.etaMinkowski.null]];
checkIdentity["A(d) a Lorenz-compatible monopole has zero leading flux",
  Expand[tracePair[wave,wave,etaMinkowski] /. {u1 -> (u0+u2)/2,u3 -> 0}]];

Print["PASS A(d) ALL"];
