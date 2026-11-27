(* Dispatcher wall: at most 120 s including startup and shutdown. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "form.wl"}]];

coordinates = {t,r,theta,azimuth};
delta[expression_, index_] := With[{coordinate = coordinates[[index]]}, D[expression,coordinate]];
independent = {{1,1},{1,2},{2,2},{3,3},{4,4}};
a = lapse[r]; b = scale[r]; radius = areal[r];
sinTheta = Sin[theta];
g = DiagonalMatrix[{-a^2,b^2,radius^2,radius^2 sinTheta^2}];
gi = Inverse[g];
hFields = {htt[t,r],htr[t,r],hrr[t,r],hangular[t,r]};
h = sphereTensor[hFields, sinTheta];
gamma = Table[Total@Table[gi[[c,d]] (delta[g[[d,j]],i] + delta[g[[d,i]],j] - delta[g[[i,j]],d])/2,
  {d,4}], {c,4}, {i,4}, {j,4}];
riemann[c_,d_,i_,j_] := delta[gamma[[c,j,d]],i] - delta[gamma[[c,i,d]],j] +
  Total@Table[gamma[[c,i,m]] gamma[[m,j,d]] - gamma[[c,j,m]] gamma[[m,i,d]],{m,4}];
ric = Table[Expand[Total@Table[riemann[c,j,c,i],{c,4}]],{i,4},{j,4}];
hUp = gi.h.gi;
tidal = Table[Total@Flatten@Table[g[[i,i]] riemann[i,c,j,d] hUp[[c,d]],{c,4},{d,4}],{i,4},{j,4}];

gradH = Table[Expand[delta[h[[i,j]],c] - Total@Table[gamma[[d,c,i]] h[[d,j]] + gamma[[d,c,j]] h[[i,d]],{d,4}]],
  {c,4},{i,4},{j,4}];
change = Table[Expand[gi[[c,c]] (gradH[[i,c,j]] + gradH[[j,c,i]] - gradH[[c,i,j]])/2],
  {c,4},{i,4},{j,4}];
lorenz = Table[Expand[g[[i,i]] Total[Table[gi[[d,d]] change[[i,d,d]],{d,4}]]],{i,4}];
gradLorenz[i_,j_] := (delta[lorenz[[i]],j] + delta[lorenz[[j]],i])/2 -
  Total@Table[gamma[[c,i,j]] lorenz[[c]],{c,4}];
linearRicci[i_,j_] := Total@Table[delta[change[[c,i,j]],c] - delta[change[[c,i,c]],j] +
  Total@Table[change[[c,c,d]] gamma[[d,i,j]] + gamma[[c,c,d]] change[[d,i,j]] -
    change[[c,j,d]] gamma[[d,i,c]] - gamma[[c,j,d]] change[[d,i,c]],{d,4}],{c,4}];
boxH[i_,j_] := Total@Table[gi[[c,c]] (delta[gradH[[c,i,j]],c] -
  Total@Table[gamma[[d,c,c]] gradH[[d,i,j]] + gamma[[d,c,i]] gradH[[c,d,j]] +
    gamma[[d,c,j]] gradH[[c,i,d]],{d,4}]),{c,4}];
reduced = Table[linearRicci[i,j] - gradLorenz[i,j],{i,4},{j,4}];
ricTimesH = ric.gi.h;
wave = Table[-boxH[i,j]/2,{i,4},{j,4}];
ricAlgebraic = (ricTimesH + Transpose[ricTimesH])/2 - tidal;
checkIdentity["A(a) reduced Ricci for arbitrary spherical metric and perturbation",
  Map[FullSimplify[Extract[reduced-wave-ricAlgebraic,#]] &,independent]];

scalarCurvature = Tr[gi.ric];
einstein = ric - g scalarCurvature/2;
traceReverse[matrix_] := matrix - g Tr[gi.matrix]/2;
raisedChange = h.gi.einstein;
variationDensity = traceReverse[reduced] + (g Tr[gi.h.gi.ric] - h scalarCurvature)/2 +
  Tr[gi.h] einstein/2 - raisedChange - Transpose[raisedChange];
potential = curvaturePotential[h,g,gi,ric,tidal];
checkIdentity["A(a) gauge-fixed metric Hessian is the varied Einstein density",
  Map[FullSimplify[Extract[variationDensity-traceReverse[wave]-potential,#]] &,independent]];

energy = rhoFluid[r]; pressure = pFluid[r]; sound2 = sound[r]; enthalpy = energy + pressure;
vel = {1/a,0,0,0};
stress = enthalpy Outer[Times,vel,vel] + pressure gi;
stressDown = g.stress.g;
nuSlope = D[a,r]/a;
tovNu = b ((1-w[r]^2)/(2 radius) + 4 Pi radius pressure)/w[r];
tovFirst = {lapse'[r] -> a tovNu, areal'[r] -> b w[r],
  w'[r] -> b ((1-w[r]^2)/(2 radius) - 4 Pi radius energy), pFluid'[r] -> -enthalpy tovNu};
tovSecond = {lapse''[r] -> (D[a tovNu,r] /. tovFirst), areal''[r] -> (D[b w[r],r] /. tovFirst)};
checkIdentity["A(a) TOV jets satisfy the background Einstein equations",
  Map[FullSimplify[Extract[einstein-8 Pi stressDown,#] /. tovSecond /. tovFirst] &,independent]];
onShellRic = 8 Pi traceReverse[stressDown];
neonPotential = (onShellRic.gi.h + h.gi.onShellRic)/2 - tidal;
checkIdentity["A(a) original curvature counterexample on TOV (tr entry)",
  FullSimplify[(curvaturePotential[h,g,gi,onShellRic,tidal]-neonPotential)[[1,2]] - 4 Pi enthalpy htr[t,r]]];

generator = {zt[t,r],zr[t,r],0,0};
generatorDown = g.generator;
lieMetric = Table[Total@Table[generator[[c]] delta[g[[i,j]],c] +
  g[[i,c]] delta[generator[[c]],j] + g[[j,c]] delta[generator[[c]],i],{c,4}],{i,4},{j,4}];
gaugeRules = Thread[hFields -> (Extract[lieMetric,#] & /@ Take[independent,4])];
(* Replace derivatives first because the stored Lorenz expression has jets of h. *)
gaugeRules = Join[
  Flatten[Table[Thread[(D[#,coordinate] & /@ hFields) -> (D[Last[#],coordinate] & /@ gaugeRules)],
    {coordinate,{t,r}}]], gaugeRules];
gradGenerator = Table[delta[generatorDown[[i]],c] -
  Total@Table[gamma[[d,c,i]] generatorDown[[d]],{d,4}],{c,4},{i,4}];
boxGenerator = Table[Total@Table[gi[[c,c]] (delta[gradGenerator[[c,i]],c] -
  Total@Table[gamma[[d,c,c]] gradGenerator[[d,i]] + gamma[[d,c,i]] gradGenerator[[c,d]],{d,4}]),
  {c,4}],{i,4}];
checkIdentity["A(a) residual Lorenz generators obey the vector wave operator",
  FullSimplify[(lorenz /. gaugeRules) - boxGenerator - ric.generator]];
checkIdentity["A(a) pure-gauge material areal displacement vanishes",
  FullSimplify[lieMetric[[3,3]]/(2 radius) - D[radius,r] generator[[2]]]];

volume = a b radius^2;
kFields = {ktt[t,r],ktr[t,r],krr[t,r],kangular[t,r]};
k = sphereTensor[kFields,1];
eta = testDisplacement[t,r]; xi = trialDisplacement[t,r];
matter = volume matterHessian[a,b,radius,energy,pressure,sound2,k,eta,sphereTensor[hFields,1],xi,t,r];
stationaryRules = {pFluid'[r] -> -enthalpy nuSlope, rhoFluid'[r] -> -enthalpy nuSlope/sound2};
stationarySecond = pFluid''[r] -> (D[-enthalpy nuSlope,r] /. stationaryRules);
el[bilinear_, field_] := With[{testT = D[field,t], testR = D[field,r]},
  D[bilinear,field] - D[D[bilinear,testT],t] - D[D[bilinear,testR],r]];

compression = D[xi,r] + (D[b,r]/b+2 D[radius,r]/radius) xi + hrr[t,r]/(2 b^2) + hangular[t,r]/radius^2;
deltaE = -enthalpy compression - xi D[energy,r];
deltaP = -enthalpy sound2 compression - xi D[pressure,r];
deltaVel = {htt[t,r]/(2 a^3), D[xi,t]/a, 0, 0};
deltaStress = (deltaE+deltaP) Outer[Times,vel,vel] +
  enthalpy (Outer[Times,deltaVel,vel] + Outer[Times,vel,deltaVel]) + deltaP gi - pressure hUp;
eulerianDensity = deltaStress + Tr[gi.h] stress/2;
metricTest = {eulerianDensity[[1,1]]/2,eulerianDensity[[1,2]],eulerianDensity[[2,2]]/2,eulerianDensity[[3,3]]};
checkIdentity["A(a) affine pullback metric rows give the displaced stress density",
  Table[FullSimplify[(el[matter,kFields[[j]]]/volume - metricTest[[j]]) /. stationaryRules],{j,4}]];

deltaAcceleration = (b^2 D[xi,{t,2}] + D[htr[t,r],t])/a^2 - D[htt[t,r]/a^2,r]/2;
euler = enthalpy deltaAcceleration + nuSlope (deltaE+deltaP) + D[deltaP,r];
checkIdentity["A(a) affine pullback displacement row gives the radial Euler equation",
  FullSimplify[(el[matter,eta]/volume + euler) /. stationarySecond /. stationaryRules]];

radialD[z_] := D[z,r] + (D[b,r]/b+2 D[radius,r]/radius) z;
stiffnessShift = D[nuSlope,r] - (D[b,r]/b+2 D[radius,r]/radius) nuSlope;
minusCrossPrimitive = -volume enthalpy nuSlope eta xi;
productionStiffness = enthalpy sound2 (radialD[eta] - nuSlope eta/sound2) (radialD[xi] - nuSlope xi/sound2);
actionStiffness = enthalpy (sound2 radialD[eta] radialD[xi] + stiffnessShift eta xi);
checkIdentity["A(a) production and action Cowling stiffness differ by a total derivative on TOV",
  FullSimplify[(volume (productionStiffness-actionStiffness) - D[minusCrossPrimitive,r]) /. stationaryRules]];
Print["PASS A(a) ALL"];
