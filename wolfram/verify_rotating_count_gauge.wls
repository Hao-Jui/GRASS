(* R3,600s,estimate<=2GiB,cap6GiB. Exact gauge equations, static completeness,
   fluid transformation and the degenerate rotating reduction. A general
   smooth global kernel is not certified by these local identities. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
eta={timeEta[r,theta],radialEta[r,theta],polarEta[r,theta],phiEta[r,theta]};
phase=Exp[I m phi];
etaFull=eta phase;
(* W2 owns gBackground and its coordinates. Lie variation is a different
   operation from W2's metric-Series variation; no second curvature body. *)
lie=FullSimplify[Table[Sum[etaFull[[c]]D[gBackground[[a,b]],coordinates[[c]]]+
  gBackground[[c,b]]D[etaFull[[c]],coordinates[[a]]]+
  gBackground[[a,c]]D[etaFull[[c]],coordinates[[b]]],{c,4}],{a,4},{b,4}]/phase];
aa=Exp[2nuF[r,theta]];bb=Exp[2psiF[r,theta]];cc=Exp[2alphaF[r,theta]];
om=omegaF[r,theta];
T=timeEta[r,theta];R=radialEta[r,theta];Q=polarEta[r,theta];P=phiEta[r,theta];
z=P-om T;
deltaOm=R D[om,r]+Q D[om,theta];
d=psiF[r,theta]-alphaF[r,theta]-Log[r];
gauge={lie[[2,3]]/cc,lie[[3,4]]/bb,
  (lie[[1,4]]+om lie[[4,4]])/bb,
  (lie[[4,4]]/bb-lie[[3,3]]/(r^2cc))/2};
expected={D[R,theta]+r^2 D[Q,r],D[z,theta]+D[om,theta]T+I m r^2cc/bb Q,
  -deltaOm+I m(-aa/bb T+om z),
  D[d,r]R+D[d,theta]Q+I m z-D[Q,theta]};
If[FullSimplify[gauge-expected]=!=ConstantArray[0,4],
  Print["ROTATING_COUNT_R3=FAIL gauge equations ",InputForm[gauge-expected]];Exit[1]];
Print["R3_GAUGE_EQUATIONS=PASS ",InputForm[Thread[expected==0]]];
(* Algebraic elimination of T and Z, leaving an angular/radial system. *)
zEliminated=(D[Q,theta]-D[d,r]R-D[d,theta]Q)/(I m);
tEliminated=om bb/aa zEliminated+I bb/(m aa)deltaOm;
eliminated=FullSimplify[I m(D[zEliminated,theta]+D[om,theta]tEliminated+
  I m r^2cc/bb Q)/.D[R,theta]->-r^2D[Q,r]];
expectedEvolution=D[Q,{theta,2}]-D[d,theta]D[Q,theta]-D[d,{theta,2}]Q+
  r^2D[d,r]D[Q,r]-D[d,r,theta]R+
  om bb/aa D[om,theta](D[Q,theta]-D[d,r]R-D[d,theta]Q)-
  bb/aa D[om,theta]deltaOm-m^2r^2cc/bb Q;
If[FullSimplify[eliminated-expectedEvolution]=!=0,
  Print["ROTATING_COUNT_R3=FAIL eliminated equation"];Exit[1]];
radialCoefficient=FullSimplify[Coefficient[eliminated,D[Q,r]]];
If[FullSimplify[radialCoefficient-r^2D[d,r]]=!=0,
  Print["ROTATING_COUNT_R3=FAIL radial coefficient"];Exit[1]];
Print["R3_REDUCED_GAUGE=PASS ",InputForm[eliminated==0]];
Print["R3_RADIAL_COEFFICIENT=",InputForm[radialCoefficient]];
(* Smooth centre: d=log(sin theta)+O(r^2) in a locally normal isotropic
   gauge. The radial coefficient is then O(r^3), a singular perturbation
   of the static angular constraint, not ordinary Frobenius evolution. *)
centreCoefficient=Expand[r^2D[Log[Sin[theta]]+r^2d2[theta]+r^4d4[theta],r]];
flatSector=Exp[-c/r^2];
flatLimits=Table[FullSimplify[Limit[D[flatSector,{r,n}],r->0,Direction->"FromAbove"],c>0],{n,0,6}];
flatModel=FullSimplify[r^3D[flatSector,r]-2c flatSector];
If[centreCoefficient=!=2r^3d2[theta]+4r^5d4[theta] || flatModel=!=0 ||
  flatLimits=!=ConstantArray[0,7],Print["ROTATING_COUNT_R3=FAIL irregular-centre discriminator"];Exit[1]];
Print["R3_CENTRE_DEGENERACY=PASS coefficient2*d2(theta)*r^3+O(r^5); exp(-c/r^2) solves r^3*f_r=2c*f and has checked derivatives0..6 zero at centre. General derivative has polynomial inverse powers times exp(-c/r^2), hence every derivative tends0 for c>0."];
Print["R3_FLAT_SCOPE=the model is a refusal discriminator for a Taylor-only proof, not an exhibited residual gauge on an Einstein-fluid background"];
(* Static all-m check. Spherical d=log sin(theta), omega=0. *)
staticRules={omegaF->Function[{r,theta},0],
  psiF->Function[{r,theta},alphaStatic[r]+Log[r Sin[theta]]],
  alphaF->Function[{r,theta},alphaStatic[r]],nuF->Function[{r,theta},nuStatic[r]]};
staticAngular=FullSimplify[eliminated/.staticRules,r>0&&0<theta<Pi];
expectedStatic=D[Q,{theta,2}]-Cot[theta]D[Q,theta]+(1-m^2)Csc[theta]^2 Q;
If[FullSimplify[staticAngular-expectedStatic,r>0&&0<theta<Pi]=!=0,
  Print["ROTATING_COUNT_R3=FAIL static angular equation"];Exit[1]];
fRules=Thread[{Q,D[Q,theta],D[Q,{theta,2}]}->
  {Sin[theta]f[theta],D[Sin[theta]f[theta],theta],D[Sin[theta]f[theta],{theta,2}]}];
staticF=FullSimplify[staticAngular/.fRules,0<theta<Pi];
divergenceForm=D[Sin[theta]f'[theta],theta]-m^2 f[theta]/Sin[theta];
(* The static ODE has real coefficients. Apply this real-valued identity
   separately to Re(f) and Im(f) for complex Fourier gauge amplitudes. *)
energyIdentity=Expand[f[theta]divergenceForm-
  D[Sin[theta]f[theta]f'[theta],theta]+Sin[theta]f'[theta]^2+
  m^2f[theta]^2/Sin[theta]];
If[FullSimplify[staticF-divergenceForm,0<theta<Pi]=!=0 || energyIdentity=!=0,
  Print["ROTATING_COUNT_R3=FAIL static energy identity"];Exit[1]];
axisPolynomial=Expand[(q-1)^2-m^2];
If[Factor[axisPolynomial]=!=(1-m-q)(1+m-q),
  If[Expand[axisPolynomial-(q-1-m)(q-1+m)]=!=0,
    Print["ROTATING_COUNT_R3=FAIL static axis roots"];Exit[1]]];
Print["R3_STATIC_COMPLETENESS=PASS all integer m>=2: Theta axis roots1+/-m, smooth branchTheta=O(sin^(m+1)); f=Theta/sin has zero axis flux. Integral(sin*f_theta^2+m^2*f^2/sin)=0 forcesTheta=0. Gauge73 thenT=0; gauge74 thenP=0; gauge71 givesR_theta=0, excluded by smooth m>=2 axis regularity. Kernel dimension0; no angular cutoff."];
(* Uniform-rotation Euler background gives grad ln(h_specific)=grad ln(ut).
   The pure gauge need preserve U, not each separate fluid variable. *)
uEta=FullSimplify[uCovariant.eta];
huu=FullSimplify[uBackground.lie.uBackground];
enthalpyLie=R D[Log[utExpression],r]+Q D[Log[utExpression],theta];
gaugeU=FullSimplify[enthalpyLie-huu/2];
expectedU=-I m Omega utExpression uEta;
If[FullSimplify[gaugeU-expectedU]=!=0,
  Print["ROTATING_COUNT_R3=FAIL fluid U transformation"];Exit[1]];
velocityLie=FullSimplify[Table[Sum[etaFull[[b]]D[uBackground[[a]],coordinates[[b]]]-
  uBackground[[b]]D[etaFull[[a]],coordinates[[b]]],{b,4}],{a,4}]/phase];
velocityExpected=-I m Omega utExpression eta+
  (R D[utExpression,r]+Q D[utExpression,theta]){1,0,0,Omega};
If[FullSimplify[velocityLie-velocityExpected]=!=ConstantArray[0,4],
  Print["ROTATING_COUNT_R3=FAIL fluid velocity transformation"];Exit[1]];
Print["R3_FLUID=PASS deltaU_gauge=-i*m*Omega*ut*(u.eta). For Omega!=0,m>=2 pure gauge stays in U=0 iff u.eta=0 in fluid; unchanged fluid is sufficient but not necessary. delta u^r/theta=0 forcesR=Theta=0, then delta u^t/phi=0 forcesT=P=0. Thus no nonzero fluid-invariant gauge in rotating fluid, but this does not exclude metric null gauges with changing fluid."];
Put[<|"equations"->expected,"reduced"->eliminated,"radial_coefficient"->radialCoefficient,
  "static_angular"->staticAngular,"gauge_U"->gaugeU,"velocity_Lie"->velocityLie|>,
  FileNameJoin[{stage,"rotating_count_gauge.wl"}]];
Print["ROTATING_COUNT_R3=STOP global C-infinity regular/decaying gauge dimension unproved. Need a sign/coercivity or unique-continuation theorem for this degenerate background-dependent system, including U-preserving subspace and vacuum matching. Static completeness and formal centre counts do not supply it. No claim of existence of flat residual gauge; no gauge-fixing condition justified. GR cannot pass."];
Exit[3];
