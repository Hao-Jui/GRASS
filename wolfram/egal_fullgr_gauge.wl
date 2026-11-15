(* Lane G. From repository root, only through the 4 GiB RSS watchdog:
   /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
     wolfram/egal_fullgr_gauge.wl all
   One geometry staging and sequential G1-G5. No production functions.
   Signature -+++, exp(I omega t+I mm phi), freq=gamma(omega+mm Omega).
   m0 source convention: its s=-I omega_there=I omega_here. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
gaugeRequest=If[Length[$ScriptCommandLine]>1,Last[$ScriptCommandLine],"all"];
Print["FULLGR_GAUGE_START=",DateString[]," KERNEL_PID=",$ProcessID];
If[gaugeRequest=!="all",Print["FULLGR_GAUGE_REQUEST=FAIL unknown group"];Exit[2]];
(* Execute IL92's established setup, including its held m0-source importer,
   up to its first check. Only the temporary cache name is parameterised. *)
ilHeld=ReadList[FileNameJoin[{proofRoot,"egal_il92_full_gr.wl"}],HoldComplete[Expression]];
gaugeImporting=False;
Do[
 If[MatchQ[held,HoldComplete[sourcePath=_;]],gaugeImporting=True];
 If[!FreeQ[held,HoldPattern[verify["C1_TEN_FIELDS",_]]],Break[]];
 If[gaugeImporting,ReleaseHold[held/."grass_il92_full_gr_geometry.mx"->"grass_fullgr_gauge_geometry.mx"]],
 {held,ilHeld}];
If[Length[DownValues[exact]]!=1 || Length[DownValues[div]]!=1,
 Print["FULLGR_GAUGE_IMPORT=FAIL setup"];Exit[2]];
(* Existing IL assignments are callable through the same held selector.
   Register only new names, avoiding the selector's original owners. *)
Do[
 target=ToExpression[name,InputForm,HoldComplete];
 heldBody=Cases[ilHeld,
  assignment:(HoldPattern[Set[left_,right_]]|HoldPattern[SetDelayed[left_,right_]]) /;
   HoldComplete[left]===target :> HoldComplete[assignment],Infinity];
 If[Length[heldBody]!=1,Print["FULLGR_GAUGE_IMPORT=FAIL ",name];Exit[2]];
 AssociateTo[sourceSections,"derive_six_field_geometry"->
  Join[sourceSections["derive_six_field_geometry"],heldBody]],
 {name,{"qInv","xi","density16","forceUp","force","transported","momentum19","dh","dMetricVelocity",
  "restEps","restPhi","restW","restOm","restP","restA",
  "restM","restDet","restN","restQ","restCurl","restVariables","restReduce[value_]"}}];
phiVector={0,0,0,1};
sourceAssignment["qInv"];
Print["G1=BEGIN"];
z=Table[zeta[a][r,theta]phase,{a,4}];zc=g.z;
hGauge=Table[z.grad[g[[a,b]]]+Sum[g[[c,b]]D[z[[c]],coords[[a]]]+
 g[[a,c]]D[z[[c]],coords[[b]]],{c,4}],{a,4},{b,4}];
uGauge=Table[z.grad[u[[a]]]-u.grad[z[[a]]],{a,4}];
vGauge=Map[Together,qMix.uGauge];
vPotential=z.grad[p]/enthalpy;
rhoGauge=z.grad[rho];pGauge=z.grad[p];
xiGauge=Block[{spatialVelocity=vGauge},sourceAssignment["xi"];xi];
verify["G1_15_XI",(xiGauge+qMix.z)/phase];
verify["G1_11_NORMALISATION",(2 uc.uGauge+u.hGauge.u)/phase];
verify["G1_LAGRANGIAN_INVARIANTS",{vPotential+xiGauge.grad[p]/enthalpy,
 rhoGauge+xiGauge.grad[rho]}/phase];
densityGauge16=Block[{spatialVelocity=vGauge,potential=vPotential},
 sourceAssignment["density16"];density16];
verify["G1_28_29",{densityGauge16-rhoGauge,enthalpy vPotential-pGauge}/phase];
(* Parameterise the existing metric-force derivative bodies by h=Lie_z g. *)
forceGauge=Block[{h=hGauge,huu,dh,dMetricVelocity,covH,metricVelocity,covMetricVelocity,forceUp,force},
 huu=u.h.u;sourceAssignment["dh"];sourceAssignment["dMetricVelocity"];
 sourceAssignment["covH"];sourceAssignment["metricVelocity"];sourceAssignment["covMetricVelocity"];
 sourceAssignment["forceUp"];sourceAssignment["force"];force];
transportGauge=Block[{spatialVelocity=vGauge,transported},sourceAssignment["transported"];transported];
kinematicGauge=g.qMix.transportGauge+covUCov.vGauge;
lieAcceleration=Table[z.grad[accUp[[a]]]-accUp.grad[z[[a]]],{a,4}];
forceLaw=kinematicGauge-g.qMix.lieAcceleration-qCov.hGauge.accUp;
verify["G1_10_FORCE",(forceGauge-forceLaw)/phase];
(* Keep the equilibrium equation as a differential ideal rather than invent
   incompatible pressure Hessian substitutions on an arbitrary background.
   E_b=H a_b+p_,b. Its Lie derivative and algebraic multiples vanish on an
   equilibrium background. This checks the full off-equilibrium counterterm. *)
equilibrium=enthalpy acc+grad[p];equilibriumUp=gInverse.equilibrium;
lieEquilibrium=Table[z.grad[equilibriumUp[[a]]]-equilibriumUp.grad[z[[a]]],{a,4}];
eulerGauge=Block[{spatialVelocity=vGauge,potential=vPotential,force=forceGauge,momentum19},
 sourceAssignment["momentum19"];momentum19];
eulerCounterterm=(g.qMix.lieEquilibrium+qCov.hGauge.equilibriumUp)/enthalpy-
 ((1/pg+1/enthalpy)vPotential+I AA.vGauge/freq)equilibrium;
verify["G1_19_EQUILIBRIUM_IDEAL",(eulerGauge-eulerCounterterm)/phase];
(* IL27 is the previously verified projected inverse of19. Check transport
   through that SAME rest-space inverse, without expanding geometric Q jets. *)
Do[sourceAssignment[name],{name,{"restEps","restPhi","restW","restOm","restP","restA",
 "restM","restDet","restN","restQ","restCurl","restVariables","restReduce[value_]"}}];
restGaugeVelocity={vx,vy,vz};restGaugeGradient={dx,dy,dz};
restGaugeForce=I restM.restGaugeVelocity+restGaugeGradient+hhRest restA vRest;
verify["G1_27_INVERSE_TRANSPORT",Map[restReduce,
 I restQ.(restGaugeGradient+hhRest restA vRest-restGaugeForce)-restGaugeVelocity]];
(* The scalar equation is exactly energy/I after IL27-29 (IL92 C5).
   Test the direct pure-gauge energy, using no background Einstein equation. *)
energyGauge=u.grad[rhoGauge]+vGauge.grad[rho]+enthalpy div[vGauge]+
 enthalpy u.grad[Tr[qUp.hGauge]]/2;
verify["G1_30_32_SCALAR_TRANSPORT",energyGauge/(I phase)];
Print["G1_32_FORCE_CHANGE=-s H q^{ab} hGauge_ab/2-H^2 A.Q.FGauge+div(H Q.FGauge)-dp.Q.FGauge"];
Print["G1=PASS; Eq30 transport uses verified IL92 C5 energy/I equivalence"];
ClearSystemCache[];

Print["G2=BEGIN"];
(* DN weights: t_h=2,t_V=1; s_E=0,s_fluid=1,s_C=-1.
   Hence metric -> fluid block is subprincipal (actual order2 <3),
   fluid -> metric may have order1. No explicit stress components needed. *)
P=(kr^2+kth^2/r^2)/cc0;
restMeridQ=restQ[[1;;2,1;;2]];
fluidSymbol=enthalpy ({kx,ky}.restMeridQ.{kx,ky});
verify["G2_MERIDIONAL_Q_DETERMINANT",restReduce[Det[restMeridQ]-ss/restDet]];
verify["G2_MERIDIONAL_Q_SYMMETRY",restReduce[restMeridQ[[1,2]]-restMeridQ[[2,1]]]];
barotropicQ=restMeridQ/.{ax->0,ay->0};
barotropicD=restDet/.{ax->0,ay->0};
verify["G2_BAROTROPIC_SYMBOL",Together[{kx,ky}.barotropicQ.{kx,ky}-
 (ss^2(kx^2+ky^2)-2(kx wx+ky wy)(kx ox+ky oy))/barotropicD]];
(* Cite the existing m0 determinant; do not recompute it. The general-m
   meridional principal part is unchanged, since t/phi derivatives are order0. *)
coupledDet=(-P^10/1024)fluidSymbol;
Print["G2_COUPLED_DETERMINANT=",InputForm[coupledDet]];
Print["G2_DN_OFFDIAGONAL=upper B(k) arbitrary, lower zero"];
(* Left-normalise the already invertible metric block. This verifies the
   block determinant for an arbitrary matter column without re-deriving
   the existing m0 metric determinant. *)
dnNormalised=ArrayFlatten[{{IdentityMatrix[10],Transpose[{Array[coupling,10]}]},
 {ConstantArray[0,{1,10}],{{fluidPrincipal}}}}];
verify["G2_DN_DETERMINANT_FACTOR",Det[dnNormalised]-fluidPrincipal];
(* Rank via the gauge generator: C(k)G(k)=P I_4, including all four
   components. This proves rank for every nonzero meridional k. *)
symPairs=pairs;symAmplitudes=Array[amplitude,10];
symTensor=ConstantArray[0,{4,4}];
Do[{a,b}=symPairs[[j]];symTensor[[a,b]]=symTensor[[b,a]]=symAmplitudes[[j]],{j,10}];
kCov={0,kr,kth,0};kUp=gInverse.kCov;
(* Extract, rather than reimplement, the meridional principal force from
   IL10. Its first-order metric jets generate order2, not order3, in32. *)
forceJetRules=Flatten[Table[{Derivative[1,0][metric[j]][r,theta]->kr symAmplitudes[[j]],
 Derivative[0,1][metric[j]][r,theta]->kth symAmplitudes[[j]]},{j,10}]];
leadingForce=(force/.forceJetRules/.Table[metric[j][r,theta]->0,{j,10}])/phase;
verify["G2_METRIC_FORCE_PRINCIPAL",leadingForce-kCov(u.symTensor.u)/2];
symTrace=Tr[gInverse.symTensor];symBar=symTensor-g symTrace/2;
lorenzRows=kUp.symBar;
lorenzMatrix=Table[D[lorenzRows[[a]],symAmplitudes[[j]]],{a,4},{j,10}];
zAmplitudes=Array[zg,4];
generatorTensor=Outer[Times,kCov,zAmplitudes]+Outer[Times,zAmplitudes,kCov];
generatorMatrix=Table[D[generatorTensor[[Sequence@@symPairs[[j]]]],zAmplitudes[[b]]],{j,10},{b,4}];
verify["G2_LORENZ_RANK_FOUR",lorenzMatrix.generatorMatrix-P IdentityMatrix[4]];
Print["G2=PASS conditional on finite IL coefficients and Q(k,k)!=0; m only changes coefficients"];
ClearSystemCache[];

Print["G3=BEGIN"];
(* Reuse rank-one and rank-two covariant derivative bodies, including their
   index order. zc is an arbitrary general-m covector, not a restricted gauge. *)
firstZ=Block[{uCov=zc,duCov,covUCov},
 duCov=Table[D[uCov[[a]],coords[[b]]],{a,4},{b,4}];
 sourceAssignment["covUCov"];covUCov];
secondZ=Block[{h=firstZ,dh,covH},
 sourceAssignment["dh"];
 sourceAssignment["covH"];covH];
sourceAssignment["ricciBackground"];
vectorOperator=Table[Sum[gInverse[[a,c]]secondZ[[b,c,a]],{a,4},{c,4}],{b,4}]+
 ricciBackground.gInverse.zc;
covGauge=Block[{h=hGauge,dh,covH},
 sourceAssignment["dh"];
 sourceAssignment["covH"];covH];
gaugeConstraint=Table[Sum[gInverse[[a,c]]covGauge[[a,b,c]],{a,4},{c,4}],{b,4}]-
 grad[Tr[gInverse.hGauge]]/2;
verify["G3_RESIDUAL_GAUGE",(gaugeConstraint-vectorOperator)/phase];
divZ=Tr[gInverse.firstZ];
gaugeSubtraction=(firstZ+Transpose[firstZ]-g divZ)/2;
covSubtraction=Block[{h=gaugeSubtraction,dh,covH},
 sourceAssignment["dh"];
 sourceAssignment["covH"];covH];
divSubtraction=Table[Sum[gInverse[[a,c]]covSubtraction[[a,b,c]],{a,4},{c,4}],{b,4}];
verify["G3_SUBSIDIARY_OPERATOR",(divSubtraction-vectorOperator/2)/phase];
Print["G3_CONSERVATION_SOURCE=ASSUMED (lane E); exact Einstein-fluid background, IL19 and30"];
Print["G3=PASS four residual vector fields; boundary kernel must be fixed or quotiented"];
ClearSystemCache[];

Print["G4=BEGIN"];
(* Known-answer arithmetic after constraints and quotient. Existing explicit
   spherical reduction is cited, not rebuilt; l>=2, nonzero comoving freq. *)
verify["G4_POLAR_INTERIOR",2(7+1)-2(3)-2(3)-4];
verify["G4_AXIAL_INTERIOR",2(3)-2(1)-2(1)-2];
verify["G4_POLAR_EXTERIOR",2(7)-2(3)-2(3)-2];
verify["G4_TOTAL_INTERIOR",2(11)-2(4)-2(4)-6];
Print["G4=PASS known answer polar4 axial2; count is not a solvability proof"];
ClearSystemCache[];

Print["G5=BEGIN"];
(* Wrong variant in the brief: D_b=div h_b, rather than div bar h_b.
   Obtain its symbol by changing the existing held universal symbol body;
   no second Einstein symbol engine is written. *)
m0Held=ReadList[FileNameJoin[{proofRoot,"egal_m0_general_omega.wl"}],HoldComplete[Expression]];
wrongRows=kUp.symTensor;
Do[
 target=ToExpression[name,InputForm,HoldComplete];
 heldBody=Cases[m0Held,HoldPattern[Set[left_,right_]] /;
  HoldComplete[left]===target :> HoldComplete[Set[left,right]],Infinity];
 If[Length[heldBody]!=1,Print["G5_IMPORT=FAIL ",name];Exit[2]];
 Block[{bg=g,tensor=symTensor,covector=kCov,raised=kUp,k2=P,trace=symTrace,constraint=wrongRows},
  ReleaseHold[First[heldBody]]],
 {name,{"raw","gaugeTerm"}}];
If[!FreeQ[{raw,gaugeTerm},aa|bb|cc|om],
 Print["G5_PARAMETERISATION=FAIL unconverted background"];Exit[2]];
wrongReduced=raw-gaugeTerm;
wrongMatrix=Table[D[wrongReduced[[Sequence@@symPairs[[a]]]],symAmplitudes[[b]]],{a,10},{b,10}];
verify["G5_WRONG_GAUGE_DETERMINANT",Det[wrongMatrix]+P^10/512];
wrongConstraintMatrix=Table[D[wrongRows[[a]],symAmplitudes[[j]]],{a,4},{j,10}];
verify["G5_WRONG_GAUGE_VECTOR_SYMBOL",wrongConstraintMatrix.generatorMatrix-
 (P IdentityMatrix[4]+Outer[Times,kCov,kUp])];
verify["G5_WRONG_GAUGE_VECTOR_DETERMINANT",
 Det[wrongConstraintMatrix.generatorMatrix]-2 P^4];
Print["G5_METRIC_DETERMINANT=-P^10/512; Lorenz=-P^10/1024; both elliptic for P!=0"];
Print["G5=PASS mutation detected; no claim that non-trace-reversed gauge fails ellipticity"];
ClearSystemCache[];
DeleteFile[cachePath];Print["FULLGR_GAUGE_CACHE=DELETED"];
Print["FULLGR_GAUGE_DONE=PASS KERNEL_PID=",$ProcessID," PEAK_KERNEL_BYTES=",MaxMemoryUsed[]];
Exit[0];
