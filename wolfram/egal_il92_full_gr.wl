(* Exact IL92 fluid identities. Run ONLY via Formosa/developer/wolfram_run.sh
   -m 6, optionally C1,C2,C3,C4,C7,C6,C5 (default all). Geometry is derived
   once and DumpSaved in the OS temporary directory; no repository caches.
   Rational coordinates on generic circular backgrounds avoid radical swell.
   No Einstein equations, gauge choice for delta g, or numerical samples. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
requested=If[Length[$ScriptCommandLine]>1,Last[$ScriptCommandLine],"all"];
Print["IL92_START=",DateString[]," KERNEL_PID=",$ProcessID," GROUP=",requested];
sourcePath=FileNameJoin[{proofRoot,"egal_six_field.wl"}];
(* Execute the existing selector, its source-section inventory, and exact
   checker verbatim. Do not Get the other lane's dispatcher or its checks. *)
importing=False;
Do[
 If[MatchQ[held,HoldComplete[sourceExpressions=_;]],importing=True];
 If[!FreeQ[held,HoldPattern[sphericalSetup]],Break[]];
 If[importing,ReleaseHold[held]],
 {held,ReadList[FileNameJoin[{proofRoot,"egal_m0_general_omega.wl"}],HoldComplete[Expression]]}];
If[Length[DownValues[sourceAssignment]]!=1 || Length[DownValues[exact]]!=1,
 Print["IL92_IMPORT=FAIL selector/checker missing"];Exit[2]];
(* Add existing exact tensor expressions to the selector's inventory.
   Their original numerical inputs are replaced by symbolic coordinate jets. *)
sfSource=ReadList[FileNameJoin[{proofRoot,"verify_sf_velocity_discriminator.wls"}],HoldComplete[Expression]] /.
 HoldPattern[numeric[value_]] :> value;
Do[
 heldBody=Cases[sfSource,HoldPattern[Set[left_,right_]] /;
   HoldComplete[left]===ToExpression[name,InputForm,HoldComplete] :>
   HoldComplete[Set[left,right]],Infinity];
 If[Length[heldBody]!=1,Print["IL92_IMPORT=FAIL ",name];Exit[2]];
 AssociateTo[sourceSections,"derive_six_field_geometry"->
  Join[sourceSections["derive_six_field_geometry"],heldBody]],
 {name,{"epsilon4","covUCov","covH","metricVelocity","covMetricVelocity","vorticity","generalizedOmega","azimuthUnit","epsilon2"}}];
SetAttributes[verify,HoldRest];
verify[name_String,expression_] := TimeConstrained[
 Print["IL92_",name,"=BEGIN"];
 exact["IL92_"<>name,expression]; Print["IL92_",name,"=PASS"];
 ClearSystemCache[],1200,Print["IL92_",name,"=FAIL TIMEOUT"];Exit[124]];
grad[value_] := Table[D[value,coordinates[[a]]],{a,4}];
div[vector_] := Sum[D[vector[[a]],coordinates[[a]]]+
 Sum[connectionBackground[[a,a,b]]vector[[b]],{b,4}],{a,4}];
cachePath=FileNameJoin[{$TemporaryDirectory,"grass_il92_full_gr_geometry.mx"}];
coordinates={t,r,theta,phi};coords=coordinates;
gg=gam[r,theta]; rr=rot[r,theta]; jj=ang[r,theta]; vv=warp[r,theta]; cc0=mer[r,theta];
az=gg^2(vv^2-jj^2);
sourceAssignment["bg"];
gBackground=Together[bg/.{aa->vv^2/az,bb->az,cc->cc0,om->rr-jj/az}];
gInverse=Map[Together,Inverse[gBackground],{2}];
u=gg {1,0,0,rr};uc=Map[Together,gBackground.u];
qUp=gInverse+Outer[Times,u,u];qMix=IdentityMatrix[4]+Outer[Times,u,uc];
qLow=gBackground+Outer[Times,uc,uc];qCov=Transpose[qMix];
phase=Exp[I(omega t+mm phi)];freq=gg(omega+mm rr);
p=pres[r,theta];rho=ener[r,theta];enthalpy=rho+p;pg=p adiab[r,theta];
pairs=Flatten[Table[{a,b},{a,4},{b,a,4}],1];
hPerturbation=ConstantArray[0,{4,4}];
Do[{a,b}=pairs[[k]];hPerturbation[[a,b]]=hPerturbation[[b,a]]=metric[k][r,theta] phase,{k,10}];
If[FileExistsQ[cachePath],
 Get[cachePath];Print["IL92_GEOMETRY=REUSED"],
 TimeConstrained[
 sourceAssignment["gPerturbed"];sourceAssignment["inversePerturbed"];
 sourceAssignment["connectionSeries"];
 sourceAssignment["connectionBackground"];sourceAssignment["connectionVariation"];
 connectionBackground=Map[Together,connectionBackground,{3}];
 connectionVariation=Map[Together,connectionVariation,{3}];
 DumpSave[cachePath,{connectionBackground,connectionVariation}];
 Print["IL92_GEOMETRY=STAGED BYTES=",FileByteCount[cachePath]],
 1200,Print["IL92_GEOMETRY=FAIL TIMEOUT"];Exit[124]]];
(* Symbolic inputs to the pre-existing covariant derivative/epsilon bodies. *)
g=gBackground;h=hPerturbation;uCov=uc;christoffel=connectionBackground;
duCov=Table[D[uc[[a]],coords[[b]]],{a,4},{b,4}];
sourceAssignment["covUCov"];
acc=Map[Together,covUCov.u];accUp=gInverse.acc;
pressureRules=Thread[{D[p,r],D[p,theta]}->-enthalpy acc[[{2,3}]]];
AA=grad[rho]/enthalpy^2-grad[p]/(enthalpy pg);
spatialVelocity=qMix.{0,velR[r,theta],velT[r,theta],velP[r,theta]} phase;
huu=Together[u.h.u];velocity=spatialVelocity+u huu/2;
density=dens[r,theta] phase;pressure=dpres[r,theta] phase;
qtrace=Tr[qUp.h];
dh=Table[D[h[[a,b]],coords[[c]]],{a,4},{b,4},{c,4}];
dMetricVelocity=Table[D[(h.u)[[b]],coords[[c]]],{c,4},{b,4}];
sourceAssignment["covH"];sourceAssignment["metricVelocity"];sourceAssignment["covMetricVelocity"];
forceUp=-qUp.covMetricVelocity.u+
 qUp.Table[Sum[u[[c]]u[[d]]covH[[c,d,b]],{c,4},{d,4}],{b,4}]/2-huu accUp;
force=g.forceUp;
backgroundVelocityDerivative=gInverse.covUCov;
transported=Table[Sum[u[[c]](D[spatialVelocity[[a]],coords[[c]]]+
 Sum[christoffel[[a,c,d]]spatialVelocity[[d]],{d,4}]),{c,4}],{a,4}];
verify["C1_TEN_FIELDS",Table[D[h[[Sequence@@pairs[[a]]]],metric[b][r,theta]]/phase,
 {a,10},{b,10}]-IdentityMatrix[10]];
If[requested==="all" || requested==="C1",
 (* C1: first-principles variation of the covariant stress divergence.
    Reuse the off-shell tensor-divergence variation bodies verbatim. *)
 verify["1_2_5_11",{Together[uc.u+1],qMix.velocity-spatialVelocity,
   2 uc.velocity+huu}];
 einsteinBackground=enthalpy Outer[Times,uc,uc]+p g;
 covVelocity=g.velocity+h.u;
 einsteinChange=(density+pressure)Outer[Times,uc,uc]+enthalpy
  (Outer[Times,covVelocity,uc]+Outer[Times,uc,covVelocity])+pressure g+p h;
 sourceAssignment["raisedPerturbation"];
 conservation=Table[
  sourceAssignment["divergenceChange"];sourceAssignment["inverseChangeTerm"];
  sourceAssignment["connectionChangeTerm"];
  Together[divergenceChange-inverseChangeTerm-connectionChangeTerm],{b,4}];
 energy=u.grad[density]+spatialVelocity.grad[rho]+enthalpy div[spatialVelocity]+
  enthalpy u.grad[qtrace]/2;
 momentum=enthalpy(g.qMix.transported+g.backgroundVelocityDerivative.spatialVelocity)+
  (density+pressure)acc+qCov.grad[pressure]-enthalpy force;
 verify["8",(-u.conservation-energy)/phase/.pressureRules];
 verify["9_10",(qCov.conservation-momentum)/phase/.pressureRules];
 Print["IL92_C1=PASS"];
];
(* C2: connections cancel from the Lie bracket, but not from C1. *)
phiVector={0,0,0,1};
xi=(-I/freq)(qMix-I gg/freq Outer[Times,qMix.phiVector,grad[rr]]).spatialVelocity;
potential=pot[r,theta] phase;
densityEOS=enthalpy/pg(enthalpy potential+xi.grad[p])-xi.grad[rho];
density16=enthalpy^2(potential/pg+I AA.spatialVelocity/freq);
If[MemberQ[{"all","C2","C23"},requested],
 verify["14_15",{qMix.(Table[u.grad[xi[[a]]]-xi.grad[u[[a]]],{a,4}])-spatialVelocity,
  xi.uc}];
 xiGauge=xi+gauge[r,theta] phase u;
 verify["14_GAUGE",qMix.(Table[u.grad[xiGauge[[a]]]-xiGauge.grad[u[[a]]],{a,4}])-spatialVelocity];
 verify["13_16_17_18",densityEOS-density16];
 Print["IL92_C2=PASS"];
];
(* C3: compare the Euler row from C1, before solving it, to the printed matrix. *)
qInv=freq qLow-2 I covUCov.qMix+I gg Outer[Times,qLow.phiVector,grad[rr]]-
 Outer[Times,grad[p],AA]/freq;
If[MemberQ[{"all","C3","C23"},requested],
 momentum9=enthalpy(g.qMix.transported+g.backgroundVelocityDerivative.spatialVelocity)+
  (densityEOS+enthalpy potential)acc+qCov.grad[enthalpy potential]-enthalpy force;
 momentum19=I qInv.spatialVelocity+qCov.grad[potential]+enthalpy AA potential-force;
 verify["19_20",(momentum9/enthalpy-momentum19)/phase/.pressureRules];
 Print["IL92_C3=PASS"];
];
(* C4: exact geometry first, then the universal rest-space algebra.
   epsilon orientation is +t r theta phi. Reversing it changes w,Om,eps
   together and leaves both matrices invariant. *)
If[MemberQ[{"all","C4","C7","C47","C6","C5"},requested],
 sourceAssignment["epsilon4"];
 epsilon4=FullSimplify[epsilon4,r>0 && cc0>0 && vv>0];
 sourceAssignment["vorticity"];
 killingCovExpr=g.{1,0,0,fixedRotation};
 dKillingCov=(grad /@ killingCovExpr)/.fixedRotation->rr;
 sourceAssignment["generalizedOmega"];
 lapseSquaredExpr=vv^2/az;azimuthSquaredExpr=az;
 sourceAssignment["azimuthUnit"];
 azimuthUnit=FullSimplify[azimuthUnit,vv>0];
 azimuthUnitCov=g.azimuthUnit;
 sourceAssignment["epsilon2"];
 epsilon2=Map[Together,epsilon2,{2}];
 w=Map[Together,vorticity];omVec=Map[Together,generalizedOmega];
 wc=g.w;oc=g.omVec;
 qInvKinematic=freq qLow-2 I Outer[Times,g.epsilon2.oc,azimuthUnitCov]+
  I Outer[Times,azimuthUnitCov,g.epsilon2.wc]-Outer[Times,grad[p],AA]/freq;
 (* Rest basis is orthonormal, with phihat the third vector.
    Its first two vectors can be any oriented orthonormal meridional pair. *)
 restEps={{0,1,0},{-1,0,0},{0,0,0}};restPhi={0,0,1};
 restW={wx,wy,0};restOm={ox,oy,0};restP={px,py,0};restA={ax,ay,0};
 restM=ss IdentityMatrix[3]-Outer[Times,restP,restA]/ss-
  2 I Outer[Times,restEps.restOm,restPhi]+I Outer[Times,restPhi,restEps.restW];
 restDet=(ss^4-ss^2(restA.restP+2 restOm.restW)+
  2(restW.restA)(restOm.restP))/ss;
 restN=(ss^2-restA.restP)IdentityMatrix[3]-2 Outer[Times,restW,restOm]+
  Outer[Times,restP,restA]-I Outer[Times,restPhi,
   restEps.(ss restW-(restW.restA)restP/ss)]+
  2 I Outer[Times,restEps.(ss restOm-(restOm.restP)restA/ss),restPhi];
 restQ=restN/restDet;
 restCurl=2(ox wy-oy wx)-(ax py-ay px);
 restVariables={ax,ay,px,py,ox,oy,wx,wy,ss};
 (* Polynomial ideal reduction uses only Euler's integrability relation33.
    No division by a pressure gradient or vorticity component. *)
 restReduce[value_] := Module[{fraction=Together[value]},
  Last[PolynomialReduce[Numerator[fraction],{restCurl},restVariables]]/Denominator[fraction]];
];
If[MemberQ[{"all","C4","C47"},requested],
 verify["3",acc+grad[gg]/gg-gg uc[[4]]grad[rr]];
 verify["4_6_7",Join[Table[
   Sum[epsilon4[[a,b,c,d]]g[[a,1]]g[[b,4]]D[g[[d,k]],coords[[c]]],
    {a,4},{b,4},{c,4},{d,4}],{k,{1,4}}],
   Table[D[phiVector[[a]],t]-D[{1,0,0,0}[[a]],phi],{a,4}]]];
 verify["20_KINEMATIC",qInv-qInvKinematic];
 verify["22_23_25_26",{uc.w,uc.omVec,uc.azimuthUnit,
  azimuthUnit.g.azimuthUnit-1,w[[{1,4}]],omVec[[{1,4}]],qInv.u}];
 curlAcc=Sum[epsilon2[[a,b]]D[acc[[b]],coords[[a]]],{a,4},{b,4}];
 chain34b=grad[gg uc[[4]]].epsilon2.grad[rr];
 chain34c=gg^2 vv Sum[epsilon2[[a,b]]D[rr,coords[[a]]]azimuthUnit[[c]]
  (covUCov[[b,c]]-covUCov[[c,b]]),{a,4},{b,4},{c,4}];
 epsilon3=Table[Sum[epsilon4[[a,b,c,d]]uc[[d]],{d,4}],{a,4},{b,4},{c,4}];
 chain34d=-gg^2 vv Sum[epsilon3[[a,b,c]]D[rr,coords[[a]]]covUCov[[c,b]],{a,4},{b,4},{c,4}];
 chain34e=gg^2 vv w.(g.epsilon2.g).epsilon2.grad[rr];
 chain34f=2 oc.epsilon2.wc;
 verify["34",{curlAcc-chain34b,chain34b-chain34c,chain34c-chain34d,
  chain34d-chain34e,chain34e-chain34f}];
 verify["33",AA.epsilon2.grad[p]+
  Sum[epsilon2[[a,b]]D[(grad[p]/enthalpy)[[b]],coords[[a]]],{a,4},{b,4}]];
 verify["21",restReduce[Det[restM]-restDet]];
 verify["24",Map[restReduce,restQ.restM-IdentityMatrix[3],{2}]];
 verify["24_MERIDIONAL_SYMMETRY",restReduce[restQ[[1,2]]-restQ[[2,1]]]];
 Print["IL92_C4=PASS"];
];
If[MemberQ[{"all","C7","C47"},requested],
 (* The changed sign in20 changes the rest-space matrix by this rank-one
    term: q_ac phi^c=varpi gamma phihat_a. No background term is changed. *)
 wrongM=restM-2 I vp gp^2 Outer[Times,restPhi,{rotationX,rotationY,0}];
 wrongResidual=Map[restReduce,restQ.wrongM-IdentityMatrix[3],{2}];
 Print["IL92_C7_COUNTERTERM=",InputForm[Factor[wrongResidual[[3,1]]]]];
 If[TrueQ[wrongResidual===ConstantArray[0,{3,3}]],
  Print["IL92_C7=FAIL mutation accepted"];Exit[1],Print["IL92_C7=PASS wrong inverse rejected"]];
 ClearSystemCache[];
];
Print["IL92_DONE=",requested," CACHE=",cachePath];
Exit[0];
