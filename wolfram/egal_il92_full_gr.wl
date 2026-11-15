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
If[!MemberQ[{"all","C1","C2","C3","C23","C4","C7","C47","C6","C5","C65"},requested],
 Print["IL92_REQUEST=FAIL unknown check group"];Exit[2]];
sourcePath=FileNameJoin[{proofRoot,"egal_six_field.wl"}];
(* Execute the existing selector, its source-section inventory, and exact
   checker verbatim. Do not Get the other lane's dispatcher or its checks. *)
importing=False;
Do[
 If[MatchQ[held,HoldComplete[sourceExpressions=_;]],importing=True];
 If[!FreeQ[held,HoldPattern[sphericalSetup]],Break[]];
 If[importing,ReleaseHold[held /.
   HoldPattern[Print["IDENTITY=FAIL ",name]] :> Print[name,"=FAIL ",InputForm[value]]]],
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
(* Parameterise the existing logarithmic-gradient expression by removing its
   scalar reciprocal. The derivative body itself is not duplicated. *)
gradientSource=Cases[sfSource,HoldPattern[Set[gradLogUt,right_]] :> HoldComplete[right],Infinity];
remainderSource=Cases[sourceExpressions,HoldPattern[Set[remainder,right_]] :>
 HoldComplete[Set[remainder,right]],Infinity];
If[Length[gradientSource]!=1 || Length[remainderSource]!=1,
 Print["IL92_IMPORT=FAIL gradient/remainder source"];Exit[2]];
gradientSource=First[gradientSource]/.Power[utExpr,-1]->1;
AssociateTo[sourceSections,"derive_six_field_geometry"->
 Join[sourceSections["derive_six_field_geometry"],remainderSource]];
SetAttributes[verify,HoldRest];
verify[name_String,expression_] := TimeConstrained[
 Print["IL92_",name,"=BEGIN"];
 exact["IL92_"<>name,expression]; Print["IL92_",name,"=PASS"];
 Scan[If[StringMatchQ[#,DigitCharacter..] && #=!=name,Print["IL92_",#,"=PASS"]]&,
  StringSplit[name,"_"]];
 ClearSystemCache[],1200,Print["IL92_",name,"=FAIL TIMEOUT"];Exit[124]];
grad[value_] := ReleaseHold[gradientSource/.utExpr->value/.coords->coordinates];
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
If[MemberQ[{"all","C4","C7","C47","C6","C5","C65"},requested],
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
  Block[{numerator=Numerator[fraction],denominator=restCurl,
    coordinatesCartesian=restVariables,remainder},
   sourceAssignment["remainder"];remainder/Denominator[fraction]]];
 genericDet=(freq^4-freq^2(AA.gInverse.grad[p]+2 omVec.g.w)+
  2(w.AA)(omVec.grad[p]))/freq;
 genericQ=((freq^2-AA.gInverse.grad[p])qUp-2 Outer[Times,w,omVec]+
  Outer[Times,gInverse.grad[p],gInverse.AA]-
  I Outer[Times,azimuthUnit,epsilon2.(freq wc-(w.AA)grad[p]/freq)]+
  2 I Outer[Times,epsilon2.(freq oc-(omVec.grad[p])AA/freq),azimuthUnit])/genericDet;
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
 wrongResidual=TimeConstrained[Map[restReduce,restQ.wrongM-IdentityMatrix[3],{2}],
  1200,Print["IL92_C7=FAIL TIMEOUT"];Exit[124]];
 Print["IL92_C7_COUNTERTERM=",InputForm[Factor[wrongResidual[[3,1]]]]];
 If[TrueQ[wrongResidual===ConstantArray[0,{3,3}]],
  Print["IL92_C7=FAIL mutation accepted"];Exit[1],Print["IL92_C7=PASS wrong inverse rejected"]];
 ClearSystemCache[];
];
(* C6: known static spherical answer. Reuse the existing derivative pullback
   rather than constructing a second connection in areal coordinates. *)
If[MemberQ[{"all","C6","C65"},requested],
 sourceAssignment["radiusDerivative"];
 radiusDerivative=radiusDerivative/.Sqrt[1-2 m[R]/R]->Exp[-lam[R]];
 sourceAssignment["radialDerivative"];sourceAssignment["jet"];
 sphericalH=en0[R]+pr0[R];sphericalPG=pr0[R]ga0[R];
 sphericalA=en0'[R]/sphericalH^2-pr0'[R]/(sphericalH sphericalPG);
 buoyancy=Exp[2(nu[R]-lam[R])]sphericalA pr0'[R];
 functions={gam,rot,ang,warp,mer,pres,ener,adiab,pot};
 values={Exp[-nu[R]],0,0,Exp[nu[R]]R Sin[theta],R^2/r^2,
  pr0[R],en0[R],ga0[R],omega Exp[-nu[R]]radialV[R]harmonic[theta]};
 argumentJets=Flatten[Table[{fn[r,theta],D[fn[r,theta],r],D[fn[r,theta],theta],
  D[fn[r,theta],{r,2}],D[fn[r,theta],r,theta],D[fn[r,theta],{theta,2}]},{fn,functions}]];
 sphericalRules=Thread[argumentJets->Flatten[jet /@ values]];
 sphericalPullback[value_] := Simplify[Together[(value/.sphericalRules)/phase]/.
  nu'[R]->-pr0'[R]/sphericalH];
 velocityStatic=I genericQ.(grad[potential]+enthalpy AA potential);
 (* Reconstruct xi from the solved spatial velocity, not from16 or28. *)
 xiStatic=(-I/freq)(qMix-I gg/freq Outer[Times,qMix.phiVector,grad[rr]]).velocityStatic;
 densityStatic=enthalpy/pg(enthalpy potential+xiStatic.grad[p])-xiStatic.grad[rho];
 answer48=-sphericalH^2 sphericalA omega Exp[nu[R]-2 lam[R]]/
  (omega^2-buoyancy)radialV'[R]harmonic[theta]+
  sphericalH omega Exp[-nu[R]](sphericalH/sphericalPG-
   (sphericalH^2 sphericalA^2 Exp[2(nu[R]-lam[R])]+buoyancy)/(omega^2-buoyancy))
   radialV[R]harmonic[theta];
 answer49=I omega^2 Exp[-2 lam[R]]/(omega^2-buoyancy)
  (radialV'[R]+radialV[R]pr0'[R]/sphericalH+sphericalH sphericalA radialV[R])harmonic[theta];
 verify["48",sphericalPullback[densityStatic]-answer48];
 verify["49",sphericalPullback[radiusDerivative velocityStatic[[2]]]-answer49];
 verify["50",sphericalPullback[velocityStatic[[3]]]-I radialV[R]harmonic'[theta]/R^2];
 verify["51",sphericalPullback[velocityStatic[[4]]]+mm radialV[R]harmonic[theta]/(R^2 Sin[theta]^2)];
 verify["52",(AA[[2]]/.sphericalRules)/radiusDerivative-sphericalA];
 verify["C6_TIME",sphericalPullback[velocityStatic[[1]]]];
 Print["IL92_C6=PASS Eq53 used only as the definition of n^2"];
];
(* C5: solve the independently obtained Euler matrix, then put the direct
   Lagrangian EOS and C1 energy variation into scalar form. We leave Q's
   entries arbitrary subject ONLY to spatial projection and the meridional
   symmetry established by33/C4. This avoids expanding derivatives of an
   already proven rational inverse and is a stronger product-rule identity. *)
If[MemberQ[{"all","C5","C65"},requested],
 restGradient={dx,dy,dz};restForce={fx,fy,fz};
 restRhs=-restGradient-hhRest restA vRest+restForce;
 verify["27",Map[restReduce,LinearSolve[I restM,restRhs]-
  I restQ.(restGradient+hhRest restA vRest-restForce)]];
 embedding=Transpose[{{0,1,0,0},{0,0,1,0},azimuthUnit}];
 coefficientQ=Table[qEntry[a,b][r,theta],{a,3},{b,3}];
 coefficientQ[[2,1]]=coefficientQ[[1,2]];
 scalarQ=embedding.coefficientQ.Transpose[embedding];
 sourceCov=qCov.{fT[r,theta],fR[r,theta],fTh[r,theta],fPh[r,theta]} phase;
 solvedSpatial=I scalarQ.(grad[potential]+enthalpy AA potential-sourceCov);
 solvedXi=(-I/freq)(qMix-I gg/freq Outer[Times,qMix.phiVector,grad[rr]]).solvedSpatial;
 solvedDensityEOS=enthalpy/pg(enthalpy potential+solvedXi.grad[p])-solvedXi.grad[rho];
 density28=enthalpy^2/freq((freq/pg-enthalpy AA.scalarQ.AA)potential-
  AA.scalarQ.(grad[potential]-sourceCov));
 verify["28",(solvedDensityEOS-density28)/phase];
 pressure29=enthalpy potential;
 verify["29",pressure29/enthalpy-potential];
 traceSource=traceAmp[r,theta] phase;
 directEnergy=u.grad[solvedDensityEOS]+solvedSpatial.grad[rho]+enthalpy div[solvedSpatial]+
  enthalpy u.grad[traceSource]/2;
 psi31=enthalpy^2(freq/pg-enthalpy AA.scalarQ.AA)+div[enthalpy^2 scalarQ.AA]-
  enthalpy grad[p].scalarQ.AA+
  I/(vv gg)(mm+freq uc[[4]])enthalpy^2 azimuthUnitCov.(scalarQ-Transpose[scalarQ]).AA;
 scalarForce32=-freq enthalpy traceSource/2-enthalpy^2 AA.scalarQ.sourceCov+
  div[enthalpy scalarQ.sourceCov]-grad[p].scalarQ.sourceCov;
 scalar30=div[enthalpy scalarQ.grad[potential]]-grad[p].scalarQ.grad[potential]+
  psi31 potential-scalarForce32;
 noSource=Thread[{fT,fR,fTh,fPh,traceAmp}->ConstantArray[Function[{x,y},0],5]];
 verify["30_31",((directEnergy/I-scalar30)/phase)/.noSource];
 verify["32",((directEnergy/I-scalar30)/phase)/.pot->Function[{x,y},0]];
 wrongIndex=Factor[restReduce[restForce.(restQ-Transpose[restQ]).restP]];
 Print["IL92_32_WRONG_INDEX_RESIDUAL=",InputForm[wrongIndex]];
 If[wrongIndex===0,Print["IL92_32_INDEX=FAIL alternative not discriminated"];Exit[1],
  Print["IL92_32_INDEX=PASS Q^{ba} required"]];
 Print["IL92_C5=PASS"];
];
If[requested==="all",
 Print["IL92_12=UNVERIFIED Einstein field equation is an input, no Einstein-sector derivation"];
 DeleteFile[cachePath];Print["IL92_CACHE=DELETED"]];
Print["IL92_DONE=",requested," CACHE=",cachePath];
Exit[0];
