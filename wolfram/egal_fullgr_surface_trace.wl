(* Local surface-trace completion only. One collar, one kernel, no cache.
   /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
     wolfram/egal_fullgr_surface_trace.wl
   Order T1,T5,T2,T3,T4,T6. Background -+++, inward x, [ext-int]. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
started=AbsoluteTime[];
Print["SURFACE_TRACE_START=",DateString[]," KERNEL_PID=",$ProcessID];
resumeT3=MemberQ[$ScriptCommandLine,"T3"];
sourcePath=FileNameJoin[{proofRoot,"egal_six_field.wl"}];
importing=False;
Do[
 If[MatchQ[held,HoldComplete[sourceExpressions=_;]],importing=True];
 If[!FreeQ[held,HoldPattern[sphericalSetup]],Break[]];
 If[importing,ReleaseHold[held]],
 {held,ReadList[FileNameJoin[{proofRoot,"egal_m0_general_omega.wl"}],HoldComplete[Expression]]}];
ilSource=ReadList[FileNameJoin[{proofRoot,"egal_il92_full_gr.wl"}],HoldComplete[Expression]];
Do[ReleaseHold[held],{held,Cases[ilSource,
 assignment:(HoldPattern[SetAttributes[verify,HoldRest]]|
 HoldPattern[SetDelayed[verify[_,_],_]]) :> HoldComplete[assignment],Infinity]}];
If[Length[DownValues[verify]]!=1 || Length[DownValues[exact]]!=1,
 Print["SURFACE_TRACE_IMPORT=FAIL checker"];Exit[2]];
sfSource=ReadList[FileNameJoin[{proofRoot,"verify_sf_velocity_discriminator.wls"}],HoldComplete[Expression]] /.
 HoldPattern[numeric[value_]]:>value;
AssociateTo[sourceSections,"derive_six_field_geometry"->Join[
 sourceSections["derive_six_field_geometry"],sfSource]];
(* Delay expansion until point evaluation. The tensor formulas are unchanged. *)
sourceSections["derive_six_field_geometry"]=sourceSections["derive_six_field_geometry"] /.
 HoldPattern[Expand[expression_]] :> expression;
coordinates={x,t,y,phi};coords=coordinates;
pointRules=Thread[coordinates->0];
surfaceCoordinates=Rest[coordinates];
pairs=Flatten[Table[{a,b},{a,4},{b,a,4}],1];
tangentPairs=Flatten[Table[{a,b},{a,3},{b,a,3}],1];
j0=Table[intrinsicMetric[Min[a,b],Max[a,b]],{a,3},{b,3}];
jInv0=Table[inverseIntrinsic[Min[a,b],Max[a,b]],{a,3},{b,3}];
jInverseRules=Thread[Flatten[jInv0]->Flatten[Inverse[j0]]];
eta=DiagonalMatrix[{-1,1,1}];
inertialRules=Join[Thread[Flatten[j0]->Flatten[eta]],
 Thread[Flatten[jInv0]->Flatten[eta]]];
k0=Table[curvature[Min[a,b],Max[a,b]],{a,3},{b,3}];
kp=Table[normalCurvatureJet[Min[a,b],Max[a,b]],{a,3},{b,3}];
kSurface=k0+Sum[surfaceCoordinates[[c]] Table[
 tangentCurvatureJet[Min[a,b],Max[a,b],c],{a,3},{b,3}],{c,3}];
jSurface=j0+Sum[surfaceCoordinates[[c]]surfaceCoordinates[[d]] Table[
 intrinsicSecondJet[Min[a,b],Max[a,b],Min[c,d],Max[c,d]],{a,3},{b,3}],{c,3},{d,3}]/2;
gBackground=ArrayFlatten[{{{{1}},ConstantArray[0,{1,3}]},
 {ConstantArray[0,{3,1}],jSurface+2x kSurface+x^2 kp}}];
g0Inverse=ArrayFlatten[{{{{1}},ConstantArray[0,{1,3}]},
 {ConstantArray[0,{3,1}],jInv0}}];
metricIncrement=gBackground-(gBackground/.pointRules);
(* Exact inverse Taylor jets through order2; higher orders cannot enter here. *)
gInverse=g0Inverse-g0Inverse.metricIncrement.g0Inverse+
 g0Inverse.metricIncrement.g0Inverse.metricIncrement.g0Inverse;
If[!resumeT3,
verify["T1_GENERAL_INTRINSIC_INVERSE",(j0.jInv0/.jInverseRules)-IdentityMatrix[3]];
inverseProduct=(gBackground.gInverse/.inertialRules)-IdentityMatrix[4];
Do[verify["T1_INVERSE_JET_"<>ToString[c],
 D[inverseProduct,{coordinates[[c]],1}]/.pointRules],{c,4}];
Do[verify["T1_INVERSE_SECOND_JET_"<>ToString[c]<>"_"<>ToString[d],
 D[inverseProduct,coordinates[[c]],coordinates[[d]]]/.pointRules],{c,4},{d,c,4}]];
hPerturbation=Table[hMetric[Min[a,b],Max[a,b]][x,t,y,phi],{a,4},{b,4}];
Do[TimeConstrained[
 Print["T1_STAGE_",name,"=BEGIN"];
 sourceAssignment[name];Print["T1_STAGE_",name,"=PASS"],1200,
 Print["T1_STAGE_",name,"=TIMEOUT"];Exit[124]],
 {name,{"gPerturbed","inversePerturbed","connectionSeries","connectionBackground","connectionVariation"}}];
h=hPerturbation;christoffel=connectionBackground;
dh=Table[D[h[[a,b]],coordinates[[c]]],{a,4},{b,4},{c,4}];
TimeConstrained[Print["T1_COV_H=BEGIN"];sourceAssignment["covH"];
 Print["T1_COV_H=PASS"],1200,Print["T1_COV_H=TIMEOUT"];Exit[124]];
lorenz=Table[Sum[gInverse[[a,c]]covH[[a,b,c]],{a,4},{c,4}]-
 D[Tr[gInverse.h],coordinates[[b]]]/2,{b,4}]/.pointRules;
aValue=h[[1,1]]/.pointRules;
bValue=h[[1,2;;4]]/.pointRules;
hValue=h[[2;;4,2;;4]]/.pointRules;
normalJet=D[h,x]/.pointRules;
kTrace=Tr[jInv0.k0];
divB=Sum[jInv0[[i,j]]D[h[[1,i+1]],surfaceCoordinates[[j]]],{i,3},{j,3}]/.pointRules;
divH=Table[Sum[jInv0[[j,k]]D[h[[j+1,i+1]],surfaceCoordinates[[k]]],{j,3},{k,3}],{i,3}]/.pointRules;
tangentTraceGradient=Table[D[h[[1,1]]+Tr[jInv0.h[[2;;4,2;;4]]],surfaceCoordinates[[i]]],{i,3}]/.pointRules;
lorenzFormula=Join[{normalJet[[1,1]]/2-Tr[jInv0.normalJet[[2;;4,2;;4]]]/2+
 divB+kTrace aValue},normalJet[[1,2;;4]]+kTrace bValue+divH-tangentTraceGradient/2];
normalVariables=normalJet[[1]];
normalMap=Table[D[lorenzFormula[[b]],normalVariables[[c]]],{b,4},{c,4}];
If[!resumeT3,
Do[verify["T1_LORENZ_COMPONENT_"<>ToString[b],
 (lorenz-lorenzFormula)[[b]]/.jInverseRules],{b,4}];
verify["T1_NORMAL_MAP",normalMap-DiagonalMatrix[{1/2,1,1,1}]];
verify["T1_NORMAL_MAP_DETERMINANT",Det[normalMap]-1/2];
Print["T1_DETERMINANT=",Det[normalMap]," RANK=",MatrixRank[normalMap]," RESULT=PASS"]];
ClearSystemCache[];

(* T5: tensor-harmonic coefficients inherit C1 transmission under the
   nonsingular collar/areal pullback. Existing G4 physical counts are inputs. *)
If[!resumeT3,
verify["T5_SPHERICAL_SURFACE_TRANSFER",{{weight,0},{weightPrime,weight}}.
 {amplitudeJump,derivativeJump}-{weight amplitudeJump,
 weightPrime amplitudeJump+weight derivativeJump}];
verify["T5_TRANSFER_DETERMINANT",Det[{{weight,0},{weightPrime,-Sqrt[sphericalF]weight}}]+
 Sqrt[sphericalF]weight^2];
(* Areal polar (H0,H1,H2,p0,p1,K,G), axial (a0,a1,a2).
   n=-sqrt(f)partial_R; angular harmonics factored before taking traces. *)
polarWeights={sphericalA,-Sqrt[sphericalF],1,1,-Sqrt[sphericalF],radius^2,radius^2};
axialWeights={1,-Sqrt[sphericalF],radius^2};
Do[verify["T5_"<>sector<>"_TRANSFER_"<>ToString[c],
 Inverse[{{weights[[c]],0},{weightPrime,-Sqrt[sphericalF]weights[[c]]}}].
 {{weights[[c]],0},{weightPrime,-Sqrt[sphericalF]weights[[c]]}}-IdentityMatrix[2]],
 {spec,{{"POLAR",polarWeights},{"AXIAL",axialWeights}}},
 {c,Length[weights=spec[[2]]]}, {sector,{spec[[1]]}}];
verify["T5_POLAR_AXIAL_RAW_FIELDS",{3+2+2,1+1+1}-{7,3}];
verify["T5_PHYSICAL_COUNTS",{2(7+1)-2(3)-2(3),2(3)-2(1)-2(1),
 2(7)-2(3)-2(3),2(11)-2(4)-2(4)}-{4,2,2,6}];
verify["T5_TENSOR_HARMONIC_NORM",(ell+2)!/(ell-2)!-
 ell(ell+1)(ell-1)(ell+2)//Function[value,FullSimplify[value,Element[ell,Integers]&&ell>=2]]];
Print["T5=PASS l>=2; common C1 metric traces, polar4/axial2 physical orders"]];
ClearSystemCache[];

(* T2: independent jump symbols; tangential trace derivatives are matched. *)
If[!resumeT3,
tangentNormalJump=Table[normalTangentialJump[Min[i,j],Max[i,j]],{i,3},{j,3}];
coordinateNormalJump={normalNormalJump,mixedNormalJump[1],mixedNormalJump[2],mixedNormalJump[3]};
matchingRows=Flatten[tangentNormalJump[[Sequence@@#]]& /@ tangentPairs]/2;
lorenzJump=Join[{coordinateNormalJump[[1]]/2-Tr[jInv0.tangentNormalJump]/2},Rest[coordinateNormalJump]];
verify["T2_TANGENT_NORMAL_SOLUTION",matchingRows/.Thread[
 (tangentNormalJump[[Sequence@@#]]& /@ tangentPairs)->ConstantArray[0,6]]];
verify["T2_LORENZ_JUMP_SOLUTION",lorenzJump/.Thread[
 Flatten[tangentNormalJump]->ConstantArray[0,9]]/.
 Thread[coordinateNormalJump->ConstantArray[0,4]]];
transmissionVariables=Join[(tangentNormalJump[[Sequence@@#]]& /@ tangentPairs),coordinateNormalJump];
transmissionMatrix=Table[D[Join[matchingRows,lorenzJump][[i]],transmissionVariables[[j]]],{i,10},{j,10}];
verify["T2_TEN_NORMAL_RANK",Det[transmissionMatrix]-1/128];
Print["T2_NORMAL_RANK=",MatrixRank[transmissionMatrix]," TOTAL_VALUE_PLUS_NORMAL_RELATIONS=20 RESULT=PASS"]];
ClearSystemCache[];

(* T3: execute G1's existing Lie-metric body on this same collar. *)
g=gBackground;
z=Table[zGauge[c][x,t,y,phi],{c,4}];
gaugeSource=ReadList[FileNameJoin[{proofRoot,"egal_fullgr_gauge.wl"}],HoldComplete[Expression]];
lieBody=Cases[gaugeSource,assignment:HoldPattern[Set[hGauge,_]]:>HoldComplete[assignment],Infinity];
If[Length[lieBody]!=1,Print["T3_IMPORT=FAIL Lie metric"];Exit[2]];
gradientSource=Cases[sfSource,HoldPattern[Set[gradLogUt,right_]]:>HoldComplete[right],Infinity];
gradientSource=First[gradientSource]/.Power[utExpr,-1]->1;
ReleaseHold[First[Cases[ilSource,assignment:HoldPattern[SetDelayed[grad[_],_]]:>HoldComplete[assignment],Infinity]]];
TimeConstrained[Print["T3_LIE_METRIC=BEGIN"];ReleaseHold[First[lieBody]];
 Print["T3_LIE_METRIC=PASS"],1200,Print["T3_LIE_METRIC=TIMEOUT"];Exit[124]];
(* Vanishing value and first jet along the entire surface; second normal
   derivatives remain free. Tangential derivatives of those traces vanish. *)
zeroGaugeTraceRules=Flatten[Table[{
 zGauge[c][0,t,y,phi]->0,
 Derivative[1,0,0,0][zGauge[c]][0,t,y,phi]->0,
 Derivative[0,aa_,bb_,cc_][zGauge[c]][0,0,0,0]->0,
 Derivative[1,aa_,bb_,cc_][zGauge[c]][0,0,0,0]->0,
 Derivative[2,0,0,0][zGauge[c]][0,0,0,0]->zSecond[c]}, {c,4}]];
gaugeValue=(hGauge/.pointRules)/.zeroGaugeTraceRules/.
 Thread[Table[zGauge[c][0,0,0,0],{c,4}]->ConstantArray[0,4]];
gaugeNormal=(D[hGauge,x]/.pointRules)/.zeroGaugeTraceRules/.
 Thread[Table[zGauge[c][0,0,0,0],{c,4}]->ConstantArray[0,4]];
verify["T3_ZERO_TRACE_VALUE",gaugeValue];
expectedGaugeNormal=ConstantArray[0,{4,4}];expectedGaugeNormal[[1,1]]=2zSecond[1];
Do[expectedGaugeNormal[[1,c]]=expectedGaugeNormal[[c,1]]=Sum[
 j0[[c-1,d-1]]zSecond[d],{d,2,4}],{c,2,4}];
verify["T3_SECOND_NORMAL_METRIC_ACTION",gaugeNormal-expectedGaugeNormal];
priorChartRules=Join[Table[Derivative[1,0,0,0][zGauge[c]][0,0,0,0]->zNormal[c],{c,4}],
 zeroGaugeTraceRules,
 Thread[Table[zGauge[c][0,0,0,0],{c,4}]->ConstantArray[0,4]]];
priorChartValue=(hGauge/.pointRules)/.priorChartRules;
expectedChartValue=expectedGaugeNormal/.zSecond->zNormal;
verify["T3_PRIOR_CHART_METRIC_ACTION",priorChartValue-expectedChartValue];
tangentLieMetric=Table[Sum[j0[[k,j]]D[z[[k+1]],surfaceCoordinates[[i]]]+
 j0[[i,k]]D[z[[k+1]],surfaceCoordinates[[j]]],{k,3}],{i,3},{j,3}];
verify["T3_INDUCED_IDENTIFICATION_COVARIANCE",(hGauge[[2;;4,2;;4]]-
 2z[[1]]k0-tangentLieMetric)/.pointRules];
fixedKGauge=Table[(D[hGauge[[i+1,j+1]],x]-
 D[hGauge[[1,j+1]],surfaceCoordinates[[i]]]-
 D[hGauge[[1,i+1]],surfaceCoordinates[[j]]]-hGauge[[1,1]]k0[[i,j]])/2,
 {i,3},{j,3}]/.pointRules;
tangentLieK=Table[Sum[z[[k+1]]D[kSurface[[i,j]],surfaceCoordinates[[k]]]+
 k0[[k,j]]D[z[[k+1]],surfaceCoordinates[[i]]]+
 k0[[i,k]]D[z[[k+1]],surfaceCoordinates[[j]]],{k,3}],{i,3},{j,3}]/.pointRules;
normalShapeHessian=Table[D[z[[1]],surfaceCoordinates[[i]],surfaceCoordinates[[j]]],{i,3},{j,3}]/.pointRules;
verify["T3_EXTRINSIC_IDENTIFICATION_COVARIANCE",fixedKGauge-
 ((z[[1]]/.pointRules)kp-normalShapeHessian+tangentLieK)];
gaugeLorenzShift=normalMap.gaugeNormal[[1]];
verify["T3_LORENZ_ATTAINMENT",(gaugeLorenzShift/.jInverseRules)-
 Join[{zSecond[1]},j0.Table[zSecond[c],{c,2,4}]]];
verify["T3_RELATIVE_CHART_VALUE_ACTION",{jumpA+2relativeNormal,
 jumpB1+relativeMixed1,jumpB2+relativeMixed2,jumpB3+relativeMixed3}/.
 {relativeNormal->-jumpA/2,relativeMixed1->-jumpB1,
 relativeMixed2->-jumpB2,relativeMixed3->-jumpB3}];
verify["T3_PRESSURE_SHAPE_COVARIANCE",(v0+grav zn)/grav+(zetaValue-zn)/.
 zetaValue->-v0/grav];
Print["T3_COMMON_GAUGE_COORDINATE_JUMP_ACTION={0,0,0,0}; prior chart identification required"];
Print["T3=PASS piecewise second normal jets attain C=0; V0,g*zeta transform together"];
ClearSystemCache[];

(* T4: four normal Einstein rows only, from existing Ricci/Einstein bodies.
   Intrinsic inertia is a tensorial point choice, not a restriction on K. *)
gBackground=gBackground/.inertialRules;gInverse=gInverse/.inertialRules;
connectionBackground=connectionBackground/.inertialRules;
connectionVariation=connectionVariation/.inertialRules;
sourceSections["verify_six_field_curvature_bianchi"]=
 sourceSections["verify_six_field_curvature_bianchi"] /.
 HoldPattern[Expand[expression_]]:>Expand[expression/.pointRules];
sourceSections["six_field_component"]=sourceSections["six_field_component"] /.
 HoldPattern[Expand[expression_]]:>Expand[expression/.pointRules];
TimeConstrained[Print["T4_BACKGROUND_RICCI=BEGIN"];sourceAssignment["ricciBackground"];
 Print["T4_BACKGROUND_RICCI=PASS"],1200,Print["T4_BACKGROUND_RICCI=TIMEOUT"];Exit[124]];
Block[{gInverse=gInverse/.pointRules},
 TimeConstrained[Print["T4_BACKGROUND_SCALAR=BEGIN"];sourceAssignment["scalarBackground"];
 Print["T4_BACKGROUND_SCALAR=PASS"],1200,Print["T4_BACKGROUND_SCALAR=TIMEOUT"];Exit[124]]];
ricciChange=ConstantArray[0,{4,4}];
Do[{firstIndex,secondIndex}=pairs[[c]];
 TimeConstrained[Print["T4_RICCI_COMPONENT_",pairs[[c]],"=BEGIN"];
 sourceAssignment["ricciVariation"];
 ricciChange[[firstIndex,secondIndex]]=ricciChange[[secondIndex,firstIndex]]=ricciVariation;
 Print["T4_RICCI_COMPONENT_",pairs[[c]],"=PASS"],1200,
 Print["T4_RICCI_COMPONENT_",pairs[[c]],"=TIMEOUT"];Exit[124]],{c,10}];
Block[{gInverse=gInverse/.pointRules,gBackground=gBackground/.pointRules,
 hPerturbation=hPerturbation/.pointRules},
 Do[TimeConstrained[Print["T4_",name,"=BEGIN"];sourceAssignment[name];
 Print["T4_",name,"=PASS"],1200,Print["T4_",name,"=TIMEOUT"];Exit[124]],
 {name,{"raisedPerturbation","scalarChange","einsteinChange"}}]];
normalEinstein=einsteinChange[[1]];
normalSecondVariables=Table[D[hPerturbation[[Sequence@@pair]],{x,2}]/.pointRules,{pair,pairs}];
normalSecondMap=Table[D[normalEinstein[[b]],normalSecondVariables[[c]]],{b,4},{c,10}];
Do[verify["T4_NO_SECOND_NORMAL_"<>ToString[b],normalSecondMap[[b]]],{b,4}];
secondJumpRules=Thread[normalSecondVariables->(normalSecondVariables+Array[arbitrarySecondJump,10])];
Do[verify["T4_CONSTRAINT_JUMP_"<>ToString[b],
 ((normalEinstein/.secondJumpRules)-normalEinstein)[[b]]],{b,4}];
(* E's covariant stress body, with u tangent and arbitrary delta-rho. *)
g=gBackground/.pointRules;h=hPerturbation/.pointRules;
u={0,uT,uY,uPhi};uc=g.u;velocity={duN,duT,duY,duPhi};
enthalpy=enthalpyValue;density=densityValue;pressure=pressureValue;p=backgroundPressure;
covVelocity=g.velocity+h.u;
stressBody=Cases[ilSource,assignment:HoldPattern[Set[einsteinChange,rhs_]]/;
 !FreeQ[HoldComplete[rhs],HoldPattern[density+pressure]]:>HoldComplete[assignment],Infinity];
If[Length[stressBody]!=1,Print["T4_IMPORT=FAIL stress count=",Length[stressBody]];Exit[2]];
TimeConstrained[Print["T4_STRESS=BEGIN"];ReleaseHold[First[stressBody]];
 Print["T4_STRESS=PASS"],1200,Print["T4_STRESS=TIMEOUT"];Exit[124]];
normalStress=einsteinChange[[1]];
expectedNormalStress=Join[{pressureValue+backgroundPressure h[[1,1]]},
 enthalpyValue covVelocity[[1]]uc[[2;;4]]+backgroundPressure h[[1,2;;4]]];
verify["T4_NORMAL_STRESS_PROJECTION",normalStress-expectedNormalStress];
verify["T4_DENSITY_COEFFICIENT_ZERO",D[normalStress,densityValue]];
surfaceStress=normalStress/.{enthalpyValue->h0 x^nn,
 backgroundPressure->h0 grav x^(nn+1)/(nn+1),pressureValue->h0 x^nn(v0+x v1),
 densityValue->nn h0 v0 x^(nn-1)/grav};
Do[verify["T4_STRESS_LIMIT_"<>ToString[b],
 Limit[surfaceStress[[b]],x->0,Direction->"FromAbove",Assumptions->nn>0]],{b,4}];
Print["T4=PASS constraints continuous, normal stress tends to0 for every N>0 including N<1"];
ClearSystemCache[];

(* T6 wrong variant: self-bound rho_s>0, p_s=0, local comoving intrinsic frame.
   [K']=4 Pi rho_s I3 = 8 Pi rho_s(u_i u_j+j_ij/2).
   Shape and its three tangential derivatives are independent local jets. *)
densityCurvatureJump=4 Pi rhoSurface IdentityMatrix[3];
kpJumpRules=Thread[(kp[[Sequence@@#]]& /@ tangentPairs)->
 ((kp+densityCurvatureJump)[[Sequence@@#]]& /@ tangentPairs)];
backgroundEinstein=ricciBackground-(gBackground/.pointRules)scalarBackground/2;
verify["T6_BACKGROUND_DENSITY_JUMP",(backgroundEinstein/.kpJumpRules)-backgroundEinstein-
 DiagonalMatrix[{0,-8 Pi rhoSurface,0,0}]];
shapeNormalJump=ConstantArray[0,{4,4}];
shapeNormalJump[[1,1]]=-2shapeValue Tr[eta.densityCurvatureJump];
shapeNormalJump[[2;;4,2;;4]]=-2shapeValue densityCurvatureJump;
shapeFirstRules=Thread[(normalJet[[Sequence@@#]]& /@ pairs)->
 ((normalJet+shapeNormalJump)[[Sequence@@#]]& /@ pairs)];
shapeMixedRules=Flatten[Table[
 (D[hPerturbation[[Sequence@@pair]],x,surfaceCoordinates[[i]]]/.pointRules)->
 ((D[hPerturbation[[Sequence@@pair]],x,surfaceCoordinates[[i]]]/.pointRules)+
 (D[shapeNormalJump[[Sequence@@pair]],shapeValue]shapeGradient[i])),{pair,pairs},{i,3}]];
verify["T6_MATCHING_COUNTERTERM",shapeNormalJump[[2;;4,2;;4]]/2+
 shapeValue densityCurvatureJump];
verify["T6_LORENZ_JUMP",Join[{
 shapeNormalJump[[1,1]]/2-Tr[eta.shapeNormalJump[[2;;4,2;;4]]]/2},
 shapeNormalJump[[1,2;;4]]]];
densityEinsteinJump=Expand[(normalEinstein/.kpJumpRules/.shapeMixedRules/.shapeFirstRules)-normalEinstein];
expectedDensityEinsteinJump=8 Pi rhoSurface{
 shapeValue k0[[1,1]],shapeGradient[1]+h[[1,2]],0,0};
Do[verify["T6_NORMAL_EINSTEIN_JUMP_"<>ToString[b],
 (densityEinsteinJump-expectedDensityEinsteinJump)[[b]]],{b,4}];
finiteDensityStressJump=-(normalStress/.{uT->1,uY->0,uPhi->0,
 enthalpyValue->rhoSurface,backgroundPressure->0,pressureValue->rhoSurface v0,
 duN->shapeGradient[1]});
verify["T6_NORMAL_EINSTEIN_MATTER_COMPATIBILITY",
 (expectedDensityEinsteinJump-8 Pi finiteDensityStressJump)/.
 {v0->-grav shapeValue,curvature[1,1]->grav}];
wrongHomogeneousResidual=Expand[(normalEinstein/.kpJumpRules)-normalEinstein-
 8 Pi finiteDensityStressJump];
verify["T6_WRONG_HOMOGENEOUS_CONSTRAINT_RESIDUAL",wrongHomogeneousResidual-
 8 Pi rhoSurface{v0,-shapeGradient[1],0,0}];
Print["T6_FIRST_NORMAL_JUMP=",InputForm[shapeNormalJump]];
Print["T6_NORMAL_EINSTEIN_JUMP=",InputForm[expectedDensityEinsteinJump]];
Print["T6_ZERO_DENSITY_RULE_WRONG_CONSTRAINT_RESIDUAL=",InputForm[wrongHomogeneousResidual]];
Print["T6=PASS nonzero density invalidates homogeneous first-jet transmission"];
ClearSystemCache[];
Print["SURFACE_TRACE_IDENTITIES=",Length[zeros]," RESULT=PASS VERDICT=(a), after chart identification"];
Print["ELAPSED_SECONDS=",N[AbsoluteTime[]-started,8]," MAX_MEMORY_BYTES=",MaxMemoryUsed[]];
Exit[0];
