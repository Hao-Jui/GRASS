(* Exact checks for a cold circular barotrope. Run through run_all.sh.
   e^(-I omega t+I m phi), s=u^t(-omega+m Omega), as in the GRASS code.
   All inverses are on u-perp; zero denominators are excluded unless tested. *)
$HistoryLength = 0;
ClearAll["Global`*"];
section = Last[$ScriptCommandLine];
If[!MemberQ[{"reduction","inverse","uniform","corotation","weak-form"},section],
 Print["IL_DIFF_REQUEST=FAIL unknown section"]; Exit[2]];
Print["IL_DIFF_BEGIN=",section," KERNEL_PID=",$ProcessID];
proofRoot = DirectoryName[DirectoryName[$InputFileName]];
ilHeld = ReadList[FileNameJoin[{proofRoot,"egal_il92_full_gr.wl"}],HoldComplete[Expression]] /.
 HoldPattern[omega] :> -inertialFrequency;

(* Same held selector, exact checker and derivative imports as the Einstein
   proof. The held IL92 bootstrap assigns its own importing flag. *)
differentialImporting = False;
Do[
 If[!FreeQ[held,HoldPattern[Set[sourcePath,_]]],differentialImporting=True];
 If[!FreeQ[held,HoldPattern[Set[cachePath,_]]],Break[]];
 If[differentialImporting,ReleaseHold[held]], {held,ilHeld}];
If[!AssociationQ[sourceSections] || Length[DownValues[exact]]!=1,
 Print["IL_DIFF_IMPORT=FAIL checker"]; Exit[2]];
Print["IL_DIFF_IMPORT=PASS checker"];

If[section==="reduction",
 requested="C23";
 differentialImporting=False;
 kinematicBlock=Select[ilHeld,!FreeQ[#,HoldPattern[Set[restEps,_]]]&];
 If[Length[kinematicBlock]!=1,Print["IL_DIFF_IMPORT=FAIL kinematics"];Exit[2]];
 Do[
  If[held===First[kinematicBlock],Break[]];
  If[!FreeQ[held,HoldPattern[Set[coordinates,_]]],differentialImporting=True];
  If[differentialImporting,ReleaseHold[held /.
   {HoldPattern[FileExistsQ[cachePath]]:>False,
    HoldPattern[DumpSave[cachePath,_]]:>Null,
    HoldPattern[Print["IL92_GEOMETRY=STAGED BYTES=",_]]:>Print["IL92_GEOMETRY=IN_MEMORY"]}]],
  {held,ilHeld}];
 requested="C4";
 ReleaseHold[First[kinematicBlock]];
 exact["REDUCTION_FOURIER_CONVENTION",freq+gg(inertialFrequency-mm rr)];
 exact["REDUCTION_EULER_TENSOR",qInv-qInvKinematic];

 specificMomentum=gg uc[[4]];
 fixedLogGradient=(gg^2 grad[g[[1,1]]+2 frozenRotation g[[1,4]]+
    frozenRotation^2 g[[4,4]]]/2)/.frozenRotation->rr;
 exact["REDUCTION_LOG_UT",grad[gg]/gg-fixedLogGradient-specificMomentum grad[rr]];
 exact["REDUCTION_PRESSURE_AND_ACCELERATION",acc+fixedLogGradient];
 metricDerivatives=Map[grad,g,{2}];
 metricVelocityTerm=Table[metricDerivatives[[a,All,b]].u,{a,4},{b,4}];
 exact["REDUCTION_DU_COV",duCov-metricVelocityTerm-Outer[Times,uc,grad[gg]/gg]-
   gg Outer[Times,g[[All,4]],grad[rr]]];
 shearScale=gg^2 vv;
 canonicalGradient=grad[specificMomentum]-specificMomentum^2 grad[rr];
 exact["REDUCTION_SHEAR_VORTICITY",w-2 omVec-shearScale epsilon2.grad[rr]];
 exact["REDUCTION_CANONICAL_VORTICITY",w-epsilon2.canonicalGradient/shearScale];
 geometricMomentum=-uc[[4]]/uc[[1]];
 exact["REDUCTION_GEOMETRIC_MOMENTUM",grad[geometricMomentum]-
   canonicalGradient/(1+rr specificMomentum)^2];

 (* Use the cold EOS in the existing energy, displacement and metric-force
    bodies. The equilibrium pressure gradient is the fixed-Omega log jet. *)
 coldDensity=enthalpy^2 potential/pg;
 energyCold=u.grad[coldDensity]+spatialVelocity.grad[rho]+enthalpy div[spatialVelocity]+
   enthalpy u.grad[qtrace]/2;
 trialFlux=enthalpy spatialVelocity/I;
 energyFlux=div[trialFlux]-grad[p].trialFlux/enthalpy+freq coldDensity+freq enthalpy qtrace/2;
 exact["REDUCTION_ENERGY_FLUX",(energyCold/I-energyFlux)/phase];
 exact["REDUCTION_SURFACE_SHEAR",((xi+I spatialVelocity/freq).grad[p])/phase];
 forceInCode=qCov.(-covMetricVelocity.u+
    Table[Sum[u[[c]]u[[d]]covH[[c,d,b]],{c,4},{d,4}],{b,4}]/2)+huu fixedLogGradient;
 exact["REDUCTION_METRIC_FORCE",(force-forceInCode)/phase];
 Do[
  target=ToExpression[name,InputForm,HoldComplete];
  definitions=Cases[ilHeld,assignment:HoldPattern[Set[left_,_]] /;
    HoldComplete[left]===target :> HoldComplete[assignment],Infinity];
  If[Length[definitions]!=1,Print["IL_DIFF_IMPORT=FAIL ",name];Exit[2]];
  ReleaseHold[First[definitions]], {name,{"einsteinBackground","covVelocity","einsteinChange"}}];
 stressTraceChange=Tr[gInverse.einsteinChange-gInverse.h.gInverse.einsteinBackground];
 exact["REDUCTION_STRESS_TRACE",(stressTraceChange+density-3 pressure)/phase];
];

If[section=!="reduction",
 (* Import IL20/21/24; the rest-space test below uses the same matrices as
    egal_fullgr_boundary.wl:B1, in a frame adapted to dOmega. *)
 Do[
  target=ToExpression[name,InputForm,HoldComplete];
  definitions=Cases[ilHeld,assignment:HoldPattern[Set[left_,_]] /;
    HoldComplete[left]===target :> HoldComplete[assignment],Infinity];
  If[Length[definitions]!=1,Print["IL_DIFF_IMPORT=FAIL ",name];Exit[2]];
  AssociateTo[sourceSections,"derive_six_field_geometry"->
    Join[sourceSections["derive_six_field_geometry"],definitions]];
  sourceAssignment[name],
  {name,{"restEps","restPhi","restW","restOm","restP","restA","restM","restDet","restN","restQ"}}];
 coldRules={ax->0,ay->0};
 alignedRules={wx->0,ox->0};
 alignedM=restM/.coldRules/.alignedRules;
 alignedQ=restQ/.coldRules/.alignedRules;
 epicyclic=2 oy wy;
 meridionalQ=alignedQ[[1;;2,1;;2]];
];

Switch[section,
"reduction",Null,
"inverse",
 exact["INVERSE_COLD_DETERMINANT",(Det[restM]/.coldRules)-
   ss (ss^2-2 restOm.restW)];
 exact["INVERSE_ALIGNED_LEFT_RIGHT",
   {alignedQ.alignedM-IdentityMatrix[3],alignedM.alignedQ-IdentityMatrix[3]}];
 exact["INVERSE_MERIDIONAL_EIGENVALUES",meridionalQ-
   DiagonalMatrix[{ss/(ss^2-epicyclic),1/ss}]];
 exact["INVERSE_SHEAR_MUTATION",((alignedM/.wy->2 oy)-alignedM)[[3,1]]-
   I (2 oy-wy)];
 If[TrueQ[Simplify[((alignedM/.wy->2 oy)-alignedM)[[3,1]]]===0],Exit[1]];

 (* dOmega=f'(j) dj, where the Uryu law directly gives f. The product
    retains the two signs rather than taking a squared vorticity norm. *)
 canonical=momentumGradient-specificMomentum^2 lawSlope momentumGradient;
 wAligned=canonical/shearScale;
 twiceOAligned=wAligned-shearScale lawSlope momentumGradient;
 exact["INVERSE_RAYLEIGH_PRODUCT",wAligned twiceOAligned-
   (momentumGradient/shearScale)^2 (1-specificMomentum^2 lawSlope)
    (1-(specificMomentum^2+shearScale^2)lawSlope)];
 constJLawFactor=(1-specificMomentum^2 lawSlope)(1-(specificMomentum^2+shearScale^2)lawSlope)/.
   lawSlope->-inverseLengthSquared;
 If[!TrueQ[FullSimplify[constJLawFactor>0,
    Element[{specificMomentum,shearScale},Reals] && inverseLengthSquared>0]],
  Print["INVERSE_CONST_J_LAW_SIGN=FAIL"];Exit[1]];
 Print["INVERSE_CONST_J_LAW_SIGN=PASS"];
 uryuA=(specificMomentum/uryuLengthA)^(uryuP+uryuQ);
 uryuB=(specificMomentum/uryuLengthB)^uryuP;
 uryuRotation=centralRotation (1+uryuB)/(1+uryuA);
 exact["INVERSE_URYU_SLOPE",D[uryuRotation,specificMomentum]-
   uryuRotation/specificMomentum (uryuP uryuB/(1+uryuB)-
    (uryuP+uryuQ)uryuA/(1+uryuA))];
 newtonJ=cylinder^2 rotation[cylinder];
 newtonW=D[newtonJ,cylinder]/cylinder;
 newtonTwiceO=newtonW-cylinder rotation'[cylinder];
 exact["INVERSE_NEWTONIAN_RAYLEIGH",newtonW newtonTwiceO-D[newtonJ^2,cylinder]/cylinder^3];
 exact["INVERSE_NEWTONIAN_CONSTANT_J",newtonW/.rotation->Function[{c},constantJ/c^2]];

 (* Three distinct residues, followed by both nilpotent coalescences. *)
 simpleQ=alignedQ/.wy->epicycle^2/(2 oy);
 poleNumerator=Map[Cancel,ss (ss^2-epicycle^2) simpleQ,{2}];
 poleLocations={0,epicycle,-epicycle};
 poleResidues=Table[(poleNumerator/.ss->pole)/(3 pole^2-epicycle^2),{pole,poleLocations}];
 exact["INVERSE_SIMPLE_POLES",simpleQ-
   Sum[poleResidues[[k]]/(ss-poleLocations[[k]]),{k,3}]];
 Do[
  nilpotent=(alignedM-ss IdentityMatrix[3])/.vanishingVector;
  exact["INVERSE_COALESCED_"<>ToString[First[vanishingVector]],
    {nilpotent.nilpotent,(alignedQ/.vanishingVector)-IdentityMatrix[3]/ss+nilpotent/ss^2}],
  {vanishingVector,{wy->0,oy->0}}];
 poleDenominator=gamma (massMode localRotation-inertialFrequency)-restPole;
 exact["INVERSE_COALESCED_FREQUENCY_JETS",
   {D[poleDenominator^-2,inertialFrequency]-2 gamma poleDenominator^-3,
    D[poleDenominator^-2,{inertialFrequency,2}]-6 gamma^2 poleDenominator^-4}];
 exact["INVERSE_NONREAL_POLE",Det[alignedM]/.{oy->1,wy->-1/2,ss->I}],

"uniform",
 exact["UNIFORM_DETERMINANT",(restDet/.coldRules/.{ox->wx/2,oy->wy/2})-
   ss (ss^2-wx^2-wy^2)];
 exact["UNIFORM_PRODUCTION_MERIDIONAL_INVERSE",(meridionalQ/.oy->wy/2)-
   DiagonalMatrix[{ss/(ss^2-wy^2),1/ss}]];
 exact["UNIFORM_STATIC_INVERSE",(alignedQ/.{wy->0,oy->0})-IdentityMatrix[3]/ss];
 (* Unit-covector symbol with a=|k_tangent|^2; the numerator covers the
    closed real segment between 0 and kappa2, for either sign of kappa2. *)
 exact["ADMISSION_UNIT_COVECTOR",directionWeight meridionalQ[[2,2]]+
   (1-directionWeight)meridionalQ[[1,1]]-
   (ss^2-epicyclic directionWeight)/(ss (ss^2-epicyclic))];
 signedSegment=((cap>=0 && 0<=targetSquare<=cap)||(cap<0 && cap<=targetSquare<=0));
 If[!TrueQ[Resolve[ForAll[{cap,targetSquare},
    Equivalent[Exists[directionWeight,0<=directionWeight<=1 &&
      targetSquare==cap directionWeight],signedSegment]],Reals]],
  Print["ADMISSION_SIGNED_SEGMENT=FAIL"];Exit[1]];
 Print["ADMISSION_SIGNED_SEGMENT=PASS"];
 exact["ADMISSION_COMPLEX_SQUARE",ComplexExpand[Im[(sr+I si)^2]]-2 sr si];
 If[!TrueQ[Resolve[ForAll[{cap,sr,si},
   Implies[cap>=0,Equivalent[2 sr si==0 && 0<=sr^2-si^2<=cap,
    si==0 && sr^2<=cap]]],Reals]],Print["ADMISSION_RIGID_CODE_GATE=FAIL"];Exit[1]];
 Print["ADMISSION_RIGID_CODE_GATE=PASS"];
 exact["ADMISSION_NEGATIVE_KAPPA_IMAGINARY_NULL",
   ((ss^2-epicyclic directionWeight)/.{wy->-1/2,oy->1,ss->I/2,directionWeight->1/4})],

"corotation",
 (* x is a transverse coordinate, y is orthogonal along the level set.
    Freeze only the normal Taylor order, retaining arbitrary tangential
    variation; J is the volume factor and beta=(ds/dx) at x=0. *)
 exact["COROTATION_PLAIN_TANGENTIAL_POLE",Limit[ss meridionalQ[[2,2]],ss->0]-1];
 exact["COROTATION_WEIGHTED_NORMAL",Limit[meridionalQ[[1,1]]/ss,ss->0]+1/epicyclic];
 exact["COROTATION_WEIGHTED_TANGENT",Limit[ss^2 meridionalQ[[2,2]]/ss,ss->0]-1];
 layerV=x^indicialPower amplitude[y];
 normalCoefficient=normal0[y]+x normal1[y];
 tangentCoefficient=(tangent0[y]+x tangent1[y])/x^2;
 layerRow=D[normalCoefficient D[layerV,x],x]+D[tangentCoefficient D[layerV,y],y]+
   potential0[y] layerV/x;
 indicialRow=Expand[PowerExpand[Expand[x^(2-indicialPower) layerRow]]]/.x->0;
 exact["COROTATION_INDICIAL_OPERATOR",indicialRow-
   normal0[y] indicialPower(indicialPower-1) amplitude[y]-
   D[tangent0[y] D[amplitude[y],y],y]];
 frozenPolynomial=(indicialRow/normal0[y])/.
   {amplitude[y]->1,amplitude''[y]->-tangentWave^2,tangent0'[y]->0,
    tangent0[y]->volumeH tangentialMetric/beta^2,
    normal0[y]->-volumeH normalMetric/epicyclic};
 pitch=epicyclic tangentialMetric tangentWave^2/(beta^2 normalMetric);
 exact["COROTATION_FROZEN_POLYNOMIAL",frozenPolynomial-indicialPower(indicialPower-1)-pitch];
 powers={(1-Sqrt[1-4 pitch])/2,(1+Sqrt[1-4 pitch])/2};
 exact["COROTATION_FROBENIUS_POWERS",Table[frozenPolynomial/.indicialPower->power,{power,powers}]];
 exact["COROTATION_REPEATED_LOG",
   D[Sqrt[x] Log[x],{x,2}]+Sqrt[x] Log[x]/(4 x^2)];
 zeroTangent=v0+v1 x+logSlope x Log[x];
 exact["COROTATION_ZERO_TANGENT_LOG",
   Limit[x (D[zeroTangent,{x,2}]+simplePole zeroTangent/x),x->0,Direction->"FromAbove"]-
   (logSlope+simplePole v0)];
 exact["COROTATION_VELOCITY_CAN_DIVERGE",
   PowerExpand[x^(1-indicialPower) I meridionalQ[[2,2]] I tangentWave x^indicialPower /.
     ss->beta x]+tangentWave/beta];

 (* c identically zero near the layer. The upper mixed coefficient of Q
    is nonzero for w=0, and absent for O=0. In a frozen proper frame,
    beta=gamma*m*dOmega/dx and L=gamma*m/shearScale at corotation. *)
 Do[
  layerQ=alignedQ/.zeroVector/.{ss->beta x,oy->shearScale rotationGradient/2};
  layerAzimuth=beta/(shearScale rotationGradient);
  layerV=x^indicialPower;
  coalescedRow=D[layerQ[[1,1]]/(beta x) D[layerV,x],x]+
    D[I layerAzimuth layerQ[[1,3]],x] layerV/(beta x);
  exact["COROTATION_COALESCED_"<>ToString[First[zeroVector]],
   PowerExpand[Expand[beta^2 x^(4-indicialPower) coalescedRow]]-
    (indicialPower(indicialPower-3)+If[First[zeroVector]===wy,2,0])],
  {zeroVector,{wy->0,oy->0}}],

"weak-form",
 (* Normal x points along increasing Omega. With epsilon_xy=+1,
    w_y-2 O_y=-B d_x Omega, B=gamma^2 varpi.  The Fourier projection of
    phihat is i L with B L=gamma*m+s*j.  All differentiation in x,y is
    at fixed inertial frequency. *)
 azimuthProjection=(gamma massMode+ss specificMomentum)/shearScale;
 shearRules={wy->2 oy-shearScale rotationGradient};
 killingDrift=I azimuthProjection (alignedQ[[1;;2,3]]+alignedQ[[3,1;;2]]);
 pressureOverH={logGammaX-specificMomentum rotationGradient,logGammaY};
 logSDerivative={logGammaX+gamma massMode rotationGradient/ss,logGammaY};
 pressureDrift=meridionalQ.pressureOverH;
 weightDrift=meridionalQ.logSDerivative;
 exact["WEAK_SHEAR_DRIFT",(killingDrift+weightDrift-pressureDrift)/.shearRules];
 exact["WEAK_DROPPED_SHEAR_COUNTERTERM",
   ((weightDrift-pressureDrift)-{azimuthProjection shearScale rotationGradient/
     (ss^2-epicyclic),0})/.shearRules];

 (* Meridional Green identity after multiplication of R30 by 1/s.
    Test and trial are independent amplitudes (one can be conjugated);
    the local scalar zero-order term cancels from the Green identity. *)
 derivatives={x,y};
 testAmplitude=testField[x,y]; trialAmplitude=trialField[x,y];
 testGradient=Table[D[testAmplitude,k],{k,derivatives}];
 trialGradient=Table[D[trialAmplitude,k],{k,derivatives}];
 weightedMeridian=DiagonalMatrix[{normalWeight[x,y],tangentWeight[x,y]}];
 trialFlux=weightedMeridian.trialGradient;
 testFlux=weightedMeridian.testGradient;
 greenFlux=testAmplitude trialFlux-trialAmplitude testFlux;
 exact["WEAK_WEIGHTED_GREEN_IDENTITY",Sum[
   testAmplitude D[trialFlux[[k]],derivatives[[k]]]-
   trialAmplitude D[testFlux[[k]],derivatives[[k]]]-
   D[greenFlux[[k]],derivatives[[k]]],{k,2}]];
 realCoefficients=Flatten[{meridionalQ,alignedQ[[3,3]],
    I azimuthProjection alignedQ[[1;;2,3]],I azimuthProjection alignedQ[[3,1;;2]]}];
 exact["WEAK_REAL_COEFFICIENTS_AT_REAL_FREQUENCY",ComplexExpand[Im /@ realCoefficients]];
];
ClearSystemCache[];
Print["IL_DIFF_PASS=",section];
Exit[0];
