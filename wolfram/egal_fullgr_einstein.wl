(* Lane E. Run from repository root, only through Formosa's watchdog -m 4.
   E12 -> E4 -> E35; geometry cached once in the OS temporary directory.
   No gauge/symbol/boundary analysis. E4 wall STOP; E35 unverified; E6 report. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
requested=Last[$ScriptCommandLine];
Print["E_START=",DateString[]," KERNEL_PID=",$ProcessID," GROUP=",requested];
If[!MemberQ[{"E12","E4","E35","E6"},requested],Print["E_REQUEST=FAIL"];Exit[2]];
ilSource=ReadList[FileNameJoin[{proofRoot,"egal_il92_full_gr.wl"}],HoldComplete[Expression]] /.
 HoldPattern[metric]->qField;
(* Execute the existing import/gradient/divergence/check harness, not its
   driver, geometry cache or fluid checks. *)
eImportActive=False;
Do[
 If[!FreeQ[held,HoldPattern[Set[sourcePath,_]]],eImportActive=True];
 If[!FreeQ[held,HoldPattern[Set[cachePath,_]]],Break[]];
 If[eImportActive,ReleaseHold[held]],{held,ilSource}];
If[!AssociationQ[sourceSections] || Length[DownValues[exact]]!=1,
 Print["E_IMPORT=FAIL HARNESS=",InputForm[Take[ilSource,UpTo[8]]]];Exit[2]];
m0Source=ReadList[FileNameJoin[{proofRoot,"egal_m0_general_omega.wl"}],HoldComplete[Expression]];
sourceBranch[name_String] := Module[{matches},
 matches=Cases[m0Source,HoldPattern[Switch[section,___,key_String,body_,___]] /;
  key===name :> HoldComplete[body],Infinity];
 If[Length[matches]!=1,Print["E_BRANCH=FAIL ",name," count=",Length[matches]];Exit[2]];
 First[matches]];
ilObject[name_String,inventory_:ilSource] := Block[
 {sourceSections=AssociationMap[inventory&,Keys[sourceSections]]},sourceAssignment[name]];
stagePath=FileNameJoin[{$TemporaryDirectory,"grass_fullgr_einstein_geometry.mx"}];
cacheRoot=DirectoryName[stagePath];
resultPath=FileNameJoin[{$TemporaryDirectory,"grass_fullgr_einstein_operator.mx"}];
e4Verified=False;
(* The rational chart is IL92 Eq5 with four unrestricted metric potentials
   and arbitrary rotation. It avoids a normalisation square root; see record. *)
coordinates={t,r,theta,phi};coords=coordinates;
sourceAssignment["bg"];
Scan[ilObject,{"gg","rr","jj","vv","cc0","az","gBackground"}];
gInput=gBackground;
If[Dimensions[gInput]=!={4,4} || FreeQ[gInput,_gam] || FreeQ[gInput,_mer],
 Print["E_METRIC_INPUT=FAIL"];Exit[2]];
Scan[ilObject,{"u","uc"}];exact["E_INPUT_VELOCITY",uc.u+1];
fourierEinstein[azimuth_,timeRate_] := ReleaseHold[sourceBranch["stage"] /.
 HoldPattern[Exp[s t]] :> Exp[timeRate t+I azimuth phi] /.
 HoldPattern[Set[gBackground,rhs_]] :> Set[gBackground,gInput]];
If[requested==="E12",
 TimeConstrained[fourierEinstein[mm,I omega],1200,Print["E_STAGE=TIMEOUT"];Exit[124]],
 If[!FileExistsQ[stagePath] || !FileExistsQ[resultPath],Print["E_CACHE=MISSING"];Exit[2]];
 Get[stagePath];Get[resultPath]];
If[requested==="E35" && !TrueQ[e4Verified],Print["E35=REFUSE E4_UNVERIFIED"];Exit[2]];
If[FreeQ[ricciBackground,Derivative],Print["E_BACKGROUND_JETS=FAIL"];Exit[2]];
phase=Exp[I(omega t+mm phi)];
If[requested==="E12",
 (* Execute the existing Ricci/Einstein route. Its Ricci body intentionally
    evaluates phi=0; restore the common Fourier phase afterwards. *)
 ricciChange=ConstantArray[0,{4,4}];
 Do[{firstIndex,secondIndex}=pair;sourceAssignment["ricciVariation"];
  ricciChange[[firstIndex,secondIndex]]=ricciChange[[secondIndex,firstIndex]]=
   ricciVariation Exp[I mm phi],{pair,pairs}];
 Scan[sourceAssignment,{"raisedPerturbation","scalarChange","einsteinChange"}];
 deltaG=einsteinChange;
 Print["E1_INPUT_CHECK=",{!FreeQ[deltaG,mm],!FreeQ[deltaG,omega],Length[pairs]}];
 If[FreeQ[deltaG,mm] || FreeQ[deltaG,omega] || Dimensions[deltaG]=!={4,4},
  Print["E1_INPUT=FAIL"];Exit[2]];
 (* m=0 regression: original source perturbation and original variation
    bodies, same background. No background geometry is recomputed. *)
 generalH=hPerturbation;generalConnection=connectionVariation;
 hPerturbation=hPerturbation/.mm->0/.omega->-I s;
 Scan[sourceAssignment,{"gPerturbed","inversePerturbed","connectionSeries","connectionVariation"}];
 exact["E1_M0_CONNECTION",connectionVariation-(generalConnection/.mm->0/.omega->-I s)];
 ricciChange=ConstantArray[0,{4,4}];
 Do[{firstIndex,secondIndex}=pair;sourceAssignment["ricciVariation"];
  ricciChange[[firstIndex,secondIndex]]=ricciChange[[secondIndex,firstIndex]]=ricciVariation,{pair,pairs}];
 Scan[sourceAssignment,{"raisedPerturbation","scalarChange","einsteinChange"}];
 Do[exact["E1_M0_ROW_"<>ToString[k],(einsteinChange-(deltaG/.mm->0/.omega->-I s))[[Sequence@@pairs[[k]]]]],{k,10}];
 hPerturbation=generalH;connectionVariation=generalConnection;
 ClearSystemCache[];
 Print["E1=PASS"];
];
(* IL objects are executed from their existing assignments. Q is retained
   as the already-proved projected inverse; its entries need not be expanded
   in the ten Einstein equations. *)
Scan[ilObject,{"u","uc","qUp","qMix","qLow","qCov","freq","p","rho","enthalpy","pg",
 "g","h","uCov","christoffel","duCov"}];
sourceAssignment["covUCov"];
Scan[ilObject,{"acc","accUp","pressureRules","AA","huu","qtrace","dh","dMetricVelocity"}];
Scan[sourceAssignment,{"covH","metricVelocity","covMetricVelocity"}];
Scan[ilObject,{"forceUp","force"}];
(* Preserve projection and the Eq33 meridional symmetry without expanding
   the inverse. The definition scalarQ=Q is Eq24, cited in the record. *)
phiVector={0,0,0,1};
azimuthUnit=qMix.phiVector/(vv gg);
Scan[ilObject,{"embedding","coefficientQ"}];
coefficientQ[[2,1]]=coefficientQ[[1,2]];
ilObject["scalarQ"];
sourceCov=force;
ilObject["potential"];
ilObject["solvedSpatial"];
spatialVelocity=solvedSpatial;
velocity=spatialVelocity+u huu/2;
ilObject["density28"];density=density28;
ilObject["pressure29"];pressure=pressure29;
ilObject["covVelocity"];
ilObject["einsteinChange"];deltaT=einsteinChange;
If[requested==="E12",
 (* Direct derivative of Eq1, including the lowering-metric variation. *)
 familyU=u+eps velocity;familyRho=rho+eps density;familyP=p+eps pressure;
 familyG=g+eps h;familyUC=familyG.familyU;
 directStress=D[(familyRho+familyP)Outer[Times,familyUC,familyUC]+familyP familyG,eps]/.eps->0;
 exact["E2_NORMALISATION",(2 uc.velocity+huu)/phase];
 Do[exact["E2_ROW_"<>ToString[k],((directStress-deltaT)/phase)[[Sequence@@pairs[[k]]]]],{k,10}];
 DumpSave[resultPath,{deltaG}];
 Print["E2=PASS TEN_COVARIANT_ROWS"];
];
If[requested==="E4",
 (* Parameterise the existing spherical setup, rather than recomputing any
    areal connection/curvature. Its Einstein tensor is the cached E1 tensor. *)
 setupDefinition=First[Cases[m0Source,definition:HoldPattern[SetDelayed[sphericalSetup[],_]] :>
  HoldComplete[definition],Infinity]];
 setupDefinition=setupDefinition /.
  HoldPattern[Set[bFunctions,_]] :> Set[bFunctions,{gam,rot,ang,warp,mer}] /.
  HoldPattern[Set[bExpressions,_]] :> Set[bExpressions,
   {Exp[-nu[R]],0,0,Exp[nu[R]]R Sin[theta],R^2/r^2}] /.
  HoldPattern[Set[ricciChange,_]] :> Null /.
  HoldPattern[Do[body_,{pair,pairs}]] :> Null /.
  HoldPattern[Set[hPerturbation,_]] :> Set[hPerturbation,hPerturbation/phase] /.
  HoldPattern[sourceAssignment["raisedPerturbation"]] :> Null /.
  HoldPattern[sourceAssignment["scalarChange"]] :> Null /.
  HoldPattern[sourceAssignment["einsteinChange"]] :> Set[einsteinChange,deltaG/phase];
 ReleaseHold[setupDefinition];
 tensorDefinition=First[Cases[m0Source,definition:HoldPattern[SetDelayed[sphericalTensor[_],_]] :>
  HoldComplete[definition],Infinity]];
 ReleaseHold[tensorDefinition];
 staticQRules=Flatten[Table[qEntry[a,b][r,theta]->If[a==b,
  {1/cc0,1/(r^2 cc0),1}[[a]]/freq,0],{a,3},{b,3}]];
 staticMatter=(deltaT/phase)/.staticQRules;
 polarSource=sourceBranch["polar"] /.
  HoldPattern[Set[angularRules,_]] :> Set[angularRules,
   {yharm''[theta]->-Cot[theta]yharm'[theta]-(ll-mm^2 Csc[theta]^2)yharm[theta]}] /.
  HoldPattern[Set[xiTh,rhs_]] :> (xiTh=rhs;xiPhi=-I mm R^(ell-2)vexpr yy/Sin[theta]^2) /.
  HoldPattern[Set[du,rhs_]] :> (du=rhs;du[[4]]=Exp[-nu[R]]s xiPhi) /.
  HoldPattern[Set[baryonCompression,rhs_]] :> Set[baryonCompression,rhs+I mm xiPhi] /.
  HoldPattern[Set[polQ,rhs_]] :> (polQ=rhs;
   backgroundPullback=Join[backgroundPullback,
    Thread[Flatten[ordinaryJets[#[r,theta]]& /@ {pres,ener,adiab,pot}]->
     Flatten[jet /@ {p[R],en[R],(en[R]+p[R])cs[R]/p[R],dp/(en[R]+p[R])}]]];
   matterDifference=Block[{einsteinChange=staticMatter},sphericalTensor[polTensor]]-jac.stress.jac;
   Do[exact["E4_POLAR_STRESS_"<>ToString[k],reducePolar[matterDifference[[Sequence@@pairs[[k]]]]]],{k,10}]) /.
  HoldPattern[s]->I omega;
 TimeConstrained[ReleaseHold[polarSource],1200,Print["E4_POLAR=TIMEOUT"];Exit[124]];
 ClearSystemCache[];
 axialSource=sourceBranch["axial"] /.
  HoldPattern[Set[angularSecond,rhs_]] :> Set[angularSecond,rhs+mm^2 Csc[theta]^2 yharm[theta]] /.
  HoldPattern[Set[axGeometry,rhs_]] :> (
   axTensor[[1,3]]=axTensor[[3,1]]=I mm hzero yy/Sin[theta];
   axTensor[[2,3]]=axTensor[[3,2]]=I mm hone yy/Sin[theta];
   axGeometry=rhs) /.
  HoldPattern[Set[axQ,rhs_]] :> (axQ=rhs;
   backgroundPullback=Join[backgroundPullback,
    Thread[Flatten[ordinaryJets[#[r,theta]]& /@ {pres,ener,adiab,pot}]->
     Flatten[jet /@ {p[R],en[R],(en[R]+p[R])cs[R]/p[R],0}]]];
   matterDifference=Block[{einsteinChange=staticMatter},sphericalTensor[axTensor]]-p[R]jac.axTensor.jac;
   Do[exact["E4_AXIAL_STRESS_"<>ToString[k],Simplify[Together[
    matterDifference[[Sequence@@pairs[[k]]]]/.tov]]],{k,10}]) /.
  HoldPattern[s]->I omega;
 TimeConstrained[ReleaseHold[axialSource],1200,Print["E4_AXIAL=TIMEOUT"];Exit[124]];
 e4Verified=True;DumpSave[resultPath,{deltaG,e4Verified}];
 Print["E4=PASS GENERAL_m SAME_GENERIC_ell"];
];
If[requested==="E35",
 (* Full off-shell Bianchi, arbitrary m and four-potential background. *)
 einsteinChange=deltaG;sourceAssignment["raisedPerturbation"];
 divDeltaG={};correctionG={};
 Do[TimeConstrained[
   Scan[sourceAssignment,{"divergenceChange","inverseChangeTerm","connectionChangeTerm"}];
   AppendTo[divDeltaG,divergenceChange];
   AppendTo[correctionG,inverseChangeTerm+connectionChangeTerm];
   exact["E3_OFFSHELL_BIANCHI_"<>ToString[b],
    (divergenceChange-inverseChangeTerm-connectionChangeTerm)/phase];
   ClearSystemCache[],1200,Print["E3_BIANCHI=TIMEOUT"];Exit[124]],{b,4}];
 (* The background Einstein equation enters ONLY by setting the residual
    background tensor in correctionG-8 Pi correctionT to zero. *)
 ilObject["einsteinBackground"];stressBackground=einsteinBackground;
 einsteinChange=deltaT;conservation={};divDeltaT={};correctionT={};
 Do[Scan[sourceAssignment,{"divergenceChange","inverseChangeTerm","connectionChangeTerm"}];
  AppendTo[divDeltaT,divergenceChange];
  AppendTo[correctionT,inverseChangeTerm+connectionChangeTerm];
  AppendTo[conservation,divergenceChange-inverseChangeTerm-connectionChangeTerm],{b,4}];
 exact["E3_BACKGROUND_RESIDUAL_DECOMPOSITION",
  (divDeltaG-8 Pi divDeltaT-(correctionG-8 Pi correctionT)+8 Pi conservation)/phase];
 (* Execute the existing energy/momentum/scalar expressions with the actual
    force and trace of the E2 metric. No force channel is omitted. *)
 Scan[ilObject,{"backgroundVelocityDerivative","transported","energy","momentum","qInv","momentum19"}];
 traceSource=qtrace;
 Scan[ilObject,{"psi31","scalarForce32","scalar30"}];
 Do[TimeConstrained[
  exact["E3_IL19_IL30_"<>ToString[b],
   ((conservation-enthalpy momentum19+I uc scalar30)/phase)[[b]]/.pressureRules];
  ClearSystemCache[],1200,Print["E3_CONSERVATION=TIMEOUT"];Exit[124]],{b,4}];
 Print["E3=PASS ON_BACKGROUND_EINSTEIN divE=-8Pi H R19+8Pi i u R30"];
 (* E5: flip ONLY -i Q.F in27 to +i Q.F. Density28, pressure29
    and scalar30 are unchanged. First verify the actual stress counterterm. *)
 wrongVelocity=velocity+2 I scalarQ.force;
 wrongStress=Block[{velocity=wrongVelocity,covVelocity,einsteinChange},
  ilObject["covVelocity"];ilObject["einsteinChange"];einsteinChange];
 forceVelocity=scalarQ.force;
 expectedStressChange=2 I enthalpy(Outer[Times,uc,g.forceVelocity]+
  Outer[Times,g.forceVelocity,uc]);
 exact["E5_STRESS_COUNTERTERM",(wrongStress-deltaT-expectedStressChange)/phase];
 (* A=0 is an admissible subclass, not a numerical point. Its unchanged28
    still satisfies the EOS, while R19_wrong=-2F follows from the existing
    exact projected inverse. Leave all rest force components arbitrary. *)
 Scan[ilObject,{"restEps","restPhi","restW","restOm","restP","restA","restM",
  "restDet","restN","restQ","restCurl","restVariables"}];
 ReleaseHold[First[Cases[ilSource,definition:HoldPattern[SetDelayed[restReduce[_],_]] :>
  HoldComplete[definition],Infinity]]];
 restForce={fx,fy,fz};
 wrongMomentum=Map[restReduce,I restM.(2 I restQ.restForce)];
 exact["E5_WRONG_MOMENTUM",wrongMomentum+2 restForce];
 Print["E5_PROJECTED_DIV_E_COUNTERTERM_A0=",InputForm[16 Pi enthalpy restForce]];
 forceDerivative=D[force[[2]]/phase,Derivative[1,0][qField[1]][r,theta]];
 exact["E5_METRIC_FORCE_COEFFICIENT",forceDerivative-gg^2/2];
 Print["E5_d_r_h_tt_COUNTERTERM=",InputForm[8 Pi enthalpy gg^2]];
 If[TrueQ[Simplify[forceDerivative]===0],Print["E5=FAIL MUTATION_ACCEPTED"];Exit[1]];
 Print["E5=PASS WRONG_SIGN_REJECTED"];
 ClearSystemCache[];
];
If[MemberQ[{"E12","E35","E6"},requested],
 (* E6: report orders, not symbols. -1 means field absent. *)
 Do[rowG=deltaG[[Sequence@@pairs[[k]]]];
  rowT=deltaT[[Sequence@@pairs[[k]]]];
  orderG=Max[Join[{-1},If[FreeQ[rowG,_qField],{},{0}],
   Cases[rowG,HoldPattern[Derivative[a_,b_][qField[_]][r,theta]]:>a+b,Infinity]]];
  orderTh=Max[Join[{-1},If[FreeQ[rowT,_qField],{},{0}],
   Cases[rowT,HoldPattern[Derivative[a_,b_][qField[_]][r,theta]]:>a+b,Infinity]]];
  orderTV=Max[Join[{-1},If[FreeQ[rowT,_pot],{},{0}],
   Cases[rowT,HoldPattern[Derivative[a_,b_][pot][r,theta]]:>a+b,Infinity]]];
  Print["E6_ROW=",pairs[[k]]," ORDER_h_G=",orderG," ORDER_h_T=",orderTh," ORDER_V_T=",orderTV],{k,10}];
];
If[requested==="E35",
 DeleteFile[stagePath];DeleteFile[resultPath];Print["E_CACHE=DELETED"]];
Print["E_DONE=",requested];
Exit[0];
