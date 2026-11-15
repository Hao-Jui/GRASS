(* Lane E. Run from repository root, only through Formosa's watchdog -m 4.
   E12 -> E4 -> E35; geometry cached once in the OS temporary directory.
   No gauge, symbol, boundary or numerical analysis. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
requested=Last[$ScriptCommandLine];
Print["E_START=",DateString[]," KERNEL_PID=",$ProcessID," GROUP=",requested];
If[!MemberQ[{"E12","E4","E35"},requested],Print["E_REQUEST=FAIL"];Exit[2]];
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
 ReleaseHold[polarSource];ClearSystemCache[];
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
 ReleaseHold[axialSource];
 Print["E4=PASS GENERAL_m SAME_GENERIC_ell"];
];
If[requested==="E35",
 Print["E35=UNIMPLEMENTED"];Exit[2]];
Print["E_DONE=",requested];
Exit[0];
