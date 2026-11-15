(* Lane B: exact local singularity and boundary proofs; no production body.
   Run from repository root through Formosa/developer/wolfram_run.sh -m 4.
   The held-source selector, exact checker and IL algebra are reused.
   No metric/connection engine or cache is constructed. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
section=If[Length[$ScriptCommandLine]>1,Last[$ScriptCommandLine],"B1"];
Print["BOUNDARY_SECTION=",section," KERNEL_PID=",$ProcessID];
started=AbsoluteTime[];
sourcePath=FileNameJoin[{proofRoot,"egal_six_field.wl"}];
importing=False;
Do[
 If[MatchQ[held,HoldComplete[sourceExpressions=_;]],importing=True];
 If[!FreeQ[held,HoldPattern[sphericalSetup]],Break[]];
 If[importing,ReleaseHold[held]],
 {held,ReadList[FileNameJoin[{proofRoot,"egal_m0_general_omega.wl"}],HoldComplete[Expression]]}];
ilSource=ReadList[FileNameJoin[{proofRoot,"egal_il92_full_gr.wl"}],HoldComplete[Expression]];
sfSource=ReadList[FileNameJoin[{proofRoot,"verify_sf_velocity_discriminator.wls"}],HoldComplete[Expression]]/.
 HoldPattern[numeric[value_]]:>value;
AssociateTo[sourceSections,"derive_six_field_geometry"->Join[
 sourceSections["derive_six_field_geometry"],
 Cases[ilSource,assignment:HoldPattern[Set[left_Symbol,_]]/;
  StringStartsQ[SymbolName[Unevaluated[left]],"rest"]:>HoldComplete[assignment],Infinity],sfSource,
 Cases[sourceExpressions,HoldPattern[Set[remainder,right_]]:>HoldComplete[Set[remainder,right]],Infinity]]];
Do[sourceAssignment[name],{name,{"restEps","restPhi","restW","restOm","restP","restA",
 "restM","restDet","restN","restQ","restCurl","restVariables"}}];
ReleaseHold[First[Cases[ilSource,
 assignment:HoldPattern[SetDelayed[restReduce[_],_]]:>HoldComplete[assignment],Infinity]]];
TimeConstrained[
Switch[section,
"B1",
(* Rigid rotation: the gradient-of-gamma term dies by antisymmetry.
   Execute the existing epsilon/vorticity/angular-velocity bodies. *)
g=DiagonalMatrix[{-1,1,1,1}];sourceAssignment["epsilon4"];
u={gg,u1,u2,u3};uCov={ut,ur,uth,uph};
dKillingCov=Array[killingJet,{4,4}];
duCov=Outer[Times,uCov/gg,{gt,gr,gth,gph}]+gg dKillingCov;
sourceAssignment["vorticity"];sourceAssignment["generalizedOmega"];
exact["B1_RIGID_W_EQUALS_2O",vorticity-2 generalizedOmega];
p4=ss restDet;
exact["B1_DETERMINANT",restReduce[Det[restM]-restDet]];
exact["B1_MERIDIONAL_DETERMINANT",restReduce[Det[restQ[[1;;2,1;;2]]]-ss^2/p4]];
exact["B1_MERIDIONAL_SYMMETRY",restReduce[restQ[[1,2]]-restQ[[2,1]]]];
rigidRules={ox->wx/2,oy->wy/2,ax->0,ay->0};
exact["B1_RIGID_BAROTROPE_D",(restDet/.rigidRules)-ss(ss^2-wx^2-wy^2)];
qRigid=restQ/.rigidRules/.wy->0;
exact["B1_RIGID_MERIDIONAL_EIGENVALUES",qRigid[[1;;2,1;;2]]-
 DiagonalMatrix[{1/ss,ss/(ss^2-wx^2)}]];
exact["B1_GENERAL_ROOTS",(xx-(sum+Sqrt[sum^2-4 prod])/2)
 (xx-(sum-Sqrt[sum^2-4 prod])/2)-(xx^2-sum xx+prod)];
exact["B1_RIGID_STRATIFIED_DISCRIMINANT",
 (buoy+kpar+kperp)^2-4buoy kpar-
 ((buoy-kpar-kperp)^2+4buoy kperp)];
exact["B1_NEGATIVE_BUOYANCY_ROOT_PRODUCT",(-bb)kpar+bb kpar];
(* Exact allowed local unstable example: P=(1,0), A=(-a,0), no rotation.
   s=i sqrt(a), a>0 is a nonreal-frequency real-position pole. *)
unstableM=restM/.{ox->0,oy->0,wx->0,wy->0,px->1,py->0,ax->-aa,ay->0};
exact["B1_NONREAL_POLE",Det[unstableM]/.ss->I Sqrt[aa]];
Print["B1_NONREAL_POLE_COUNTEREXAMPLE D=",InputForm[Factor[Det[unstableM]]]];
exact["B1_SIMPLE_POLE_SCALE",D[ss^4-sum ss^2+prod,ss]-(4ss^3-2sum ss)];
Print["B1=PASS local criteria; no unconditional target-branch exclusion"],
_,Print["BOUNDARY_REQUEST=FAIL unknown section"];Exit[2]
];
ClearSystemCache[];
Print["BOUNDARY_IDENTITIES=",Length[zeros]," SECTION=",section," RESULT=PASS"];
Print["ELAPSED_SECONDS=",N[AbsoluteTime[]-started,8]];
Exit[0],1200,Print["BOUNDARY_WALL_LIMIT=1200s"];Exit[124]];
