(* W2 common stage: first variation of the connection, from the metric.
   Generalises the metric-Series construction in verify_static_tide_limit.wls.
   Four coordinates,64 connection entries,derivatives through order2; estimate
   <2 GiB including symbolic expression history (disabled);600 s,watchdog6 GiB. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName],"verify_six_field_phases.wls"}]];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
If[!DirectoryQ[stage],CreateDirectory[stage]];
If[FileExistsQ[FileNameJoin[{stage,"six_field_geometry.mx"}]],
  Print["SIX_FIELD_GEOMETRY=REFUSE existing stage; use it rather than re-derive"];Exit[2]];
coordinates = {t,r,theta,phi};
backgroundFunctions = {nuF,psiF,alphaF,omegaF};
fieldFunctions = {hF,pF,kF,lF,mF,aF};
backgroundRules = {aa->Exp[2 nuF[r,theta]],bb->Exp[2 psiF[r,theta]],
  cc->Exp[2 alphaF[r,theta]],om->omegaF[r,theta]};
amplitudeRules = Thread[{hh,pp,kk,ll,mm,av}->(#[r,theta]& /@ fieldFunctions)];
gBackground = bg /. backgroundRules;
gInverse = Simplify[Inverse[gBackground]];
hPerturbation = (tensor /. backgroundRules /. amplitudeRules) Exp[I m phi];
gPerturbed = gBackground+eps hPerturbation;
inversePerturbed = gInverse-eps gInverse.hPerturbation.gInverse;
connectionSeries = Table[Expand[Sum[inversePerturbed[[a,d]]/2
  (D[gPerturbed[[d,b]],coordinates[[c]]]+D[gPerturbed[[d,c]],coordinates[[b]]]-
   D[gPerturbed[[b,c]],coordinates[[d]]]),{d,4}]],{a,4},{b,4},{c,4}];
connectionBackground = Coefficient[connectionSeries,eps,0];
connectionVariation = Coefficient[connectionSeries,eps,1];
identityError = Simplify[connectionVariation-Transpose[connectionVariation,{1,3,2}]];
If[identityError =!= ConstantArray[0,{4,4,4}],Print["SIX_FIELD_GEOMETRY=FAIL"];Exit[1]];
utExpression = 1/Sqrt[Exp[2 nuF[r,theta]]-Exp[2 psiF[r,theta]](Omega-omegaF[r,theta])^2];
uBackground = utExpression {1,0,0,Omega};
uCovariant = gBackground.uBackground;
eulerStage = Get[FileNameJoin[{stage,"six_field_euler.wl"}]];
eulerRules = Join[backgroundRules,amplitudeRules,{ut->utExpression,
  sig->m Omega utExpression, U->uF[r,theta],Ur->D[uF[r,theta],r],Utheta->D[uF[r,theta],theta],
  rt->D[uCovariant[[1]],r]+uCovariant[[1]]D[Log[utExpression],r],
  rp->D[uCovariant[[4]],r]+uCovariant[[4]]D[Log[utExpression],r],
  qt->D[uCovariant[[1]],theta]+uCovariant[[1]]D[Log[utExpression],theta],
  qp->D[uCovariant[[4]],theta]+uCovariant[[4]]D[Log[utExpression],theta]}];
eulerMatrixFull = eulerStage[[1]] /. eulerRules;
eulerRhsFull = eulerStage[[2]] /. eulerRules;
DumpSave[FileNameJoin[{stage,"six_field_geometry.mx"}],
  {coordinates,backgroundFunctions,fieldFunctions,gBackground,gInverse,hPerturbation,
   connectionBackground,connectionVariation,utExpression,uBackground,uCovariant,
   eulerMatrixFull,eulerRhsFull}];
Print["SIX_FIELD_GEOMETRY=PASS entries64, symmetric lower connection indices; staged once"];
Print["STAGE_BYTES=",FileByteCount[FileNameJoin[{stage,"six_field_geometry.mx"}]]];
ClearSystemCache[];
