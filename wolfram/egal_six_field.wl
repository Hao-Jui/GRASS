(* Six-field SF98-gauge derivations and the rotating solution count: one section per identity.
   Run one section:  wolfram_run.sh -m 6 wolfram/egal_six_field.wl <section>
   Sections share derive-once intermediates under the untracked wolfram/stage/.
   The dispatcher lives in the Egal` context because sections call ClearAll["Global`*"]. *)
Egal`egalRun[Egal`name_String] := Module[{Egal`stream = OpenRead[$InputFileName], Egal`expr, Egal`active = False, Egal`found = False},
  While[(Egal`expr = Read[Egal`stream, HoldComplete[Expression]]) =!= EndOfFile,
    If[MatchQ[Egal`expr, HoldComplete[Egal`egalSection[_String];]],
      If[Egal`active, Break[]]; Egal`active = Egal`expr === HoldComplete[Egal`egalSection[Egal`name];]; Egal`found = Egal`found || Egal`active,
      If[Egal`active, ReleaseHold[Egal`expr]]]];
  Close[Egal`stream];
  If[!Egal`found, Print["EGAL_SECTION=FAIL unknown section ", Egal`name]; Exit[2]]];
If[Length[$ScriptCommandLine] != 2,
  Print["usage: egal_six_field.wl <section>"]; Exit[2]];
Egal`egalRun[$ScriptCommandLine[[2]]];
Exit[0];

(* ::Section:: six_field_component *)
Egal`egalSection["six_field_component"];
(* W2 shared expression exporter; component-specific .wls files set component.
   Inactive LinearSolve/Part is exact Euler elimination, activated after numeric
   jet substitution; it avoids a redundant symbolic inverse expansion. *)
stageDirectory = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stageDirectory,"six_field_geometry.mx"}]];
componentName = StringJoin[({"t","r","th","ph"}[[#]]&) /@ component];
{firstIndex,secondIndex} = component;
existingComponent = FileNameJoin[{stageDirectory,"six_field_e_"<>componentName<>".wl"}];
If[FileExistsQ[existingComponent],
  previousComponent = Get[existingComponent];
  ricciVariation = previousComponent["ricci"] /.
    Thread[previousComponent["symbols"]->previousComponent["arguments"]],
ricciVariation = Expand[Sum[
  D[connectionVariation[[c,firstIndex,secondIndex]],coordinates[[c]]]-
  D[connectionVariation[[c,firstIndex,c]],coordinates[[secondIndex]]]+
  Sum[connectionVariation[[c,c,d]]connectionBackground[[d,firstIndex,secondIndex]]+
    connectionBackground[[c,c,d]]connectionVariation[[d,firstIndex,secondIndex]]-
    connectionVariation[[c,secondIndex,d]]connectionBackground[[d,firstIndex,c]]-
    connectionBackground[[c,secondIndex,d]]connectionVariation[[d,firstIndex,c]],{d,4}],{c,4}] /. phi->0]];
physicalVelocity = DiagonalMatrix[{1,I,I,1}].Table[
  Inactive[Part][Inactive[LinearSolve][eulerMatrixFull,eulerRhsFull],i],{i,4}];
metricAmplitude = hPerturbation /. phi->0;
huuAmplitude = Expand[uBackground.metricAmplitude.uBackground];
pressureChange = (energy+pressure)(uF[r,theta]+huuAmplitude/2);
energyChange = pressureChange/soundSpeedSquared;
covariantVelocityChange = gBackground.physicalVelocity+metricAmplitude.uBackground;
stressVariation = (energyChange+pressureChange)uCovariant[[firstIndex]]uCovariant[[secondIndex]]+
  (energy+pressure)(covariantVelocityChange[[firstIndex]]uCovariant[[secondIndex]]+
    uCovariant[[firstIndex]]covariantVelocityChange[[secondIndex]])+
  (energyChange-pressureChange)gBackground[[firstIndex,secondIndex]]/2+
  (energy-pressure)metricAmplitude[[firstIndex,secondIndex]]/2;
(* stationary_response:265-267 bypasses every fluid operation in vacuum.
   Its static branch:268-271 enforces normalisation directly, because the
   stationary Euler inverse is singular at Omega=omega=0. *)
staticPressureChange = (energy+pressure)huuAmplitude/2;
staticEnergyChange = staticPressureChange/soundSpeedSquared;
staticVelocity = {utExpression huuAmplitude/2,0,0,0};
staticCovariantVelocity = gBackground.staticVelocity+metricAmplitude.uBackground;
staticStressVariation = (staticEnergyChange+staticPressureChange)uCovariant[[firstIndex]]uCovariant[[secondIndex]]+
  (energy+pressure)(staticCovariantVelocity[[firstIndex]]uCovariant[[secondIndex]]+
    uCovariant[[firstIndex]]staticCovariantVelocity[[secondIndex]])+
  (staticEnergyChange-staticPressureChange)gBackground[[firstIndex,secondIndex]]/2+
  (energy-pressure)metricAmplitude[[firstIndex,secondIndex]]/2;
einsteinExpression = ricciVariation-8 Pi Piecewise[{{stressVariation,energy+pressure>0}},0];
staticExpression = ricciVariation-8 Pi Piecewise[{{staticStressVariation,energy+pressure>0}},0];
jetArguments = Join[Flatten[Table[{fun[r,theta],D[fun[r,theta],r],D[fun[r,theta],theta],
  D[fun[r,theta],{r,2}],D[fun[r,theta],r,theta],D[fun[r,theta],{theta,2}]},
  {fun,Join[backgroundFunctions,fieldFunctions,{uF}]}]],{r,theta,m,Omega,energy,pressure,soundSpeedSquared}];
jetSymbols = Array[sixJet,Length[jetArguments]];
jetRules = Thread[jetArguments->jetSymbols];
exported = einsteinExpression /. jetRules;
ricciExported = ricciVariation /. jetRules;
If[!FreeQ[exported,Derivative] || !FreeQ[exported,phi],
  Print["SIX_FIELD_COMPONENT_",componentName,"=FAIL unmapped derivative/phase"];Exit[1]];
Put[<|"component"->component,"arguments"->jetArguments,"symbols"->jetSymbols,
  "expression"->exported,"ricci"->ricciExported,
  "expression_unbranched"->((ricciVariation-8 Pi stressVariation)/.jetRules),
  "static_expression"->(staticExpression/.jetRules)|>,
  FileNameJoin[{stageDirectory,"six_field_e_"<>componentName<>".wl"}]];
Print["SIX_FIELD_COMPONENT_",componentName,"=PASS explicit expression with exact Euler elimination"];
Print["EXPRESSION_LEAVES=",LeafCount[exported]];
ClearSystemCache[];

(* ::Section:: six_field_ordinary_jets *)
Egal`egalSection["six_field_ordinary_jets"];
(* Shared W5 ordinary spherical-coordinate jets and field substitution. *)
jets[value_] := {value,D[value,r],D[value,theta],D[value,{r,2}],
  D[value,r,theta],D[value,{theta,2}]};
fieldRules[values_] := Thread[fieldArguments->Flatten[jets /@ values]];

(* ::Section:: six_field_static_pullback *)
Egal`egalSection["six_field_static_pullback"];
(* Shared W7 isotropic-to-areal derivative chain; consumes the staged operator. *)
radiusDerivative = R/r Sqrt[1-2 m[R]/R];
radialDerivative[expression_] := D[expression,r]+radiusDerivative D[expression,R];
jet[expression_] := {expression,radialDerivative[expression],D[expression,theta],
  radialDerivative[radialDerivative[expression]],D[radialDerivative[expression],theta],D[expression,{theta,2}]};

(* ::Section:: derive_six_field_e_phph *)
Egal`egalSection["derive_six_field_e_phph"];
(* W2 phph: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {4,4};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_e_rph *)
Egal`egalSection["derive_six_field_e_rph"];
(* W2 rph: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {2,4};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_e_rr *)
Egal`egalSection["derive_six_field_e_rr"];
(* W2 rr: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {2,2};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_e_rth *)
Egal`egalSection["derive_six_field_e_rth"];
(* W2 rth: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {2,3};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_e_thph *)
Egal`egalSection["derive_six_field_e_thph"];
(* W2 thph: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {3,4};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_e_thth *)
Egal`egalSection["derive_six_field_e_thth"];
(* W2 thth: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {3,3};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_e_tph *)
Egal`egalSection["derive_six_field_e_tph"];
(* W2 tph: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {1,4};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_e_tr *)
Egal`egalSection["derive_six_field_e_tr"];
(* W2 tr: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {1,2};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_e_tt *)
Egal`egalSection["derive_six_field_e_tt"];
(* W2 tt: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {1,1};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_e_tth *)
Egal`egalSection["derive_six_field_e_tth"];
(* W2 tth: estimate <2 GiB;600 s;common geometry loaded, never re-derived. *)
$HistoryLength = 0;
component = {1,3};
Egal`egalRun["six_field_component"];

(* ::Section:: derive_six_field_geometry *)
Egal`egalSection["derive_six_field_geometry"];
(* W2 common stage: first variation of the connection, from the metric.
   Generalises the metric-Series construction in verify_static_tide_limit.wls.
   Four coordinates,64 connection entries,derivatives through order2; estimate
   <2 GiB including symbolic expression history (disabled);600 s,watchdog6 GiB. *)
$HistoryLength = 0;
Egal`egalRun["verify_six_field_phases"];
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

(* ::Section:: derive_six_field_rw_reference *)
Egal`egalSection["derive_six_field_rw_reference"];
(* W7 independent static reference; reuse the existing areal derivation only,
   no stellar integration. Registered600 s, estimated RSS <2 GiB. *)
$HistoryLength = 0;
If[FileExistsQ[FileNameJoin[{DirectoryName[$InputFileName],"stage","six_field_rw_areal.wl"}]],
  Print["SIX_FIELD_RW_REFERENCE=PASS existing stage reused"];Exit[0]];
SixFieldAudit`exportRW = True;
Get[FileNameJoin[{DirectoryName[$InputFileName],"verify_static_tide_limit.wls"}]];

(* ::Section:: export_six_field_pointwise *)
Egal`egalSection["export_six_field_pointwise"];
(* G1 reference generation from the staged W2 equations, validated by W7.
   Five smooth points x m2..5, including rotating vacuum. No geometry rederive.
   Registered600 s, estimated RSS <1 GiB. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
names = {"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
data = Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
jet[value_] := {value,D[value,r],D[value,theta],D[value,{r,2}],D[value,r,theta],D[value,{theta,2}]};
potentials = r^2({2/100,-1/100,1/100,2/1000}+
  {5/1000,3/1000,4/1000,8/10000}Cos[theta]^2)+{0,0,0,1/100};
background = {(potentials[[1]]+potentials[[2]])/2,
  (potentials[[1]]-potentials[[2]])/2+Log[r Sin[theta]],potentials[[3]],potentials[[4]]};
harmonic = r^m Sin[theta]^m;
fields = harmonic {3/100(1+17/100 r+7/100 Cos[theta]^2),
  -2/100(1+19/100 r+5/100 Cos[theta]^2),1/100(1+7/100 r^2+13/100 Cos[theta]^2),
  2/100 r(1+5/100 r^2+3/100 Cos[theta]^2),
  1/100 r^2 Sin[theta]^2 Cos[theta](1+3/100 r+11/100 Cos[theta]^2),
  1/100 Sin[theta]^2/r(1+13/100 r^2+17/100 Cos[theta]^2)};
trial = 7/100 harmonic(1+11/100 r^2+9/100 Cos[theta]^2);
jetExpressions = Flatten[jet /@ Join[background,fields,{trial}]];
potentialJets = jet /@ potentials;
fieldJets = jet /@ fields;
rows = {};
Do[
  pointRules = {r->{7/10,11/10,13/10,17/10,21/10}[[point]],
    theta->ArcCos[{1/10,1/4,37/100,3/5,4/5}[[point]]],m->mode};
  density = If[point==5,0,2/100]; pressureValue=If[point==5,0,1/1000];
  cs=If[point==5,0,1/10];
  values = N[Join[jetExpressions,{r,theta,m,2/25,density,pressureValue,cs}]/.pointRules,40];
  components = Table[
    componentData=Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
    result=Quiet[Activate[componentData["expression"]/.Thread[componentData["symbols"]->values]]];
    If[!NumberQ[result] || !FreeQ[result,Indeterminate|ComplexInfinity|DirectedInfinity],
      Print["SIX_FIELD_POINTWISE_EXPORT=FAIL ",name," ",mode," ",point];Exit[1]];
    {Re[result],Im[result]},{name,names}];
  row = N[Join[{mode,r,Cos[theta],2/25,density,pressureValue,cs}/.pointRules,
    Flatten[Transpose[potentialJets]/.pointRules],Flatten[fieldJets/.pointRules],
    jet[trial]/.pointRules,Flatten[components]],25];
  AppendTo[rows,row],{mode,2,5},{point,5}];
output=FileNameJoin[{DirectoryName[$InputFileName],"..","tests","neutral","six_field_points.dat"}];
stream=OpenWrite[output];
WriteString[stream,"20\n"];
Do[WriteString[stream,StringRiffle[(ToString[FortranForm[#]]& /@ row)," "],"\n"],{row,rows}];
Close[stream];
Print["SIX_FIELD_POINTWISE_EXPORT=PASS cases=20 components=200 precision=40 digits; vacuum included"];
ClearSystemCache[];

(* ::Section:: verify_six_field_angular_matrices *)
Egal`egalSection["verify_six_field_angular_matrices"];
(* Registered wall600s,estimate<0.3GiB,6GiB RSS watchdog.
   One identity: conjugated differentiation of the odd M angular basis. *)
$HistoryLength=0;
Clear[f,t];
odd=Cos[t] f[t];
first=Cos[t] f'[t]-Sin[t] f[t];
second=Cos[t] f''[t]-2 Sin[t] f'[t]-Cos[t] f[t];
If[Expand[D[odd,t]-first]=!=0||Expand[D[odd,{t,2}]-second]=!=0,
 Print["SIX_FIELD_ODD_ANGULAR_MATRICES=FAIL"];Exit[1]];
Print["SIX_FIELD_ODD_ANGULAR_MATRICES=PASS D_M=mu D_even/mu-sin/mu; Dtt_M=mu Dtt_even/mu-2sin D_even/mu-I"];
Exit[0];

(* ::Section:: verify_six_field_bianchi *)
Egal`egalSection["verify_six_field_bianchi"];
(* W6: residual propagation from the linearised contracted Bianchi identity.
   E_ab = delta(R_ab-8 pi S_ab), F_ab=E_ab-g_ab Tr(E)/2. On an Einstein
   background, div(F)=-8 pi delta(div T); retain that matter defect explicitly.
   Loads the staged connection, no curvature re-derivation. <2 GiB,600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
names = {{ett,etr,etth,etph},{etr,err,erth,erph},{etth,erth,ethth,ethph},{etph,erph,ethph,ephph}};
residual = Map[#[r,theta] Exp[I m phi]&,names,{2}];
residualTrace = Sum[gInverse[[a,b]]residual[[a,b]],{a,4},{b,4}];
einsteinResidual = residual-gBackground residualTrace/2;
divergence = Table[Sum[gInverse[[a,c]](D[einsteinResidual[[a,b]],coordinates[[c]]]-
  Sum[connectionBackground[[d,c,a]]einsteinResidual[[d,b]]+
    connectionBackground[[d,c,b]]einsteinResidual[[a,d]],{d,4}]),{a,4},{c,4}],{b,4}];
(* W4 coupled-symbol check selects phiphi for p. *)
solved = {ett,etr,etth,err,erph,ephph};
constraintRows = TrueQ[SixFieldAudit`constraintRows];
If[constraintRows,solved={ett,etr,etth,erth,erph,ethph}];
solvedRules = (#->Function[{r,theta},0]& /@ solved);
unusedDivergence = Simplify[divergence /. solvedRules /. phi->0];
knownDivergence = Simplify[(divergence /. phi->0)-unusedDivergence];
(* t divergence is algebraic in etphi; phi divergence is first order in
   ethetaphi. The two remaining identities propagate erth and ephph. *)
propagated = {etph[r,theta],Derivative[0,1][ethph][r,theta],
  Derivative[0,1][erth][r,theta],Derivative[1,0][erth][r,theta]};
If[constraintRows,propagated={etph[r,theta],Derivative[1,0][err][r,theta],
  Derivative[0,1][ethth][r,theta],ephph[r,theta]}];
matterDefects = Array[matterDefect,4];
coefficientMatrix = Table[Simplify[Coefficient[unusedDivergence[[b]],propagated[[j]]]],{b,4},{j,4}];
determinant = Factor[Det[coefficientMatrix]];
If[determinant === 0,Print["SIX_FIELD_BIANCHI=FAIL propagation rank"];Exit[1]];
rightHandSide = -8 Pi matterDefects-knownDivergence-(unusedDivergence-coefficientMatrix.propagated);
relations = Thread[propagated->Simplify[LinearSolve[coefficientMatrix,rightHandSide]]];
error = Simplify[(unusedDivergence+knownDivergence+8 Pi matterDefects)/.relations];
If[error =!= ConstantArray[0,4],Print["SIX_FIELD_BIANCHI=FAIL ",InputForm[error]];Exit[1]];
Print["PROPAGATION_DETERMINANT=",InputForm[determinant]];
If[constraintRows,Print["UNUSED_COMPONENTS={tphi,rr,thetatheta,phiphi}"],
  Print["UNUSED_COMPONENTS={tphi,rtheta,thetatheta,thetaphi}"]];
Print["BIANCHI_RELATIONS=",InputForm[relations]];
Put[<|"divergence"->unusedDivergence,"relations"->relations,
  "solved_residual_forcing"->knownDivergence,"matter_defects"->matterDefects|>,
  FileNameJoin[{stage,If[constraintRows,"six_field_bianchi_constraint.wl","six_field_bianchi.wl"]}]];
Print["SIX_FIELD_BIANCHI=PASS residual propagation with explicit matter defects"];
Print["DOMAIN=m!=0,r>0,axis excluded,g^phiphi!=0; propagation chart degenerates on an ergosurface"];
Print["EXPECTATION=conditional differential propagation, not unique algebraic reconstruction; requires compatible boundary data and matter continuity; no arbitrary-trial-U zero claim"];
ClearSystemCache[];

(* ::Section:: verify_six_field_boundary *)
Egal`egalSection["verify_six_field_boundary"];
(* W5: regularity and neutral exterior conditions from the staged W2 operator.
   The flat operator is the leading operator at a smooth centre and at an
   asymptotically flat exterior. Finite-dimensional indicial sectors are
   checked against the full angular expression, not angular samples alone.
   These are necessary leading-sector conditions, not a sufficiency theorem
   for the coupled boundary problem. The static three-field discretisation
   missed G2; see records/neutral/six_field.md before reusing its candidate rows.
   Estimate <2 GiB,600 s; history disabled; run only through the owner watchdog. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
names = {"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
$Assumptions = r>0 && 0<theta<Pi && Element[{r,theta,q},Reals];
fail[label_, evidence_] := (Print[label,"=FAIL ",InputForm[evidence]];Exit[1]);
assert[label_, condition_, evidence_:{}] :=
  If[!TrueQ[condition],fail[label,evidence]];
zeroQ[expression_] := And@@(TrueQ[FullSimplify[#==0,$Assumptions]]& /@ Flatten[{expression}]);
Egal`egalRun["six_field_ordinary_jets"];
data = Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
fieldArguments = data["arguments"][[25;;60]];
flatRules = Thread[data["arguments"][[1;;24]]->
  Flatten[jets /@ {0,Log[r Sin[theta]],0,0}]];
ricciFlat = Table[
  data = Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
  FullSimplify[data["ricci"] /. Thread[data["symbols"]->data["arguments"]] /. flatRules,
    $Assumptions],{name,names}];
assert["BOUNDARY_FLAT_BACKGROUND",FreeQ[ricciFlat,nuF|psiF|alphaF|omegaF],ricciFlat];
(* Optional caller reuses this exact leading-operator body, without repeating
   W5's finite-sector tests. Ordinary W5 execution is unchanged. *)
If[TrueQ[RotatingCount`ExportFlatOnly],
  Put[<|"names"->names,"ricci"->ricciFlat,"arguments"->fieldArguments|>,
    FileNameJoin[{stage,"rotating_count_flat.wl"}]];
  Throw["ROTATING_COUNT_FLAT_REUSE",RotatingCount`ExportFlatOnly]];

(* Cartesian transformation tests the tensor, including its constrained zero
   components. A sin^m factor in a coordinate amplitude alone is insufficient. *)
cp = (zeta+1/zeta)/2; sp = (zeta-1/zeta)/(2 I);
jacobian = {{1,0,0,0},{0,Sin[theta]cp,Sin[theta]sp,Cos[theta]},
  {0,Cos[theta]cp/r,Cos[theta]sp/r,-Sin[theta]/r},
  {0,-sp/(r Sin[theta]),cp/(r Sin[theta]),0}};
flatTensor = (hPerturbation /. phi->0) /.
  {nuF[r,theta]->0,psiF[r,theta]->Log[r Sin[theta]],
   alphaF[r,theta]->0,omegaF[r,theta]->0};
axisCartesian[mode_, values_] := FullSimplify[
  (Transpose[jacobian].(flatTensor /. Thread[(#[r,theta]& /@ fieldFunctions)->values]).jacobian)*zeta^mode /.
    r->1 /. theta->ArcSin[x],0<x<1];
axisSmoothQ[tensor_,mode_] := Module[{polynomial,coefficient},
  polynomial = Expand[tensor];
  And@@Flatten[Table[
    coefficient = FullSimplify[Coefficient[polynomial[[a,b]],zeta,n],0<x<1];
    If[coefficient===0,True,
      (n==0 || zeroQ[Normal[Series[coefficient,{x,0,n-1}]]]) &&
      zeroQ[(coefficient /. x->-x)-(-1)^n coefficient]],
    {a,4},{b,4},{n,0,mode+2}]]];
Do[
  regularAxisValues = Sin[theta]^mode {hh,pp,kk,ll,
    Sin[theta]^2 Cos[theta]mm,Sin[theta]^2 av};
  Do[
    basisTensor = axisCartesian[mode,regularAxisValues /.
      Thread[{hh,pp,kk,ll,mm,av}->IdentityMatrix[6][[field]]]];
    assert["BOUNDARY_AXIS_CARTESIAN",axisSmoothQ[basisTensor,mode],{mode,field}],{field,6}];
  badM = axisCartesian[mode,{0,0,0,0,Sin[theta]^mode Cos[theta],0}];
  badA = axisCartesian[mode,{0,0,0,0,0,Sin[theta]^mode}];
  assert["BOUNDARY_AXIS_REFUSAL",!axisSmoothQ[badM,mode] && !axisSmoothQ[badA,mode],mode];
  Print["AXIS m=",mode," independent Cartesian-smooth factors={sin^m,sin^m,sin^m,sin^m,sin^(m+2),sin^(m+2)}; paper-factor Mhat/ahat refused"],
  {mode,2,5}];
Print["SIX_FIELD_AXIS_CARTESIAN=PASS"];

(* Exact scalar indicial polynomials, using all ten derived Ricci components. *)
Do[
  scalarValues = r^q Sin[theta]^mode {1,-1,-1,0,0,0};
  scalarEquations = FullSimplify[ricciFlat /. m->mode /. fieldRules[scalarValues],$Assumptions];
  radialPolynomial = FullSimplify[r^(2-q)scalarEquations[[1]]/Sin[theta]^mode,$Assumptions];
  assert["BOUNDARY_SCALAR_RADIAL",zeroQ[radialPolynomial-(q-mode)(q+mode+1)],{mode,radialPolynomial}];
  Do[assert["BOUNDARY_SCALAR_LIMIT",zeroQ[scalarEquations /. q->root],{mode,root}],
    {root,{mode,-mode-1}}];
  axisEquations = ricciFlat /. m->mode /. fieldRules[Sin[theta]^q {1,-1,-1,0,0,0}];
  axisPolynomial = FullSimplify[Limit[FullSimplify[
    r^2 Sin[theta]^(2-q)axisEquations[[1]],$Assumptions],theta->0,Direction->"FromAbove"]];
  assert["BOUNDARY_SCALAR_AXIS",zeroQ[axisPolynomial-(q^2-mode^2)],{mode,axisPolynomial}];
  Print["SCALAR_INDICIAL m=",mode," centre/exterior=",InputForm[Factor[radialPolynomial]],
    " axis=",InputForm[Factor[axisPolynomial]]],{mode,2,5}];
Print["SIX_FIELD_SCALAR_INDICIAL=PASS"];

(* A determinant of independent rows supplies a superset of rank-loss roots.
   Every retained null vector must also annihilate the unsampled operator. *)
indicialSystem[values_,amplitudes_,mode_] := Module[
  {expression,matrix,sampled,reduced,pivots,polynomial,roots,answer={},basis},
  expression = FullSimplify[(ricciFlat /. m->mode /. fieldRules[values]) /. r->1,
    0<theta<Pi && Element[q,Reals]];
  matrix = Table[Coefficient[expression[[component]],amplitude],
    {component,Length[names]},{amplitude,amplitudes}];
  sampled = Join@@Table[FullSimplify[matrix /. theta->ArcCos[point]],
    {point,{0,1/5,3/5,4/5,12/13}}];
  reduced = RowReduce[Transpose[sampled /. q->17]];
  pivots = Flatten[Table[Position[reduced[[i]],entry_/;entry=!=0,{1},1,Heads->False],{i,Length[reduced]}]];
  assert["BOUNDARY_INDICIAL_GENERIC_RANK",Length[pivots]===Length[amplitudes],{mode,pivots}];
  polynomial = Factor[Numerator[Together[Det[sampled[[pivots]]]]]];
  assert["BOUNDARY_INDICIAL_DETERMINANT",polynomial=!=0,{mode,polynomial}];
  roots = DeleteDuplicates[Refine[q /. Solve[polynomial==0,q],$Assumptions]];
  Do[
    basis = NullSpace[FullSimplify[sampled /. q->root]];
    If[Length[basis]>0,
      assert["BOUNDARY_INDICIAL_FULL_ANGULAR",
        And@@(zeroQ[(matrix /. q->root).#]& /@ basis),{mode,root,basis}];
      AppendTo[answer,<|"power"->root,"basis"->basis|>]],{root,roots}];
  <|"determinant"->polynomial,"modes"->answer|>];

coordinatesCartesian = {xx,yy,zz};
radiusSquared = xx^2+yy^2+zz^2;
azimuthalPolynomial[mode_] := (xx+I yy)^mode;
radialVector = {xx,yy,zz}; azimuthalVector = {-yy,xx,0};
gravityCartesian[mode_] := Join[
  {-2 H azimuthalPolynomial[mode]radiusSquared^((q-mode)/2)},
  Flatten[2 P azimuthalPolynomial[mode]radiusSquared^((q-mode)/2)IdentityMatrix[3]+
    2(K-P)azimuthalPolynomial[mode]radiusSquared^((q-mode-2)/2)Outer[Times,radialVector,radialVector]-
    I A azimuthalPolynomial[mode]radiusSquared^((q-mode-2)/2)
      (Outer[Times,radialVector,azimuthalVector]+Outer[Times,azimuthalVector,radialVector])]];
vectorCartesian[mode_] := I azimuthalPolynomial[mode](
  L0 radiusSquared^((q-mode-1)/2)radialVector+
  radiusSquared^((q-mode-3)/2)(L2 zz^2 radialVector+M0 {zz^2 xx,zz^2 yy,-(xx^2+yy^2)zz}));
cartesianToSpherical[expression_] := FullSimplify[expression /.
  Thread[coordinatesCartesian->r {Sin[theta]cp,Sin[theta]sp,Cos[theta]}],
  $Assumptions && zeta!=0];

(* Divisibility by r^2 certifies a Cartesian polynomial. Filtering the full
   null space, rather than individual generators, preserves cancellations. *)
smoothSubspace[entry_,cartesian_,amplitudes_,parity_] := Module[
  {power=entry["power"],basis=entry["basis"],parameters,cart,remainders={},
   numerator,denominator,remainder,coefficients,matrix,combinations},
  If[!IntegerQ[power] || !EvenQ[power-parity],Return[{}]];
  parameters = Array[regularCoefficient,Length[basis]];
  cart = Together[cartesian /. q->power /. Thread[amplitudes->Transpose[basis].parameters]];
  Do[
    numerator = Numerator[component]; denominator = Denominator[component];
    assert["BOUNDARY_CARTESIAN_RATIONAL",
      PolynomialQ[numerator,coordinatesCartesian] && PolynomialQ[denominator,coordinatesCartesian],
      {power,component}];
    remainder = Last[PolynomialReduce[numerator,{denominator},coordinatesCartesian]];
    If[remainder=!=0,remainders=Join[remainders,
      Last /@ CoefficientRules[Expand[remainder],coordinatesCartesian]]],{component,cart}];
  If[remainders==={},Return[basis]];
  matrix = Table[Coefficient[coefficient,parameter],{coefficient,remainders},{parameter,parameters}];
  combinations = NullSpace[matrix];
  (Transpose[basis].#&) /@ combinations];

boundaryResults = Association[];
Do[
  gravityValues = {H r^q Sin[theta]^mode,P r^q Sin[theta]^mode,
    K r^q Sin[theta]^mode,0,0,A r^(q-1)Sin[theta]^(mode+2)};
  vectorValues = {0,0,0,r^q Sin[theta]^mode(L0+L2 Cos[theta]^2),
    M0 r^(q+1)Sin[theta]^(mode+2)Cos[theta],0};
  transformedGravity = zeta^mode Transpose[jacobian].
    (flatTensor /. Thread[(#[r,theta]& /@ fieldFunctions)->gravityValues]).jacobian;
  transformedVector = zeta^mode Transpose[jacobian].
    (flatTensor /. Thread[(#[r,theta]& /@ fieldFunctions)->vectorValues]).jacobian;
  assert["BOUNDARY_CENTRE_CARTESIAN_TRANSFORM",zeroQ[
    Join[{transformedGravity[[1,1]]},Flatten[transformedGravity[[2;;4,2;;4]]]]-
      cartesianToSpherical[gravityCartesian[mode]]] &&
    zeroQ[transformedVector[[1,2;;4]]-cartesianToSpherical[vectorCartesian[mode]]],mode];
  gravity = indicialSystem[gravityValues,{H,P,K,A},mode];
  vector = indicialSystem[vectorValues,{L0,L2,M0},mode];
  regularGravity = Table[<|"power"->entry["power"],
    "basis"->smoothSubspace[entry,gravityCartesian[mode],{H,P,K,A},mode]|>,{entry,gravity["modes"]}];
  regularVector = Table[<|"power"->entry["power"],
    "basis"->smoothSubspace[entry,vectorCartesian[mode],{L0,L2,M0},mode+1]|>,{entry,vector["modes"]}];
  regularGravity = Select[regularGravity,Length[#["basis"]]>0&];
  regularVector = Select[regularVector,Length[#["basis"]]>0&];
  assert["BOUNDARY_CENTRE_GRAVITY",Length[regularGravity]>0 &&
    AllTrue[regularGravity,#["power"]>=mode&],{mode,regularGravity}];
  assert["BOUNDARY_CENTRE_VECTOR",Length[regularVector]>0 &&
    AllTrue[regularVector,#["power"]>=mode+1&],{mode,regularVector}];
  decayingGravity = Select[gravity["modes"],TrueQ[#["power"]<0]&];
  decayingVector = Select[vector["modes"],TrueQ[#["power"]<-1]&];
  assert["BOUNDARY_INFINITY_SECTORS",Length[decayingGravity]>0 && Length[decayingVector]>0,
    {mode,gravity,vector}];
  AssociateTo[boundaryResults,mode-><|"gravity"->gravity,"vector"->vector,
    "regularGravity"->regularGravity,"regularVector"->regularVector,
    "decayingGravity"->decayingGravity,"decayingVector"->decayingVector|>];
  Print["GRAVITY_INDICIAL m=",mode," determinant=",InputForm[gravity["determinant"]],
    " modes=",InputForm[gravity["modes"]]];
  Print["VECTOR_INDICIAL m=",mode," determinant=",InputForm[vector["determinant"]],
    " modes=",InputForm[vector["modes"]]];
  Print["CENTRE_REGULAR m=",mode," gravity=",InputForm[regularGravity],
    " vector=",InputForm[regularVector]];
  Print["INFINITY_DECAY m=",mode," gravity=",InputForm[decayingGravity],
    " vector=",InputForm[decayingVector]],{mode,2,5}];
Print["SIX_FIELD_CENTRE_INFINITY_INDICIAL=PASS"];

equatorialBasis = {(1-mu^2)^(m/2),(1-mu^2)^(m/2),(1-mu^2)^(m/2),
  (1-mu^2)^(m/2),mu(1-mu^2)^((m+2)/2),(1-mu^2)^((m+2)/2)};
assert["BOUNDARY_EQUATOR",zeroQ[Join[D[equatorialBasis[[{1,2,3,4,6}]],mu] /. mu->0,
  {equatorialBasis[[5]] /. mu->0}]],equatorialBasis];
principal = Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
assert["BOUNDARY_OPEN_K",principal["coefficients"]["rr"][[3,4]]===0 &&
  principal["coefficients"]["rr"][[3,2]]=!=0,principal["coefficients"]["rr"][[3,{2,4}]]];
Print["BOUNDARY_ROWS=centre regular branch; h,p,Mhat neutral decay at infinity; k centre datum only, outer rr equation; Lhat/ahat angular regularity; equator even derivatives zero and Mhat zero"];
Print["BOUNDARY_SCOPE=flat leading indicial sectors; smooth finite centre matter and decaying asymptotic background are lower-order; higher angular sectors retain the same parity/axis restrictions"];
Put[boundaryResults,FileNameJoin[{stage,"six_field_boundary.wl"}]];
Print["SIX_FIELD_BOUNDARY=PASS"];
ClearSystemCache[];

(* ::Section:: verify_six_field_boundary_pivots *)
Egal`egalSection["verify_six_field_boundary_pivots"];
(* Harness discriminator for verify_six_field_boundary.wls:90.
   Candidates: sampled matrix rank loss, or Position selecting List heads.
   Exact 5x4 input of known rank; estimate <0.2 GiB,600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
sampled = {{1,2,0,0},{0,1,1,0},{0,0,1,1},{0,0,0,1},{1,0,0,1}};
reduced = RowReduce[Transpose[sampled]];
originalPivots = Flatten[Table[
  Position[reduced[[i]],entry_/;entry=!=0,{1},1],{i,Length[reduced]}]];
elementPivots = Flatten[Table[
  Position[reduced[[i]],entry_/;entry=!=0,{1},1,Heads->False],{i,Length[reduced]}]];
Print["BOUNDARY_PIVOT_RANK=",MatrixRank[sampled]];
Print["BOUNDARY_PIVOT_ORIGINAL=",InputForm[originalPivots]];
Print["BOUNDARY_PIVOT_ELEMENTS=",InputForm[elementPivots]];
If[MatrixRank[sampled]=!=4 || originalPivots=!={0,0,0,0} ||
  Length[elementPivots]=!=4 || Det[sampled[[elementPivots]]]===0,
  Print["SIX_FIELD_BOUNDARY_PIVOT_DISCRIMINATOR=FAIL"];Exit[1]];
Print["SIX_FIELD_BOUNDARY_PIVOT_DISCRIMINATOR=PASS rank loss excluded; default Position selects head0"];
ClearSystemCache[];

(* ::Section:: verify_six_field_boundary_roots *)
Egal`egalSection["verify_six_field_boundary_roots"];
(* Harness discriminator for verify_six_field_boundary.wls:94,125.
   Candidates: a genuine noninteger exponent, or an integer wrapped in a
   condition already implied by the unchanged assumptions.
   Estimate <0.2 GiB,600 s; history disabled; owner watchdog only. *)
$HistoryLength = 0;
ClearAll["Global`*"];
$Assumptions = r>0 && 0<theta<Pi && Element[{r,theta,q},Reals];
conditionalRoot = ConditionalExpression[2,Element[r,Reals]&&Element[theta,Reals]];
refinedRoot = Refine[conditionalRoot,$Assumptions];
unresolvedRoot = ConditionalExpression[2,unresolvedParameter>0];
Print["BOUNDARY_ROOT_ORIGINAL_INTEGER=",IntegerQ[conditionalRoot]];
Print["BOUNDARY_ROOT_REFINED=",InputForm[refinedRoot]];
If[IntegerQ[conditionalRoot] || refinedRoot=!=2 ||
  Refine[unresolvedRoot,$Assumptions]=!=unresolvedRoot ||
  Refine[ConditionalExpression[2,r<0],$Assumptions]===2,
  Print["SIX_FIELD_BOUNDARY_ROOT_DISCRIMINATOR=FAIL"];Exit[1]];
Print["SIX_FIELD_BOUNDARY_ROOT_DISCRIMINATOR=PASS integer recovered only under justified condition"];
ClearSystemCache[];

(* ::Section:: verify_six_field_constraint_bianchi *)
Egal`egalSection["verify_six_field_constraint_bianchi"];
(* Rotating candidateB residual propagation, same W6 divergence/solve body.
   Registered600s,estimate<1GiB,cap6GiB. *)
$HistoryLength=0;
SixFieldAudit`constraintRows=True;
Egal`egalRun["verify_six_field_bianchi"];

(* ::Section:: verify_six_field_constraint_symbol *)
Egal`egalSection["verify_six_field_constraint_symbol"];
(* Rotating candidateB row orders, reuse W4 symbol construction.
   Registered600s,estimate<1GiB,6GiB watchdog. *)
$HistoryLength=0;
SixFieldAudit`constraintRows=True;
Egal`egalRun["verify_six_field_coupled_symbol"];

(* ::Section:: verify_six_field_coupled_symbol *)
Egal`egalSection["verify_six_field_coupled_symbol"];
(* W4 refutation check: self-parts do not imply coupled ellipticity.
   Staged coefficients only; estimated RSS <1 GiB, registered600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data = Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
traceRows = TrueQ[SixFieldAudit`traceRows];
constraintRows = TrueQ[SixFieldAudit`constraintRows];
allCoefficients = data["coefficients"];
names = {"tt","thth","rr","tr","tth","rph"};
If[constraintRows,names={"tt","rth","thph","tr","tth","rph"}];
If[traceRows,
  AssociateTo[allCoefficients,"angular_trace"->
    (allCoefficients["thth"]/(sixJet[67]^2 Exp[2sixJet[13]] )+
     allCoefficients["phph"]/Exp[2sixJet[7]])];
  names[[2]]="angular_trace"];
symbol = Table[With[{c=allCoefficients[name][[f]]},
  c[[4]] x^2+c[[5]] x y+c[[6]] y^2],{name,names},{f,6}];
scalarDeterminant = Factor[Det[symbol[[1;;3,1;;3]]]];
vectorDeterminant = Factor[Det[symbol[[4;;6,4;;6]]]];
fullDeterminant = Factor[Det[symbol]];
If[constraintRows,
  orders=Table[With[{c=allCoefficients[name][[f]]},
    Which[!And@@(TrueQ[#===0]&/@c[[4;;6]]),2,
      !And@@(TrueQ[#===0]&/@c[[2;;3]]),1,c[[1]]=!=0,0,True,-1]],{name,names},{f,6}];
  Print["CONSTRAINT_EQUATIONS=",names];
  Print["CONSTRAINT_DERIVATIVE_ORDERS=",InputForm[orders]];
  Print["CONSTRAINT_SECOND_ORDER_DETERMINANTS=",InputForm[{scalarDeterminant,vectorDeterminant,fullDeterminant}]];
  If[orders[[1,1]]!=2||orders[[2,2]]!=2||orders[[3,3]]!=1||
    orders[[4,4]]!=2||orders[[5,5]]!=2||orders[[6,6]]!=2,
    Print["SIX_FIELD_CONSTRAINT_SYMBOL=FAIL pairing"];Exit[1]];
  Put[<|"equations"->names,"orders"->orders,"symbol"->symbol|>,
    FileNameJoin[{stage,"six_field_constraint_symbol.wl"}]];
  Print["SIX_FIELD_CONSTRAINT_SYMBOL=PASS tt:h elliptic self-part; rtheta:p mixed radial-angular; thetaphi:k angular first order; tr:L angular2,tth:M radial2,rph:a angular2"];
  Print["BOUNDARY_SCOPE=Cartesian centre/axis/parity and decaying infinity from W5; no extra outer-k unknown or rr boundary row; mixed coupled conditioning must be measured"];
  Exit[0]];
If[traceRows,
  Print["TRACE_SCALAR_DETERMINANT=",InputForm[scalarDeterminant]];
  Print["TRACE_VECTOR_DETERMINANT=",InputForm[vectorDeterminant]];
  Print["TRACE_FULL_DETERMINANT=",InputForm[fullDeterminant]];
  Put[<|"symbol"->symbol,"scalar_determinant"->scalarDeterminant,
    "vector_determinant"->vectorDeterminant,"full_determinant"->fullDeterminant,
    "selected_equations"->names|>,FileNameJoin[{stage,"six_field_trace_symbol.wl"}]];
  If[scalarDeterminant===0 || vectorDeterminant=!=0 || fullDeterminant=!=0,
    Print["SIX_FIELD_TRACE_SYMBOL=FAIL rank discriminator"];Exit[1]];
  Print["SIX_FIELD_TRACE_SYMBOL=PASS scalar determinant nonzero polynomial; vector/full second-order rank remains deficient"];
  Exit[0]];
characteristicValue = Simplify[scalarDeterminant /. y->sixJet[67] x];
alternativeNames = {"tt","phph","rr"};
alternativeSymbol = Table[With[{c=data["coefficients"][name][[f]]},
  c[[4]] x^2+c[[5]] x y+c[[6]] y^2],{name,alternativeNames},{f,3}];
alternativeDeterminant = Factor[Det[alternativeSymbol]];
expectedAlternative = Exp[2 sixJet[1]+2 sixJet[7]-4 sixJet[13]] *
  (x^2+y^2/sixJet[67]^2)^2 y^2/sixJet[67]^2;
Print["SCALAR_SECOND_ORDER_DETERMINANT=",InputForm[scalarDeterminant]];
Print["VECTOR_SECOND_ORDER_DETERMINANT=",InputForm[vectorDeterminant]];
Print["FULL_SECOND_ORDER_DETERMINANT=",InputForm[fullDeterminant]];
Print["SCALAR_AT_y_eq_r_x=",InputForm[characteristicValue]];
Print["ALTERNATIVE_tt_phph_rr_DETERMINANT=",InputForm[alternativeDeterminant]];
If[scalarDeterminant === 0 || vectorDeterminant =!= 0 || fullDeterminant =!= 0 || characteristicValue =!= 0 ||
  Simplify[alternativeDeterminant-expectedAlternative] =!= 0,
  Print["SIX_FIELD_COUPLED_SYMBOL=FAIL discriminator"];Exit[1]];
Put[<|"symbol"->symbol,"scalar_determinant"->scalarDeterminant,
  "vector_determinant"->vectorDeterminant,"alternative_scalar_determinant"->alternativeDeterminant,
  "selected_equations"->{"tt","phph","rr","tr","tth","rph"}|>,
  FileNameJoin[{stage,"six_field_coupled_symbol.wl"}]];
Print["SIX_FIELD_COUPLED_SYMBOL=PASS coupled principal symbol is singular; individual equation types do not prove coupled ellipticity"];
Print["SELECTED_PAIRING={tt:h,phph:p,rr:k,tr:Lhat,tth:Mhat,rph:ahat}; phph removes oblique scalar characteristic rays"];
ClearSystemCache[];

(* ::Section:: verify_six_field_covariant_euler *)
Egal`egalSection["verify_six_field_covariant_euler"];
(* W3: independent full-tensor covariant Euler check, reusing the existing
   SF/canonical/direct-Euler discriminator. Estimate <1 GiB; registered600 s.
   All six amplitudes nonzero; flat/curved backgrounds, m=2,3,4,5. *)
$HistoryLength = 0;
SixFieldAudit`fullTensor = True;
Get[FileNameJoin[{DirectoryName[$InputFileName],"verify_sf_velocity_discriminator.wls"}]];
If[!TrueQ[fullSixFieldAudit] || failures != 0,
  Print["SIX_FIELD_COVARIANT_EULER=FAIL"];Exit[1]];
Clear[SixFieldAudit`fullTensor];
Print["SIX_FIELD_COVARIANT_EULER=PASS"];
ClearSystemCache[];

(* ::Section:: verify_six_field_curvature_bianchi *)
Egal`egalSection["verify_six_field_curvature_bianchi"];
(* W6 geometric identity, including all off-shell connection/background terms.
   Reuses W2 delta Ricci and connection stages. Only the zeroth-order curvature
   is new; it is staged once. Estimated RSS <2 GiB, registered600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
backgroundStage = FileNameJoin[{stage,"six_field_background_curvature.mx"}];
If[FileExistsQ[backgroundStage],Get[backgroundStage],
  ricciBackground = Table[Expand[Sum[
    D[connectionBackground[[c,a,b]],coordinates[[c]]]-D[connectionBackground[[c,a,c]],coordinates[[b]]]+
    Sum[connectionBackground[[c,c,d]]connectionBackground[[d,a,b]]-
      connectionBackground[[c,b,d]]connectionBackground[[d,a,c]],{d,4}],{c,4}]],{a,4},{b,4}];
  scalarBackground = Simplify[Sum[gInverse[[a,b]]ricciBackground[[a,b]],{a,4},{b,4}]];
  einsteinBackground = ricciBackground-gBackground scalarBackground/2;
  DumpSave[backgroundStage,{ricciBackground,scalarBackground,einsteinBackground}]];
ricciChange = ConstantArray[0,{4,4}];
Do[
  data = Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
  {a,b}=data["component"];
  ricciChange[[a,b]] = (data["ricci"] /. Thread[data["symbols"]->data["arguments"]])Exp[I m phi];
  ricciChange[[b,a]] = ricciChange[[a,b]],
  {name,{"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"}}];
raisedPerturbation = gInverse.hPerturbation.gInverse;
scalarChange = Sum[gInverse[[a,b]]ricciChange[[a,b]]-
  raisedPerturbation[[a,b]]ricciBackground[[a,b]],{a,4},{b,4}];
einsteinChange = ricciChange-hPerturbation scalarBackground/2-gBackground scalarChange/2;
errors = Table[
  divergenceChange = Sum[gInverse[[a,c]](D[einsteinChange[[a,b]],coordinates[[c]]]-
    Sum[connectionBackground[[d,c,a]]einsteinChange[[d,b]]+
      connectionBackground[[d,c,b]]einsteinChange[[a,d]],{d,4}]),{a,4},{c,4}];
  inverseChangeTerm = Sum[raisedPerturbation[[a,c]](D[einsteinBackground[[a,b]],coordinates[[c]]]-
    Sum[connectionBackground[[d,c,a]]einsteinBackground[[d,b]]+
      connectionBackground[[d,c,b]]einsteinBackground[[a,d]],{d,4}]),{a,4},{c,4}];
  connectionChangeTerm = Sum[gInverse[[a,c]](
    connectionVariation[[d,c,a]]einsteinBackground[[d,b]]+
    connectionVariation[[d,c,b]]einsteinBackground[[a,d]]),{a,4},{c,4},{d,4}];
  error = Simplify[Together[Expand[(divergenceChange-inverseChangeTerm-connectionChangeTerm)/Exp[I m phi]]]];
  Print["CURVATURE_BIANCHI_",b,"=",InputForm[error]];
  If[error =!= 0,Print["SIX_FIELD_CURVATURE_BIANCHI=FAIL component=",b];Exit[1]];
  ClearSystemCache[];error,{b,4}];
Print["SIX_FIELD_CURVATURE_BIANCHI=PASS arbitrary stationary axisymmetric background; full off-shell variation"];
Put[errors,FileNameJoin[{stage,"six_field_curvature_bianchi.wl"}]];

(* ::Section:: verify_six_field_eq85_chain *)
Egal`egalSection["verify_six_field_eq85_chain"];
(* One identity: Eq85's compactified second derivative rewrite in the W2 rr
   principal group. Registered600s,estimate<0.3GiB,6GiB watchdog. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data=Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
ch=data["coefficients"]["rr"][[1,4]];
cp=data["coefficients"]["rr"][[2,4]];
If[Simplify[cp-2ch]=!=0,Print["SIX_FIELD_EQ85_CHAIN=FAIL rr ratio"];Exit[1]];
j=(1-s)^2/re; js=D[j,s];
rr[fs_,fss_]:=j^2 fss+j js fs;
old=rr[hs,hss]+2rr[ps,pss];
switched=Expand[old/.pss->(-hss)];
physical=-rr[hs,hss]+2js(j hs+j ps);
If[Expand[switched-physical]=!=0,
 Print["SIX_FIELD_EQ85_CHAIN=FAIL derivative transformation"];Exit[1]];
Print["SIX_FIELD_EQ85_CHAIN=PASS c_prr=2c_hrr; switched group=-h_rr+2 J_s(h_r+p_r), J_s=-2(1-s)/re"];
Print["RR_H_SECOND_COEFFICIENT=",InputForm[ch]];
Exit[0];

(* ::Section:: verify_six_field_euler *)
Egal`egalSection["verify_six_field_euler"];
(* W3: canonical Euler system with all six fields. Reuse the W1 tensor.
   Nearest identity: verify_stationary_euler.wls:4-27. Estimate <0.5 GiB,600 s. *)
$HistoryLength = 0;
Egal`egalRun["verify_six_field_phases"];
u = {ut,0,0,Omega ut}; uc = bg.u;
w = {{0,-rt,-qt,0},{rt,0,0,rp},{qt,0,0,qp},{0,-rp,-qp,0}};
rows = DiagonalMatrix[{-I,-1,-1,-I}];
cols = DiagonalMatrix[{1,I,I,1}];
matrix = rows.(I sig bg+Transpose[w]).cols;
H = Expand[u.tensor.u]; f = U+H/2;
rhs = Simplify[rows.(-{0,Ur,Utheta,I m U}-I sig (tensor.u+f uc))];
expectedMatrix = {{sig bg[[1,1]],rt,qt,sig bg[[1,4]]},
  {rt,sig cc,0,rp},{qt,0,sig r^2 cc,qp},{sig bg[[4,1]],rp,qp,sig bb}};
expectedRhs = {-sig ((tensor.u)[[1]]+f uc[[1]]),
  Ur-sig ut (ll-av bb (Omega-om)/sn^2),Utheta-sig ut mm/sn,
  -m U-sig ((tensor.u)[[4]]+f uc[[4]])};
normalization = FullSimplify[ut(rhs[[1]]+Omega rhs[[4]])+sig H/2,
  ut^2(aa-bb(Omega-om)^2)==1 && sig==m Omega ut];
If[Simplify[matrix-expectedMatrix] =!= ConstantArray[0,{4,4}] ||
    Simplify[rhs-expectedRhs] =!= ConstantArray[0,4] || normalization =!= 0,
  Print["SIX_FIELD_EULER=FAIL ",InputForm[{matrix-expectedMatrix,rhs-expectedRhs,normalization}]];Exit[1]];
Print["SIX_FIELD_EULER=PASS"];
Print["RHS=",InputForm[rhs]];
Print["H_UU=",InputForm[Factor[H]],"; TRACE=",InputForm[Simplify[Tr[Inverse[bg].tensor]]]];
If[!DirectoryQ[FileNameJoin[{DirectoryName[$InputFileName],"stage"}]],
  CreateDirectory[FileNameJoin[{DirectoryName[$InputFileName],"stage"}]]];
Put[{matrix,rhs},FileNameJoin[{DirectoryName[$InputFileName],"stage","six_field_euler.wl"}]];
ClearSystemCache[];

(* ::Section:: verify_six_field_matter_bianchi *)
Egal`egalSection["verify_six_field_matter_bianchi"];
(* W6 source identification. Generic perfect-fluid divergence decomposition,
   first variation, and the off-shell trace-reversal correction. The full
   geometric identity is separately asserted in curvature_bianchi.
   Registered600 s; estimated RSS <1 GiB. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
(* Product-rule expansion before using any fluid equation. *)
gradEnergy = Array[energyGradient,4];
gradPressure = Array[pressureGradient,4];
acceleration = Array[accelerationComponent,4];
continuity = uBackground.gradEnergy+(energy+pressure)divergenceU;
euler = acceleration+(gradPressure+uCovariant(uBackground.gradPressure))/(energy+pressure);
directDivergence = uCovariant(uBackground.(gradEnergy+gradPressure))+
  (energy+pressure)(uCovariant divergenceU+acceleration)+gradPressure;
decomposition = Simplify[Expand[directDivergence-(energy+pressure)euler-uCovariant continuity]];
Print["MATTER_DECOMPOSITION=",InputForm[decomposition]];
If[decomposition =!= ConstantArray[0,4],Print["SIX_FIELD_MATTER_BIANCHI=FAIL energy convention"];Exit[1]];
(* Off shell, Q is the background trace-reversed residual and H its trace
   reversal. delta H = F+Z. These finite background terms must be included
   when interpreting numerical residual propagation. *)
qNames = {{qtt,qtr,qtth,qtph},{qtr,qrr,qrth,qrph},{qtth,qrth,qthth,qthph},{qtph,qrph,qthph,qphph}};
qResidual = Map[#[r,theta]&,qNames,{2}];
qTrace = Sum[gInverse[[a,b]]qResidual[[a,b]],{a,4},{b,4}];
hRaised = gInverse.hPerturbation.gInverse;
hQ = Sum[hRaised[[a,b]]qResidual[[a,b]],{a,4},{b,4}];
zCorrection = (gBackground hQ-hPerturbation qTrace)/2;
backgroundResidual = qResidual-gBackground qTrace/2;
backgroundCorrection = Table[
  Sum[hRaised[[a,c]](D[backgroundResidual[[a,b]],coordinates[[c]]]-
    Sum[connectionBackground[[d,c,a]]backgroundResidual[[d,b]]+
      connectionBackground[[d,c,b]]backgroundResidual[[a,d]],{d,4}]),{a,4},{c,4}]+
  Sum[gInverse[[a,c]](connectionVariation[[d,c,a]]backgroundResidual[[d,b]]+
    connectionVariation[[d,c,b]]backgroundResidual[[a,d]]),{a,4},{c,4},{d,4}]-
  Sum[gInverse[[a,c]](D[zCorrection[[a,b]],coordinates[[c]]]-
    Sum[connectionBackground[[d,c,a]]zCorrection[[d,b]]+
      connectionBackground[[d,c,b]]zCorrection[[a,d]],{d,4}]),{a,4},{c,4}],{b,4}] /. phi->0;
If[Expand[backgroundCorrection /. Thread[Flatten[qNames]->ConstantArray[Function[{r,theta},0],16]]] =!= ConstantArray[0,4],
  Print["SIX_FIELD_MATTER_BIANCHI=FAIL on-shell background reduction"];Exit[1]];
(* After the independently checked Euler elimination, delta(div T)_b=u_b C.
   C=du^r e_r+du^theta e_theta+i sigma de+(e+p)[div du+i sigma Tr(h)/2].
   It is generally nonzero before the projected continuity equation is solved. *)
continuityChange = velocityR energyR+velocityTheta energyTheta+I sigma energyChange+
  (energy+pressure)(divergenceVelocity+I sigma tracePerturbation/2);
Put[<|"background_correction"->backgroundCorrection,
  "matter_divergence_after_euler"->uCovariant continuityChange,
  "effective_matter_defect"->uCovariant continuityChange-backgroundCorrection/(8 Pi)|>,
  FileNameJoin[{stage,"six_field_matter_bianchi.wl"}]];
Print["SIX_FIELD_MATTER_BIANCHI=PASS perfect-fluid decomposition; explicit off-shell correction incl Z"];
Print["CONTINUITY_DEFECT=",InputForm[continuityChange]];
ClearSystemCache[];

(* ::Section:: verify_six_field_phases *)
Egal`egalSection["verify_six_field_phases"];
(* W1: reality/reflection identity for the established six-field tensor.
   Basis tensor established by verify_sf_full_gauge.wls; not re-derived here.
   Real regular amplitudes are h,p,k,Lhat,Mhat,ahat. Estimate <0.5 GiB,600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
sn = Sin[theta];
bg = {{-aa + om^2 bb, 0, 0, -om bb}, {0, cc, 0, 0},
  {0, 0, r^2 cc, 0}, {-om bb, 0, 0, bb}};
tensor = {{-2 hh aa + 2 pp om^2 bb, I (ll + av om bb/sn^2), I mm/sn, -2 om pp bb},
  {I (ll + av om bb/sn^2), 2 kk cc, 0, -I av bb/sn^2},
  {I mm/sn, 0, 2 pp r^2 cc, 0}, {-2 om pp bb, -I av bb/sn^2, 0, 2 pp bb}};
phase = DiagonalMatrix[{1, I, I, 1}];
realAssumptions = Element[{aa,bb,cc,om,r,theta,hh,pp,kk,ll,mm,av},Reals];
realIdentity = Simplify[ComplexExpand[Im[phase.tensor.phase]], realAssumptions && 0 < theta < Pi];
reflection = DiagonalMatrix[{1,1,-1,1}];
reflected = tensor /. {theta -> Pi-theta, mm -> -mm};
reflectionIdentity = Simplify[reflected-reflection.tensor.reflection];
If[realIdentity =!= ConstantArray[0,{4,4}] || reflectionIdentity =!= ConstantArray[0,{4,4}],
  Print["SIX_FIELD_PHASE_REFLECTION=FAIL ",InputForm[{realIdentity,reflectionIdentity}]];Exit[1]];
Print["SIX_FIELD_PHASE_REFLECTION=PASS"];
Print["REAL_AMPLITUDES={h,p,k,Lhat,Mhat,ahat}; L=iLhat, M=iMhat/sin(theta), a=iahat/sin(theta)^2"];
Print["PARITY={even,even,even,even,odd,even}; axis factors pending W5, not assumed from reality"];
ClearSystemCache[];

(* ::Section:: verify_six_field_principal *)
Egal`egalSection["verify_six_field_principal"];
(* W4: derivative support and mixed-order classification from W2 expressions.
   Loads staged expressions, does not rederive the connection/Ricci tensor.
   Estimate <2 GiB,600 s. Principal coefficients are fluid-independent. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
names = {"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
fields = {"h","p","k","Lhat","Mhat","ahat"};
jetNames = {"value","r","theta","rr","rtheta","thetatheta"};
support = Association[];
coefficients = Association[];
Do[
  data = Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
  expression = data["ricci"];
  localSupport = {};
  localCoefficients = Table[
    coefficient = Simplify[Coefficient[expression,sixJet[24+6(f-1)+d]]];
    If[coefficient =!= 0 && d>=2,AppendTo[localSupport,{fields[[f]],jetNames[[d]]}]];
    coefficient,{f,6},{d,6}];
  AssociateTo[support,name->localSupport];
  AssociateTo[coefficients,name->localCoefficients];
  Print["DERIVATIVES ",name," ",InputForm[localSupport]],{name,names}];
(* Classification uses the coefficients, not the printed paper equations. *)
conditions = {
  coefficients["tt"][[1,4]] =!= 0 && coefficients["tt"][[1,6]] =!= 0,
  coefficients["thth"][[2,4]] =!= 0 && coefficients["thth"][[2,6]] =!= 0,
  coefficients["rr"][[3,4]] === 0 && coefficients["rr"][[3,2]] =!= 0 && coefficients["rr"][[3,6]] =!= 0,
  coefficients["tr"][[4,4]] === 0 && coefficients["tr"][[4,6]] =!= 0,
  coefficients["tth"][[5,4]] =!= 0 && coefficients["tth"][[5,6]] === 0,
  coefficients["rph"][[6,4]] === 0 && coefficients["rph"][[6,6]] =!= 0,
  coefficients["rth"][[6,6]] === 0};
Print["CLASSIFICATION_CHECKS=",InputForm[conditions]];
If[!And@@conditions,Print["SIX_FIELD_PRINCIPAL=FAIL"];Exit[1]];
Print["PAIRING={tt:h,thth:p,rr:k,tr:Lhat,tth:Mhat,rph:ahat}; sixth=rph (angular second derivative of ahat)"];
Print["SELF_PRINCIPAL=",InputForm[({#[[1]],coefficients[#[[1]]][[#[[2]],{2,4,6}]]}& /@
  {{"tt",1},{"thth",2},{"rr",3},{"tr",4},{"tth",5},{"rph",6}})]];
Put[<|"support"->support,"coefficients"->coefficients|>,FileNameJoin[{stage,"six_field_principal.wl"}]];
Print["SIX_FIELD_PRINCIPAL=PASS"];
ClearSystemCache[];

(* ::Section:: verify_six_field_real_domain *)
Egal`egalSection["verify_six_field_real_domain"];
(* W1 discriminator: nonzero imaginary cosecants versus missing domain refinement.
   Exact interior angle avoids coordinate poles. Estimate <0.5 GiB,600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
residual = {Im[Csc[theta]], Im[Csc[theta]^2]};
atInterior = FullSimplify[residual /. theta -> Pi/3];
expanded = FullSimplify[ComplexExpand[residual], 0 < theta < Pi];
Print["INTERIOR_EXACT=", InputForm[atInterior], "; REAL_DOMAIN=", InputForm[expanded]];
If[atInterior =!= {0,0} || expanded =!= {0,0}, Print["SIX_FIELD_REAL_DOMAIN=FAIL"];Exit[1]];
Print["SIX_FIELD_REAL_DOMAIN=PASS"];
ClearSystemCache[];

(* ::Section:: verify_six_field_source_domain *)
Egal`egalSection["verify_six_field_source_domain"];
(* W2 domain discriminator: finite rotating vacuum and singular static Euler.
   Reads staged expressions only. Estimated RSS <0.5 GiB; registered600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data = Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
values = ConstantArray[0,73];
values[[{25,31,37,43,49,55,61}]] = {3,5,7,11,13,17,19}/100;
values[[{67,68,69,70,73}]] = {13/10,Pi/3,3,2/25,0};
rules = Thread[data["symbols"]->values];
vacuum = Quiet[Activate[data["expression_unbranched"] /. rules]];
Print["ORIGINAL_VACUUM_NONFINITE=",!FreeQ[vacuum,Indeterminate|ComplexInfinity|DirectedInfinity]];
branchedVacuum = Quiet[Activate[data["expression"] /. rules]];
vacuumError = Simplify[branchedVacuum-(data["ricci"]/.rules)];
Print["BRANCHED_VACUUM_MINUS_RICCI=",vacuumError];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
staticMatrix = eulerMatrixFull /. {Omega->0,omegaF->Function[{r,theta},0]};
Print["STATIC_EULER_DETERMINANT=",Simplify[Det[staticMatrix]]];
If[FreeQ[vacuum,Indeterminate|ComplexInfinity|DirectedInfinity] || vacuumError =!= 0 ||
  Simplify[Det[staticMatrix]] =!= 0,
  Print["SIX_FIELD_SOURCE_DOMAIN=FAIL discriminator assumptions"];Exit[1]];
Print["SIX_FIELD_SOURCE_DOMAIN=PASS vacuum bypass; static source avoids singular Euler inverse"];
ClearSystemCache[];

(* ::Section:: verify_six_field_static_boundary *)
Egal`egalSection["verify_six_field_static_boundary"];
(* Static verification boundary at the existing finite outer radius.
   Reuse the W7 areal operator, not a new curvature body. <0.5 GiB,600 s. *)
(* The asserted RW boundary relations are necessary. The three-field band
   reduction using them missed G2; they do not certify boundary sufficiency. *)
$HistoryLength=0;
ClearAll["Global`*"];
data=Get[FileNameJoin[{DirectoryName[$InputFileName],"stage","six_field_rw_areal.wl"}]];
angular=FullSimplify[data["equations"][[3,4]]/.ph->0];
expected=I Cos[th]Sin[th](H0[r]-H2[r]);
radial=FullSimplify[data["equations"][[2,3]]/.{H0->H,H2->H}/.
  K'[r]->H'[r]+H[r]*(2(m[r]+4 Pi r^3 p[r])/(r(r-2m[r])))];
If[FullSimplify[angular-expected]=!=0 || radial=!=0,
  Print["SIX_FIELD_STATIC_BOUNDARY=FAIL ",InputForm[{angular-expected,radial}]];Exit[1]];
Print["SIX_FIELD_STATIC_BOUNDARY=PASS outer thphi fixes k=-h; outer rtheta closes free p; no imposed p=0"];

(* ::Section:: verify_six_field_static_limit *)
Egal`egalSection["verify_six_field_static_limit"];
(* W7b: compare W2's independent h,k,p static equations to the established
   areal Regge-Wheeler operator, including the isotropic coordinate chain.
   Uses only staged operators. Registered600 s, estimated RSS <2 GiB. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
reference = Get[FileNameJoin[{stage,"six_field_rw_areal.wl"}]];
names = {"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
Egal`egalRun["six_field_static_pullback"];
angular = Sin[theta]^2;
functions = {nu[R]/2,Log[R]+Log[Sin[theta]],Log[R/r],0,
  -H0[R] angular/2,K[R] angular/2,H2[R] angular/2,0,0,0,0};
backgroundRules = reference["background_rules"] /. r->R;
values = Join[Flatten[jet /@ functions],{r,theta,2,0,e[R],p[R],cs2[R]}] /. backgroundRules;
assumptions = R>0 && r>0 && R>2 m[R] && 0<theta<Pi && e[R]+p[R]>0;
jacobian = DiagonalMatrix[{1,radiusDerivative,1,1}];
referenceEquations = jacobian.(reference["equations"] /. {r->R,th->theta,ph->0}).jacobian;
errors = {};
Do[
  data = Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
  actual = data["static_expression"] /. Thread[data["symbols"]->values];
  {a,b} = data["component"];
  error = FullSimplify[actual-referenceEquations[[a,b]],assumptions];
  AppendTo[errors,error];
  Print["STATIC_RW_",name,"=",InputForm[error]];
  If[error =!= 0,Print["SIX_FIELD_STATIC_LIMIT=FAIL component=",name];Exit[1]];
  ClearSystemCache[],{name,names}];
Put[errors,FileNameJoin[{stage,"six_field_static_errors.wl"}]];
Print["SIX_FIELD_STATIC_LIMIT=PASS all ten components; H0=-2h,H2=2k,K=2p; isotropic-to-areal chain"];

(* ::Section:: verify_six_field_static_solution_count *)
Egal`egalSection["verify_six_field_static_solution_count"];
(* Continuation2(iii): count centre-regular static m2 solutions and the boundary
   trace, using the staged W2 operator. Registered600s, estimate<1GiB, cap6GiB.
   Angular cutoffs alone are not a proof for general angular dependence. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
operatorFile=FileNameJoin[{stage,"six_field_static_count_operator.wl"}];
names={"tt","rr","rth","rph","thth","thph","phph"};
Egal`egalRun["six_field_ordinary_jets"];
assert[label_,condition_,evidence_:{}]:=If[!TrueQ[condition],
  Print[label,"=FAIL ",InputForm[evidence]];Exit[1]];
If[FileExistsQ[operatorFile],
  operators=Get[operatorFile],
  values=Join[Flatten[jets /@ {v[r],alpha[r]+Log[r Sin[theta]],alpha[r],0,
    hh[r,theta],pp[r,theta],kk[r,theta],0,0,0,0}],{r,theta,2,0,energy[r],pressure[r],sound[r]}];
  operators=Association@Table[
    data=Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
    name->FullSimplify[data["static_expression"]/.Thread[data["symbols"]->values],
      r>0&&0<theta<Pi],{name,names}];
  Put[operators,operatorFile]];
flatRules=Thread[{v[r],v'[r],v''[r],alpha[r],alpha'[r],alpha''[r],energy[r],pressure[r],sound[r]}->
  {0,0,0,0,0,0,0,0,1}];
flat=FullSimplify[operators/.flatRules,r>0&&0<theta<Pi];
assert["STATIC_FLAT_BACKGROUND_REMOVED",FreeQ[flat,v|alpha|energy|pressure|sound],flat];
expected=2 I(Cot[theta](hh[r,theta]+kk[r,theta])-D[hh[r,theta]+kk[r,theta],theta]);
assert["STATIC_GENERAL_ANGULAR_CONSTRAINT",FullSimplify[operators["thph"]-expected]===0];
Print["STATIC_GENERAL_THETA_PHI=",InputForm[operators["thph"]]];
Put[flat,FileNameJoin[{stage,"six_field_static_count_flat.wl"}]];
fieldArguments=Flatten[jets/@{hh[r,theta],pp[r,theta],kk[r,theta]}];
angularRule=Y''[theta]->-Cot[theta]Y'[theta]+(4 Csc[theta]^2-lambda)Y[theta];
indicial=Association@Table[name->FullSimplify[(flat[name]/.fieldRules[r^q Y[theta]{H,P,K}])/.r->1/.
  angularRule,0<theta<Pi],{name,names}];
scalarA={indicial["tt"],indicial["rr"],indicial["thth"]+indicial["phph"]/Sin[theta]^2};
scalarAMatrix=Table[FullSimplify[Coefficient[scalarA[[i]],amplitude]/Y[theta],0<theta<Pi],
  {i,3},{amplitude,{H,P,K}}];
assert["SCALAR_TRACE_COVARIANCE",FreeQ[scalarAMatrix,theta|Y],scalarAMatrix];
Print["CANDIDATE_A_INDICIAL_MATRIX=",InputForm[scalarAMatrix]];
Print["CANDIDATE_A_INDICIAL_DETERMINANT=",InputForm[Factor[Det[scalarAMatrix]]]];
scalarB={indicial["tt"]/Y[theta],indicial["rth"]/Y'[theta],
  indicial["thph"]/(2 I(Cot[theta]Y[theta]-Y'[theta]))};
scalarBMatrix=Table[FullSimplify[Coefficient[scalarB[[i]],amplitude],0<theta<Pi],
  {i,3},{amplitude,{H,P,K}}];
Print["CANDIDATE_B_INDICIAL_DETERMINANT=",InputForm[Factor[Det[scalarBMatrix]]]];
leadingValues=r^q Sin[theta]^2 Cos[theta]^d {0,P,K};
leadingRows={flat["rr"] r^(2-q)/(Sin[theta]^2 Cos[theta]^d),
  flat["phph"] r^(-q)/(Sin[theta]^2 Cos[theta]^(d+2))}/.fieldRules[leadingValues];
leadingRows=FullSimplify[PowerExpand[leadingRows/.theta->ArcCos[x]],
  x>1&&Element[{d,q},Reals]];
leadingRows=FullSimplify[Limit[leadingRows,x->Infinity],Element[{d,q},Reals]];
leadingMatrix=Table[FullSimplify[Coefficient[leadingRows[[i]],amplitude]],{i,2},{amplitude,{P,K}}];
Print["FAILED_SPATIAL_LEADING_MATRIX=",InputForm[leadingMatrix]];
Print["FAILED_SPATIAL_LEADING_DETERMINANT=",InputForm[Factor[Det[leadingMatrix]]]];
(* A positive l1 comparison function would exclude every l>=2 Dirichlet
   zero mode without a numerical stellar or angular sweep. Search only the
   logarithmic derivatives of nu' F^a exp(b nu), using exact TOV rules. *)
F=1-2 mass[r]/r;
nuPrime=2(mass[r]+4 Pi r^3 pr[r])/(r^2 F);
tovFirst={mass'[r]->4 Pi r^2 en[r],pr'[r]->-(en[r]+pr[r])nuPrime/2,
  en'[r]->-(en[r]+pr[r])nuPrime/(2 cs[r])};
masterA=2/r+(2 mass[r]/r^2+4 Pi r(pr[r]-en[r]))/F;
masterQ[lam_]:=-lam/(r^2 F)+4 Pi(5 en[r]+9 pr[r]+(en[r]+pr[r])/cs[r])/F-nuPrime^2;
comparisonSlope=Together[(D[nuPrime,r]/nuPrime+aa D[F,r]/F+bb nuPrime)/.tovFirst];
comparisonDefect=Factor[Together[(D[comparisonSlope,r]/.tovFirst)+comparisonSlope^2+
  masterA comparisonSlope+masterQ[2]]];
comparisonPolynomial=Numerator[comparisonDefect]/.{mass[r]->mm,en[r]->ee,pr[r]->pe,cs[r]->ce};
comparisonSolutions=Solve[Thread[(Last/@CoefficientRules[comparisonPolynomial,{r,mm,ee,pe,ce}])==0],{aa,bb}];
Print["RW_POSITIVE_COMPARISON_PARAMETERS=",InputForm[comparisonSolutions]];
assert["RW_COMPARISON_PARAMETERS",comparisonSolutions==={{aa->1/2,bb->-1/2}},comparisonSolutions];
positiveSlope=FullSimplify[comparisonSlope/.First[comparisonSolutions]];
assert["RW_POSITIVE_L1_SOLUTION",FullSimplify[comparisonDefect/.First[comparisonSolutions]]===0];
transformedPotential=FullSimplify[(D[positiveSlope,r]/.tovFirst)+positiveSlope^2+
  masterA positiveSlope+masterQ[lambda]];
assert["RW_ALL_L_DIRICHLET_COERCIVITY",FullSimplify[transformedPotential+(lambda-2)/(r^2 F)]===0,
  transformedPotential];
Print["RW_POSITIVE_COMPARISON=PASS g=nuPrime*Sqrt[1-2M/r]*Exp[-nu/2]>0; L_l(g w)/g=w''+(A+2g'/g)w'-(lambda-2)/(r^2F)w"];
Print["RW_DIRICHLET_UNIQUENESS=PASS positive integrating-factor energy; lambda>=6, centre w~r^(l-1), outer w=0 imply w=0"];
assert["A_GENERAL_L_INDICIAL",FullSimplify[Det[scalarAMatrix]-
  2(lambda-2)lambda(lambda-q-q^2)]===0];
assert["B_GENERAL_L_INDICIAL",FullSimplify[Det[scalarBMatrix]-q(lambda-q-q^2)]===0];
assert["FAILED_GENERAL_DEGREE_TRIANGLE",FullSimplify[Det[leadingMatrix]-
  (d+1)(d+2)(d+3-q)(d+4+q)]===0];
topCoefficient=FullSimplify[(leadingMatrix[[1]].{1,1})/.d->q-2];
assert["FAILED_TOP_CARTESIAN_COEFFICIENT",FullSimplify[topCoefficient-q(1-q)]===0];
assert["FAILED_DESCENDING_CARTESIAN_INJECTIVE",
  FullSimplify[Det[leadingMatrix]!=0,Element[{d,q},Integers]&&d>=0&&q>=d+4]===True];
ghost=FullSimplify[flat/@{"tt","rr","phph"}/.fieldRules[r^3 Sin[theta]^2{0,1,2}],r>0&&0<theta<Pi];
rwReference=Get[FileNameJoin[{stage,"six_field_rw_areal.wl"}]];
rwGhost=FullSimplify[rwReference["equations"][[4,4]]/.ph->0/.
  {H0->Function[{r},0],H2->Function[{r},4r^3],K->Function[{r},2r^3],
   m->Function[{r},0],e->Function[{r},0],p->Function[{r},0],cs2->Function[{r},1]}];
assert["FAILED_LEADING_GHOST_REFUTED",ghost==={0,0,4r^3 Sin[theta]^2}&&
  FullSimplify[rwGhost-4r^3 Sin[th]^2]===0,{ghost,rwGhost}];
Print["FAILED_ANALYTIC_CENTRE_COUNT=PASS one free harmonic amplitude at every even degree q=2,4,...; arbitrary-degree triangular proof, not a finite cutoff"];
Print["FAILED_LEADING_GHOST_REFUTED=PASS leading q=d+3 determinant root is not a full angular solution; independent RW component confirms residual 4r^3 sin^2(theta)"];

(* Reuse W6's full generic divergence: unused plus solved forcing, not a
   second covariant-divergence body. Scalar-type static residuals follow
   from the arbitrary-angular W2 expressions. *)
staticGradient=FullSimplify[operators["rth"]-D[operators["rph"]/(2 I),theta]];
assert["STATIC_RESIDUAL_POLAR_GRADIENT",staticGradient===0,staticGradient];
DD=hh[r,theta]+kk[r,theta];
tf=FullSimplify[(operators["thth"]-operators["phph"]/Sin[theta]^2)/2];
expectedTF=-(D[DD,{theta,2}]-Cot[theta]D[DD,theta]+4 Csc[theta]^2 DD)/2;
assert["STATIC_RESIDUAL_POLAR_HESSIAN",FullSimplify[tf-expectedTF]===0,tf-expectedTF];
bianchi=Get[FileNameJoin[{stage,"six_field_bianchi.wl"}]];
fullDivergence=bianchi["divergence"]+bianchi["solved_residual_forcing"];
bgData=Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
sphericalRules=Thread[bgData["arguments"][[1;;24]]->
  Flatten[jets/@{v[r],alpha[r]+Log[r Sin[theta]],alpha[r],0}]];
tfY=Y''[theta]+lambda Y[theta]/2;
residualNames={ett,etr,etth,etph,err,erth,erph,ethth,ethph,ephph};
residualValues={0,0,0,0,0,J[r]Y'[theta],2 I J[r]Y[theta],Q[r]tfY,
  2 I Q[r](Y'[theta]-Cot[theta]Y[theta]),-Sin[theta]^2 Q[r]tfY};
residualRules=Thread[Flatten[jets/@(#[r,theta]&/@residualNames)]->Flatten[jets/@residualValues]];
harmonicRules={Y'''[theta]->D[-Cot[theta]Y'[theta]+(4 Csc[theta]^2-lambda)Y[theta],theta],angularRule};
divA=FullSimplify[(fullDivergence/.m->2/.sphericalRules/.residualRules)/.harmonicRules/.angularRule,
  r>0&&0<theta<Pi];
assert["A_RADIAL_BIANCHI_INVERTIBLE",FullSimplify[divA[[2]]+
  lambda Exp[-2alpha[r]]J[r]Y[theta]/r^2]===0,divA[[2]]];
assert["A_ANGULAR_BIANCHI_INVERTIBLE",FullSimplify[(divA[[3]]/.
  {J[r]->0,J'[r]->0})-(2-lambda)Exp[-2alpha[r]]Q[r]Y'[theta]/(2r^2)]===0,divA[[3]]];
Print["A_ALL_ANGULAR_CONSTRAINT_CLOSURE=PASS lambda*J=0,(lambda-2)*Q=0; m2 has lambda=l(l+1)>=6, so every unused static component vanishes"];
kernel=DSolveValue[Cot[theta]z[theta]-z'[theta]==0,z[theta],theta];
assert["B_AXIS_KERNEL",FullSimplify[Cot[theta]kernel-D[kernel,theta]]===0,kernel];
axisCoefficient=Limit[kernel/Sin[theta],theta->0,Direction->"FromAbove"];
Print["B_ANGULAR_KERNEL=",InputForm[kernel]," axis linear coefficient=",InputForm[axisCoefficient],
  "; m2 O(sin^2) removes it"];
rthetaB=FullSimplify[operators["rth"]/.Thread[jets[kk[r,theta]]->-jets[hh[r,theta]]]];
expectedRthetaB=-D[D[pp[r,theta],r]+D[hh[r,theta],r]+2v'[r]hh[r,theta],theta];
assert["B_GENERAL_RADIAL_CONSTRAINT",FullSimplify[rthetaB-expectedRthetaB]===0,rthetaB];
Print["B_ALL_ANGULAR_CONSTRAINT_CLOSURE=PASS k=-h,p_r=-h_r-2nu_r*h; angular constant removed by axis, radial integration function removed by centre smoothness"];
ttClosed=operators["tt"]/.Thread[jets[kk[r,theta]]->-jets[hh[r,theta]]]/.
  Derivative[1,0][pp][r,theta]->-D[hh[r,theta],r]-2v'[r]hh[r,theta];
assert["STATIC_TT_CLOSED_FIELDS",FreeQ[ttClosed,pp|kk]];
Egal`egalRun["six_field_static_pullback"];
pullbackRules=Join[Thread[jets[hh[r,theta]]->jet[-H[R]Y[theta]/2]],
  Thread[{v[r],v'[r],v''[r]}->(jet[nu[R]/2][[{1,2,4}]])],
  Thread[{alpha[r],alpha'[r],alpha''[r]}->(jet[Log[R/r]][[{1,2,4}]])],
  {energy[r]->e[R],pressure[r]->p[R],sound[r]->cs2[R]}];
arealTT=FullSimplify[(ttClosed/.pullbackRules/.angularRule)/.
  (rwReference["background_rules"]/.r->R),R>2m[R]&&r>0&&e[R]+p[R]>0&&0<theta<Pi];
arealMaster=H''[R]+(masterA/.{r->R,mass->m,en->e,pr->p,cs->cs2})H'[R]+
  (masterQ[lambda]/.{r->R,mass->m,en->e,pr->p,cs->cs2})H[R];
masterFactor=FullSimplify[Coefficient[arealTT,H''[R]]/Y[theta]];
assert["STATIC_ALL_L_MASTER",FullSimplify[arealTT-masterFactor Y[theta]arealMaster,
  R>2m[R]&&e[R]+p[R]>0&&0<theta<Pi]===0,arealTT-masterFactor Y[theta]arealMaster];
assert["STATIC_MASTER_FACTOR_NONZERO",FullSimplify[masterFactor!=0,R>2m[R]&&R>0&&Element[nu[R],Reals]]===True];
Print["STATIC_ALL_L_RW_MASTER=PASS exact full W2 pullback; factor=",InputForm[masterFactor]];

(* Every homogeneous Cartesian-smooth scalar h,p of even radial degree2n
   has sin²(theta) times an even polynomial of degree<=2n-2. For the spatial
   tensor 2p delta_ij+2(k-p)n_i n_j, analytic divisibility requires k-p to
   have angular degree<=2n-2. This finite degree is imposed by radial degree,
   not an independently chosen angular cutoff. *)
counts={};
Do[
  amplitudes=Join[Array[hc,n],Array[pc,n],Array[dc,Max[0,n-1]]];
  hPolynomial=Sum[hc[j]Cos[theta]^(2(j-1)),{j,n}];
  pPolynomial=Sum[pc[j]Cos[theta]^(2(j-1)),{j,n}];
  dPolynomial=Sum[dc[j]Cos[theta]^(2(j-1)),{j,n-1}];
  values=r^(2n)Sin[theta]^2{hPolynomial,pPolynomial,pPolynomial+dPolynomial};
  expressions=Table[FullSimplify[(flat[name]/.fieldRules[values])/.r->1/.
    theta->ArcCos[x],-1<x<1],{name,{"tt","rr","phph"}}];
  polynomialRows=Flatten[CoefficientList[Numerator[Together[#]],x]&/@expressions];
  matrix=Normal[CoefficientArrays[polynomialRows,amplitudes][[2]]];
  basis=NullSpace[matrix];
  AppendTo[counts,{2n,Length[amplitudes],MatrixRank[matrix],Length[basis]}];
  Print["FAILED_SET_CARTESIAN_DEGREE_COUNT=",Last[counts]];
  ,{n,1,6}];
Put[<|"A_matrix"->scalarAMatrix,"B_matrix"->scalarBMatrix,"failed_counts"->counts|>,
  FileNameJoin[{stage,"six_field_static_degree_counts.wl"}]];
Print["CANDIDATE_A_COUNT=PASS one centre-regular amplitude per l=2,4,...; h_out is the sole independent datum; k+h and rtheta outer rows are dependent constraints; RW energy excludes zero modes"];
Print["CANDIDATE_B_COUNT=PASS one centre-regular amplitude per l=2,4,...; same unique Dirichlet problem; q=0 p integration branch excluded by centre smoothness"];
Print["SIX_FIELD_STATIC_SOLUTION_COUNT=PASS analytic count for failed set, refuted leading ghost, all-angular candidate closures and global Dirichlet uniqueness"];
ClearSystemCache[];

(* ::Section:: verify_six_field_symbol_input *)
Egal`egalSection["verify_six_field_symbol_input"];
(* Harness discriminator: determinant formula versus a newline-terminated
   expected expression. Registered600 s; estimated RSS <0.2 GiB. *)
$HistoryLength=0;
ClearAll["Global`*"];
parsed = ToExpression["expected = Exp[v]\n (x^2+y^2/r^2)^2 y^2/r^2;",InputForm,HoldComplete];
Print["EXPECTED_INPUT_PARSE=",InputForm[parsed]];
expected = Exp[v]
 (x^2+y^2/r^2)^2 y^2/r^2;
inline = Exp[v]*(x^2+y^2/r^2)^2*y^2/r^2;
derived = Exp[v]*y^2*(y^2+x^2*r^2)^2/r^6;
Print["EXPECTED_ASSIGNED=",InputForm[expected]];
Print["INLINE_DETERMINANT_DIFFERENCE=",Simplify[inline-derived]];
If[expected =!= Exp[v] || Simplify[inline-derived] =!= 0,
  Print["SIX_FIELD_SYMBOL_INPUT=FAIL discriminator"];Exit[1]];
Print["SIX_FIELD_SYMBOL_INPUT=PASS formula agrees; newline terminated assignment"];

(* ::Section:: verify_six_field_trace_symbol *)
Egal`egalSection["verify_six_field_trace_symbol"];
(* Continuation2 candidateA rotating principal part. Reuses W4's symbol body.
   Registered600s,estimate<1GiB,6GiB watchdog. *)
$HistoryLength=0;
SixFieldAudit`traceRows=True;
Egal`egalRun["verify_six_field_coupled_symbol"];

(* ::Section:: verify_six_field_truncation *)
Egal`egalSection["verify_six_field_truncation"];
(* W7a: tensor jets, fluid forcing and source reduce exactly to the current
   stationary_response two-field inputs. Its unchanged generic Ricci operator
   then gives the same tt/tr equations (indeed all ten components).
   Registered600 s; estimated RSS <1 GiB. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
truncation = {pF->Function[{r,theta},-hF[r,theta]],
  kF->Function[{r,theta},-hF[r,theta]],mF->Function[{r,theta},0],aF->Function[{r,theta},0]};
codeTensor = -2 hF[r,theta] gBackground;
codeTensor[[1,1]] = -2 hF[r,theta](Exp[2 nuF[r,theta]]+omegaF[r,theta]^2 Exp[2 psiF[r,theta]]);
codeTensor[[1,2]] = I lF[r,theta]; codeTensor[[2,1]] = codeTensor[[1,2]];
tensorError = Expand[(hPerturbation/.truncation)-codeTensor Exp[I m phi]];
jetError = Join[Flatten[tensorError],Flatten[Table[D[tensorError,coordinate],{coordinate,coordinates}]],
  Flatten[Table[D[tensorError,coordinate1,coordinate2],{coordinate1,coordinates},{coordinate2,coordinates}]]];
If[jetError =!= ConstantArray[0,Length[jetError]],Print["SIX_FIELD_TRUNCATION=FAIL tensor jets"];Exit[1]];
Hcode = Expand[uBackground.codeTensor.uBackground];
fcode = uF[r,theta]+Hcode/2;
sigma = m Omega utExpression;
codeRhs = {-sigma((codeTensor.uBackground)[[1]]+fcode uCovariant[[1]]),
  D[uF[r,theta],r]-sigma lF[r,theta]utExpression,D[uF[r,theta],theta],
  -m uF[r,theta]-sigma((codeTensor.uBackground)[[4]]+fcode uCovariant[[4]])};
rhsError = Simplify[(eulerRhsFull/.truncation)-codeRhs];
If[rhsError =!= ConstantArray[0,4],Print["SIX_FIELD_TRUNCATION=FAIL Euler ",InputForm[rhsError]];Exit[1]];
Print["TWO_FIELD_TENSOR_JETS=PASS order0,1,2 including exp(+I m phi)"];
Print["TWO_FIELD_EULER_SOURCE=PASS same matrix, RHS, Huu, trace and barotropic source"];
Print["SIX_FIELD_TRUNCATION=PASS tt/tr and all unused components share unchanged linearized_ricci"];
ClearSystemCache[];

(* ::Section:: verify_six_field_vector_boundary_trace *)
Egal`egalSection["verify_six_field_vector_boundary_trace"];
(* Registered600s,estimate<0.3GiB,6GiB watchdog. W5 leading vacuum branches. *)
$HistoryLength=0;
Clear[r,m];
trace={{r^(m+2),r^(-m-1)},{r^(m+1)/(m+1),-r^(-m-2)/(m+2)}};
det=FullSimplify[Det[trace],Assumptions->r>0&&Element[m,Integers]&&m>=2];
If[FullSimplify[det+(2m+3)/((m+1)(m+2))]=!=0,
 Print["SIX_FIELD_VECTOR_BOUNDARY_TRACE=FAIL"];Exit[1]];
Print["SIX_FIELD_VECTOR_BOUNDARY_TRACE=PASS finite-R simultaneous L=M=0 removes both leading branches; determinant=",InputForm[det]];
Print["SCOPE=zero endpoint values approximate compactified infinity; not exact finite-R decaying Robin data"];
Exit[0];

(* ::Section:: verify_rotating_count_gauge *)
Egal`egalSection["verify_rotating_count_gauge"];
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

(* ::Section:: verify_rotating_count_gauge_analytic *)
Egal`egalSection["verify_rotating_count_gauge_analytic"];
(* R3b, analytic class; 600s, estimate<=2GiB, cap6GiB.
   Reuse exact R3 Lie equations. New operation: arbitrary weighted Taylor
   coefficient, rather than the smooth flat-sector discriminator of R3. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
gaugeData=Get[FileNameJoin[{stage,"rotating_count_gauge.wl"}]];
eq=gaugeData["equations"];
$Assumptions=r>0&&0<theta<Pi&&Element[{q,m,nu0,alpha0,omega0},Reals];
centreRules={nuF->Function[{r,theta},nu0+r^2 nu2[theta]],
 alphaF->Function[{r,theta},alpha0+r^2 alpha2[theta]],
 psiF->Function[{r,theta},alpha0+Log[r Sin[theta]]+r^2 beta2[theta]],
 omegaF->Function[{r,theta},omega0+r^2 omega2[theta]],
 radialEta->Function[{r,theta},r^(q+1) radial0[theta]],
 polarEta->Function[{r,theta},r^q polar0[theta]],
 timeEta->Function[{r,theta},r^(q+2) time0[theta]],
 phiEta->Function[{r,theta},r^q z0[theta]+(omega0+r^2 omega2[theta])r^(q+2)time0[theta]]};
leading=FullSimplify[MapThread[
 Limit[FullSimplify[#1/r^#2,$Assumptions],r->0,Direction->"FromAbove"]&,
 {eq/.centreRules,{q+1,q,q,q}}],$Assumptions];
expected={radial0'[theta]+q polar0[theta],
 z0'[theta]+I m Csc[theta]^2 polar0[theta],
 I m(-Exp[2(nu0-alpha0)]Csc[theta]^2 time0[theta]+omega0 z0[theta]),
 Cot[theta]polar0[theta]+I m z0[theta]-polar0'[theta]};
If[FullSimplify[leading-expected,$Assumptions]=!=ConstantArray[0,4],
 Print["ROTATING_COUNT_R3B=FAIL centre coefficient ",InputForm[leading]];Exit[1]];
Print["R3B_ARBITRARY_ORDER=PASS analytic class; every real q leading equations=",InputForm[expected]];
angular=FullSimplify[I m(expected[[2]]/.z0->Function[{theta},
 (polar0'[theta]-Cot[theta]polar0[theta])/(I m)]),$Assumptions];
energyOperator=D[Sin[theta]f'[theta],theta]-m^2 f[theta]/Sin[theta];
angularF=FullSimplify[angular/.polar0->Function[{theta},Sin[theta]f[theta]],$Assumptions];
energy=Expand[f[theta]energyOperator-D[Sin[theta]f[theta]f'[theta],theta]+
 Sin[theta]f'[theta]^2+m^2 f[theta]^2/Sin[theta]];
If[FullSimplify[angularF-energyOperator,$Assumptions]=!=0||energy=!=0,
 Print["ROTATING_COUNT_R3B=FAIL all-angular energy"];Exit[1]];
Print["R3B_ALL_ORDERS=PASS analytic class; apply real energy identity separately to real/imaginary parts. Regular axis branch polar0=O(sin^(m+1)) gives zero flux; positive integral forces polar0=z0=0. radial0'=0 and smooth Fourier m>=2 force radial0=0; algebraic row forces time0=0. No smallest nonzero weighted Taylor degree exists, at any q or angular degree. Convergent centre gauge germ dimension0; deltaU=0 subset dimension0."];
(* Infinity: only the angular pair is needed. The algebraic equation fixes
   timeEta two/three orders lower; arbitrary decaying tails are not asserted
   to be Frobenius without an explicit continuation assumption. *)
infinityRules={nuF->Function[{r,theta},nu1/r],
 alphaF->Function[{r,theta},alpha1/r],
 psiF->Function[{r,theta},Log[r Sin[theta]]+alpha1/r+betaI[theta]/r^2],
 omegaF->Function[{r,theta},omegaI[theta]/r^3],
 radialEta->Function[{r,theta},r^(q+1) radial0[theta]],
 polarEta->Function[{r,theta},r^q polar0[theta]],
 timeEta->Function[{r,theta},r^(q-1)time0[theta]],
 phiEta->Function[{r,theta},r^q z0[theta]+omegaI[theta]r^(q-4)time0[theta]]};
infinityLeading=FullSimplify[MapThread[
 Limit[FullSimplify[#1/r^#2,$Assumptions],r->Infinity]&,
 {eq[[{1,2,4}]]/.infinityRules,{q+1,q,q}}],$Assumptions];
If[FullSimplify[infinityLeading-expected[[{1,2,4}]],$Assumptions]=!=ConstantArray[0,3],
 Print["ROTATING_COUNT_R3B=FAIL infinity coefficient ",InputForm[infinityLeading]];Exit[1]];
Print["R3B_INFINITY=PASS analytic class; identical all-angular obstruction for every power/Frobenius exponent; zero decaying Frobenius gauge germs."];
Print["R3B_GLOBAL=CONDITIONAL analytic class dimension0 (and deltaU=0 dimension0) if the zero centre germ continues uniquely through connected interior/vacuum and matching surface. Analyticity across the surface, or convergent one-sided surface Taylor series with all jets matched, suffices by identity theorem. Analyticity only on open interior/exterior regions with finite matching is insufficient. Centre/axis analyticity alone has not proved continuation; emergence away from centre remains unverified. Separate from the proved local count."];
Put[<|"centre_leading"->leading,"infinity_leading"->infinityLeading,
 "local_analytic_gauge_dimension"->0,"global_continuation_proved"->False|>,
 FileNameJoin[{stage,"rotating_count_gauge_analytic.wl"}]];
Print["ROTATING_COUNT_R3B=PASS exact arbitrary-order/all-angular analytic germ obstruction; global continuation explicitly conditional"];
ClearSystemCache[];

(* ::Section:: verify_rotating_count_local *)
Egal`egalSection["verify_rotating_count_local"];
(* R4 analytic class, 600s, <=2GiB estimate, cap6GiB. Reuse W5's exact
   W2-to-flat substitution via its optional export hook, no re-derivation. *)
$HistoryLength=0;
ClearAll["Global`*"];
RotatingCount`ExportFlatOnly=True;
Catch[Egal`egalRun["verify_six_field_boundary"],
 RotatingCount`ExportFlatOnly];
RotatingCount`ExportFlatOnly=False;
flatData=Get[FileNameJoin[{stage,"rotating_count_flat.wl"}]];
ricciFlat=flatData["ricci"];fieldArguments=flatData["arguments"];
gravityValues={r^q H[theta],r^q P[theta],r^q K[theta],0,0,r^(q-1)A[theta]};
gravity=FullSimplify[(ricciFlat/.fieldRules[gravityValues])/.r->1,
 0<theta<Pi&&Element[{q,m},Reals]];
vectorValues={0,0,0,r^q V[theta],r^(q+1)W[theta],0};
vector=FullSimplify[(ricciFlat/.fieldRules[vectorValues])/.r->1,
 0<theta<Pi&&Element[{q,m},Reals]];
Print["R4_FLAT_GRAVITY=",InputForm[Thread[names->gravity]]];
Print["R4_FLAT_VECTOR=",InputForm[Thread[names->vector]]];
(* Reuse W6 divergence, including its solved-row forcing, not a second
   coordinate divergence implementation. *)
bianchi=Get[FileNameJoin[{stage,"six_field_bianchi.wl"}]];
divergence=bianchi["divergence"]+bianchi["solved_residual_forcing"];
residualNames={ett,etr,etth,etph,err,erth,erph,ethth,ethph,ephph};
bgData=Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
backgroundFlat=Thread[bgData["arguments"][[1;;24]]->Flatten[jets/@{0,Log[r Sin[theta]],0,0}]];
residualB={0,0,0,0,r^(q-2)ra[theta],0,0,r^q rb[theta],0,r^q Sin[theta]^2 rc[theta]};
rulesB=Thread[Flatten[jets/@(#[r,theta]&/@residualNames)]->Flatten[jets/@residualB]];
divB=FullSimplify[(divergence/.backgroundFlat/.rulesB)/.r->1,
 0<theta<Pi&&Element[{q,m},Reals]];
expectedB={0,((q+2)ra[theta]-q(rb[theta]+rc[theta]))/2,
 (-ra'[theta]+rb'[theta]-rc'[theta])/2+Cot[theta](rb[theta]-rc[theta]),
 I m(rc[theta]-ra[theta]-rb[theta])/2};
assert["R4_B_RESIDUAL_BIANCHI",zeroQ[divB-expectedB],divB];
Print["R4_B_ALL_ANGULAR=PASS analytic class flat homogeneous branch: m!=0 gives rc=ra+rb; angular equation (sin(theta)*ra)'=0 and analytic axis remove ra; radial equation q*rb=0. Thus q!=0 branches satisfy all ten rows. q=0 is an excluded centre/nondecaying infinity integration sector, not a gauge family."];
residualP={0,0,0,0,0,r^(q-1)jj[theta],0,0,r^q Sin[theta]kk[theta],r^q Sin[theta]^2 cc[theta]};
rulesP=Thread[Flatten[jets/@(#[r,theta]&/@residualNames)]->Flatten[jets/@residualP]];
divP=FullSimplify[(divergence/.backgroundFlat/.rulesP)/.r->1,
 0<theta<Pi&&Element[{q,m},Reals]];
expectedP={0,jj'[theta]+Cot[theta]jj[theta]-q cc[theta]/2,
 (q+1)jj[theta]-cc'[theta]/2-Cot[theta]cc[theta]+I m Csc[theta]kk[theta],
 Sin[theta](kk'[theta]+2Cot[theta]kk[theta])+I m cc[theta]/2};
assert["R4_P_RESIDUAL_BIANCHI",zeroQ[divP-expectedP],divP];
cRule=cc->Function[{theta},2(jj'[theta]+Cot[theta]jj[theta])/q];
kRule=kk->Function[{theta},-I m jj[theta]/(q Sin[theta])];
jOperator=jj''[theta]+3Cot[theta]jj'[theta]-
 (q(q+1)+2+(m^2-1)Csc[theta]^2)jj[theta];
assert["R4_P_RESIDUAL_REDUCTION",zeroQ[(q expectedP[[3]]/.cRule/.kRule)+jOperator]];
assert["R4_P_RESIDUAL_AXIS_CONSTANT",zeroQ[(expectedP[[4]]/.cRule/.kRule)]];
jGegenbauer=Sin[theta]^(m-1)pol[Cos[theta]];
gegenbauer=FullSimplify[(jOperator/.jj->Function[{theta},Sin[theta]^(m-1)pol[Cos[theta]]])/
 Sin[theta]^(m-1),0<theta<Pi];
gegenbauerExpected=(1-Cos[theta]^2)pol''[Cos[theta]]-(2m+2)Cos[theta]pol'[Cos[theta]]-
 (q(q+1)+m(m+1))pol[Cos[theta]];
assert["R4_P_GEGENBAUER_ALL_DEGREES",zeroQ[gegenbauer-gegenbauerExpected],gegenbauer];
assert["R4_P_GEGENBAUER_EIGENVALUE",Expand[m(m+1)+n(n+2m+1)-(m+n)(m+n+1)]===0];
Print["R4_P_RESIDUAL_INDICIAL=PASS analytic-axis residuals jj=sin^(m-1)*GegenbauerC[n,m+1/2,cos(theta)], n odd>=1 by equatorial parity, j=m+n: q(q+1)+j(j+1)=0. Roots -1/2+/-i*sqrt(j(j+1)-1/4), both decay, neither analytic at centre. This verifies residual branches; metric lifting/existence is separate."];
(* Arbitrary scalar angular harmonic, no l cutoff. *)
scalarRules={H->Function[{theta},yy[theta]],P->Function[{theta},-yy[theta]],
 K->Function[{theta},-yy[theta]],A->Function[{theta},0]};
harmonicRule=yy''[theta]->-Cot[theta]yy'[theta]+(m^2 Csc[theta]^2-l(l+1))yy[theta];
scalarRows=FullSimplify[(gravity/.scalarRules)/.harmonicRule,0<theta<Pi];
assert["R4_SCALAR_ALL_L",zeroQ[scalarRows/.q->l]&&zeroQ[scalarRows/.q->-l-1],scalarRows];
Print["R4_SCALAR_BRANCH=PASS analytic class flat leading scalar q=l,-l-1, (h,p,k,a)=(Y,-Y,-Y,0), every l=m,m+2,...; one regular and one decaying harmonic. Static reduction reproduces inherited B flat determinant q*(lambda-q-q^2), with q=0 removed."];
(* Explicit all-j vector obtained from curl(v)=grad(psi), v_phi=0. *)
vectorRules={V->Function[{theta},Sin[theta]yy'[theta]/(I m)],
 W->Function[{theta},-q Sin[theta]^2 yy[theta]/(I m)]};
(* The vector ansatz differentiates Y once, so its second-order rows contain
   Y'''. Reuse the differentiated harmonic-rule route of the static count. *)
harmonicThird=yy'''[theta]->D[-Cot[theta]yy'[theta]+(m^2 Csc[theta]^2-l(l+1))yy[theta],theta];
vectorRows=FullSimplify[(vector/.vectorRules)/.harmonicThird/.harmonicRule,0<theta<Pi];
assert["R4_VECTOR_ALL_J",zeroQ[vectorRows/.q->l]&&zeroQ[vectorRows/.q->-l-1],vectorRows];
Print["R4_VECTOR_BRANCH=PASS analytic class flat leading vector q=j,-j-1, j=m+1,m+3,... by equator parity. Lhat has r^q, Mhat r^(q+1); one regular and one decaying harmonic. A gradient ambiguity preserving v_phi=0 has im*f=0, hence zero for m>=2."];
(* Reproduce the existing static scalar determinant, rather than substituting
   the rotating leading identities for the previously proved static count. *)
staticRules={H->Function[{theta},hs yy[theta]],P->Function[{theta},ps yy[theta]],
 K->Function[{theta},ks yy[theta]],A->Function[{theta},0]};
staticRows=FullSimplify[(gravity[[{1,6,9}]]/.staticRules)/.harmonicRule,0<theta<Pi];
staticRows=FullSimplify[staticRows/{yy[theta],yy'[theta],I m(Cot[theta]yy[theta]-yy'[theta])},0<theta<Pi];
staticMatrix=Table[Coefficient[staticRows[[i]],amp],{i,3},{amp,{hs,ps,ks}}];
assert["R4_STATIC_B_DETERMINANT",Factor[Det[staticMatrix]-q(l(l+1)-q-q^2)]===0,staticMatrix];
inheritedStatic=Get[FileNameJoin[{stage,"six_field_static_degree_counts.wl"}]];
assert["R4_STATIC_INHERITED_DETERMINANT",Factor[Det[inheritedStatic["B_matrix"]]-q(lambda-q-q^2)]===0];
Print["R4_STATIC_REDUCTION=PASS analytic class inherited scalar B determinant q*(lambda-q-q^2), regular scalar count1 per l; static result retained, not upgraded to rotating existence."];
(* A refusal discriminator for analytic existence, not an Einstein-fluid
   counterexample. The actual gauge radial coefficient is in staged R3. *)
gaugeData=Get[FileNameJoin[{stage,"rotating_count_gauge.wl"}]];
gaugeCentre=FullSimplify[gaugeData["radial_coefficient"]/.
 {psiF->Function[{r,theta},Log[r Sin[theta]]+r^2 beta2[theta]],
  alphaF->Function[{r,theta},r^2 alpha2[theta]]},r>0&&0<theta<Pi];
assert["R4_IRREGULAR_COEFFICIENT",zeroQ[gaugeCentre-2r^3(beta2[theta]-alpha2[theta])]];
formalCoefficient=-2^nn Pochhammer[mm/2,nn]/aa^(nn+1);
recurrence=FullSimplify[FunctionExpand[
 aa formalCoefficient-(mm+2nn-2)(formalCoefficient/.nn->nn-1)],
 Element[nn,Integers]&&nn>=1&&mm>0&&aa!=0];
assert["R4_ANALYTIC_REFUSAL_RECURRENCE",recurrence===0,recurrence];
ratio=FullSimplify[FunctionExpand[(formalCoefficient/.nn->nn+1)/formalCoefficient],
 Element[nn,Integers]&&nn>=0&&mm>0&&aa!=0];
assert["R4_ANALYTIC_REFUSAL_RATIO",FullSimplify[ratio-(mm+2nn)/aa]===0,ratio];
Print["R4_CONVERGENCE_DISCRIMINATOR=PASS r^3*f_r=aa*f+r^mm has unique formal coefficients -2^n*Pochhammer[mm/2,n]/aa^(n+1); successive ratio (mm+2n)/aa is unbounded, so radius0 for aa!=0,mm>0. This is not an exhibited physical failure; it refutes a formal-rank-only proof of analytic existence for an irregular centre."];
Put[<|"gravity"->gravity,"vector"->vector|>,FileNameJoin[{stage,"rotating_count_local.wl"}]];
Print["ROTATING_COUNT_R4=STOP analytic class rotating convergent branch counts unproved. All-angular flat leading identities and inherited static reduction pass, but rotating recurrence compatibility and a convergence majorant/structural cancellation of the r^3*d_r term are not established. Necessary indicial branches are not counts of convergent solutions. S_P extra residual branches have no certified metric lift here. Cannot infer free boundary data, square closure or global kernel. GR incomplete; Step N not authorised by the gate."];
ClearSystemCache[];
Exit[3];

(* ::Section:: verify_rotating_count_orders *)
Egal`egalSection["verify_rotating_count_orders"];
(* R1, 600 s, estimate <=2 GiB, cap6 GiB via Formosa watchdog.
   Reuse W4 coefficients; no geometry or component re-derivation.
   DN duality: top determinants at the maximum assignment order certify
   every possible admissible weight, not just the displayed assignment. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data=Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
coefficients=data["coefficients"];
names={"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
fields={"h","p","k","Lhat","Mhat","ahat"};
radialDegree={0,1,0,2,1,0};
angularDegree={0,0,1,0,1,2};
totalDegree=radialDegree+angularDegree;
orders=Association[];
Do[
  support=Table[Flatten[Position[coefficients[name][[j]],z_/;z=!=0,{1},Heads->False]],{j,6}];
  radial=Table[If[support[[j]]==={},-1,Max[radialDegree[[support[[j]]]]]],{j,6}];
  angular=Table[If[support[[j]]==={},-1,Max[angularDegree[[support[[j]]]]]],{j,6}];
  total=Table[If[support[[j]]==={},-1,Max[totalDegree[[support[[j]]]]]],{j,6}];
  AssociateTo[orders,name->total];
  Print["R1_ORDERS row=",name," fields=",fields," radial=",InputForm[radial],
    " angular=",InputForm[angular]," total=",InputForm[total]],{name,names}];
(* Euler elimination changes only value terms. Setting every absent entry
   to order0 is a conservative upper bound including those matter terms.
   An attaining matching with positive orders proves the bound is exact. *)
sets=<|"S_B"->{"tt","rth","thph","tr","tth","rph"},
  "S_P"->{"tt","thth","rr","tr","tth","rph"}|>;
results=Association[];
Do[
  rows=sets[set];
  orderMatrix=orders/@rows;
  upperOrders=Map[Max[0,#]&,orderMatrix,{2}];
  matchingOrders=Table[Sum[upperOrders[[i,permutation[[i]]]],{i,6}],
    {permutation,Permutations[Range[6]]}];
  assignmentOrder=Max[matchingOrders];
  matching=Permutations[Range[6]][[First[FirstPosition[matchingOrders,assignmentOrder]]]];
  s=ConstantArray[2,6];t=If[set==="S_B",{0,0,-1,0,0,0},ConstantArray[0,6]];
  If[!And@@Flatten[Table[s[[i]]+t[[j]]>=upperOrders[[i,j]],{i,6},{j,6}]] ||
    Total[s]+Total[t]=!=assignmentOrder ||
    !And@@Table[orderMatrix[[i,matching[[i]]]]>0,{i,6}],
    Print["ROTATING_COUNT_R1=FAIL assignment/dual certificate"];Exit[1]];
  weightedSymbol=Table[Sum[If[totalDegree[[d]]==s[[i]]+t[[j]],
    coefficients[rows[[i]]][[j,d]] x^radialDegree[[d]] y^angularDegree[[d]],0],{d,2,6}],
    {i,6},{j,6}];
  determinant=Factor[Det[weightedSymbol]];
  Print["R1_DN set=",set," orders=",InputForm[orderMatrix],
    " s=",s," t=",t," assignment_order=",assignmentOrder,
    " attaining_matching=",matching," determinant=",InputForm[determinant]];
  If[determinant=!=0,Print["ROTATING_COUNT_R1=FAIL zero-symbol hypothesis refuted"];Exit[1]];
  AssociateTo[results,set-><|"rows"->rows,"orders"->orderMatrix,"s"->s,"t"->t,
    "assignment_order"->assignmentOrder,"symbol"->weightedSymbol,"determinant"->determinant|>];
  Print["R1_DN_ALL_WEIGHTS=PASS ",set,
    " every optimal dual has the same top homogeneous determinant0; larger dual sum has no tight matching"],
  {set,Keys[sets]}];
(* Direction statements are row normal forms, not a diagonalised coupled
   evolution theorem. R2 determines sign and magnitude of the rr coefficient. *)
If[coefficients["rr"][[3,4]]=!=0 || coefficients["rr"][[3,2]]===0 ||
  coefficients["rr"][[3,6]]===0 || coefficients["tr"][[4,4]]=!=0 ||
  coefficients["rph"][[6,4]]=!=0 || coefficients["tth"][[5,6]]=!=0,
  Print["ROTATING_COUNT_R1=FAIL row normal directions"];Exit[1]];
Print["R1_DIRECTIONS=S_P rr: first radial evolution of k with angular diffusion; sign/domain in R2. Both sets tr/rph: second angular equations for Lhat/ahat; tth: second radial equation for Mhat. S_B rth: mixed radial/angular constraint; thph: first angular constraint for k coupled to mixed ahat derivatives. These are not six independent scalar evolution equations."];
Print["R1_ELLIPTICITY=neither raw S_B nor raw S_P is DN elliptic for any weights. All covectors are characteristic for their DN symbol; no coupled well-posed marching direction follows from self-parts."];
Print["R1_SCOPE=generic r>0,0<theta<Pi rotating background; order tables use Ricci value support, full matter can add order0 only. Axis/centre/static order drops need R3/R4. No third set selected."];
Put[results,FileNameJoin[{stage,"rotating_count_orders.wl"}]];
Print["ROTATING_COUNT_R1=PASS exact derivative orders; optimal DN duals and all-weight nonellipticity"];
ClearSystemCache[];

(* ::Section:: verify_rotating_count_rr *)
Egal`egalSection["verify_rotating_count_rr"];
(* R2,600s,estimate<=2GiB,cap6GiB. Exact rr coefficient normal form;
   reused W2 Ricci, shared jets and W7 derivative chain, no tensor rederive. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data=Get[FileNameJoin[{stage,"six_field_e_rr.wl"}]];
raw=data["ricci"]/.Thread[data["symbols"]->data["arguments"]];
Egal`egalRun["six_field_ordinary_jets"];
$Assumptions=r>0&&0<theta<Pi&&Element[{r,theta,m},Reals];
kr=FullSimplify[Coefficient[raw,D[kF[r,theta],r]]];
ktt=FullSimplify[Coefficient[raw,D[kF[r,theta],{theta,2}]]];
kt=FullSimplify[Coefficient[raw,D[kF[r,theta],theta]]];
km2=FullSimplify[Coefficient[Coefficient[raw,kF[r,theta]],m,2]];
expectedKr=D[nuF[r,theta]+psiF[r,theta]+alphaF[r,theta]+Log[r],r];
expectedM2=Exp[2alphaF[r,theta]](Exp[-2psiF[r,theta]]-
  omegaF[r,theta]^2 Exp[-2nuF[r,theta]]);
If[FullSimplify[kr-expectedKr]=!=0 || ktt=!=-1/r^2 ||
  FullSimplify[km2-expectedM2]=!=0,
  Print["ROTATING_COUNT_R2=FAIL rr coefficients ",InputForm[{kr,ktt,km2}]];Exit[1]];
Print["R2_RR_COEFFICIENTS b=",InputForm[kr]," k_thth=",InputForm[ktt],
  " k_th=",InputForm[kt]," m2_k=",InputForm[km2]];
Print["R2_NORMAL_FORM=k_r=D*k_thth-(c_m2/b)*m^2*k+remaining forcing; D=1/(r^2*b), b=d_r log(r exp(nu+psi+alpha)); only where b!=0"];
Print["R2_ROTATING_DIRECTION=outward scalar forward diffusion where b>0; inward where b<0; b=0 is not radial evolution. m2 damping has sign(g^phiphi/b); ergoregion can reverse its sign. Background timelike-fluid inequality alone does not bound b."];
staticRules=Thread[data["arguments"][[1;;24]]->
  Flatten[jets/@{v[r],al[r]+Log[r Sin[theta]],al[r],0}]];
staticB=FullSimplify[kr/.staticRules];
staticM=FullSimplify[km2/.staticRules];
If[FullSimplify[staticB-(v'[r]+2al'[r]+2/r)]=!=0 ||
  FullSimplify[staticM-1/(r^2 Sin[theta]^2)]=!=0,
  Print["ROTATING_COUNT_R2=FAIL static reduction"];Exit[1]];
Egal`egalRun["six_field_static_pullback"];
pullback=Join[Thread[{v[r],v'[r],v''[r]}->jet[nu[R]/2][[{1,2,4}]]],
  Thread[{al[r],al'[r],al''[r]}->jet[Log[R/r]][[{1,2,4}]]]];
tovNu=nu'[R]->2(m[R]+4Pi R^3 p[R])/(R(R-2m[R]));
arealB=FullSimplify[staticB/.pullback/.tovNu,R>2m[R]&&r>0&&R>0];
expectedB=(2-3m[R]/R+4Pi R^2 p[R])/(r Sqrt[1-2m[R]/R]);
If[FullSimplify[arealB-expectedB,R>2m[R]&&r>0&&R>0]=!=0 ||
  !TrueQ[FullSimplify[expectedB>0,R>2m[R]&&m[R]>=0&&p[R]>=0&&r>0&&R>0]],
  Print["ROTATING_COUNT_R2=FAIL TOV sign ",InputForm[arealB]];Exit[1]];
Print["R2_STATIC_TOV=PASS b=",InputForm[expectedB],
  "; D=sqrt(F)/(r*(2-3M/R+4piR^2p))>0 for F>0,M>=0,p>=0; outward scalar diffusion, inward backward diffusion"];
flat=FullSimplify[raw/.staticRules/.{v->Function[{r},0],al->Function[{r},0]}];
fieldArguments=data["arguments"][[25;;60]];
flatK=FullSimplify[flat/.fieldRules[{0,0,r^q Y[theta],0,0,0}]];
harmonic=Y''[theta]->-Cot[theta]Y'[theta]+(m^2 Csc[theta]^2-lambda)Y[theta];
flatRatio=FullSimplify[r^(2-q)flatK/Y[theta]/.harmonic];
If[FullSimplify[flatRatio-(2q+lambda)]=!=0,
  Print["ROTATING_COUNT_R2=FAIL flat harmonic ",InputForm[flatRatio]];Exit[1]];
Print["R2_FLAT_K=PASS 2r*k_r+lambda*k=0 -> q=-lambda/2,lambda=l(l+1); nonzero homogeneous k-only modes singular at centre, decaying at infinity"];
(* Eq85: reuse its existing compactified-coordinate proof unchanged.
   It exits, so keep the new R2 results before loading it. *)
ch=Coefficient[raw,D[hF[r,theta],{r,2}]];
cp=Coefficient[raw,D[pF[r,theta],{r,2}]];
If[FullSimplify[cp-2ch]=!=0,
  Print["ROTATING_COUNT_R2=FAIL h,p principal ratio"];Exit[1]];
Print["R2_EQ85_EFFECT=only the h,p second-radial forcing changes; k_r,k_thth and m2*k coefficients unchanged. Approximation is coordinate-dependent; shared Eq85 chain verifies compactification terms."];
Print["R2_MEASURED_FACTS=the rr scalar direction does not explain collocated rr accuracy failures, marched P singularity, or worsening Eq85 accuracy. It rules out backward scalar diffusion as a static outward-marching explanation. Coupled row closure and forcing/discretisation remain unproved candidates; no measured failure attributed."];
Print["R2_BVP=collocation itself is admissible for a forward parabolic self-row with regular initial/angular data; an independent terminal value generally overdetermines it. No full coupled BVP admissibility follows from this self-row or R1."];
Put[<|"b"->kr,"k_thth"->ktt,"k_th"->kt,"m2_k"->km2,
  "static_b"->staticB,"tov_b"->expectedB,"flat_indicial"->flatRatio|>,
  FileNameJoin[{stage,"rotating_count_rr.wl"}]];
Print["ROTATING_COUNT_R2=PASS exact rr normal form; static outward diffusion; Eq85 leaves k self coefficients unchanged"];
Egal`egalRun["verify_six_field_eq85_chain"];

(* ::Section:: verify_rotating_count_ten_symbol *)
Egal`egalSection["verify_rotating_count_ten_symbol"];
(* R5 symbol subidentity, 600s <=2GiB estimate, cap6GiB.
   Reuse R1/W4 coefficient matrices; distinct rectangular-rank operation. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data=Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
component=Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
names={"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
coefficients=data["coefficients"];
degree={0,1,1,2,2,2};rd={0,1,0,2,1,0};ad={0,0,1,0,1,2};
orders=Table[Max[Prepend[Table[If[coefficients[name][[j,d]]===0,-1,degree[[d]]],{d,2,6}],0]],
 {name,names},{j,6}];
flatRules={nuF->Function[{r,theta},0],alphaF->Function[{r,theta},0],
 psiF->Function[{r,theta},Log[r Sin[theta]]],omegaF->Function[{r,theta},0]};
flatCoefficients=FullSimplify[coefficients/.
 Thread[component["symbols"]->component["arguments"]]/.flatRules,r>0&&0<theta<Pi];
t={1,1,0,0,0,1};s=Max/@(orders-ConstantArray[t,10]);
symbol=Table[Sum[If[degree[[d]]==s[[i]]+t[[j]],
 flatCoefficients[names[[i]]][[j,d]]x^rd[[d]]y^ad[[d]],0],{d,2,6}],{i,10},{j,6}];
symbolPoint=FullSimplify[symbol/.{r->1,theta->Pi/2},Element[{x,y,m},Reals]];
gram=FullSimplify[ConjugateTranspose[symbolPoint].symbolPoint,Element[{x,y,m},Reals]];
determinant=Factor[Det[gram]];
Print["R5_TEN_WEIGHTS s=",s," t=",t," flat_equator_gram=",InputForm[determinant]];
Print["R5_TEN_RADIAL_RANK=",MatrixRank[symbolPoint/.{x->1,y->0}],
 " angular_rank=",MatrixRank[symbolPoint/.{x->0,y->1}]];
(* Any injective rectangular DN symbol has a nonzero tight six-row minor.
   For a given minor, admissible weight sum is >= its max assignment degree.
   Larger sums have no tight matching. At equality the determinant is the
   same top homogeneous part for every dual. Compare radial assignment
   degrees first, and compute only the potentially surviving top minors. *)
radialOrders=Table[Max[Prepend[Table[If[coefficients[name][[j,d]]===0,-1,rd[[d]]],{d,2,6}],0]],
 {name,names},{j,6}];
permutations=Permutations[Range[6]];
surviving={};certificates={};
Do[
 local=orders[[rows]];localRadial=radialOrders[[rows]];
 top=Max[Table[Sum[local[[i,p[[i]]]],{i,6}],{p,permutations}]];
 radialTop=Max[Table[Sum[localRadial[[i,p[[i]]]],{i,6}],{p,permutations}]];
 positiveMatchings=Select[permutations,And@@Table[local[[i,#[[i]]]]>0,{i,6}]&];
 If[positiveMatchings==={}||Max[Table[Sum[local[[i,p[[i]]]],{i,6}],{p,positiveMatchings}]]=!=top,
  Print["ROTATING_COUNT_TEN_SYMBOL=FAIL absent-entry certificate ",rows];Exit[1]];
 AppendTo[certificates,{rows,top,radialTop}];
 If[radialTop==top,AppendTo[surviving,{rows,top}]],{rows,Subsets[Range[10],{6}]}];
Print["R5_TEN_POTENTIAL_RADIAL_MINORS=",InputForm[surviving]];
If[Length[certificates]=!=210||surviving=!={},
 Print["ROTATING_COUNT_TEN_SYMBOL=FAIL all-weights obstruction"];Exit[1]];
Print["R5_TEN_ALL_WEIGHTS=PASS all210 minors have Dr<D, every D attained by a strictly positive derivative matching; no absent/value-only entry is used for the lower bound. Any admissible DN weight sum W_I>=D>Dr, so every pure-radial maximal principal minor vanishes. Ten-row operator is not injectively DN elliptic for any weights, on the generic rotating background. The same proof covers every six-row subset."];
Put[<|"orders"->orders,"s"->s,"t"->t,"flat_symbol"->symbol,
 "flat_point_gram_determinant"->determinant,"radial_certificates"->certificates|>,FileNameJoin[{stage,"rotating_count_ten_symbol.wl"}]];
Print["ROTATING_COUNT_TEN_SYMBOL=PASS exact rectangular symbol and all-weight radial noninjectivity"];
ClearSystemCache[];
