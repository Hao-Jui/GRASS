(* Pointwise reference for src/qnm/qnm_metric_rows_mod.f90 and src/qnm/potential/potential_closure_mod.f90
   (tests/qnm/test_qnm_pointwise.f90). From the repository root, one fresh kernel per section:
   /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
     wolfram/egal_fullgr_pointwise.wl cases|wtr
   cases: rewrites the "cases" block of tests/reference/qnm_pointwise.ref (3 points x m in {0,2,3}).
   wtr: exact W-TR identity, records/qnm/fullgr_solver_plan_2.md:9-13.
   Held-source imports only: egal_il92_full_gr.wl (setup, IL24 inverse, IL10/27-29 objects),
   egal_fullgr_gauge.wl (Lorenz term, gauge vector operator), egal_fullgr_einstein.wl (ilObject),
   the six-field Ricci/curvature bodies through the IL selector, egal_m0_fluid_rows.wl (writer).
   Inputs are dyadic (exact in binary); the IL rational-chart jets are exact functions of the GRASS
   potential jets, evaluated at 60 digits; values are written with 22 digits. 1200 s per identity. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
section=Last[$ScriptCommandLine];
If[!MemberQ[{"cases","wtr"},section],Print["USAGE: egal_fullgr_pointwise.wl cases|wtr"];Exit[2]];
Print["POINTWISE_START=",DateString[]," KERNEL_PID=",$ProcessID," SECTION=",section," VERSION=",$Version];
ilHeld=ReadList[FileNameJoin[{proofRoot,"egal_il92_full_gr.wl"}],HoldComplete[Expression]];
gaugeHeld=ReadList[FileNameJoin[{proofRoot,"egal_fullgr_gauge.wl"}],HoldComplete[Expression]];
einsteinHeld=ReadList[FileNameJoin[{proofRoot,"egal_fullgr_einstein.wl"}],HoldComplete[Expression]];
writerHeld=ReadList[FileNameJoin[{proofRoot,"egal_m0_fluid_rows.wl"}],HoldComplete[Expression]];
(* IL92 setup up to its first check, as egal_fullgr_gauge.wl:15-23, own cache name. *)
pointwiseImporting=False;
TimeConstrained[Do[
 If[MatchQ[held,HoldComplete[sourcePath=_;]],pointwiseImporting=True];
 If[!FreeQ[held,HoldPattern[verify["C1_TEN_FIELDS",_]]],Break[]];
 If[pointwiseImporting,ReleaseHold[held/."grass_il92_full_gr_geometry.mx"->"grass_fullgr_pointwise_geometry.mx"]],
 {held,ilHeld}],1200,Print["POINTWISE_SETUP=TIMEOUT"];Exit[124]];
If[Length[DownValues[exact]]!=1 || Length[DownValues[div]]!=1 || !ValueQ[covH] || !ValueQ[force],
 Print["POINTWISE_IMPORT=FAIL setup ",{pointwiseImporting,Length[DownValues[exact]],Length[DownValues[div]],ValueQ[covH],ValueQ[force]}];Exit[2]];
Print["POINTWISE_SETUP=PASS"];
(* The gauge lane's registration of IL bodies, then the same loop over its own bodies. *)
gaugeRegistration=Cases[gaugeHeld,held:HoldComplete[CompoundExpression[Do[_,{name,list_List}],___]] /;
 MemberQ[list,"qInv"] :> held];
If[Length[gaugeRegistration]!=1,Print["POINTWISE_IMPORT=FAIL gauge registration"];Exit[2]];
ReleaseHold[First[gaugeRegistration]];
ReleaseHold[First[gaugeRegistration]/.{HoldPattern[ilHeld]:>gaugeHeld,
 HoldPattern[{name,_List}]:>{name,{"z","zc","hGauge","covGauge","gaugeConstraint","firstZ","secondZ",
  "vectorOperator","divZ","gaugeSubtraction"}}}];
ilObjectHeld=Cases[einsteinHeld,held:HoldComplete[CompoundExpression[SetDelayed[ilObject[__],_],___]] :> held];
If[Length[ilObjectHeld]!=1,Print["POINTWISE_IMPORT=FAIL ilObject"];Exit[2]];
ReleaseHold[First[ilObjectHeld]];ilSource=ilHeld;
Scan[ilObject[#,writerHeld]&,{"taylor2[c_, p_]","dyadic[span_]","cdyadic[span_]","fmt[v_]","reim[list_]",
 "writeBlock[name_, body_]"}];
(* Cold barotrope: A_a = 0 (records/qnm/fullgr_design.md:14). *)
AA={0,0,0,0};
(* IL C4 kinematics through IL24, executed from the held C4 body up to genericQ. *)
c4Body=Cases[ilHeld,HoldPattern[If[MemberQ[keys_List,requested],body_]] /;
 MemberQ[keys,"C65"] && !FreeQ[HoldComplete[body],HoldPattern[genericQ=_]] :> Hold[body],Infinity];
If[Length[c4Body]!=1,Print["POINTWISE_IMPORT=FAIL C4 body"];Exit[2]];
c4Statements=Replace[First[c4Body],Hold[CompoundExpression[statements___]]:>Hold[statements]];
TimeConstrained[Do[
 statement=Extract[c4Statements,{k},HoldComplete];ReleaseHold[statement];
 If[!FreeQ[statement,HoldPattern[genericQ=_]],Break[]],{k,Length[c4Statements]}],
 1200,Print["POINTWISE_C4=TIMEOUT"];Exit[124]];
If[!ValueQ[genericQ],Print["POINTWISE_IMPORT=FAIL genericQ"];Exit[2]];
ilObject["phiVector"];sourceAssignment["qInv"];
Print["POINTWISE_C4=PASS"];

(* delta(X_ab-g_ab X/2) of a symmetric tensor X with background value xBackground: the six-field
   Einstein-variation bodies with Ricci replaced by X. *)
traceReversedVariation[change_,xBackground_] := Block[{ricciChange=change,ricciBackground=xBackground,
  scalarBackground,raisedPerturbation,scalarChange,einsteinChange},
 sourceAssignment["scalarBackground"];sourceAssignment["raisedPerturbation"];
 sourceAssignment["scalarChange"];sourceAssignment["einsteinChange"];einsteinChange];
traceReversed[x_] := Block[{ricciBackground=x,scalarBackground,einsteinBackground},
 sourceAssignment["scalarBackground"];sourceAssignment["einsteinBackground"];einsteinBackground];
symmetricSymbols[head_] := Table[head[Min[a,b],Max[a,b]],{a,4},{b,4}];

If[section==="wtr",
 (* rows = dR - grad_(a C_b) - 8 pi delta(T-gT/2); Mred = dG - 8 pi dT - K(C), design:27-28.
    Claim: rows - trRev(Mred) = -h tr(E_bg)/2 + g h^cd E_bg,cd/2, E_bg = G_bg - 8 pi T_bg. *)
 TimeConstrained[
  dR=symmetricSymbols[ricciSymbol];gradC=symmetricSymbols[lorenzSymbol];
  dT=symmetricSymbols[stressSymbol];rBackground=symmetricSymbols[backgroundRicci];
  tBackground=symmetricSymbols[backgroundStress];
  rowsTR=dR-gradC-8 Pi traceReversedVariation[dT,tBackground];
  dG=traceReversedVariation[dR,rBackground];
  kC=Block[{firstZ=gradC,divZ,gaugeSubtraction},sourceAssignment["divZ"];
   sourceAssignment["gaugeSubtraction"];gaugeSubtraction];
  mRed=dG-8 Pi dT-kC;
  eBackground=traceReversed[rBackground]-8 Pi tBackground;
  raised=gInverse.hPerturbation.gInverse;
  bgE1=-hPerturbation Tr[gInverse.eBackground]/2+gBackground Total[raised eBackground,2]/2;
  residual=rowsTR-traceReversed[mRed]-bgE1;
  Do[Print["WTR_COMPONENT=",pairs[[k]]];
   exact["WTR_ROW_"<>ToString[k],residual[[Sequence@@pairs[[k]]]]],{k,10}];
  Print["WTR_BG_E1_TERM_11=",If[TrueQ[Simplify[bgE1[[1,1]]]===0],"ZERO","NONZERO"]];
  Print["WTR=PASS trace-reversed rows equal trRev(Mred) modulo BG-E1"],
  1200,Print["WTR=TIMEOUT"];Exit[124]];
 DeleteFile[cachePath];Print["POINTWISE_DONE=wtr CACHE_DELETED"];Exit[0]];

(* Symbolic objects, each from its held body. *)
TimeConstrained[
 ricciChange=ConstantArray[0,{4,4}];
 Do[{firstIndex,secondIndex}=pair;sourceAssignment["ricciVariation"];
  Print["RICCI_COMPONENT=",pair];
  ricciChange[[firstIndex,secondIndex]]=ricciChange[[secondIndex,firstIndex]]=ricciVariation,{pair,pairs}],
 1200,Print["POINTWISE_RICCI=TIMEOUT"];Exit[124]];
TimeConstrained[
 lorenzC=Block[{covGauge=covH,hGauge=h,gaugeConstraint},sourceAssignment["gaugeConstraint"];gaugeConstraint];
 lorenzFirst=Block[{zc=lorenzC,firstZ},sourceAssignment["firstZ"];firstZ];
 lorenzGradient=Block[{firstZ=lorenzFirst,divZ=0,gaugeSubtraction},sourceAssignment["gaugeSubtraction"];
  gaugeSubtraction];
 Print["LORENZ=STAGED"];
 Scan[sourceAssignment,{"z","zc","hGauge","covGauge","gaugeConstraint"}];
 gaugeLorenz=gaugeConstraint;
 Scan[sourceAssignment,{"firstZ","secondZ","ricciBackground","vectorOperator"}];
 Print["GAUGE_VECTOR=STAGED"],
 1200,Print["POINTWISE_LORENZ=TIMEOUT"];Exit[124]];
TimeConstrained[
 ilObject["potential"];
 {inverseQ,potentialForce}={genericQ,force};
 Block[{scalarQ=inverseQ,sourceCov=potentialForce},
  ilObject["solvedSpatial"];ilObject["density28"];ilObject["pressure29"]];
 Block[{spatialVelocity=solvedSpatial},ilObject["velocity"]];
 Block[{density=density28,pressure=pressure29},ilObject["covVelocity"];ilObject["einsteinChange"];
  fluidStress=einsteinChange];
 ilObject["einsteinBackground"];fluidBackground=einsteinBackground;
 stressTR=traceReversedVariation[fluidStress,fluidBackground];
 wCov=grad[potential]-force;
 flux=enthalpy inverseQ.wCov;
 sources={freq enthalpy^2 potential/pg+freq enthalpy qtrace/2,-(grad[p]/.pressureRules).inverseQ.wCov};
 Print["CLOSURE=STAGED"],
 1200,Print["POINTWISE_CLOSURE=TIMEOUT"];Exit[124]];

prec=60;
backgroundHeads={gam,rot,ang,warp,mer};
jetOrders={{0,0},{1,0},{0,1},{2,0},{1,1},{0,2}};
(* Jets no output may use: their appearance fails the evaluation. *)
unused=ConstantArray[unusedJet,5];
headJets[head_,values_] := Thread[(Derivative[Sequence@@#][head][r,theta]&/@jetOrders)->values]/.
 Derivative[0,0][head][r,theta]->head[r,theta];
explicitJets[expression_,{r0_,theta0_}] := N[Table[D[expression,{r,o[[1]]},{theta,o[[2]]}],{o,jetOrders}]/.
 {r->r0,theta->theta0},prec];
caseValues[point_,mode_,lambda_,hj_,zj_,vj_] := Module[{r0,theta0,qc,omegaFluid,e0,p0,cs2,q,aaG,bbG,ccG,omG,
  explicit,rules,coordinateRules,evaluate,grassMetric,checks,quantities},
 {r0,theta0,qc,omegaFluid,{e0,p0,cs2}}=point;
 q=Table[taylor2[qc[[i]],{r0,theta0}]/.{x->r,y->theta},{i,4}];
 aaG=Exp[q[[1]]+q[[2]]];bbG=Exp[q[[1]]-q[[2]]]r^2 Sin[theta]^2;ccG=Exp[2 q[[3]]];omG=q[[4]];
 (* IL rational chart of the same metric and rigid flow (egal_il92_full_gr.wl:57-60). *)
 explicit={1/Sqrt[aaG-(omegaFluid-omG)^2 bbG],omegaFluid,(omegaFluid-omG)bbG,Sqrt[aaG bbG],ccG};
 rules=Join[Flatten[MapThread[headJets[#1,explicitJets[#2,{r0,theta0}]]&,{backgroundHeads,explicit}]],
  headJets[pres,Join[{p0},unused]],headJets[ener,Join[{e0},unused]],
  headJets[adiab,Join[{(e0+p0)cs2/p0},unused]],
  Flatten[Table[headJets[metric[k],hj[[k]]],{k,10}]],Flatten[Table[headJets[zeta[c],zj[[c]]],{c,4}]],
  headJets[pot,Join[vj,Take[unused,3]]]];
 coordinateRules={r->r0,theta->theta0,t->0,phi->0,omega->-I lambda,mm->mode};
 evaluate[expression_] := Module[{value=(expression/.pressureRules/.rules)/.coordinateRules},
  If[!FreeQ[value,Derivative] || !FreeQ[value,gam|rot|ang|warp|mer|pres|ener|adiab|pot|metric|zeta|t|phi|r|theta|omega|mm|unusedJet],
   Print["POINTWISE_EVALUATION=FAIL unresolved ",Short[value,3]];Exit[2]];N[value,prec]];
 grassMetric={{-aaG+omG^2 bbG,0,0,-omG bbG},{0,ccG,0,0},{0,0,r^2 ccG,0},{-omG bbG,0,0,bbG}};
 checks={Max[Abs[evaluate[g]-N[grassMetric/.{r->r0,theta->theta0},prec]]],Abs[evaluate[uc.u+1]],
  Max[Abs[evaluate[gaugeLorenz-vectorOperator]]],Max[Abs[evaluate[inverseQ.qInv-qMix]]]};
 quantities={evaluate[ricciChange[[Sequence@@#]]]&/@pairs,evaluate[lorenzC],
  evaluate[lorenzGradient[[Sequence@@#]]]&/@pairs,
  Flatten[Table[evaluate[covH[[Sequence@@pairs[[k]],c]]],{c,4},{k,10}]],evaluate[vectorOperator],
  Flatten[Transpose[evaluate[inverseQ]]],evaluate[force],evaluate[velocity],evaluate[flux],evaluate[sources],
  {evaluate[density28]},{evaluate[pressure29]},evaluate[stressTR[[Sequence@@#]]]&/@pairs,
  {evaluate[w.wc]},{evaluate[freq]}};
 {checks,quantities}];

If[section==="cases",
 refPath=FileNameJoin[{ParentDirectory[proofRoot],"tests","reference","qnm_pointwise.ref"}];
 lines={};seedLog={};reseedLog={};structuralZeros=0;worstCheck=0;
 Do[
  SeedRandom[pointSeed,Method->"MersenneTwister"];
  r0=RandomInteger[{48,96}]/64;mu0=RandomChoice[{-1,1}]RandomInteger[{16,48}]/64;
  qc=Table[dyadic[16],{4},{6}];qc[[4,1]]=RandomInteger[{2,6}]/64;
  omegaFluid=RandomInteger[{10,24}]/64;
  matter={RandomInteger[{16,48}]/64,RandomInteger[{2,12}]/64,RandomInteger[{8,32}]/64};
  point={r0,ArcCos[mu0],qc,omegaFluid,matter};
  Do[
   caseSeed=100 pointSeed+mode;
   While[True,
    SeedRandom[caseSeed,Method->"MersenneTwister"];
    lambda=cdyadic[32];
    hj=Table[cdyadic[32],{10},{6}];zj=Table[cdyadic[32],{4},{6}];vj=Table[cdyadic[32],{3}];
    If[Re[lambda]==0 || Im[lambda]==0,AppendTo[reseedLog,{caseSeed,"lambda on an axis"}];caseSeed+=1000;Continue[]];
    Print["CASE=",{pointSeed,mode,caseSeed}," BEGIN"];
    {checks,quantities}=TimeConstrained[caseValues[point,mode,lambda,hj,zj,vj],1200,
     Print["CASE=TIMEOUT"];Exit[124]];
    flat=Flatten[quantities];
    small=Select[Abs[flat],1*^-25<#<1*^-6&];
    If[small=!={},AppendTo[reseedLog,{caseSeed,"nonstructural entry below 1e-6: "<>ToString[N[Min[small],3]]}];
     caseSeed+=1000;Continue[]];
    Break[]];
   structuralZeros+=Count[Abs[flat],_?(#<=1*^-25&)];
   quantities=quantities/.v_?NumericQ/;Abs[v]<=1*^-25:>0;
   worstCheck=Max[worstCheck,Max[checks]];
   Print["CASE=",{pointSeed,mode,caseSeed}," CHECKS(metric map, normalisation, C[2 grad z]-L1 z, Q.M-q)=",
    N[checks,3]];
   If[Max[checks]>1*^-30,Print["POINTWISE_SELF_CHECK=FAIL"];Exit[1]];
   AppendTo[seedLog,{pointSeed,mode,caseSeed}];
   AppendTo[lines,StringRiffle[fmt/@Join[{r0,mu0},Flatten[Transpose[qc]],{omegaFluid,mode,Re[lambda],Im[lambda]},
    matter,reim[Flatten[hj]],reim[Flatten[zj]],reim[vj],
    reim[quantities[[1]]],reim[quantities[[2]]],reim[quantities[[3]]],reim[quantities[[4]]],
    reim[quantities[[5]]],reim[quantities[[6]]],reim[quantities[[7]]],reim[quantities[[8]]],
    reim[quantities[[9]]],reim[quantities[[10]]],reim[quantities[[11]]],reim[quantities[[12]]],
    reim[quantities[[13]]],Re[quantities[[14]]],reim[quantities[[15]]]]," "]];
   ClearSystemCache[],{mode,{0,2,3}}],
  {pointSeed,{1,2,3}}];
 layout=StringRiffle[{
  "# wolfram/egal_fullgr_pointwise.wl cases: wolfram_run.sh -m 4 wolfram/egal_fullgr_pointwise.wl cases; "<>
   $Version<>"; "<>DateString[{"Year","-","Month","-","Day"}],
  "# seeds {point, m, case} used: "<>ToString[seedLog,InputForm],
  "# reseeds {case seed, reason}: "<>ToString[reseedLog,InputForm]<>
   "; structural zeros (|value| <= 1e-25, written 0.0): "<>ToString[structuralZeros],
  "# r mu q(4,6) Omega m Re/Im(lambda) e p cs2 h(re/im,6,10) z(re/im,6,4) V(re/im,3) | dR(re/im,10)"<>
   " C(re/im,4) grad_(aC_b)(re/im,10) grad_c h_ab(re/im,10,4) L1z(re/im,4) Q^ab(re/im,4,4) F_a(re/im,4)"<>
   " delta u^a(re/im,4) HQ^abW_b(re/im,4) R30 terms(re/im,2) delta rho(re/im) delta p(re/im)"<>
   " delta(T-gT/2)(re/im,10) kappa^2 s(re/im); pairs tt tr tth tph rr rth rph thth thph phph;"<>
   " jets value d_r d_theta d_rr d_rtheta d_thetatheta; Fortran column-major order"},"\n"];
 writeBlock["cases",lines];
 Print["POINTWISE_SELF_CHECK_MAX=",N[worstCheck,3]," RESEEDS=",Length[reseedLog]," ZEROS=",structuralZeros];
 DeleteFile[cachePath];Print["POINTWISE_DONE=cases CACHE_DELETED"];Exit[0]];
