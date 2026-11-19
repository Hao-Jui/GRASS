(* Disposable evidence. From the root, use Formosa/developer/wolfram_run.sh
   -m 4 via /usr/bin/time -l. See records/qnm/fullgr_rotcoef.md. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
section=Last[$ScriptCommandLine];
Print["ROTCOEF_SECTION=",section," KERNEL_PID=",$ProcessID];
evidence=FileNameJoin[{DirectoryName[proofRoot],"records","qnm","fullgr_rotcoef_evidence"}];
scratch=FileNameJoin[{evidence,"scratch"}];
If[!DirectoryQ[scratch],CreateDirectory[scratch,CreateIntermediateDirectories->True]];
projectedPath=FileNameJoin[{scratch,"projected.mx"}];
reducedPath=FileNameJoin[{scratch,"radial.mx"}];
checkedPath=FileNameJoin[{scratch,"verified.mx"}];
exteriorPath=FileNameJoin[{scratch,"exterior.mx"}];
sourcePath=FileNameJoin[{proofRoot,"egal_six_field.wl"}];

polarSource=ReadList[FileNameJoin[{proofRoot,"egal_m0_general_omega.wl"}],HoldComplete[Expression]];
ilSource=ReadList[FileNameJoin[{proofRoot,"egal_il92_full_gr.wl"}],HoldComplete[Expression]];
einsteinSource=ReadList[FileNameJoin[{proofRoot,"egal_fullgr_einstein.wl"}],HoldComplete[Expression]];
sfSource=ReadList[FileNameJoin[{proofRoot,"verify_sf_velocity_discriminator.wls"}],HoldComplete[Expression]] /.
 HoldPattern[numeric[value_]]:>value;
referenceSource=ReadList[FileNameJoin[{proofRoot,"egal_fullgr_reference1d.wl"}],HoldComplete[Expression]];
(* Import the reference selector with its actual geometry inventory. *)
Do[
 If[MatchQ[held,HoldComplete[sourceExpressions=_;]],importing=True];
 If[!FreeQ[held,HoldPattern[sphericalSetup]],Break[]];
 If[TrueQ[importing],ReleaseHold[held]],
 {held,polarSource}];
Do[ReleaseHold[held],{held,Cases[referenceSource,
 definition:HoldPattern[SetDelayed[importAssignment[_,_],_]]:>HoldComplete[definition],Infinity]}];
Do[ReleaseHold[held],{held,Cases[einsteinSource,
 definition:HoldPattern[SetDelayed[ilObject[__],_]]:>HoldComplete[definition],Infinity]}];
If[Length[DownValues[sourceAssignment]]!=1 || Length[DownValues[importAssignment]]!=1,
 Print["ROTCOEF_IMPORT=FAIL"];Exit[2]];
AssociateTo[sourceSections,"derive_six_field_geometry"->
 Join[sourceSections["derive_six_field_geometry"],sfSource]];
gradientSource=First[Cases[sfSource,HoldPattern[Set[gradLogUt,right_]]:>
 HoldComplete[right],Infinity]]/.Power[utExpr,-1]->1;
Scan[importAssignment[ilSource,#]&,
 {HoldComplete[grad[value_]],HoldComplete[div[vector_]],HoldComplete[phiVector]}];

(* Retain only the tangent in a polynomial whose inverse metric is exact.
   The spectral frequency is held fixed during this operation. *)
spinJet[value_] := Expand[Coefficient[value,rotation,0]+rotation Coefficient[value,rotation,1]];
angularMoment[value_,mu_Integer] := Module[{rational,polynomial},
 rational=Together[TrigExpand[value]/.
    {Sin[theta]->sine,Cos[theta]->cosine,Cot[theta]->cosine/sine,
     Csc[theta]->1/sine,Sec[theta]->1/cosine,Tan[theta]->sine/cosine}];
 rational=Together[rational/.Power[sine,k_Integer?EvenQ]:>(1-cosine^2)^(k/2)];
 polynomial=Cancel[rational];
 If[polynomial===0,Return[0]];
 If[!FreeQ[polynomial,sine] || !PolynomialQ[polynomial,cosine],
  Print["ANGULAR_PROJECTION=FAIL m=",mu," ",Short[polynomial,3]];Exit[2]];
 Together[CoefficientList[polynomial,cosine].Table[If[EvenQ[k],2/(k+1),0],
  {k,0,Exponent[polynomial,cosine]}]]
];
(* Scalar, vector and trace-free tensor contractions use the unit sphere.
   The phi Fourier phases cancel between each row and its test. *)
polarProject[tensor_,vector_,scalar_,mu_Integer] := Module[
 {harmonic=Sin[theta]^2,gradient,hessian,unitInverse,sphere,tests,norms},
 gradient={D[harmonic,theta],-I mu harmonic};
 unitInverse=DiagonalMatrix[{1,Csc[theta]^2}];
 hessian={{D[harmonic,{theta,2}]+3harmonic,-I mu (D[harmonic,theta]-Cot[theta]harmonic)},
  {-I mu (D[harmonic,theta]-Cot[theta]harmonic),
   -mu^2 harmonic+Sin[theta]Cos[theta]D[harmonic,theta]+3 Sin[theta]^2 harmonic}};
 sphere=tensor[[3;;4,3;;4]];
 tests=Join[harmonic {tensor[[1,1]],tensor[[1,2]],tensor[[2,2]]},
  {(tensor[[1,3;;4]].unitInverse.gradient),(tensor[[2,3;;4]].unitInverse.gradient),
   harmonic Tr[unitInverse.sphere],Tr[unitInverse.hessian.unitInverse.sphere],
   vector[[2]] harmonic,vector[[3;;4]].unitInverse.gradient,scalar harmonic}];
 norms={1,1,1,6,6,1,12,1,6,1} 16/15;
 MapThread[If[#1===0,0,angularMoment[#1,mu]/#2]&,{tests,norms}]
];

(* Use the held metric, connection, Ricci and Einstein bodies in the areal
   chart. Its independent angular radius replaces the isotropic r^2 cc.
   Momentum is the held, verified Eq.19 before inversion, with A=0 and
   rigid rotation; the energy equation is the verified Eq.8. *)
projectedRows[mu_Integer,axial_:False] := Block[
 {gBackground,gInverse,gPerturbed,inversePerturbed,connectionSeries,
  connectionBackground,connectionVariation,ricciBackground,scalarBackground,
  einsteinBackground,raisedPerturbation,scalarChange,einsteinChange,
  ricciChange,ricciVariation,firstIndex,secondIndex,hPerturbation,
  coordinates={t,r,theta,phi},coords={t,r,theta,phi},bg,g,h,u,gg,rr,uc,qUp,
  qMix,qCov,qLow,freq,p,rho,enthalpy,pg,potential,AA,huu,qtrace,dh,
  dMetricVelocity,covH,metricVelocity,covMetricVelocity,covUCov,duCov,
  uCov,christoffel,acc,accUp,force,forceUp,spatialVelocity,velocity,
  density,pressure,pressure29,covVelocity,qInv,energy,phase,seed,displacement,
  harmonic,azimuth,axialVector,bgDragging,metricRows,fluidRows,energyRow},
 harmonic=Sin[theta]^2;
 azimuth=Exp[I(omega t+mu phi)];
 phase=azimuth;
 sourceAssignment["bg"];
 gBackground=(bg/.{aa->lapse[r]^2,bb->r^2 Sin[theta]^2,cc->1/rf[r],
   om->rotation drag[r]});
 gBackground[[3,3]]=r^2;
 sourceAssignment["gInverse"];
 gInverse=Map[spinJet,gInverse,{2}];
 gBackground=Map[spinJet,gBackground,{2}];
 seed=-r^2 harmonic DiagonalMatrix[{lapse[r]^2 ht[r],hr[r]/rf[r],r^2 kkf[r],
    r^2 Sin[theta]^2 kkf[r]}];
 seed[[1,2]]=seed[[2,1]]=-I omega r^3 hhf[r]harmonic;
 displacement={0,Sqrt[rf[r]] r wwf[r]harmonic,
  -vvf[r]D[harmonic,theta],-I mu vvf[r]harmonic/Sin[theta]^2};
 If[TrueQ[axial],
  harmonic=Sin[theta]^2 Cos[theta];
  axialVector={I mu harmonic/Sin[theta],-Sin[theta]D[harmonic,theta]};
  seed=ConstantArray[0,{4,4}];
  seed[[1,3;;4]]=seed[[3;;4,1]]=atf[r] axialVector;
  seed[[2,3;;4]]=seed[[3;;4,2]]=arf[r] axialVector;
  displacement=Join[{0,0},avf[r]DiagonalMatrix[{1,Csc[theta]^2}].axialVector]];
 hPerturbation=seed phase;
 Scan[sourceAssignment,{"gPerturbed","inversePerturbed","connectionSeries",
  "connectionBackground","connectionVariation"}];
 connectionBackground=Map[spinJet,connectionBackground,{3}];
 connectionVariation=Map[spinJet,connectionVariation,{3}];
 sourceAssignment["ricciBackground"];
 ricciBackground=Map[spinJet,ricciBackground,{2}];
 Scan[sourceAssignment,{"scalarBackground","einsteinBackground"}];
 ricciChange=ConstantArray[0,{4,4}];
 Do[{firstIndex,secondIndex}=pair;sourceAssignment["ricciVariation"];
  ricciChange[[firstIndex,secondIndex]]=ricciChange[[secondIndex,firstIndex]]=
   spinJet[ricciVariation] Exp[I mu phi],{pair,tensorPairs}];
 Scan[sourceAssignment,{"raisedPerturbation","scalarChange","einsteinChange"}];
 metricRows=Map[spinJet,einsteinChange/phase,{2}];
 g=gBackground;h=hPerturbation;christoffel=connectionBackground;
 gg=1/lapse[r];rr=rotation spin;
 u=gg {1,0,0,rr};uc=Map[spinJet,g.u];uCov=uc;
 qMix=Map[spinJet,IdentityMatrix[4]+Outer[Times,u,uc],{2}];
 qCov=Transpose[qMix];
 qUp=Map[spinJet,gInverse+Outer[Times,u,u],{2}];
 qLow=Map[spinJet,g+Outer[Times,uc,uc],{2}];
 freq=gg(omega+mu rr);
 p=pres1[r];rho=ener1[r];enthalpy=rho+p;pg=enthalpy cs1[r];AA={0,0,0,0};
 huu=spinJet[u.h.u];qtrace=spinJet[Tr[qUp.h]];
 (* X=-e^nu r^-2 Delta p. For a barotrope Eulerian delta e=delta p/c_s^2. *)
 potential=If[TrueQ[axial],0,(-r^2 xxf[r]harmonic/lapse[r]-
  displacement[[2]]D[p,r])phase/enthalpy];
 spatialVelocity=Map[spinJet,I freq qMix.displacement phase];
 velocity=Map[spinJet,spatialVelocity+u huu/2];
 duCov=Table[D[uc[[a]],coords[[b]]],{a,4},{b,4}];
 dh=Table[D[h[[a,b]],coords[[c]]],{a,4},{b,4},{c,4}];
 dMetricVelocity=Table[D[(h.u)[[b]],coords[[c]]],{c,4},{b,4}];
 Scan[sourceAssignment,{"covUCov","covH","metricVelocity","covMetricVelocity"}];
 covUCov=Map[spinJet,covUCov,{2}];
 acc=Map[spinJet,covUCov.u];accUp=Map[spinJet,gInverse.acc];
 Scan[importAssignment[ilSource,#]&,{HoldComplete[forceUp],HoldComplete[force],
  HoldComplete[qInv],HoldComplete[pressure29],HoldComplete[covVelocity]}];
 pressure=pressure29;density=pressure/cs1[r];
 ilObject["einsteinChange"];
 metricRows=Map[spinJet,metricRows-8 Pi einsteinChange/phase,{2}];
 importAssignment[ilSource,HoldComplete[energy]];
 fluidRows=Map[spinJet,(I qInv.spatialVelocity+qCov.grad[potential]-force)/phase];
 energyRow=spinJet[energy/phase];
 bgDragging=Together[spinJet[(einsteinBackground[[1,4]]-
  8 Pi (enthalpy uc[[1]]uc[[4]]+p g[[1,4]]))/Sin[theta]^2]];
 Print["PROJECTING m=",mu," AXIAL_INPUT=",axial];
 {polarProject[metricRows,fluidRows,energyRow,mu],bgDragging}
];

(* Keep all differential coefficients rational by integrating U=sqrt(f) W.
   These are identical DL variables in the interior, with a radial rescaling
   of the displacement. Background jets use the held TOV rate definitions. *)
Scan[importAssignment[polarSource,#]&,{HoldComplete[f],HoldComplete[np],
 HoldComplete[tovFirst],HoldComplete[elln],HoldComplete[h0expr],
 HoldComplete[vexpr],HoldComplete[rhs]}];
llBodies=DeleteDuplicates[Cases[polarSource,
 assignment:HoldPattern[Set[ll,_]]:>HoldComplete[assignment],Infinity]];
If[Length[llBodies]!=1,Print["IMPORT_LL=FAIL"];Exit[2]];
ReleaseHold[First[llBodies]];
state={h1f[r],kf[r],urf[r],xf[r]};
auxiliary={ht[r],hr[r],vvf[r]};
radialMap={hhf->h1f,kkf->kf,xxf->xf,wwf->Function[{x},urf[x]/Sqrt[1-2 m[x]/x]],
 rf->Function[{x},1-2 m[x]/x],pres1->p,ener1->en,cs1->cs};
baseMap={R->r,ell->2,s->I omega,nu->Function[{x},Log[lapse[x]]],
 wf->Function[{x},urf[x]/Sqrt[1-2 m[x]/x]]};
baseRules=Join[tovFirst/.R->r,{lapse'[r]->lapse[r](np/.R->r)}];
backgroundRules=Join[Thread[D[baseRules[[All,1]],{r,3}]->D[baseRules[[All,2]],{r,3}]],
 Thread[D[baseRules[[All,1]],{r,2}]->D[baseRules[[All,2]],{r,2}]],
 Thread[D[baseRules[[All,1]],r]->D[baseRules[[All,2]],r]],baseRules];
radialSimplify[value_] := Factor[Cancel[value //. backgroundRules]];

vacuumFluid={p->Function[{x},0],en->Function[{x},0],cs->Function[{x},1],
 urf->Function[{x},0],xf->Function[{x},0],vvf->Function[{x},0]};

radialReduction[raw_List,vacuum_:False] := Module[
 {rows,staticRows,tangentRows,known,zerothAux,zerothRates,staticJets,source,
  chosen,unknowns,weights,forcing,solutions,angles,nState=Length[state],nAux=Length[auxiliary],
  fluidMap=If[vacuum,vacuumFluid,{}]},
 chosen=If[vacuum,{2,3,4,5,7},{2,3,4,5,7,8,9,10}];
 rows=radialSimplify /@ ((raw/.radialMap)/.fluidMap);
 staticRows=Coefficient[#,rotation,0]& /@ rows;
 tangentRows=Coefficient[#,rotation,1]& /@ rows;
 zerothAux=radialSimplify /@ ((Take[{h0expr,h0expr,vexpr},nAux]/.baseMap)/.fluidMap);
 zerothRates=(Take[rhs,nState]/.baseMap)/.fluidMap;
 If[!vacuum,zerothRates[[3]]=Sqrt[f/.R->r] zerothRates[[3]]+
  (D[f/.R->r,r]/(2(f/.R->r))) urf[r]];
 zerothRates=radialSimplify /@ zerothRates;
 known=Join[Thread[auxiliary->zerothAux],Thread[D[state,r]->zerothRates]];
 staticJets=Join[Thread[D[auxiliary,{r,2}]->((D[zerothAux,{r,2}]/.
    Thread[D[state,{r,2}]->D[zerothRates,r]])/.known)],
  Thread[D[auxiliary,r]->(D[zerothAux,r]/.known)],
  Thread[D[state,{r,2}]->(D[zerothRates,r]/.known)],known];
 exact["DL_STATIC_ROWS",radialSimplify /@ (staticRows/.staticJets)];
 source=radialSimplify /@ (tangentRows/.staticJets);
 unknowns=Join[D[state,r],auxiliary,D[Take[auxiliary,2],r]];
 weights=Table[radialSimplify[Coefficient[staticRows[[i]],jet]],{i,chosen},{jet,unknowns}];
 angles=radialSimplify /@ (Coefficient[D[staticRows[[7]],r],#]& /@ unknowns);
 weights=Append[weights,angles];
 forcing=Append[source[[chosen]],radialSimplify[D[source[[7]],r]/.known]];
 Print["STATIC_PIVOT_PATTERN=",Map[Boole[#=!=0]&,weights,{2}]];
 solutions=radialSimplify /@ LinearSolve[weights,-forcing];
 If[!VectorQ[solutions]||Length[solutions]!=Length[unknowns],Print["RADIAL_REDUCTION=REFUSE"];Exit[2]];
 exact["C1_SELECTED_TANGENT_ROWS",radialSimplify /@ (weights.solutions+forcing)];
 <|"baseRates"->zerothRates,"baseAux"->zerothAux,"tangentRates"->Take[solutions,nState],
  "tangentAux"->solutions[[nState+1;;nState+nAux]],"tangentAuxPrime"->Take[solutions,-2],
  "rawStatic"->staticRows,"source"->source|>
];

(* The tangent of a radial jet includes the change of the base trajectory.
   The generated vacuum/stellar rates keep the dragging jets explicit, so
   a later no-drag mutation can actually set every dragging jet to zero. *)
verifyRadialTangent[reduced_Association,mu_Integer] := Module[
 {baseRates=reduced["baseRates"],baseAux=reduced["baseAux"],
  staticRows=reduced["rawStatic"],tangentRates,tangentAux,tangentAuxPrime,
  total,baseFlow,applyHartle,secondRates,auxPrimeCheck,secondAux,firstAux,nState=Length[state],
  perturbationJets,residual,row,delta},
 applyHartle[value_]:=radialSimplify[value //. hartleRules];
 tangentRates=applyHartle /@ reduced["tangentRates"];
 tangentAux=applyHartle /@ reduced["tangentAux"];
 tangentAuxPrime=applyHartle /@ reduced["tangentAuxPrime"];
 baseFlow=Thread[D[state,r]->baseRates];
 total[value_]:=applyHartle[D[value,r]/.baseFlow];
 firstAux=MapThread[applyHartle[total[#1]+#2]&,{
  tangentAux,Table[D[component,state[[k]]],{component,baseAux},{k,nState}].tangentRates}];
 auxPrimeCheck=applyHartle /@ (Take[firstAux,2]-tangentAuxPrime);
 exact["C1_AUXILIARY_RADIAL_JETS_m="<>ToString[mu],auxPrimeCheck];
 secondRates=MapThread[applyHartle[total[#1]+#2]&,{
  tangentRates,Table[D[component,state[[k]]],{component,baseRates},{k,nState}].tangentRates}];
 secondAux=MapThread[applyHartle[total[#1]+#2]&,{
  firstAux,Table[D[component,state[[k]]],{component,total /@ baseAux},{k,nState}].tangentRates}];
 perturbationJets=Join[Thread[D[state,r]->tangentRates],Thread[D[state,{r,2}]->secondRates],
  Thread[auxiliary->tangentAux],Thread[D[auxiliary,r]->firstAux],Thread[D[auxiliary,{r,2}]->secondAux]];
 (* The static projected operator is homogeneous linear. Differentiate it
    with respect to each non-free field jet and apply the tangent jet. *)
 Do[
  Print["C1_FULL_ROW_BEGIN m=",mu," row=",row];
  residual=staticRows[[row]];
  delta=Total[(Coefficient[residual,#[[1]]] #[[2]])& /@ perturbationJets];
  exact["C1_HELD_ROW_m="<>ToString[mu]<>"_"<>ToString[row],
   applyHartle[reduced["source"][[row]]+delta]],{row,Length[staticRows]}];
];

(* J/M^2 = inertia (M Omega), and the vacuum solve uses M=1. The two
   fixed master rows are the held reference's surface transformation. *)
vacuumPhaseMatrix[raw_List,mu_Integer] := Block[
 {state=Take[state,2],auxiliary=Take[auxiliary,2],hartleRules,
  backgroundRules=DeleteCases[backgroundRules/.vacuumFluid,HoldPattern[Rule[0,_]]],
  vacuumBackground,matrixBase,matrixTangent,fv,bv,map,vacuumRows,sphericalMatrix,rotationMatrix,tail},
 hartleRules={drag''[r]->-4 drag'[r]/r,drag'''[r]->20 drag'[r]/r^2,
  drag''''[r]->-120 drag'[r]/r^3};
 vacuumRows=radialReduction[Take[raw,7],True];
 verifyRadialTangent[vacuumRows,mu];
 fv=1-2/r;bv=(2r^2-6r-3)/((r-2)(2r+3));
 map={r^4 {-fv,1}/(2r+3),fv r^2 {1,0}};
 map[[2]]-=fv bv map[[1]]/r;
 vacuumBackground={m->Function[{x},1],lapse->Function[{x},Sqrt[1-2/x]],
  drag->Function[{x},2 inertia/x^3]};
 matrixBase=Table[D[component,field],{component,vacuumRows["baseRates"]},{field,state}]/.vacuumBackground;
 matrixTangent=Table[D[component,field],{component,vacuumRows["tangentRates"]},{field,state}]/.vacuumBackground;
 sphericalMatrix=Map[Factor,(D[map,r]+map.matrixBase).Inverse[map],{2}];
 exact["C1_EXTERIOR_ZERILLI_m="<>ToString[mu],
  sphericalMatrix-{{0,1/fv},{(zerilli-omega^2)/fv,0}}];
 rotationMatrix=Map[Factor,map.matrixTangent.Inverse[map],{2}];
 tail=Map[Limit[#,r->Infinity]&,r rotationMatrix,{2}];
 Print["VACUUM_TAIL_m=",mu," ",InputForm[tail]];
 (* The 1/r matrix can move eigenvectors. Its diagonal in the outgoing and
    incoming eigenspaces must vanish to leave both phase exponents intact. *)
 exact["C1_ASYMPTOTIC_PHASE_m="<>ToString[mu],Table[
  {sign I omega,1}.tail.{1,sign I omega},{sign,{-1,1}}]];
 rotationMatrix
];

(* Load the held asymptotic recurrence setup, but no reference dispatcher. *)
seriesSource=ReadList["/Users/horay/ptmp/Celephais/wolfram/egal_otpsi_chandrasekhar_20261027.wls",HoldComplete[Expression]];
zerilli=Block[{f,r,lam,potential},importAssignment[seriesSource,HoldComplete[f]];
 importAssignment[seriesSource,HoldComplete[potential]];potential/.lam->2];

tensorPairs=Flatten[Table[{a,b},{a,4},{b,a,4}],1];
ClearSystemCache[];
TimeConstrained[
 Switch[section,
  "project",
  plusRows=projectedRows[2];
  minusRows=projectedRows[-2];
  axialStatic=projectedRows[2,True][[1]]/.rotation->0;
  exact["AXIAL_3_TO_POLAR_2_STATIC_BLOCK",axialStatic];
  DumpSave[projectedPath,{plusRows,minusRows}];
  Print["PROJECT_STAGE_BYTES=",FileByteCount[projectedPath]],
  "reduce",
  If[!FileExistsQ[projectedPath],Print["PROJECT_STAGE=MISSING"];Exit[2]];
  Get[projectedPath];
  Print["RADIAL_REDUCTION_BEGIN m=2"];
  reducedPlus=radialReduction[plusRows[[1]]];
  Print["RADIAL_REDUCTION_BEGIN m=-2"];
  reducedMinus=radialReduction[minusRows[[1]]];
  DumpSave[reducedPath,{reducedPlus,reducedMinus}];
  Print["RADIAL_STAGE_BYTES=",FileByteCount[reducedPath]],
  "verify-rows",
  If[!FileExistsQ[reducedPath],Print["RADIAL_STAGE=MISSING"];Exit[2]];
  Get[projectedPath];Get[reducedPath];
  dragRate=drag''[r]/.First[Solve[
   radialSimplify[Coefficient[plusRows[[2]]/.radialMap,rotation,1]]==0,drag''[r]]];
  logJ=-4 Pi r (en[r]+p[r])/(1-2 m[r]/r);
  exact["C1_BACKGROUND_DRAGGING",radialSimplify[dragRate+(4/r+logJ) drag'[r]-
   (4/r) logJ (spin-drag[r])]];
  hartleRules={drag''''[r]->radialSimplify[D[dragRate,{r,2}]],
   drag'''[r]->radialSimplify[D[dragRate,r]],drag''[r]->dragRate};
  verifyRadialTangent[reducedPlus,2];
  verifyRadialTangent[reducedMinus,-2];
  DumpSave[checkedPath,{dragRate,hartleRules}];
  Print["C1=PASS"],
  "exterior-symbolic",
  If[!FileExistsQ[checkedPath],Print["C1_INTERIOR_STAGE=MISSING"];Exit[2]];
  Get[projectedPath];
  Print["C1_VACUUM_BEGIN m=2"];
  vacuumPlus=vacuumPhaseMatrix[plusRows[[1]],2];
  Print["C1_VACUUM_BEGIN m=-2"];
  vacuumMinus=vacuumPhaseMatrix[minusRows[[1]],-2];
  DumpSave[exteriorPath,{vacuumPlus,vacuumMinus}];
  Print["C1_VACUUM=PASS"],
  "static-discriminator",
  Get[projectedPath];
  staticCheck=Coefficient[#,rotation,0]& /@ (plusRows[[1]]/.radialMap);
  showRows=Simplify /@ staticCheck[[{1,9,10}]];
  Print["STATIC_RAW_TT_X_EULER_ENERGY=",InputForm[
   {Coefficient[showRows[[1]],xf[r]],showRows[[2]],Coefficient[showRows[[3]],xf[r]]}]];
  Print["DL_H0_V=",InputForm[{h0expr,vexpr}/.baseMap]],
  _,Print["ROTCOEF_SECTION=UNKNOWN ",section];Exit[2]
 ],
 If[section==="project",600,1200],Print["ROTCOEF_SECTION=TIMEOUT ",section];Exit[124]];
ClearSystemCache[];
Print["ROTCOEF_SECTION=COMPLETE ",section];
Exit[0];
