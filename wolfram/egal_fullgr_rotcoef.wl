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

(* Dimensionless form of the held surface transformation (Z, dZ/dr-star).
   The second row includes the held logarithmic derivative numerator. *)
masterMap[rad_] := Module[{fv=1-2/rad,bv,first},
 bv=(2rad^2-6rad-3)/((rad-2)(2rad+3));
 first=rad^4 {-fv,1}/(2rad+3);
 {first,fv rad^2 {1,0}-fv bv first/rad}
];

(* J/M^2 = inertia (M Omega), and the vacuum solve uses M=1. *)
vacuumPhaseMatrix[raw_List,mu_Integer] := Block[
 {state=Take[state,2],auxiliary=Take[auxiliary,2],hartleRules,
  backgroundRules=DeleteCases[backgroundRules/.vacuumFluid,HoldPattern[Rule[0,_]]],
  vacuumBackground,matrixBase,matrixTangent,fv,map,vacuumRows,sphericalMatrix,rotationMatrix,tail},
 hartleRules={drag''[r]->-4 drag'[r]/r,drag'''[r]->20 drag'[r]/r^2,
  drag''''[r]->-120 drag'[r]/r^3};
 vacuumRows=radialReduction[Take[raw,7],True];
 verifyRadialTangent[vacuumRows,mu];
 fv=1-2/r;map=masterMap[r];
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

(* Newtonian C2 uses the independent Lane–Emden density and the coupled
   Euler–Poisson eigenproblem. x = r sqrt(2 Pi/K), a = omega^2/(4 Pi rho_c).
   U = delta h + delta Phi; xi_r proportional to U', xi_h to U/x. *)
newtonianMode[wp_Integer,goal_Integer,cut_] := Module[
 {inner=N[10^-5,wp],outer=N[Pi-cut,wp],profile,shoot,objective,sol,initial,u,x,a,
  solution,surface,root,amp,trial,displacements,products,integrals},
 profile[x_]=Sin[x]/x;
 shoot[frequency_?NumericQ] := Module[{a0=N[frequency,wp]},
  initial=Transpose[Function[pair,With[{first=pair[[1]],second=pair[[2]]},
   With[{b=(2 first/3-a0(first-second))/14,c=(first-second)/14},
    {first inner^2+b inner^4,2 first inner+4 b inner^3,
     second inner^2+c inner^4,2 second inner+4 c inner^3}]]]/@{{1,0},{0,1}}];
  trial[x_?NumericQ,values_List]:=With[{pair=Partition[values,2],den=profile[x]},Flatten[{
   pair[[2]],-(2/x+profile'[x]/den)pair[[2]]+6 pair[[1]]/x^2-a0(pair[[1]]-pair[[3]])/den,
   pair[[4]],-2 pair[[4]]/x+6 pair[[3]]/x^2+pair[[1]]-pair[[3]]}]];
  sol=NDSolveValue[{u'[x]==trial[x,u[x]],u[inner]==Flatten[initial]},u,{x,inner,outer},
   WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,MaxSteps->100000,
   Method->{"ExplicitRungeKutta","DifferenceOrder"->9}];
  If[!MatchQ[sol,_InterpolatingFunction] || sol["Domain"][[1,2]]!=outer,
   Print["C2_NEWTONIAN_DOMAIN=FAIL"];Exit[2]];
  surface=With[{pair=Partition[sol[outer],2]},
   {profile'[outer]pair[[2]]+a0(pair[[1]]-pair[[3]]),pair[[4]]+3 pair[[3]]/outer}];
  {Det[surface],sol,surface}];
 objective[frequency_?NumericQ]:=First[shoot[frequency]];
 root=a/.FindRoot[objective[a]==0,{a,N[15/100,wp],N[17/100,wp]},
   WorkingPrecision->wp,AccuracyGoal->goal-3,PrecisionGoal->goal-3,MaxIterations->20,Method->"Secant"];
 {trial,solution,surface}=shoot[root];
 If[!TrueQ[0<root<1 && Abs[trial]<10^(-goal+3)],Print["C2_NEWTONIAN_ROOT=FAIL ",trial];Exit[1]];
 amp={1,-surface[[2,1]]/surface[[2,2]]};
 displacements[x_?NumericQ] := With[{pair=Partition[solution[x],2].amp},{pair[[2]],pair[[1]]/x}];
 products[x_?NumericQ,component_] := With[{d=displacements[x]},x^2 profile[x] If[component==1,
   2 d[[1]]d[[2]]+d[[2]]^2,d[[1]]^2+6 d[[2]]^2]];
 integrals=Table[NIntegrate[products[x,index],{x,inner,outer},WorkingPrecision->wp,
   AccuracyGoal->goal-4,PrecisionGoal->goal-4],{index,2}];
 Print["C2_NEWTONIAN a=",InputForm[N[root,16]]," LEDOUX=",InputForm[N[Divide@@integrals,16]],
  " MATCH=",InputForm[N[trial,6]]," SURFACE=",InputForm[N[surface.amp,6]]];
 <|"a"->root,"C"->Divide@@integrals|>
];

(* Only existing body inputs are replaced. The 8-state held DL IVP is
   reused with the values and the two directional derivatives packed as
   columns, and its numerical method options remain the source defaults. *)
numericImports[] := (
 Scan[importAssignment[referenceSource,#]&,{HoldComplete[densityUnit],HoldComplete[solarToCode],
  HoldComplete[energy[h_]],HoldComplete[pressure[h_]],HoldComplete[sound[h_]],
  HoldComplete[tovRates],HoldComplete[centreExpression],
  HoldComplete[show[name_,value_]],HoldComplete[solveRoot[function_,guess_,wp_Integer]],
  HoldComplete[numberString[value_]],HoldComplete[readRoot[mode_String,configuration_String:"fine_b"]],
  HoldComplete[seriesOrder],HoldComplete[numericRecurrence]}];
 importAssignment[referenceSource/.HoldPattern[Set[starInterpolation,All]]:>All,
  HoldComplete[starInterpolation]];
 (* The held TOV body fixes e_c by a literal. Redirect that single input. *)
 importAssignment[referenceSource/.HoldPattern[Set[ec,2*10^15 densityUnit]] :>
    Set[ec,centralDensity densityUnit],HoldComplete[starBackground[wp_Integer,goal_Integer]]];
 rootFile=FileNameJoin[{DirectoryName[evidence],"fullgr_reference1d_evidence","roots.tsv"}];
 Scan[importAssignment[seriesSource,#]&,{HoldComplete[assert[name_,test_]],HoldComplete[formalA]}];
 Scan[importAssignment[referenceSource,#]&,{HoldComplete[outgoingCoefficients[w_?NumericQ,order_Integer]],
   HoldComplete[outgoingData[w_?NumericQ,r_?NumericQ,n_Integer]]}];
 (* The original data polynomial and recurrence have the same local x. *)
 checks=0;
 heldInterior=Cases[referenceSource,assignment:HoldPattern[Set[sol,
   NDSolveValue[{y'[r]==rate[r,y[r]],y[begin]==initial},__]]] :> HoldComplete[assignment],Infinity];
 If[Length[heldInterior]!=1 || Length[numericRecurrence]!=1,
  Print["NUMERIC_IMPORT=FAIL IRV_OR_RECURRENCE"];Exit[2]];
);

draggingBackground[bg_Association,wp_Integer,goal_Integer] := Module[
 {ms,hs,radius,start,jLog,sol,scale,coefficient,b,r,eta},
 {ms,hs}=bg["solution"];radius=bg["R"];start=Part[ms["Domain"],1,1];
 coefficient=8 Pi(bg["ec"]+bg["pc"])/5;
 jLog[x_?NumericQ]:=With[{eta=hs[x]},-4 Pi x (energy[eta]+pressure[eta])/(1-2 ms[x]/x)];
 sol=NDSolveValue[{b''[r]==-(4/r+jLog[r])b'[r]-4/r jLog[r]b[r],
  b[start]==1+coefficient start^2,b'[start]==2 coefficient start},b,{r,start,radius},
  WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,MaxSteps->100000,
  MaxStepFraction->1/500,InterpolationOrder->All,Method->{"ExplicitRungeKutta","DifferenceOrder"->9}];
 assert["HARTLE_SOLVE_DOMAIN",MatchQ[sol,_InterpolatingFunction]&&sol["Domain"][[1,2]]==radius];
 scale=sol[radius]+radius sol'[radius]/3;
 assert["HARTLE_NORMALISATION",scale>1 && sol'[radius]>0];
 <|"solution"->sol,"scale"->scale,"I"->radius^4 sol'[radius]/(6 scale)|>
];

stellarMatrices[reduced_Association,optimise_:True] := Module[{a0,a1,parameters,rename,body,optimised,template},
 parameters={rad,mas,prs,ene,css,lap,dg,dgp,dgpp,dgppp,cssp,omega};
 rename=Thread[{r,m[r],p[r],en[r],cs[r],lapse[r],drag[r],drag'[r],drag''[r],drag'''[r],cs'[r],omega}->parameters];
 {a0,a1}=Table[Table[D[component,field],{component,reduced[key]},{field,state}],
  {key,{"baseRates","tangentRates"}}];
 If[!FreeQ[{a0,a1}/.rename,Derivative],Print["NUMERIC_BACKGROUND_JETS=FAIL"];Exit[2]];
 body={a0,D[a0,omega],a1/.spin->1}/.rename;
 (* Same exact optimiser and held extraction as the Celephais tangent
    evaluator. Bind its inputs once for repeated IVP evaluations. *)
 optimised=If[optimise,With[{vars=parameters},ReleaseHold[
   Replace[Experimental`OptimizeExpression[body],Experimental`OptimizedExpression[expression_] :>
    HoldComplete[template[vars,expression]]] /. template->Function]],
  Function[Evaluate[parameters],Evaluate[body]]];
 If[Head[optimised]=!=Function,Print["NUMERIC_MATRIX_OPTIMISER=FAIL"];Exit[2]];
 {Function[Evaluate[parameters],Evaluate[First[body]]],optimised}
];

tangentInterior[w_?NumericQ,bg_Association,dragging_Association,matrices_List,
 config_List,activeDrag_:True,derivatives_:True] := Block[
 {rate,begin,end,initial,sol,r,y,wp=config[[2]],goal=config[[3]],ms,hs,radius,mass,
  rotated,normalisation,parameters,frequency,base,baseFrequency,baseRotation,
  a0,aw,a1,mats,pivot={1,4},boundary={1,3},data,terms,progress,progressStart,
  shortProbe=interiorProbe==="short",startupProbe=interiorProbe==="startup",
  guard=If[IntegerQ[interiorEvaluationGuard],interiorEvaluationGuard,0],matrixInput,ivpEnd},
 {ms,hs}=bg["solution"];radius=bg["R"];mass=bg["M"];frequency=w/mass;
 rotated=dragging["solution"];normalisation=dragging["scale"];
 begin=radius config[[5]];end=If[shortProbe,2 begin,radius(1-config[[4]])];
 assert["INTERIOR_DOMAIN_INPUT",begin>=ms["Domain"][[1,1]] && begin<end && end<radius];
 parameters[x_?NumericQ]:=Module[{e0=hs[x],j,d,dp,dpp,dppp,mu,muP,pr,er,css0,np0,he,jp},
  mu=ms[x];pr=pressure[e0];er=energy[e0];css0=sound[e0];he=er+pr;
  muP=4 Pi x^2 er;np0=(mu+4 Pi x^3 pr)/(x(x-2mu));
  If[activeDrag && derivatives,
   d=1-rotated[x]/normalisation;dp=-rotated'[x]/normalisation;
   j=-4 Pi x^2 he/(x-2mu);
   jp=j(2/x-np0(1+1/css0)-(1-2muP)/(x-2mu));
   dpp=-(4/x+j)dp+4/x j(1-d);
   dppp=(4/x^2-jp)dp-(4/x+j)dpp+4(jp/x-j/x^2)(1-d)-4 j dp/x,
   d=dp=dpp=dppp=0];
  {x,mu,pr,er,css0,Exp[bg["nus"]-e0],d,dp,dpp,dppp,-np0 Exp[-e0],frequency}];
 matrixInput[x_?NumericQ]:=If[guard==0,parameters[x],
  SetPrecision[parameters[SetPrecision[x,wp+guard]],wp+guard]];
 base=N[centreExpression/.{ec->bg["ec"],pc->bg["pc"],nuc->bg["nuc"],om->frequency},wp];
 If[derivatives,
  baseFrequency=N[(D[centreExpression,om]/. {ec->bg["ec"],pc->bg["pc"],nuc->bg["nuc"],
    om->frequency})/mass,wp];
  mats=Apply[Last[matrices],matrixInput[begin]];
  baseRotation=ConstantArray[0,{4,2}];
  baseRotation[[pivot]]=LinearSolve[mats[[1,boundary,pivot]],-(mats[[3]].base)[[boundary]]/mass];
  Print["CENTRE_UNSCALED_RATE_CHECK=",InputForm[N[Norm[begin(mats[[1]].baseRotation+
    mats[[3]].base/mass),Infinity],6]]];
  initial=Flatten[Join[base,baseFrequency,baseRotation,2]];
  rate[rad_?NumericQ,values_List]:=Module[{input=matrixInput[rad],pair=Partition[values,6],baseColumns},
   {a0,aw,a1}=Apply[Last[matrices],input];baseColumns=pair[[All,1;;2]];
   Flatten[a0.pair+Join[ConstantArray[0,{4,2}],aw.baseColumns/mass,a1.baseColumns/mass,2]]],
  initial=Flatten[base];
  rate[rad_?NumericQ,values_List]:=Flatten[(Apply[First[matrices],parameters[rad]]).Partition[values,2]]];
 progress=Join[{11 begin/10,2 begin,5 begin},
  radius {10^-5,10^-4,10^-3,1/100,1/10,1/2,9/10,99/100,999/1000,9999/10000}];
 progressStart=AbsoluteTime[];
 ReleaseHold[(First[heldInterior]/.HoldPattern[MaxStepFraction->1/400] :>
   (MaxStepFraction->If[shortProbe,1,config[[7]]])) /.
  HoldPattern[NDSolveValue[{equations___},variable_,range_,options___]] :>
   NDSolveValue[If[startupProbe,{equations,WhenEvent[r==2 begin,"StopIntegration"]},{equations}],
    variable,range,options,
    StartingStepSize->If[IntegerQ[interiorInitialDivisor],begin/interiorInitialDivisor,Automatic],
    StepMonitor :> If[derivatives && progress=!={} && r>=First[progress],
    Print["INTERIOR_PROGRESS r/R=",N[r/radius,6]," s=",N[AbsoluteTime[]-progressStart,6]];
    progress=Drop[progress,1]]]];
 ivpEnd=If[startupProbe,2 begin,end];
 If[shortProbe || startupProbe,
  Print["CENTRE_PROBE_DOMAIN=",InputForm[If[MatchQ[sol,_InterpolatingFunction],sol["Domain"],None]]]];
 assert[If[shortProbe || startupProbe,"INTERIOR_PROBE_REACHED_END","INTERIOR_REACHED_SURFACE"],
  MatchQ[sol,_InterpolatingFunction]&&Abs[sol["Domain"][[1,2]]-ivpEnd]<10^-goal];
 If[shortProbe || startupProbe,Return[sol[ivpEnd]]];
 data=Partition[sol[end],If[derivatives,6,2]];
 (* X=0 selects one combination of the two regular columns. Differentiate
    the combination, then use the held surface Zerilli map on each column. *)
 assert["SURFACE_PRESSURE_PIVOT",TrueQ[Abs[data[[4,2]]]>0]];
 terms=If[derivatives,Table[data[[All,i]]-data[[All,i+1]] data[[4,1]]/data[[4,2]]-
   If[i==1,0,data[[All,2]] (data[[4,i]]-data[[4,i+1]] data[[4,1]]/data[[4,2]])/data[[4,2]]],
   {i,{1,3,5}}],{data[[All,1]]-data[[All,2]] data[[4,1]]/data[[4,2]]}];
 {end/mass,terms}
];

riccatiRates[x_?NumericQ,w_?NumericQ,values_List,spinMatrix_] := Module[
 {fv=1-2/x,log=First[values],base=(zerilli/.r->x)-w^2},
 If[Length[values]==1,Return[{(base-log^2)/fv}]];
 {(base-log^2)/fv,(-2 w-2 log values[[2]])/fv,
  -2 log values[[3]]/fv+spinMatrix[[2,1]]+(spinMatrix[[2,2]]-spinMatrix[[1,1]])log-
   spinMatrix[[1,2]]log^2}
];

(* Evolve the inward-stable logarithmic derivative and its tangents. The
   same exact Zerilli series sets the scalar far datum. At finite far
   radius the two tangent data need only polynomial accuracy because
   their homogeneous solution is damped toward the star on the ray. *)
tangentExterior[w_?NumericQ,rs_?NumericQ,matrix_,inertiaValue_,config_List,
 sign_Integer,derivatives_:True] := Module[
 {wp=config[[2]],goal=config[[3]],direction,far,padding,initial,data,farRadius,sol,rate,t,y,firstSpin},
 direction=N[Exp[-I sign config[[1]]],wp];
 far=N[config[[6]]/Abs[w],wp];farRadius=rs+direction far;
 padding=Max[1,(rs-2)/8];
 data=outgoingData[sign w,farRadius,40];
 initial={-I sign w+(1-2/farRadius) data[[2]]/data[[1]]};
 If[derivatives,initial=Join[initial,{-I sign,0}]];
 firstSpin=Function[{x},Evaluate[matrix/.{r->x,omega->w,inertia->inertiaValue}]];
 rate[t_?NumericQ,values_List]:=With[{x=rs+direction t},
  direction riccatiRates[x,w,values,If[derivatives,firstSpin[x],None]]];
 sol=NDSolveValue[{y'[t]==rate[t,y[t]],y[far]==initial},y,{t,-padding,far},
  WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,MaxSteps->100000,
  MaxStepFraction->config[[7]],InterpolationOrder->All,Method->{"ExplicitRungeKutta","DifferenceOrder"->9}];
 Print["CONTOUR_DOMAIN=",Head[sol]," ",InputForm[If[MatchQ[sol,_InterpolatingFunction],sol["Domain"],Short[sol,2]]]];
 assert["EXTERIOR_REACHED_MATCH",MatchQ[sol,_InterpolatingFunction] && sol["Domain"][[1,1]]<=0 &&
  sol["Domain"][[1,2]]>=far];
 sol[0]
];

frequencyMatch[w_?NumericQ,bg_Association,dragging_Association,matrices_List,
 vacuum_,config_List,sign_Integer,activeDrag_:True,derivatives_:True,checkpoint_:None] := Module[
 {outside,rs,columns,master,log,answer,start,normalisedInertia,interior,stored,path,key,
  conjugate=False},
 start=AbsoluteTime[];
 If[ListQ[checkpoint],
  {path,key}=Take[checkpoint,2];conjugate=Length[checkpoint]==3 && TrueQ[checkpoint[[3]]];
  key=ToString[Join[key,{If[conjugate,Conjugate[w],w],bg["M"],bg["R"],config[[{2,3,4,5,7}]],
   activeDrag,derivatives}],InputForm];
  If[FileExistsQ[path],stored=Get[path]],stored=None];
 If[AssociationQ[stored] && SameQ[stored["inputs"],key],
  interior=stored["interior"];
  If[conjugate,interior[[2]]=Map[Conjugate,interior[[2]],{2}]];
  Print["REUSED_INTERIOR_CHECKPOINT=",FileNameTake[path]," CONJUGATE=",conjugate],
  interior=tangentInterior[w,bg,dragging,matrices,config,activeDrag,derivatives];
  If[ListQ[checkpoint] && !conjugate,Put[<|"inputs"->key,"interior"->interior|>,path]]];
 {rs,columns}=interior;
 Print["INTERIOR_SECONDS=",N[AbsoluteTime[]-start,5]];start=AbsoluteTime[];
 normalisedInertia=If[activeDrag,dragging["I"]/bg["M"]^3,0];
 outside=tangentExterior[w,rs,vacuum,normalisedInertia,config,sign,derivatives];
 Print["EXTERIOR_SECONDS=",N[AbsoluteTime[]-start,5]];
 master=(masterMap[rs].Take[#,2]& /@ columns);
 log=master[[1,2]]/master[[1,1]];
 answer=Join[{log},((#[[2]]-log #[[1]])/master[[1,1]]& /@ Rest[master])]-outside;
 Print["MATCH wM=",InputForm[N[w,18]]," JETS=",InputForm[N[answer,13]]];
 answer
];

runCoefficient[mode_String,density_,mu_Integer,config_List,referenceName_String:"fine_b",rootOnly_:False] := Block[
 {centralDensity=density,bg,dragging,matrices,vacuum,ref,guess,root,freq,jet,ci,sign=1,
  activeDrag=mode=!="no-drag",wp=config[[2]],goal=config[[3]],compactness,answer,point,rootStage,
  interiorStage,reduced,conjugateInterior},
 If[!And@@(FileExistsQ /@ {checkedPath,reducedPath,exteriorPath}),
  Print["C1_STAGES=MISSING"];Exit[2]];
 Get[reducedPath];Get[exteriorPath];numericImports[];
 bg=starBackground[wp+12,goal+8];
 assert["REQUESTED_CENTRAL_DENSITY",Abs[bg["ec"]/(density densityUnit)-1]<10^-wp];
 dragging=If[activeDrag && !rootOnly,draggingBackground[bg,wp+10,goal+6],
  <|"solution"->None,"scale"->1,"I"->0|>];
 reduced=If[mu==2,reducedPlus,reducedMinus];
 matrices=stellarMatrices[reduced];
 vacuum=If[mu==2,vacuumPlus,vacuumMinus];
 compactness=bg["M"]/bg["R"];
 show["STAR_DENSITY_M_R_I",{density,bg["M"]solarToCode,bg["R"]solarToCode,dragging["I"]}];
 If[mode==="weak",
  Get[FileNameJoin[{scratch,"newton.mx"}]];
  ref=-mu(1-newtonResult["C"]);
  guess=bg["M"] Sqrt[4 Pi newtonResult["a"]((-1+Sqrt[1+400 bg["ec"]])/200)];
  freq[point_?NumericQ]:=First[frequencyMatch[point,bg,dragging,matrices,vacuum,config,1,True,False]];
  rootStage=FileNameJoin[{scratch,"weak-"<>StringTake[section,-2]<>"-root.wl"}];
  If[FileExistsQ[rootStage],
   root=Get[rootStage];assert["REUSED_WEAK_ROOT",NumericQ[root] && Re[root]>0 && Im[root]>0];
   (* A held root specifies the frequency argument of this IVP. Working
      precision applies to the evaluation at that fixed argument. *)
   root=SetPrecision[root,wp],
   root=solveRoot[freq,guess(1+I compactness^(5/2)),wp];Put[root,rootStage]];
  If[rootOnly,Return[root]],
  root=readRoot["f",referenceName];
  If[mode==="incoming",sign=-1;root=Conjugate[root]]];
 If[StringQ[interiorProbe],Return[tangentInterior[N[root,wp],bg,dragging,matrices,config]]];
 (* On the real stellar interval, these exact expressions commute with
    conjugation. This includes their derivatives in w and real spin. *)
 conjugateInterior=mode==="incoming" && FreeQ[
  {reduced["baseRates"],reduced["tangentRates"],centreExpression},
  _Complex | _Real | Power[Except[E],exponent_ /; !IntegerQ[exponent]]];
 If[mode==="incoming",Print["C5_STELLAR_REAL_FORM=",conjugateInterior]];
 interiorStage=If[mode==="outgoing" || conjugateInterior,
  {FileNameJoin[{scratch,"interior-"<>ToString[mu]<>"-"<>StringDrop[referenceName,-2]<>".wl"}],
   {density,mu},conjugateInterior},None];
 jet=frequencyMatch[N[root,wp],bg,dragging,matrices,vacuum,config,sign,activeDrag,True,interiorStage];
 assert["MATCH_SIMPLE_ROOT",VectorQ[jet,NumericQ] && Length[jet]==3 && Abs[jet[[2]]]>0 &&
  TrueQ[Abs[jet[[1]]/jet[[2]]]/Abs[root]<10^-7]];
 ci=-jet[[3]]/jet[[2]];
 answer=<|"mode"->mode,"m"->mu,"ec"->density,"M/R"->compactness,"w"->root,"jets"->jet,
  "c"->ci,"Ceff"->1+ci/mu|>;
 show["ROTATION_COEFFICIENT",ci];
 If[mode==="weak",answer=Join[answer,<|"newton"->ref,"gap"->Abs[ci-ref],"bar"->5compactness|>];
  show["C2_DENSITY_C_COMPACTNESS_GAP_BAR",{density,ci,compactness,Abs[ci-ref],5compactness}]];
 answer
];

weakConfig={Pi/4,34,15,10^-6,10^-6,46,1/350};
targetConfigs=<|"base_a"->{Pi/4,34,14,10^-6,10^-6,42,1/350},
 "base_b"->{Pi/3,34,14,10^-6,10^-6,42,1/350},
 "fine_a"->{Pi/4,40,17,10^-7,10^-7,48,1/500},
 "fine_b"->{Pi/3,40,17,10^-7,10^-7,48,1/500}|>;

(* The held Schwarzschild Frobenius polynomial seeds the horizon. Only
   the forced Laurent recurrence for the rotation tangent is new. J/M^2
   has unit derivative here, so this yields d(M omega)/d(J/M^2). *)
leaverImports={HoldComplete[bhPublished[2,0]],HoldComplete[leaverWorkingDigits[depth_]],
 HoldComplete[kerrRadialCoefficients[j_,w_,eigen_,m_,a_,spin_:-2]],
 HoldComplete[kerrAngularCoefficients[j_,c_,eigen_,m_,spin_:-2]],
 HoldComplete[kerrFiniteQ[x_]],HoldComplete[kerrSpinQ[a_]],HoldComplete[kerrModeQ[l_,m_,n_]],
 HoldComplete[kerrFraction[coefficients_,inv_]],
 HoldComplete[LeaverKerrRadialFraction[w_?NumericQ,eigen_?NumericQ,m_Integer,a_?NumericQ,inv_Integer,depth_Integer]],
 HoldComplete[LeaverKerrAngularFraction[w_?NumericQ,eigen_?NumericQ,l_Integer,m_Integer,a_?NumericQ,depth_Integer]],
 HoldComplete[kerrSolve[l_,m_,n_,a_,rd_,ad_,digits_,seed_]]};
blackHoleAnchor[] := Module[
 {leaverSource,reference,wp=40,goal=20,config,seed,spinStep=1/100000,roots,w0,heldHorizon,
  horizonAmplitude,horizonDatum,w,horizonPoly,zeta,fh,l0,forcing,linear,
  poleOrder,degree=18,shift=10^-3,rs=N[7/2,40],matrix,normal,seriesJ,seriesQ,coefs,k,j,
  initial,rhsAt,values,sol,inner,outer,jet,rotationDerivative,difference,defect,start,
  radialDepth=256,angularDepth=64,digits},
 numericImports[];
 leaverSource=ReadList["/Users/horay/ptmp/Celephais/wolfram/egal_bh_leaver.wl",HoldComplete[Expression]];
 If[TrueQ[diagnoseLeaver],leaverSource=leaverSource/.HoldPattern[Quiet[check_Check]] :> check];
 Scan[importAssignment[leaverSource,#]&,leaverImports];
 Get[exteriorPath];
 start=AbsoluteTime[];
 seed={bhPublished[2,0],4};
 digits=If[TrueQ[diagnoseLeaver],128,leaverWorkingDigits[radialDepth]];
 If[TrueQ[diagnoseLeaver],Print["C3_SEED_AND_FRACTIONS=",InputForm[{seed,
  LeaverKerrRadialFraction[N[seed[[1]],digits],4,-2,0,0,radialDepth],
  LeaverKerrAngularFraction[N[seed[[1]],digits],4,2,-2,0,angularDepth]}]]];
 reference=kerrSolve[2,-2,0,0,radialDepth,angularDepth,digits,seed];
 If[!VectorQ[reference,NumericQ],Print["C3_LEAVER_ZERO=UNREACHABLE"];Return[$Failed]];
 roots=kerrSolve[2,-2,0,#,radialDepth,angularDepth,digits,reference]& /@ {spinStep,-spinStep};
 If[!MatrixQ[roots,NumericQ],Print["C3_LEAVER_SPIN=UNREACHABLE"];Return[$Failed]];
 w0=N[Conjugate[reference[[1]]],wp+12];
 difference=Conjugate[(Subtract@@roots[[All,1]])/(2 spinStep)];
 Print["C3_LEAVER_SECONDS=",N[AbsoluteTime[]-start,6]];
 (* The held final logarithmic-derivative output is replaced by its
    already-computed amplitude polynomial; the recurrence is unchanged. *)
 importAssignment[referenceSource,HoldComplete[horizonPolynomial]];
 heldHorizon=Cases[referenceSource,
  HoldPattern[SetDelayed[horizonLog[args___],Module[locals_,CompoundExpression[steps___,result_]]]] :>
   HoldComplete[SetDelayed[horizonAmplitude[args],Module[locals,CompoundExpression[steps,pol]]]],Infinity];
 (* The recurrence's pol and x are its original symbols. Match them before
    this Module substitutes its own numerical variables. *)
 If[Length[heldHorizon]!=1,Print["C3_HORIZON_IMPORT=UNREACHABLE"];Return[$Failed]];
 ReleaseHold[First[heldHorizon]];
 fh=1-2/(2+zeta);
 horizonDatum[point_?NumericQ]:=Module[{amplitude=horizonAmplitude[point,2+shift,degree+5]},
  amplitude=amplitude/.x->zeta;
  I point+(fh D[amplitude,zeta]/amplitude/.zeta->shift)];
 horizonPoly=horizonAmplitude[w0,2+shift,degree+5]/.x->zeta;
 l0=I w0+fh D[horizonPoly,zeta]/horizonPoly;
 matrix=vacuumPlus/.{r->zeta+2,omega->w0,inertia->1};
 poleOrder=Max[1,Max[Function[entry,With[{fraction=Together[entry]},
  If[entry===0,0,Exponent[Denominator[fraction],zeta,Min]-Exponent[Numerator[fraction],zeta,Min]]]] /@ Flatten[matrix]]];
 forcing=matrix[[2,1]]+(matrix[[2,2]]-matrix[[1,1]])l0-matrix[[1,2]] l0^2;
 linear=-2 l0/fh;
 seriesJ=Normal[Series[Cancel[zeta linear],{zeta,0,degree+poleOrder}]];
 seriesQ=Normal[Series[Cancel[zeta^poleOrder forcing],{zeta,0,degree+poleOrder-1}]];
 Do[coefs[k]=(Coefficient[seriesQ,zeta,k+poleOrder-1]+
   Sum[Coefficient[seriesJ,zeta,j] coefs[k-j],{j,1,k+poleOrder-1}])/(k-Coefficient[seriesJ,zeta,0]),
   {k,1-poleOrder,degree}];
 initial=N[{horizonDatum[w0],(horizonDatum[w0+10^-12]-horizonDatum[w0-10^-12])/(2 10^-12),
   Sum[coefs[k] shift^k,{k,1-poleOrder,degree}]},wp];
 Print["C3_HORIZON_POLE_ORDER=",poleOrder," INITIAL=",InputForm[N[initial,12]]];
 assert["C3_HORIZON_INITIAL",VectorQ[initial,NumericQ]];
 normal=Function[{point},Evaluate[vacuumPlus/.{r->point,omega->w0,inertia->1}]];
 rhsAt[point_?NumericQ,jetValues_List]:=riccatiRates[point,w0,jetValues,normal[point]];
 sol=NDSolveValue[{values'[w]==rhsAt[w,values[w]],values[2+shift]==initial},values,{w,2+shift,rs},
  WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,MaxSteps->100000,
  MaxStepFraction->1/500,Method->{"ExplicitRungeKutta","DifferenceOrder"->9}];
 assert["C3_HORIZON_DOMAIN",MatchQ[sol,_InterpolatingFunction]&&sol["Domain"][[1,2]]==rs];
 inner=sol[rs];config={Pi/3,wp,goal,0,0,48,1/500};
 outer=tangentExterior[w0,rs,vacuumPlus,1,config,1];
 jet=inner-outer;
 assert["C3_SCHWARZSCHILD_ROOT",Abs[jet[[1]]]<10^-12 && Abs[jet[[2]]]>0];
 rotationDerivative=-jet[[3]]/jet[[2]];
 defect=Abs[rotationDerivative-difference]/Abs[difference];
 Print["C3_VALUES=",InputForm[N[{w0,rotationDerivative,difference,defect},18]],
  " MISMATCH=",InputForm[N[jet[[1]],8]]];
 If[!TrueQ[defect<=10^-4],Print["C3=FAIL"],Print["C3=PASS"]];
 <|"root"->w0,"derivative"->rotationDerivative,"leaver"->difference,"relative"->defect|>
];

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
  "newtonian",
  If[!FileExistsQ[exteriorPath],Print["C1_VACUUM_STAGE=MISSING"];Exit[2]];
  newtonResult=newtonianMode[26,13,10^-7];
  DumpSave[FileNameJoin[{scratch,"newton.mx"}],{newtonResult}],
  "weak-14"|"weak-13"|"weak-12",
  weakDensity=2 10^ToExpression[StringTake[section,-2]];
  If[!FileExistsQ[FileNameJoin[{scratch,"newton.mx"}]],Print["C2_NEWTONIAN_STAGE=MISSING"];Exit[2]];
  measured=Block[{interiorInitialDivisor=If[section==="weak-14",Automatic,100]},
   runCoefficient["weak",weakDensity,2,weakConfig]];
  Put[measured,FileNameJoin[{scratch,section<>".wl"}]],
  "weak-root-13"|"weak-root-12",
  weakDensity=2 10^ToExpression[StringTake[section,-2]];
  If[!FileExistsQ[FileNameJoin[{scratch,"newton.mx"}]],Print["C2_NEWTONIAN_STAGE=MISSING"];Exit[2]];
  Print["WEAK_ROOT_CHECKPOINT=",InputForm[runCoefficient["weak",weakDensity,2,weakConfig,"fine_b",True]]],
  "weak-centre-13",
  Block[{interiorProbe="short",interiorEvaluationGuard=12},runCoefficient["weak",2 10^13,2,weakConfig]],
  "weak-start-13",
  Block[{interiorProbe="startup",interiorInitialDivisor=100},runCoefficient["weak",2 10^13,2,weakConfig]],
  "exterior-domain",
  numericImports[];Get[exteriorPath];
  tangentExterior[N[(1/80)(1+I/1500),34],N[19,34],vacuumPlus,0,weakConfig,1,False],
  "matrix-runtime",
  numericImports[];Get[reducedPath];
  matrixEvaluators=Last/@(stellarMatrices[reducedPlus,#]& /@ {False,True});
  matrixSamples={{10^-5,10^-17,1/100000,1/4000,1/20,9/10,1/50,10^-6,1/100,10^-7,-10^-8,1/10+I/1000},
   {5,1/25,1/100000,1/10000,1/50,9/10,3/100,-1/100,-1/1000,1/10000,-1/1000,1/10+I/1000},
   {11,1/10,10^-16,10^-9,10^-6,9/10,1/100,-1/1000,1/10000,-1/100000,-1/1000,1/10+I/1000}};
  matrixPairs=Table[Apply[evaluator,point],{point,matrixSamples},{evaluator,matrixEvaluators}];
  gaps=(Subtract@@#)& /@ matrixPairs;
  mismatches=Position[Map[Together[#]===0&,gaps,{4}],False,{4}];
  If[mismatches=!={},firstMismatch=First[mismatches];Print["NUMERIC_MATRIX_MISMATCH=",firstMismatch,
    " OLD_NEW=",Short[Extract[matrixPairs,Join[{First[firstMismatch],#},Rest[firstMismatch]]]& /@ {1,2},3],
    " HEADS=",Head /@ Flatten[Extract[gaps,firstMismatch]]]];
  assert["NUMERIC_MATRIX_EXACT_SAMPLES",mismatches==={} && ArrayDepth[gaps]==4];
  matrixSamples=N[matrixSamples,40];
  matrixSeconds=Table[First[AbsoluteTiming[Do[Apply[evaluator,point],{30},{point,matrixSamples}]]],
   {evaluator,matrixEvaluators}];
  Print["NUMERIC_MATRIX_SECONDS=",InputForm[matrixSeconds]," SPEEDUP=",Divide@@matrixSeconds],
  "weak-report",
  weakResults=Get[FileNameJoin[{scratch,"weak-"<>ToString[#]<>".wl"}]]& /@ {14,13,12};
  If[!VectorQ[weakResults,AssociationQ],Print["C2_STAGES=MISSING"];Exit[2]];
  weakGaps=Lookup[weakResults,"gap"];
  Print["C2_GAPS=",InputForm[N[weakGaps,15]]," LAST_BAR=",InputForm[N[Last[weakResults]["bar"],15]]];
  If[!TrueQ[Greater@@weakGaps && Last[weakGaps]<=Last[weakResults]["bar"]],
   Print["C2=FAIL ONE NEWTONIAN RERUN"];Exit[1]];
  Print["C2=PASS"],
  "C3",
  bhAnchorResult=blackHoleAnchor[];
  If[AssociationQ[bhAnchorResult],Put[bhAnchorResult,FileNameJoin[{scratch,"C3.wl"}]],Print["C3=SKIP"]],
  "C3-leaver-diagnostic",
  Block[{diagnoseLeaver=True},blackHoleAnchor[]],
  "newtonian-rerun",
  newtonRerun=newtonianMode[32,16,10^-8];
  Put[newtonRerun,FileNameJoin[{scratch,"newton-rerun.wl"}]],
  "C4-plus-base_a"|"C4-plus-base_b"|"C4-plus-fine_a"|"C4-plus-fine_b"|
    "C4-minus-base_a"|"C4-minus-base_b"|"C4-minus-fine_a"|"C4-minus-fine_b",
  {checkRun,azimuthRun,setting}=StringSplit[section,"-"];
  measured=runCoefficient["outgoing",2 10^15,If[azimuthRun==="plus",2,-2],targetConfigs[setting],setting];
  Put[measured,FileNameJoin[{scratch,section<>".wl"}]],
  "C4-report",
  coefficients=Table[Lookup[Table[Get[FileNameJoin[{scratch,"C4-"<>azimuthRun<>"-"<>setting<>".wl"}]],
    {setting,Keys[targetConfigs]}],"c"],{azimuthRun,{"plus","minus"}}];
  If[Dimensions[coefficients]=!={2,4}||!MatrixQ[coefficients,NumericQ],Print["C4_STAGES=MISSING"];Exit[2]];
  canonical=coefficients[[All,-1]];
  absoluteSpreads=Max[Abs[Subtract@@#]& /@ Subsets[#,{2}]]& /@ coefficients;
  relativeSpreads=absoluteSpreads/Abs[canonical];
  mirrorDefect=Max[Abs[Total[coefficients]/coefficients[[1]]]];
  componentSpreads=Function[group,Map[Max[#]-Min[#]&,{Re[group],Im[group]}]] /@ coefficients;
  Print["C4_COEFFICIENTS=",InputForm[N[coefficients,19]]];
  Print["C4_RELATIVE_SPREADS=",InputForm[N[relativeSpreads,10]],
   " MIRROR_RELATIVE_DEFECT=",InputForm[N[mirrorDefect,10]],
   " COMPONENT_SPREADS=",InputForm[N[componentSpreads,10]]];
  If[!TrueQ[Max[relativeSpreads]<=10^-6 && mirrorDefect<=10^-8],Print["C4=FAIL"];Exit[1]];
  summary=<|"c"->canonical,"S"->Re[Subtract@@canonical],"Ceff"->1+canonical/{2,-2},
   "absoluteSpreads"->absoluteSpreads,"relativeSpreads"->relativeSpreads,"mirror"->mirrorDefect|>;
  Put[summary,FileNameJoin[{scratch,"C4-report.wl"}]];
  Print["C4_SUMMARY=",InputForm[N[summary,18]]];Print["C4=PASS"],
  "C5-no-drag"|"C5-incoming",
  variant=StringDrop[section,3];
  measured=runCoefficient[variant,2 10^15,2,targetConfigs["fine_b"]];
  Put[measured,FileNameJoin[{scratch,section<>".wl"}]],
  "C5-report",
  summary=Get[FileNameJoin[{scratch,"C4-report.wl"}]];
  variants=Lookup[Table[Get[FileNameJoin[{scratch,"C5-"<>variant<>".wl"}]],
    {variant,{"no-drag","incoming"}}],"c"];
  If[!AssociationQ[summary] || Length[variants]!=2 || !VectorQ[variants,NumericQ],
   Print["C5_STAGES=MISSING"];Exit[2]];
  variantChanges=Abs[variants-First[summary["c"]]];
  variantBar=100 First[summary["absoluteSpreads"]];
  Print["C5_VALUES=",InputForm[N[variants,18]]," ABS_CHANGES=",InputForm[N[variantChanges,10]],
   " BAR=",InputForm[N[variantBar,10]]];
  If[TrueQ[Min[variantChanges]>variantBar],Print["C5=PASS"],Print["C5=FAIL"];Exit[1]],
  "static-discriminator",
  Get[projectedPath];
  staticCheck=Coefficient[#,rotation,0]& /@ (plusRows[[1]]/.radialMap);
  showRows=Simplify /@ staticCheck[[{1,9,10}]];
  Print["STATIC_RAW_TT_X_EULER_ENERGY=",InputForm[
   {Coefficient[showRows[[1]],xf[r]],showRows[[2]],Coefficient[showRows[[3]],xf[r]]}]];
  Print["DL_H0_V=",InputForm[{h0expr,vexpr}/.baseMap]],
  _,Print["ROTCOEF_SECTION=UNKNOWN ",section];Exit[2]
 ],
 If[section==="project",600,1200],
 If[section==="C3",Print["C3=SKIP TIMEOUT"],Print["ROTCOEF_SECTION=TIMEOUT ",section];Exit[124]]];
ClearSystemCache[];
Print["ROTCOEF_SECTION=COMPLETE ",section];
Exit[0];
