(* DISPOSABLE evidence tooling. Run from the repository root through
   /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
   wolfram/egal_fullgr_reference1d.wl <section>. See the accompanying record. *)
$HistoryLength = 0;
ClearAll["Global`*"];
section = Last[$ScriptCommandLine];
Print["SECTION=", section, " KERNEL_PID=", $ProcessID];
started = AbsoluteTime[];
root = DirectoryName[DirectoryName[$InputFileName]];
evidence = FileNameJoin[{root, "records", "qnm", "fullgr_reference1d_evidence"}];
If[!DirectoryQ[evidence], CreateDirectory[evidence]];
polarSource = ReadList[FileNameJoin[{root,"wolfram","egal_m0_general_omega.wl"}],HoldComplete[Expression]];
(* Bootstrap the existing importer once, then adapt only its source ownership.
   No other script's top-level code is executed. *)
importerBody=Cases[polarSource,assignment:HoldPattern[SetDelayed[sourceAssignment[_],_]]:>
 HoldComplete[assignment],Infinity];
If[Length[importerBody]!=1,Print["IMPORT_BOOTSTRAP=FAIL"];Exit[2]];
ReleaseHold[First[importerBody]];
importAssignment[source_, target_HoldComplete] := Block[
 {sourceSections=<|"derive_six_field_geometry"->source|>},
 sourceAssignment[StringTake[ToString[target,InputForm],{14,-2}]]];
zeros=<||>; counterterms=<||>;
importAssignment[polarSource,HoldComplete[exact[name_String,expression_]]];
(* ll has three identical assignments in distinct source sections. Select the
   identical held body once; a changed sibling would make this import fail. *)
llBodies=DeleteDuplicates[Cases[polarSource,
 assignment:HoldPattern[Set[ll,_]]:>HoldComplete[assignment],Infinity]];
checkLL=Length[llBodies]===1;
If[!checkLL,Print["IMPORT_LL=FAIL"];Exit[2]];
ReleaseHold[First[llBodies]];
show[name_, value_] := Print[name,"=",InputForm[N[value,25]]];

(* Import the exact mathematical route; only replace its inputs. *)
Do[importAssignment[polarSource,target],{target,{
 HoldComplete[f],HoldComplete[np],HoldComplete[tovFirst],HoldComplete[tov],
 HoldComplete[elln],HoldComplete[h0expr],HoldComplete[vexpr],HoldComplete[rhs]}}];
variables={h1f[R],kf[R],wf[R],xf[R]};
polarRows=rhs/.tov;
polarMatrix=Table[Coefficient[Expand[polarRows[[i]]],variables[[j]]],{i,4},{j,4}];

(* Dimensionless exterior radius r/M and frequency omega M. *)
seriesSource=ReadList["/Users/horay/ptmp/Celephais/wolfram/egal_otpsi_chandrasekhar_20261027.wls",HoldComplete[Expression]];
{exteriorF,exteriorPotential}=Block[{f,r,lam,potential},
 importAssignment[seriesSource,HoldComplete[f]];
 importAssignment[seriesSource,HoldComplete[potential]];{f,potential/.lam->2}];
ff=Function[{r},Evaluate[exteriorF]];
vz=Function[{r},Evaluate[exteriorPotential]];
checks=0;importAssignment[seriesSource,HoldComplete[assert[name_,test_]]];
seriesOrder=40;
importAssignment[seriesSource,HoldComplete[formalA]];
importAssignment[seriesSource,HoldComplete[seriesPolynomial]];
(* Only its polynomial is imported: numeric recurrence avoids exponential
   expression growth from the source's all-symbolic eight-term loop. *)
numericRecurrence=Cases[seriesSource,loop:HoldPattern[Do[_,{n,1,nmax}]]:>HoldComplete[loop],Infinity];
If[Length[numericRecurrence]!=1,Print["IMPORT_NUMERIC_RECURRENCE=FAIL"];Exit[2]];
outgoingCoefficients[w_?NumericQ,order_Integer] := Block[
 {lambda=2,sigma=-w,nmax=order,ac,get,pa,pb,pc,known,n,j,k},
 If[order<1||order>seriesOrder||TrueQ[w==0],Return[$Failed]];
 Do[importAssignment[seriesSource,target],{target,{HoldComplete[ac[0]],HoldComplete[get[k_]],
  HoldComplete[pa],HoldComplete[pb],HoldComplete[pc]}}];
 ReleaseHold[First[numericRecurrence]];Table[ac[k],{k,0,order}]];
outgoingData[w_?NumericQ,r_?NumericQ,n_Integer] := Module[{a=outgoingCoefficients[w,n],pol,av,ap},
 pol=formalA/.aa->Function[{j},If[j<=n,a[[j+1]],0]];
 av=pol/.x->1/r;
 ap=-(D[pol,x]/.x->1/r)/r^2;
 {av,ap}];

(* Factored outgoing amplitude, stable inward on r=rs+t exp(-i theta).
   No nearest existing contour integrator; source polynomial above is reused. *)
exterior[w_?NumericQ,rs_?NumericQ,theta_,wp_Integer,goal_Integer,
 length_,order_Integer,sign_:1] := Module[{ww=N[sign w,wp+20],d=N[Exp[-I theta],wp+20],
  start=N[rs,wp+20],far=N[length,wp+20],data,sol,a,t,r},
 r=start+d t;data=outgoingData[ww,start+d far,order];
 sol=NDSolveValue[{a''[t]==d^2 vz[r]/ff[r]^2 a[t]-
   d (2/(r^2 ff[r])-2 I ww/ff[r]) a'[t],
   a[far]==data[[1]],a'[far]==d data[[2]]},a,{t,-1,far},
   WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,
   MaxSteps->100000,MaxStepFraction->1/200,
   InterpolationOrder->All,Method->{"ExplicitRungeKutta","DifferenceOrder"->9}];
 Print["EXTERIOR_DOMAIN=",InputForm[sol["Domain"]]];
 assert["EXTERIOR_REACHED_MATCH",sol["Domain"][[1,1]]<=0&&sol["Domain"][[1,2]]>=far];
 <|"solution"->sol,"direction"->d,"start"->start,"frequency"->ww,
   "logderivative"->(-I ww+ff[start] sol'[0]/(d sol[0]))|>];

(* Existing Schwarzschild continued fraction, imported without alteration. *)
leaverSource=ReadList["/Users/horay/ptmp/Celephais/wolfram/egal_bh_leaver.wl",HoldComplete[Expression]];
Do[importAssignment[leaverSource,target],{target,{
 HoldComplete[bhAlpha[j_,rho_]],HoldComplete[bhBeta[j_,rho_,ell_]],
 HoldComplete[bhGamma[j_,rho_]],HoldComplete[LeaverFraction[w_?NumericQ,ell_Integer,inv_Integer,depth_Integer]],
 HoldComplete[bhPublished[2,0]],HoldComplete[leaverWorkingDigits[depth_]],
 HoldComplete[leaverSolve[ell_,n_,depth_]]}}];

(* Independent horizon series for Z=exp(+i w rstar) B(r-2), normalised B(0)=1.
   Multiply the exact factored Zerilli equation by r^3(2r+3)^2/f. *)
horizonPolynomial=Expand[r^2(r-2)(2r+3)^2 D[bb[r-2],{r,2}]+
 (2r(2r+3)^2+2 I wh r^3(2r+3)^2)D[bb[r-2],r]-
 2(12r^3+12r^2+18r+9)bb[r-2]];
horizonLog[w_?NumericQ,at_,order_Integer] := Module[{rules={cc[0]->1},pol,rec,k},
 pol=horizonPolynomial/.{bb->Function[{y},Sum[cc[j]y^j,{j,0,order}]],r->x+2,wh->w};
 Do[rec=Coefficient[Expand[pol],x,k-1]/.rules;
  AppendTo[rules,cc[k]->(- (rec/.cc[k]->0)/Coefficient[rec,cc[k]])],{k,order}];
 pol=Sum[cc[j]x^j,{j,0,order}]/.rules;
 I w+ff[at](D[pol,x]/pol/.x->at-2)];

(* Analytic cold N=1 star. Solar geometric density conversion is the EOS
   generator's exact decimal, not a newly chosen solar-mass constant. *)
densityUnit=161930347/10^26;
ccgs=29979245800;gcgs=667408/10^13;
codeTime=Sqrt[10^-15/gcgs];solarTime=Sqrt[densityUnit/gcgs];
solarToCode=Sqrt[densityUnit/10^-15];
energy[h_]=(Exp[2h]-1)/400;
pressure[h_]=(Exp[h]-1)^2/400;
sound[h_]=1-Exp[-h];
starInterpolation=Automatic;
tovRates=Function[{rr,mm,eta},Evaluate[({m'[R],-np}/.tovFirst)/.
 {en[R]->energy[eta],p[R]->pressure[eta],m[R]->mm,R->rr}]];
starBackground[wp_Integer,goal_Integer] := Module[{ec=2*10^15 densityUnit,
 pc,hc,rmin=N[10^-7,wp],sol,ms,hs,radius,mass,ns,r},
 pc=100((-1+Sqrt[1+400ec])/200)^2;hc=Log[1+200Sqrt[pc/100]];
 If[section==="crosscheck",
  precisions=Precision/@{rmin,N[4 Pi ec rmin^3/3,wp],N[hc-2 Pi(ec/3+pc)rmin^2,wp]};
  show["R3_TOV_BOUNDARY_PRECISIONS",precisions];
  assert["R3_TOV_GUARD_PRECISION",Min[precisions]>goal+5]];
 sol=NDSolveValue[{ms'[r]==tovRates[r,ms[r],hs[r]][[1]],
  hs'[r]==tovRates[r,ms[r],hs[r]][[2]],
  ms[rmin]==N[4 Pi ec rmin^3/3,wp],
  hs[rmin]==N[hc-2 Pi(ec/3+pc)rmin^2,wp],
  WhenEvent[hs[r]==0,"StopIntegration"]},{ms,hs},{r,rmin,20},
  WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,
  MaxStepFraction->1/1000,MaxSteps->100000,InterpolationOrder->starInterpolation,
  Method->{"ExplicitRungeKutta","DifferenceOrder"->9}];
 radius=sol[[1]]["Domain"][[1,2]];mass=sol[[1]][radius];ns=Log[1-2mass/radius]/2;
 <|"solution"->sol,"R"->radius,"M"->mass,"hc"->N[hc,wp],
  "ec"->N[ec,wp],"pc"->N[pc,wp],"nuc"->(ns-hc),"nus"->ns|>];

matrixExpression=polarMatrix/.{en[R]->ee,p[R]->pp,m[R]->mm,nu[R]->nn,cs[R]->cc,s->I om,ell->2,R->rr};
matrixLeavesBefore=LeafCount[matrixExpression];
matrixExpression=Map[Factor,matrixExpression,{2}];
Print["MATRIX_LEAVES_BEFORE_AFTER=",{matrixLeavesBefore,LeafCount[matrixExpression]}];
matrix=Function[{rr,mm,pp,ee,cc,nn,om},Evaluate[matrixExpression]];
(* Two regular centre amplitudes (W,K)=(1,0),(0,1); the 1/r matrix below
   checks the formula, rather than assuming the centre cancellation. *)
centreExpression=Transpose[({(4 #[[2]]+16 Pi(ec+pc)#[[1]])/6,#[[2]],#[[1]],
 (ec+pc)Exp[nuc]((4 Pi(ec+3pc)/3-om^2 Exp[-2nuc]/2)#[[1]]+#[[2]]/2)}&)/@{{1,0},{0,1}}];

interior[w_?NumericQ,bg_Association,wp_Integer,goal_Integer,cut_,centre_] := Module[
 {radius=bg["R"],mass=bg["M"],ms=bg["solution"][[1]],hs=bg["solution"][[2]],
  begin,end,initial,rate,sol,u,r,y,combo,f,b,z,nu0=bg["nuc"],freq=w/bg["M"]},
 begin=radius centre;end=radius(1-cut);
 assert["BACKGROUND_COVERS_INTERIOR",begin>=Max[ms["Domain"][[1,1]],hs["Domain"][[1,1]]]&&
  end<=Min[ms["Domain"][[1,2]],hs["Domain"][[1,2]]]];
 initial=Flatten[centreExpression/.{ec->bg["ec"],pc->bg["pc"],nuc->nu0,om->freq}];
 If[section==="crosscheck",
  precisions=Precision/@Join[{w,freq,begin,end},initial];
  show["R3_INTERIOR_INPUT_PRECISIONS",precisions];
  assert["R3_INTERIOR_GUARD_PRECISION",Min[precisions]>goal+5]];
 rate[rad_?NumericQ,v_]:=Module[{eta=hs[rad]},Flatten[
   matrix[rad,ms[rad],pressure[eta],energy[eta],sound[eta],bg["nus"]-eta,freq].Partition[v,2]]];
 sol=NDSolveValue[{y'[r]==rate[r,y[r]],y[begin]==initial},y,{r,begin,end},
  WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,
  MaxSteps->100000,MaxStepFraction->1/400,InterpolationOrder->All,
  Method->{"ExplicitRungeKutta","DifferenceOrder"->9}];
 assert["INTERIOR_REACHED_SURFACE",Abs[sol["Domain"][[1,2]]-end]<10^(-goal)];
 u=Partition[sol[end],2];
 combo=u[[All,1]]-u[[4,1]]/u[[4,2]] u[[All,2]];
 f=1-2mass/end;b=(2end^2-6mass end-3mass^2)/((end-2mass)(2end+3mass));
 z=end^4(combo[[2]]-f combo[[1]])/(2end+3mass);
 <|"logderivative"->mass(f end^2 combo[[1]]/z-f b/end),
  "surfaceX"->combo[[4]],"matchR"->end/mass,"vector"->combo|>];

match[w_?NumericQ,bg_Association,config_List,sign_:1] := Module[{inside,outside,value,timing},
 timing=AbsoluteTiming[inside=interior[w,bg,config[[2]],config[[3]],config[[4]],config[[5]]];][[1]];
 Print["INTERIOR_SECONDS=",N[timing,6]];
 timing=AbsoluteTiming[outside=exterior[w,inside["matchR"],sign config[[1]],config[[2]],config[[3]],config[[6]],40,sign];][[1]];
 Print["EXTERIOR_SECONDS=",N[timing,6]];
 value=inside["logderivative"]-outside["logderivative"];
 Print["MATCH wM=",InputForm[N[w,16]]," value=",InputForm[N[value,8]]];value];
solveRoot[function_,guess_,wp_Integer] := Module[{w,answer,res,evaluate,stop=Unique["rootResidual"]},
 evaluate[point_?NumericQ]:=Module[{value=function[point]},
  evaluate[point]=value;
  If[NumericQ[value]&&Abs[value]<10^-14,Print["ROOT_STOP_RESIDUAL=",InputForm[value]];Throw[point,stop]];
  value];
 answer=Catch[w/.FindRoot[evaluate[w]==0,
  {w,SetPrecision[guess,wp],SetPrecision[guess(1+1/10000),wp]},
  WorkingPrecision->wp,AccuracyGoal->13,PrecisionGoal->13,
  MaxIterations->30,Method->"Secant"],stop];
 res=evaluate[answer];
 assert["ROOT_RESIDUAL",NumericQ[answer]&&Abs[res]<10^-14];answer];

configs={{Pi/4,40,18,10^-6,10^-7,400},{Pi/3,40,18,10^-6,10^-7,400},
 {Pi/4,45,19,10^-7,10^-7,400},{Pi/3,45,19,10^-7,10^-7,400}};
configNames={"base_a","base_b","fine_a","fine_b"};
numberString[value_] := StringReplace[ToString[InputForm[N[value,24]]],
 {RegularExpression["`[0-9.]*"]->"","*^"->"e"}];
rootFile=FileNameJoin[{evidence,"roots.tsv"}];
writeRootRows[mode_String,values_List,backgrounds_List] := Module[{old={},lines,header},
 If[FileExistsQ[rootFile],old=Select[ReadList[rootFile,String],
  !StringStartsQ[#,"#"]&&!StringStartsQ[#,"mode\t"]&&!StringStartsQ[#,mode<>"\t"]&]];
 lines=Table[With[{w=values[[j]],bg=backgrounds[[j]],c=configs[[j]]},StringRiffle[
  Join[{mode,configNames[[j]]},numberString/@{c[[1]],c[[2]],c[[3]],c[[4]],c[[5]],
   Re[w]/(bg["M"]solarToCode),Im[w]/(bg["M"]solarToCode),Re[w],Im[w],
   Re[w]/(2 Pi bg["M"]solarTime 1000),1000bg["M"]solarTime/Im[w],
   bg["M"]solarToCode,bg["R"]solarToCode,bg["M"],bg["R"]}],"\t"]],{j,Length[values]}];
 header="# DISPOSABLE Wolfram reference; GRASS start 2fa7ec295fb1de6c5ea2fbe93306efa2624f9519; analytic p=100 rho0^2, e=rho0+p, ec_cgs=2e15; exp(+i omega t); geometric G=c=1; code length=sqrt(1e-15 c_cgs^2/G_cgs) cm; density multiplier=1.61930347e-18; see fullgr_reference1d.md and logs.\n"<>
 "mode\tconfiguration\tangle_rad\tworking_precision\tgoal\tsurface_cut_fraction\tcentre_fraction\tomega_code_re\tomega_code_im\tomegaM_re\tomegaM_im\tfrequency_kHz\tdamping_ms\tM_code\tR_code\tM_solar\tR_solar\n";
 Export[rootFile,header<>StringRiffle[Join[old,lines],"\n"]<>"\n","Text"]];
readRoot[mode_String,configuration_String:"fine_b"] := Module[{row,parse},
 row=StringSplit[First[Select[ReadList[rootFile,String],StringStartsQ[#,mode<>"\t"<>configuration<>"\t"]&]],"\t"];
 (* Parsing exact decimal strings with an explicit precision preserves saved digits. *)
 parse[str_]:=With[{parts=StringSplit[str,"e"]},ToExpression[parts[[1]]<>"`40"]
  If[Length[parts]==2,10^ToExpression[parts[[2]]],1]];
 parse[row[[10]]]+I parse[row[[11]]]];

(* R3 uses an unfactored wave integrated OUTWARD on the real radius, then
   directly matches the outgoing series there. The contour body cannot serve
   unchanged: it evolves a factored amplitude inward in a complex coordinate. *)
realMatch[w_?NumericQ,bg_Association,config_List] := Module[
 {inside,rs,far=1000,sol,z,r,data,value,wp=config[[2]],goal=config[[3]]},
 inside=interior[w,bg,wp,goal,config[[4]],config[[5]]];rs=inside["matchR"];
 sol=NDSolveValue[{z''[r]==-2/(r^2 ff[r])z'[r]-(w^2-vz[r])/ff[r]^2 z[r],
   z[rs]==1,z'[rs]==inside["logderivative"]/ff[rs]},z,{r,rs,far+1},
  WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,MaxSteps->100000,
  MaxStepFraction->1/1000,InterpolationOrder->All,
  Method->{"ExplicitRungeKutta","DifferenceOrder"->9}];
 assert["REAL_EXTERIOR_REACHED_MATCH",sol["Domain"][[1,2]]>=far];
 data=outgoingData[w,N[far,wp],40];
 value=ff[far](sol'[far]/sol[far]-data[[2]]/data[[1]])+I w;
 Print["REAL_MATCH wM=",InputForm[N[w,16]]," value=",InputForm[N[value,8]]];value];

ClearSystemCache[];
outcome=TimeConstrained[Switch[section,
 "symbolic",
 exact["R1_IMPORTED_LINEAR_ROWS",polarRows-polarMatrix.variables];
 (* Vacuum map: Z=R^(l+2)(K-f H1)/(n R+3M), with overall metric sign irrelevant. *)
 vac={en[R]->0,p[R]->0,m[R]->mass,nu[R]->Log[1-2mass/R]/2,s->I omega,ell->2};
 vacuumRows=Together[polarRows[[1;;2]]/.{wf[R]->0,xf[R]->0}/.vac];
 zz=R^4(kf[R]-(1-2mass/R)h1f[R])/(2R+3mass);
 zprime=Together[D[zz,R]/.{kf'[R]->vacuumRows[[2]],h1f'[R]->vacuumRows[[1]]}];
 b=(2R^2-6mass R-3mass^2)/((R-2mass)(2R+3mass));
 exact["ZERILLI_FIRST_JET",zprime-(R^2 h1f[R]-b zz/R)];
 zsecond=Together[D[zprime,R]/.{kf'[R]->vacuumRows[[2]],h1f'[R]->vacuumRows[[1]]}];
 potential=vz[R/mass]/mass^2;
 exact["ZERILLI_VACUUM_EQUATION",(1-2mass/R)^2 zsecond+
  (1-2mass/R)2mass/R^2 zprime+(omega^2-potential)zz];
 formalA=aa[0]+aa[1] x+aa[2] x^2;
 importedPolynomial=seriesPolynomial/.{lam->2,sig->-w};
 ownPolynomial=Expand[x^2(1-2x)(2+3x)^2 D[formalA,{x,2}]+
  (2x-6x^2+2 I w)(2+3x)^2 D[formalA,x]-2(12+12x+18x^2+9x^3)formalA];
 (* source polynomial evaluated before formalA existed; re-import now. *)
 importAssignment[seriesSource,HoldComplete[seriesPolynomial]];
 exact["OUTGOING_POLYNOMIAL_IMPORT",(seriesPolynomial/.{lam->2,sig->-w})-ownPolynomial];
 Print["R1=PASS"],
 "exterior",
 assert["ZERO_FREQUENCY_REFUSED",outgoingCoefficients[0,20]===$Failed];
 assert["SERIES_ORDER_REFUSED",outgoingCoefficients[1,41]===$Failed];
 known=(3736716844180418+8896231568893569 I/10)/10^16;
 Print["UNVERIFIED-FROM-MEMORY Momega=0.3736716844180418+0.08896231568893569i"];
 show["CF_OUTPUT_PRECISION_INPUT70_512",Table[Precision[LeaverFraction[N[Conjugate[known],digits],2,0,256]],{digits,{70,512}}]];
 bh=Table[Conjugate[leaverSolve[2,0,depth]],{depth,{256,512}}];
 show["BH_LEAVER_DEPTH256_512",bh];show["BH_DEPTH_RELATIVE",Abs[bh[[2]]/bh[[1]]-1]];
 assert["BH_DEPTH",Abs[bh[[2]]/bh[[1]]-1]<10^-20];
 show["BH_MEMORY_ABSOLUTE_DIFFERENCE",Abs[Last[bh]-known]];
 assert["BH_INVALID_L_REFUSED",LeaverFraction[N[known],1,0,128]===Indeterminate];
 Print["PROGRESS=R2 outgoing/incoming real-frequency solutions"];
 out=exterior[3/10,8,Pi/4,50,26,400,40];
 inc=exterior[3/10,8,-Pi/4,50,26,400,40,-1];
 radii=Table[8+route["direction"]{4,12,20},{route,{out,inc}}];
 residuals=Table[Module[{a=route["solution"],ww=route["frequency"],rr=8+route["direction"]t,d=route["direction"]},
   Abs[ff[rr]^2 a''[t]/d^2+(ff[rr]2/rr^2-2 I ww ff[rr])a'[t]/d-vz[rr]a[t]]/
    (Abs[a[t]](1+Abs[ww]^2))],{route,{out,inc}},{t,{4,12,20}}];
 show["R2_RADII",radii];show["R2_ODE_RELATIVE_RESIDUALS",residuals];
 assert["R2_ODE",Max[residuals]<10^-26];
 flux=Table[Module[{a=route["solution"],ww=route["frequency"],r=8,z,dz},
  z=Exp[-I ww(r+2Log[r/2-1])]a[0];
  dz=Exp[-I ww(r+2Log[r/2-1])](-I ww a[0]+ff[r]a'[0]/route["direction"]);
  Im[Conjugate[z]dz-z Conjugate[dz]]],{route,{out,inc}}];
 show["R2_OUTGOING_INCOMING_WRONSKIAN_IM",flux];
 assert["R2_WRONSKIAN_SIGN",flux[[1]]<0&&flux[[2]]>0];
 Print["PROGRESS=R2 contour BH versus horizon series"];
 bhContour=exterior[Last[bh],3,Pi/4,50,30,300,40];
 bhGap=bhContour["logderivative"]-horizonLog[Last[bh],3,55];
 show["BH_CONTOUR_HORIZON_GAP",bhGap];
 assert["BH_SAME_CONTOUR_ANCHOR",Abs[bhGap]<10^-18];
 Print["R2=PASS"],
 "star",
 exact["TOV_EOS_LOG_ENTHALPY",D[pressure[eta],eta]/(energy[eta]+pressure[eta])-1];
 exact["R1_NUMERIC_SUBSTITUTION",(matrixExpression/.
  {ee->en[R],pp->p[R],mm->m[R],nn->nu[R],cc->cs[R],rr->R})-
  (polarMatrix/.{s->I om,ell->2})];
 centreMatrix=Map[Limit[#,rr->0]&,rr matrixExpression/.
  {mm->4 Pi ec rr^3/3,ee->ec,pp->pc,nn->nuc,cc->2pc/(ec+pc)},{2}];
 exact["REGULAR_CENTRE",centreMatrix.centreExpression];
 Print["PROGRESS=TOV analytic star"];
 bg=starBackground[50,30];
 show["TOV_M_SOLAR",bg["M"]];show["TOV_R_SOLAR",bg["R"]];
 show["TOV_M_CODE",bg["M"]solarToCode];show["TOV_R_CODE",bg["R"]solarToCode];
 show["TOV_R_KM",bg["R"]solarTime ccgs/10^5];
 show["TOV_SURFACE_H",bg["solution"][[2]][bg["R"]]];
 show["UNIT_CODE_SECONDS",codeTime];show["UNIT_SOLAR_SECONDS",solarTime];
 assert["TOV_SURFACE",Abs[bg["solution"][[2]][bg["R"]]]<10^-25];
 assert["TOV_NO_HORIZON",bg["R"]>2bg["M"]&&bg["M"]>0];
 Print["STAR=PASS"],
 "fmode"|"restart_fmode",
 mode="f";
 guess=1/10+I/10000;
 If[section==="restart_fmode",guess=readRoot["f","base_b"];
  writeRootRows["f",{},{}];Print["INVALID_BACKGROUND_ROOTS_REMOVED_FROM_TSV"]];
 Print["PROGRESS=",mode," backgrounds and R0 four configurations"];
 backgrounds={starBackground[45,26],starBackground[55,30]};
 usedBackgrounds=backgrounds[[#]]&/@{1,1,2,2};
 done=If[FileExistsQ[rootFile],Length[Select[ReadList[rootFile,String],StringStartsQ[#,mode<>"\t"]&]],0];
 assert["SAVED_ROOT_COUNT",0<=done<=4];
 roots=Table[readRoot[mode,configNames[[j]]],{j,done}];
 Do[Print["PROGRESS=ROOT config=",InputForm[configs[[j]]]];
  answer=solveRoot[Function[{frequency},match[frequency,usedBackgrounds[[j]],configs[[j]]]],
   If[j==1,guess,Last[roots]],configs[[j,2]]];
  AppendTo[roots,answer];show["ROOT_"<>mode<>"_"<>configNames[[j]],answer];
  writeRootRows[mode,roots,Take[usedBackgrounds,j]];
  If[j<4,Print["MODE_PARTIAL=",mode," COMPLETED=",j];Break[]],{j,done+1,4}];
 If[Length[roots]==4,
 differences=Abs[(roots-Last[roots])/Last[roots]];
 show["R0_"<>mode<>"_RELATIVE",differences];
 show["R0_"<>mode<>"_COMPONENT_RELATIVE",{Max[Abs[Re[roots]-Re[Last[roots]]]]/Abs[Re[Last[roots]]],
   Max[Abs[Im[roots]-Im[Last[roots]]]]/Abs[Im[Last[roots]]]}];
 writeRootRows[mode,roots,usedBackgrounds];
 assert["R0_"<>mode,Max[differences]<10^-8];
 assert["DECAY_"<>mode,Re[Last[roots]]>0&&Im[Last[roots]]>0];
 Print["MODE=PASS ",mode],Print["NEXT_SECTION=fmode"]],
 "recover_fmode",
 (* Restore only completed roots from this tool's own log, avoiding reruns. *)
 mode="f";lines=ReadList[FileNameJoin[{evidence,"fmode.log"}],String];roots={};
 Do[prefix="ROOT_f_"<>configNames[[j]]<>"=";
  saved=Select[lines,StringStartsQ[#,prefix]&];If[Length[saved]==0,Break[]];
  value=ToExpression[StringDrop[Last[saved],StringLength[prefix]],InputForm,HoldComplete]/.
   HoldComplete[InputForm[z_]]:>z;
  assert["RECOVER_NUMERIC_ROOT",NumericQ[value]];AppendTo[roots,value],{j,2}];
 assert["RECOVER_TWO_BASE_ROOTS",Length[roots]==2];
 bg=starBackground[45,26];writeRootRows[mode,roots,{bg,bg}];
 Print["RECOVERED_ROOTS=",Length[roots]],
 "diagnostic",
 bg=starBackground[45,26];
 show["DIAGNOSTIC_MATCH",match[1/10+I/10000,bg,configs[[1]]]],
 "exteriordiagnostic",
 bg=starBackground[45,26];
 ext=exterior[N[1/10+I/10000,40],bg["R"]/bg["M"](1-10^-6),Pi/4,40,18,400,40];
 show["EXTERIOR_DIAGNOSTIC",ext["logderivative"]],
 "backgrounddiagnostic",
 bgs={Block[{starInterpolation=All},starBackground[55,30]],starBackground[55,30]};
 frequency=readRoot["f","base_b"]/bgs[[1]]["M"];
 exact["TOV_EOS_LOG_ENTHALPY",D[pressure[eta],eta]/(energy[eta]+pressure[eta])-1];
 rr0=8.10138132983657448663704876378897763909547697`50;
 Do[bg=bgs[[which]];
  Do[eta=bg["solution"][[2]][rad];mass=bg["solution"][[1]][rad];
   residual={bg["solution"][[1]]'[rad],bg["solution"][[2]]'[rad]}-tovRates[rad,mass,eta];
   show["FLOOR_BACKGROUND_"<>ToString[which],{rad,eta,sound[eta],
    residual,Norm[matrix[rad,mass,pressure[eta],energy[eta],sound[eta],bg["nus"]-eta,frequency],Infinity]}],
   {rad,rr0+{-1,0,1}/10^8}],{which,2}];
 Print["BACKGROUND_DIAGNOSTIC=PASS"],
 "crosscheck",
 bg=starBackground[55,30];reference=readRoot["f"];c=configs[[-1]];
 Print["PROGRESS=R3 outward real-radius direct series match"];
 (* Resume the smallest completed real-route residual from PID33015;
    it is an uncertified iterate, not the saved contour reference. *)
 guess=0.10859176861001218794937227127025238155`40+
   0.00005355197551441096376220745432950099`40 I;
 show["R3_RESUMED_INITIAL_GUESS",guess];
 other=solveRoot[Function[{frequency},realMatch[frequency,bg,c]],guess,c[[2]]];
 show["R3_F_REAL_ROUTE_ROOT",other];
 show["R3_F_COMPONENT_RELATIVE",{Abs[Re[other]/Re[reference]-1],Abs[Im[other]/Im[reference]-1]}];
 assert["R3",Abs[Re[other]/Re[reference]-1]<10^-6&&Abs[Im[other]/Im[reference]-1]<10^-3];
 Print["R3=PASS"],
 "incoming",
 bg=starBackground[55,30];c=configs[[-1]];
 Do[reference=readRoot[mode];Print["PROGRESS=R4 ",mode];
  wrong=match[reference,bg,c,-1];conjugate=match[Conjugate[reference],bg,c,-1];
  show["R4_"<>mode<>"_INCOMING_RESIDUAL_AT_OUTGOING_ROOT",wrong];
  show["R4_"<>mode<>"_INCOMING_CONJUGATE_RESIDUAL",conjugate];
  show["R4_"<>mode<>"_ROOT_DIFFERENCE",Conjugate[reference]-reference];
  assert["R4_"<>mode,Abs[wrong]>10^-8&&Abs[conjugate]<10^-10],{mode,{"f"}}];
 Print["R4=PASS"],
 _,Print["UNKNOWN_SECTION=",section];Exit[2]],1200,
 Print["SECTION_TIMEOUT=",section];Exit[3]];
ClearSystemCache[];
If[outcome=!=Null,Print["SECTION_DID_NOT_COMPLETE=",section];Exit[2]];
Print["SECTION_SECONDS=",N[AbsoluteTime[]-started,8]];
Exit[0];
