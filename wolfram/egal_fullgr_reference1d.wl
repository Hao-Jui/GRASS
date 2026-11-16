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
(* Parameterised held-assignment importer; nearest body: sourceAssignment at
   egal_m0_general_omega.wl:27. No other script's top-level code is executed. *)
importAssignment[source_, target_HoldComplete] := Module[{matches},
 matches = Cases[source,
  assignment:(HoldPattern[Set[left_,right_]]|HoldPattern[SetDelayed[left_,right_]]) /;
   HoldComplete[left] === target :> HoldComplete[assignment], Infinity];
 If[Length[matches]!=1,Print["IMPORT=FAIL ",target," count=",Length[matches]];Exit[2]];
 ReleaseHold[First[matches]]];
zeros=<||>; counterterms=<||>;
importAssignment[polarSource,HoldComplete[exact[name_String,expression_]]];
(* ll has three identical assignments in distinct source sections. Select the
   identical held body once; a changed sibling would make this import fail. *)
llBodies=DeleteDuplicates[Cases[polarSource,
 assignment:HoldPattern[Set[ll,_]]:>HoldComplete[assignment],Infinity]];
checkLL=Length[llBodies]===1;
If[!checkLL,Print["IMPORT_LL=FAIL"];Exit[2]];
ReleaseHold[First[llBodies]];
check[name_, condition_] := (Print[name,"=",If[TrueQ[condition],"PASS","FAIL"]];
 If[!TrueQ[condition],Exit[1]]);
show[name_, value_] := Print[name,"=",InputForm[N[value,25]]];

(* Import the exact mathematical route; only replace its inputs. *)
Do[importAssignment[polarSource,target],{target,{
 HoldComplete[f],HoldComplete[np],HoldComplete[tovFirst],HoldComplete[tov],
 HoldComplete[elln],HoldComplete[h0expr],HoldComplete[vexpr],HoldComplete[rhs]}}];
variables={h1f[R],kf[R],wf[R],xf[R]};
polarRows=rhs/.tov;
polarMatrix=Table[Coefficient[Expand[polarRows[[i]]],variables[[j]]],{i,4},{j,4}];

(* Dimensionless exterior radius r/M and frequency omega M. *)
ff[r_]=1-2/r;
vz[r_]=2 ff[r] (12 r^3+12 r^2+18 r+9)/(r^3 (2 r+3)^2);
seriesSource=ReadList["/Users/horay/ptmp/Celephais/wolfram/egal_otpsi_chandrasekhar_20261027.wls",HoldComplete[Expression]];
seriesOrder=40;
formalA=Sum[aa[k] x^k,{k,0,seriesOrder}];
importAssignment[seriesSource,HoldComplete[seriesPolynomial]];
(* Only its polynomial is imported: numeric recurrence avoids exponential
   expression growth from the source's all-symbolic eight-term loop. *)
outgoingRecurrence=Table[Coefficient[seriesPolynomial,x,k-1],{k,seriesOrder}]/.lam->2;
outgoingCoefficients[w_?NumericQ,n_Integer] := Module[{a,rec,k,known={aa[0]->1}},
 If[n<1||n>seriesOrder||TrueQ[w==0],Return[$Failed]];
 a=ConstantArray[0,n+1];a[[1]]=1;
 Do[rec=outgoingRecurrence[[k]]/.sig->-w/.known/.aa[k]->0;
  a[[k+1]]=-rec/(8 I w k);AppendTo[known,aa[k]->a[[k+1]]],{k,n}];a];
outgoingData[w_?NumericQ,r_?NumericQ,n_Integer] := Module[{a=outgoingCoefficients[w,n],av,ap},
 av=Sum[a[[k+1]]/r^k,{k,0,n}];
 ap=Sum[-k a[[k+1]]/r^(k+1),{k,1,n}];
 {av,ap}];

(* Factored outgoing amplitude, stable inward on r=rs+t exp(-i theta).
   No nearest existing contour integrator; source polynomial above is reused. *)
exterior[w_?NumericQ,rs_?NumericQ,theta_,wp_Integer,goal_Integer,
 length_,order_Integer,sign_:1] := Module[{ww=N[sign w,wp],d=N[Exp[-I theta],wp],
  start=N[rs,wp],far=N[length,wp],data,sol,a,t,r},
 r=start+d t;data=outgoingData[ww,start+d far,order];
 sol=NDSolveValue[{a''[t]==d^2 vz[r]/ff[r]^2 a[t]-
   d (2/(r^2 ff[r])-2 I ww/ff[r]) a'[t],
   a[far]==data[[1]],a'[far]==d data[[2]]},a,{t,0,far},
   WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,
   MaxSteps->100000,MaxStepFraction->1/200,
   Method->{"ExplicitRungeKutta","DifferenceOrder"->9}];
 <|"solution"->sol,"direction"->d,"start"->start,"frequency"->ww,
   "logderivative"->(-I ww+ff[start] sol'[0]/(d sol[0]))|>];

(* Existing Schwarzschild continued fraction, imported without alteration. *)
leaverSource=ReadList["/Users/horay/ptmp/Celephais/wolfram/egal_bh_leaver.wl",HoldComplete[Expression]];
Do[importAssignment[leaverSource,target],{target,{
 HoldComplete[bhAlpha[j_,rho_]],HoldComplete[bhBeta[j_,rho_,ell_]],
 HoldComplete[bhGamma[j_,rho_]],HoldComplete[LeaverFraction[w_?NumericQ,ell_Integer,inv_Integer,depth_Integer]]}}];

(* Independent horizon series for Z=exp(+i w r_*) B(r-2), normalised B(0)=1.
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
 potential=2(1-2mass/R)(12R^3+12mass R^2+18mass^2 R+9mass^3)/(R^3(2R+3mass)^2);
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
 check["ZERO_FREQUENCY_REFUSED",outgoingCoefficients[0,20]===$Failed];
 check["SERIES_ORDER_REFUSED",outgoingCoefficients[1,41]===$Failed];
 known=(3736716844180418+8896231568893569 I/10)/10^16;
 Print["UNVERIFIED-FROM-MEMORY Momega=0.3736716844180418+0.08896231568893569i"];
 bh=Table[Conjugate[w/.FindRoot[LeaverFraction[w,2,0,depth]==0,
  {w,N[Conjugate[known],70]},WorkingPrecision->70,AccuracyGoal->45,PrecisionGoal->45]],{depth,{128,256}}];
 show["BH_LEAVER_DEPTH128_256",bh];show["BH_DEPTH_RELATIVE",Abs[bh[[2]]/bh[[1]]-1]];
 check["BH_DEPTH",Abs[bh[[2]]/bh[[1]]-1]<10^-20];
 show["BH_MEMORY_ABSOLUTE_DIFFERENCE",Abs[Last[bh]-known]];
 check["BH_INVALID_L_REFUSED",LeaverFraction[N[known],1,0,128]===Indeterminate];
 Print["PROGRESS=R2 outgoing/incoming real-frequency solutions"];
 out=exterior[3/10,8,0,50,32,1000,40];
 inc=exterior[3/10,8,0,50,32,1000,40,-1];
 radii={8,12,20};
 residuals=Table[Module[{a=route["solution"],ww=route["frequency"],rr=rad,t=rad-8},
   Abs[ff[rr]^2 a''[t]+(ff[rr]2/rr^2-2 I ww ff[rr])a'[t]-vz[rr]a[t]]/
    (Abs[a[t]](1+Abs[ww]^2))],{route,{out,inc}},{rad,radii}];
 show["R2_RADII",radii];show["R2_ODE_RELATIVE_RESIDUALS",residuals];
 check["R2_ODE",Max[residuals]<10^-25];
 flux=Table[Module[{a=route["solution"],ww=route["frequency"],r=12,z,dz},
  z=Exp[-I ww(r+2Log[r/2-1])]a[r-8];
  dz=Exp[-I ww(r+2Log[r/2-1])](-I ww a[r-8]+ff[r]a'[r-8]);
  Im[Conjugate[z]dz-z Conjugate[dz]]],{route,{out,inc}}];
 show["R2_OUTGOING_INCOMING_WRONSKIAN_IM",flux];
 check["R2_WRONSKIAN_SIGN",flux[[1]]<0&&flux[[2]]>0];
 Print["PROGRESS=R2 contour BH versus horizon series"];
 bhContour=exterior[Last[bh],3,Pi/4,50,30,300,40];
 bhGap=bhContour["logderivative"]-horizonLog[Last[bh],3,55];
 show["BH_CONTOUR_HORIZON_GAP",bhGap];
 check["BH_SAME_CONTOUR_ANCHOR",Abs[bhGap]<10^-18];
 Print["R2=PASS"],
 _,Print["UNKNOWN_SECTION=",section];Exit[2]],1200,
 Print["SECTION_TIMEOUT=",section];Exit[3]];
ClearSystemCache[];
Print["SECTION_SECONDS=",N[AbsoluteTime[]-started,8]];
Exit[0];
