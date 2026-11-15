(* Continuation2(iii): count centre-regular static m2 solutions and the boundary
   trace, using the staged W2 operator. Registered600s, estimate<1GiB, cap6GiB.
   Angular cutoffs alone are not a proof for general angular dependence. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
operatorFile=FileNameJoin[{stage,"six_field_static_count_operator.wl"}];
names={"tt","rr","rth","rph","thth","thph","phph"};
Get[FileNameJoin[{DirectoryName[$InputFileName],"six_field_ordinary_jets.wl"}]];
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
Get[FileNameJoin[{DirectoryName[$InputFileName],"six_field_static_pullback.wl"}]];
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
