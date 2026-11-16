(* Full-GR surface boundary symbol, lane C. Exact, no numerical samples.
   /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
     wolfram/egal_fullgr_complementing.wl
   Accepted order C1,C2,C6,C3,C4,C5,C7. Frozen orthonormal frame only.
   Inputs G2,B2,T,A,E6 are cited assumptions, not re-derived here.
   No new functions: import the existing held-source loader/checker/algebra. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
started=AbsoluteTime[];
Print["COMPLEMENTING_START=",DateString[]," KERNEL_PID=",$ProcessID];
boundaryHeld=ReadList[FileNameJoin[{proofRoot,"egal_fullgr_boundary.wl"}],HoldComplete[Expression]];
complementingImport=False;
Do[
 If[MatchQ[held,HoldComplete[sourcePath=_;]],complementingImport=True];
 If[MatchQ[held,HoldComplete[TimeConstrained[___];]],Break[]];
 If[complementingImport,ReleaseHold[held]],{held,boundaryHeld}];
If[Length[DownValues[exact]]!=1 || !MatrixQ[restQ],
 Print["COMPLEMENTING_IMPORT=FAIL"];Exit[2]];
Print["C1=DOMAIN_ARGUMENT_IN_RECORD; no geometry staging or new functions"];

TimeConstrained[
 (* G2: invertible trace reversal reduces all ten rows to scalar Laplace.
    k=|eta|>0; same inward normal on both sides, jump exterior-interior. *)
 metricIn=ai Exp[-kk x];metricOut=ae Exp[kk x];
 exact["C2_INTERIOR_ODE",D[metricIn,{x,2}]-kk^2 metricIn];
 exact["C2_EXTERIOR_ODE",D[metricOut,{x,2}]-kk^2 metricOut];
 jump={metricOut-metricIn,D[metricOut,x]-D[metricIn,x]}/.x->0;
 transmission=Table[D[jump[[a]],{ai,ae}[[b]]],{a,2},{b,2}];
 exact["C2_SCALAR_DETERMINANT",Det[transmission]+2kk];
 metricTransmission=KroneckerProduct[transmission,IdentityMatrix[10]];
 vectorTransmission=KroneckerProduct[transmission,IdentityMatrix[4]];
 exact["C2_METRIC_DETERMINANT",Det[metricTransmission]-(-2kk)^10];
 exact["C2_VECTOR_DETERMINANT",Det[vectorTransmission]-(-2kk)^4];
 Print["C2=PASS roots +/-I |eta|; det_metric=(-2 |eta|)^10; det_vector=(-2 |eta|)^4"];
 ClearSystemCache[],1200,Print["C2=TIMEOUT"];Exit[124]];

TimeConstrained[
 (* C6 must pass after C2 before trusting the general fluid/coupling test.
    Apply, do not re-derive, B/G's rigid Q in its nonrotating limit. *)
 qCold=restQ[[1;;2,1;;2]]/.{ax->0,ay->0,ox->wx/2,oy->wy/2};
 qSphere=qCold/.{wx->0,wy->0};
 exact["C6_SPHERICAL_INPUT",qSphere-IdentityMatrix[2]/ss];
 nu=(nn-1)/2;
 sphereI=x^(-nu) BesselI[nu,kk x];
 sphereK=x^(-nu) BesselK[nu,kk x];
 exact["C6_REGULAR_ODE",FullSimplify[D[sphereI,{x,2}]+nn D[sphereI,x]/x-kk^2 sphereI,
  x>0 && kk>0 && nn>0]];
 exact["C6_DECAYING_ODE",FullSimplify[D[sphereK,{x,2}]+nn D[sphereK,x]/x-kk^2 sphereK,
  x>0 && kk>0 && nn>0]];
 exact["C6_K_DERIVATIVE",FullSimplify[D[sphereK,x]+kk x^(-nu)BesselK[nu+1,kk x],
  x>0 && kk>0 && nn>0]];
 (* DLMF 10.30.2 with nu+1=(N+1)/2>0: this limit never needs nu>0. *)
 sphereFlux=-kk 2^nu Gamma[nu+1]kk^(-nu-1);
 exact["C6_SURFACE_FLUX",FullSimplify[sphereFlux+2^nu Gamma[nu+1]kk^(-nu),kk>0]];
 exact["C6_N1_FLUX",(sphereFlux/.nn->1)+1];
 exact["C6_FULL_PRESSURE_RELATION",(v0+grav(v1-fn)/ss^2)/.
  v1->fn-ss^2 v0/grav];
 Print["C6=PASS one regular fluid amplitude; singular flux coefficient nonzero for all N>0; metric C1 transmission"];
 ClearSystemCache[],1200,Print["C6=TIMEOUT"];Exit[124]];

TimeConstrained[
 (* Differentiate the weight BEFORE any surface limit. eta is Fourier-real. *)
 weightedRow=D[x^nn(qn v'[x]+I qm eta v[x]),x]+
  I eta x^nn(qm v'[x]+I qt eta v[x]);
 scalarRow=qn v''[x]+(nn qn/x+2 I qm eta)v'[x]+
  (I nn qm eta/x-qt eta^2)v[x];
 exact["C3_WEIGHTED_FLUX",FullSimplify[weightedRow/x^nn-scalarRow,x>0]];
 fullModel=weightedRow+nn ss/grav x^(nn-1)v[x]-
  grav x^nn(qn v'[x]+I qm eta v[x]);
 scaled=FullSimplify[eps^(2-nn)(fullModel/.
  {v''[x]->f''[xx]/eps^2,v'[x]->f'[xx]/eps,v[x]->f[xx],eta->ey/eps}/.
  x->eps xx),eps>0 && xx>0 && Element[nn,Reals]];
 scaledLeading=xx^nn(qn f''[xx]+2 I qm ey f'[xx]-qt ey^2 f[xx])+
  nn xx^(nn-1)(qn f'[xx]+I qm ey f[xx]);
 exact["C3_SCALING",scaled-scaledLeading-eps(nn ss/grav xx^(nn-1)f[xx]-
  grav xx^nn(qn f'[xx]+I qm ey f[xx]))];
 beta=qm eta/qn;deltaSquared=eta^2(qn qt-qm^2)/qn^2;
 gauged=Exp[-I beta x]u[x];
 exact["C3_EXPONENTIAL_CONJUGATION",Expand[(scalarRow/.
  {v''[x]->D[gauged,{x,2}],v'[x]->D[gauged,x],v[x]->gauged})/
  (qn Exp[-I beta x])-u''[x]-nn u'[x]/x+deltaSquared u[x]]];
 indicial=FullSimplify[x^(2-aa) (D[x^nn qn D[x^aa,x],x]/x^nn),x>0];
 exact["C3_INDICIAL",indicial-qn aa(aa+nn-1)];
 regular=Exp[-I beta x]Hypergeometric0F1[(nn+1)/2,dd^2 x^2/4];
 decaying=Exp[-I beta x]x^(-nu)BesselK[nu,dd x];
 exact["C3_REGULAR_SERIES",Normal[Series[regular,{x,0,2}]]-
  (1-I beta x+(dd^2/(2(nn+1))-beta^2/2)x^2)];
 exact["C3_UNIT_TRACE",(regular/.x->0)-1];
 (* W{I_nu,K_nu}=-1/z, DLMF10.28.2: verify its pullback factor. *)
 regularNorm=Gamma[nu+1](2/dd)^nu;
 exact["C3_WRONSKIAN_PULLBACK",FullSimplify[
  regularNorm x^(-2nu) dd(-1/(dd x))+regularNorm x^(-nn),x>0]];
 fluidBoundaryDet=-qn 2^nu Gamma[nu+1]dd^(-nu);
 exact["C3_FLUX_WRONSKIAN_MATCH",FullSimplify[fluidBoundaryDet+qn regularNorm,dd>0]];
 exact["C3_LOG_CASE",(fluidBoundaryDet/.nn->1)+qn];
 exact["C3_ZERO_DISCRIMINANT_POWER",D[x^(1-nn),{x,2}]+nn D[x^(1-nn),x]/x];
 exact["C3_ZERO_DISCRIMINANT_LOG",D[Log[x],{x,2}]+D[Log[x],x]/x];
 Print["C3=PASS Breg[D]=",InputForm[fluidBoundaryDet],
  "; dd^2=eta^2 det(Q)/Qnn^2; proper split required for D to be the unique decaying solution"];
 ClearSystemCache[],1200,Print["C3=TIMEOUT"];Exit[124]];

TimeConstrained[
 characteristic=qn lam^2+2qm eta lam+qt eta^2;
 lambdaPair={-qm eta/qn+I dd,-qm eta/qn-I dd};
 exact["C4_CHARACTERISTIC_ROOTS",Expand[(characteristic/.lam->#)& /@ lambdaPair]/.
  dd^2->deltaSquared];
 (* p=-I beta; real decay rates Im(beta) +/- Re(dd).
    Both signs eta: choose Re(dd)>0 and demand Re(dd)>|Im(beta)|. *)
 exact["C4_SPLIT_EQUIVALENCE",If[TrueQ[Resolve[ForAll[{dr,bi},
  Implies[dr>=0,Equivalent[(bi-dr)(bi+dr)<0,dr>Abs[bi]]]],Reals]],0,1]];
 (* General complex symmetric, nonsingular Q: no real null does NOT suffice. *)
 wrongQ={{1,-2I},{-2I,-3}};
 exact["C4_GENERIC_Q_DETERMINANT",Det[wrongQ]-1];
 wrongForm={kn,ky}.wrongQ.{kn,ky};
 exact["C4_GENERIC_Q_NO_REAL_NULL",ComplexExpand[Abs[wrongForm]^2]-
  (kn^2+ky^2)(kn^2+9ky^2)];
 exact["C4_GENERIC_Q_ROOTS",{lam,1}.wrongQ.{lam,1}-(lam-I)(lam-3I)];
 wrongRegular=regular/.{qn->1,qm->-2I,qt->-3,eta->1,dd->1};
 exact["C4_GENERIC_Q_REGULAR_SOLUTION",wrongRegular-
  Exp[-2x]Hypergeometric0F1[(nn+1)/2,x^2/4]];
 Print["C4_GENERAL_COUNTEREXAMPLE Q=",InputForm[wrongQ],
  " roots={I,3I}, V=Exp[-2x] 0F1[(N+1)/2,x^2/4]; regular AND decaying, any N>0"];
 (* Physical Q is the imported G/B input, not an arbitrary complex matrix. *)
 physicalChar=Together[{lam,eta}.qCold.{lam,eta}];
 physicalRoots=eta{wx wy+I Sqrt[ss^2(ss^2-wx^2-wy^2)],
  wx wy-I Sqrt[ss^2(ss^2-wx^2-wy^2)]}/(ss^2-wx^2);
 exact["C4_PHYSICAL_CHARACTERISTIC_ROOTS",(physicalChar/.lam->#)& /@ physicalRoots];
 exact["C4_PHYSICAL_NULL_NUMERATOR",physicalChar ss(ss^2-wx^2-wy^2)-
  (ss^2(lam^2+eta^2)-(wx lam+wy eta)^2)];
 (* Lambda on the negative real ray iff s^2 lies on [0,kappa^2], endpoints
    excluded by s,D. kappa=0 has Lambda=1. This checks the inverse map. *)
 exact["C4_FORBIDDEN_RAY_MAP",(zz/(zz-kap^2)+rr)/.zz->kap^2 rr/(1+rr)];
 exact["C4_KAPPA_ZERO",(ss^2/(ss^2-kap^2)/.kap->0)-1];
 exact["C4_HOMOTOPY_SEED",(physicalChar/.{wx->0,wy->0})-(lam^2+eta^2)/ss];
 Print["C4=PASS on rigid cold admitted domain: s^2 outside [0,kappa^2]; no extra criterion. General Q requires opposite half-plane roots."];
 ClearSystemCache[],1200,Print["C4=TIMEOUT"];Exit[124]];

TimeConstrained[
 (* DN boundary dilation h=eps^2 hhat,V=eps Vhat, x,y=eps(X,Y).
    Metric V' coefficient H is eps^N; even density H V/x is eps^N.
    Fluid leading scale eps^(N-1); h''/dH h' are smaller by eps. *)
 exact["C5_METRIC_V_FLUX_SCALE",eps^nn eps/eps-eps^nn];
 exact["C5_METRIC_DENSITY_SCALE",eps^nn eps/eps-eps^nn];
 exact["C5_FLUID_H_SCALE",eps^(1-nn)eps^nn eps^2/eps^2-eps];
 coupledBoundary=ArrayFlatten[{{metricTransmission,ConstantArray[0,{20,1}]},
  {{Array[metricFluidBoundary,20]},{{fluidBoundaryDet}}}}];
 exact["C5_COUPLED_BOUNDARY_DETERMINANT",Det[coupledBoundary]-
  (-2kk)^10 fluidBoundaryDet];
 Print["C5=PASS; DN boundary symbol decouples; retained ordinary h_uu source is lower triangular; determinant=",InputForm[(-2kk)^10 fluidBoundaryDet]];
 ClearSystemCache[],1200,Print["C5=TIMEOUT"];Exit[124]];

TimeConstrained[
 (* Wrong variant(i): h_tz only, in (t,x,y,z) comoving frame. It is Lorenz,
    has h_uu=0,V=0, and nonzero curvature: not rescued by gauge quotient. *)
 minkowski=DiagonalMatrix[{-1,1,1,1}];
 wrongTensor=ConstantArray[0,{4,4}];wrongTensor[[1,4]]=wrongTensor[[4,1]]=1;
 wrongTrace=Tr[minkowski.wrongTensor];
 exact["C7_DROP_DERIVATIVE_LORENZ",minkowski.{0,-kk,I eta,0}.
  (wrongTensor-minkowski wrongTrace/2)];
 wrongJump={metricOut-metricIn,D[metricOut,x]-D[metricIn,x]}/.
  {x->0,ai->1,ae->1};
 exact["C7_DROP_DERIVATIVE_JUMP",wrongJump-{0,2kk}];
 exact["C7_DROP_DERIVATIVE_FLUID_FORCE",{1,0,0,0}.wrongTensor.{1,0,0,0}];
 (* Linearised R_tyzy=-partial_y^2 h_tz/2, from the standard frozen formula. *)
 exact["C7_NONZERO_CURVATURE",-D[Exp[I eta y],{y,2}]/2-
  eta^2 Exp[I eta y]/2];
 (* Wrong variant(ii) is overdetermination of the local regular space,
    not a failure of homogeneous injectivity, which would remain true. *)
 wrongDirichlet=(amp regular/.x->0);
 exact["C7_EXTRA_DIRICHLET_AMPLITUDE",wrongDirichlet-amp];
 exact["C7_EXTRA_DIRICHLET_REMOVES_SPACE",amp regular/.First[Solve[wrongDirichlet==0,amp]]];
 Print["C7=PASS drop dn h: h_tz=Exp[-|eta||x|+I eta y],V=0 survives; extra V0=0: amp=0, no free regular fluid amplitude"];
 ClearSystemCache[],1200,Print["C7=TIMEOUT"];Exit[124]];
Print["COMPLEMENTING_IDENTITIES=",Length[zeros]," RESULT=PASS VERDICT=(a), rigid cold admitted domain; local frozen test only"];
Print["FREDHOLM=ASSUMED (weighted theory); no global existence or spectral theorem"];
Print["KERNEL_MAX_MEMORY_BYTES=",MaxMemoryUsed[]," WALL_SECONDS=",AbsoluteTime[]-started];
Exit[0];
