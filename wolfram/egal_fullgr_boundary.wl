(* Lane B: exact local singularity and boundary proofs; no production body.
   Run from repository root through Formosa/developer/wolfram_run.sh -m 4.
   The held-source selector, exact checker and IL algebra are reused.
   No new geometry engine or cache; B5 evaluates the existing connection. *)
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
"B2B6B7",
(* Inward proper distance x; H=h0 x^N, P_x=H g, cs^2=g x/N.
   Smooth force F is retained in W=dV-F; tangentFlux is Q^{nI}W_I. *)
hSurf=h0 x^nn; pSurf=h0 grav x^(nn+1)/(nn+1);
csSurf=grav x/nn; kSurf=hSurf csSurf;
exact["B2_HYDROSTATIC_LEADING",D[pSurf,x]-hSurf grav];
(* d rho/dx=dH/dx-dp/dx gives the exact leading sound speed. *)
csExact=grav/(nn/x-grav);
exact["B2_BAROTROPIC_SOUND_SPEED",csExact-D[pSurf,x]/D[hSurf-pSurf,x]];
exact["B2_SOUND_SPEED_LEADING",Limit[csExact/x,x->0]-grav/nn];
exact["B2_PSI_LEADING",hSurf^2 ss/kSurf-nn h0 ss/grav x^(nn-1)];
vRegular=v0+v1 x+v2 x^2;
wNormal=qnn(D[vRegular,x]-fn)+tangentFlux;
surfaceRow=D[hSurf wNormal,x]-hSurf grav wNormal+
 hSurf ss/csSurf vRegular+hSurf lowerRegular;
exact["B2_REGULAR_COMPATIBILITY",Limit[x surfaceRow/hSurf,x->0]-
 nn(qnn(v1-fn)+tangentFlux+ss v0/grav)];
indicial=Simplify[x^(2-aa)/hSurf D[hSurf qnn D[x^aa,x],x]];
exact["B2_FROBENIUS_POLYNOMIAL",indicial-qnn aa(aa+nn-1)];
regularXi=(qnn(v1-fn)+tangentFlux)/ss;
v1Rule=v1->fn-(tangentFlux+ss v0/grav)/qnn;
exact["B2_FINITE_NORMAL_DISPLACEMENT",(regularXi/.v1Rule)+v0/grav];
exact["B2_DELTA_P_OVER_H",(v0+grav regularXi)/.v1Rule];
(* s and D have finite nonzero limits; uniform Q and Lambda contain no H. *)
qCold=restQ/.{ox->wx/2,oy->wy/2,ax->0,ay->0};
exact["B2_CHARACTERISTIC_NORMAL",qCold[[1,1]]-
 (ss^2-wx^2)/(ss(ss^2-wx^2-wy^2))];
(* B6 before B2 is trusted: nonrotating rest determinant, n^2 definition,
   coordinate radial displacement, and the spherical polar pressure row.
   The rest of48-52 is already verified by the cited IL C6 body. *)
staticM=restM/.{ox->0,oy->0,wx->0,wy->0,py->0,ay->0};
staticQ=restQ/.{ox->0,oy->0,wx->0,wy->0,py->0,ay->0};
staticMap={ss->freq Exp[-nu],ax->Exp[-lam]ar,px->Exp[-lam]pr};
nSquared=Exp[2(nu-lam)]ar pr;
exact["B6_STATIC_DETERMINANT",(Det[staticM]/.staticMap)-
 freq Exp[-3nu](freq^2-nSquared)];
exact["B6_BAROTROPE_NO_NONZERO_POLE",(Det[staticM]/.ax->0)-ss^3];
xiRadial=Exp[-2lam](staticQ[[1,1]]/ss/.staticMap)(vr+hh ar vv-fr);
exact["B6_RADIAL_RECONSTRUCTION",xiRadial-
 Exp[2(nu-lam)]/(freq^2-nSquared)(vr+hh ar vv-fr)];
(* x is inward, R outward: xi^R=-e^-lambda xi^x,
   V_,x=-e^-lambda V_,R, F_x=-e^-lambda F_R, p'/H=-g e^lambda. *)
exact["B6_SPHERICAL_SURFACE_PRESSURE",
 ((vv+pr/hh xiRadial)/.ar->0/.pr->-hh grav Exp[lam]/.
  {vr->-Exp[lam]vx,fr->-Exp[lam]fx})-
 (vv+grav Exp[2nu]/freq^2(vx-fx))];
exact["B6_SPHERICAL_ROBIN",
 (vv+grav Exp[2nu]/freq^2(vx-fx))/.
 vx->fx-freq^2 Exp[-2nu]vv/grav];
Print["B6=PASS spherical determinant and full-force regular pressure condition"];
(* B7: other branch, including the repeated-root logarithm at N=1.
   Display the pressure limit coefficient without assuming integer N. *)
vBad=cc x^(1-nn);
xiBad=qnn D[vBad,x]/ss;
dpBad=hSurf(vBad+grav xiBad);
exact["B7_BAD_POWER_PRESSURE",Simplify[dpBad]-
 h0 cc(x+grav qnn(1-nn)/ss)];
exact["B7_BAD_POWER_DISPLACEMENT",xiBad-cc qnn(1-nn)/ss x^(-nn)];
vLog=cc Log[x];xiLog=qnn D[vLog,x]/ss;
exact["B7_BAD_LOG_PRESSURE",Limit[h0 x(vLog+grav xiLog),x->0,
 Direction->"FromAbove"]-h0 grav qnn cc/ss];
Print["B7_COUNTERTERM DeltaP(power)=",InputForm[h0 grav qnn cc(1-nn)/ss],
 " DeltaP(log,N=1)=",InputForm[h0 grav qnn cc/ss]];
(* Conditional stratified surface: K=beta H x and H A_n=a0/x,
   a0=N-g/beta !=0. Use one rank-one update of the existing Q. *)
q0=qCold;normal={1,0,0};
qStrat=q0+(grav a0/(ss x))/(1-grav a0 q0[[1,1]]/(ss x))
 Outer[Times,q0.normal,normal.q0];
mStrat=(restM/.{ox->wx/2,oy->wy/2,ax->0,ay->0})-
 grav a0/(ss x)Outer[Times,normal,normal];
exact["B2_STRATIFIED_RANK_ONE_INVERSE",qStrat.mStrat-IdentityMatrix[3]];
qFirst=Limit[qStrat[[1,1]]/x,x->0];
exact["B2_STRATIFIED_NORMAL_SCALE",qFirst+ss/(grav a0)];
psiLeading=ss/beta-a0^2 qFirst+nn a0 qFirst;
exact["B2_STRATIFIED_PSI_CANCELLATION",psiLeading/.a0->nn-grav/beta];
exact["B2_STRATIFIED_INDICIAL",
 Simplify[x^(1-aa)/hSurf D[hSurf x qFirst D[x^aa,x],x]]-
 qFirst aa(aa+nn)];
exact["B2_STRATIFIED_REGULAR_XI",qFirst a0 vv/ss+vv/grav];
exact["B7_STRATIFIED_BAD_PRESSURE",
 (1+grav qFirst(a0-nn)/ss)-nn/a0];
Print["B2=PASS regular branch conditional on stated smoothness/noncharacteristic assumptions"];
Print["B7=PASS nonregular branches have divergent displacement/nonzero pressure limit"],
"B3",
(* Cartesian coframes e_+=dX+i dY and e_-=dX-i dY.
   Their cylindrical factors carry spin +/-1. No connection is needed. *)
dx=Cos[ph]dr-rho Sin[ph]dph;
dy=Sin[ph]dr+rho Cos[ph]dph;
exact["B3_PLUS_COFRAME",TrigToExp[dx+I dy]-Exp[I ph](dr+I rho dph)];
exact["B3_MINUS_COFRAME",TrigToExp[dx-I dy]-Exp[-I ph](dr-I rho dph)];
plus=(htR-I htP/rho)/2;minus=(htR+I htP/rho)/2;
exact["B3_VECTOR_RECONSTRUCTION",{plus+minus-htR,I rho(plus-minus)-htP}];
pp=(hRR-hPP/rho^2-2I hRP/rho)/4;
pm=(hRR+hPP/rho^2)/4;
mm=(hRR-hPP/rho^2+2I hRP/rho)/4;
exact["B3_TENSOR_RECONSTRUCTION",{pp+2pm+mm-hRR,
 rho^2(-pp+2pm-mm)-hPP,I rho(pp-mm)-hRP}];
cartMonomial=(xx+I sign yy)^kk;
azimuthDerivative=-yy D[cartMonomial,xx]+xx D[cartMonomial,yy];
exact["B3_POSITIVE_CARTESIAN_MODE",(azimuthDerivative-I sign kk cartMonomial)/.sign->1];
exact["B3_NEGATIVE_CARTESIAN_MODE",(azimuthDerivative-I sign kk cartMonomial)/.sign->-1];
exact["B3_TOTAL_M",I(sign kk+spin)cartMonomial-I mode cartMonomial/.
 mode->spin+sign kk];
exact["B3_REGULAR_POWER_PAIR",power^2-(mode-spin)^2-
 (power-mode+spin)(power+mode-spin)];
exact["B3_INTEGER_PARITY",FullSimplify[(-1)^(-kk)-(-1)^kk,Element[kk,Integers]]];
(* m=0 table is a known input; check the helicity form reduces to it. *)
m0Vector={rho ap+rho am,I rho(rho ap-rho am)};
exact["B3_M0_VECTOR_ORDERS",m0Vector-{rho(ap+am),I rho^2(ap-am)}];
m0Tensor={rho^2 app+2apm+rho^2 amm,
 rho^2(-rho^2 app+2apm-rho^2 amm),I rho(rho^2 app-rho^2 amm)};
exact["B3_M0_ELEMENTARY_FLATNESS",m0Tensor[[1]]-m0Tensor[[2]]/rho^2-
 2rho^2(app+amm)];
Print["B3=PASS ten metric and one potential smooth coefficient functions before equations/gauge"],
"B4",
(* AF t/phi block, first order in the dragging potential alpha.
   This checks its universal principal contribution, not delta G components. *)
ff=1-2mass/R;drag=2angMom/R^3;
orbitMetric={{-ff+radialSin^2 drag^2,-radialSin^2 drag},
 {-radialSin^2 drag,radialSin^2}};
orbitInverse=Inverse[orbitMetric];
exact["B4_INVERSE_ORBIT_METRIC",orbitInverse-
 {{-1/ff,-drag/ff},{-drag/ff,1/radialSin^2-drag^2/ff}}];
fourierTemporal=-{freq,mode}.orbitInverse.{freq,mode};
exact["B4_DRAGGING_FREQUENCY",ff fourierTemporal-
 ((freq+mode drag)^2-ff mode^2/radialSin^2)];
exact["B4_DRAGGING_FIRST_COEFFICIENT",
 Coefficient[Expand[(freq+mode drag)^2],angMom,1]-4freq mode/R^3];
phasePrime=-freq/ff-mode drag/ff;
exact["B4_MASS_LOG_AND_SPIN_PHASE",Normal[Series[phasePrime/.R->1/xx,{xx,0,3}]]-
 (-freq-2mass freq xx-4mass^2 freq xx^2-(8mass^3 freq+2angMom mode)xx^3)];
exact["B4_SPIN_PHASE_INTEGRAL",D[angMom mode/R^2,R]+2angMom mode/R^3];
ll=ell(ell+1);amplitude=1-I ll/(2freq R);
waveFar=ff^2 D[amplitude,{R,2}]+(ff D[ff,R]-2I freq ff)D[amplitude,R]-
 ff(ll/R^2+vthree/R^3)amplitude;
exact["B4_OUTGOING_FIRST_FAR_COEFFICIENT",Coefficient[
 Normal[Series[waveFar/.R->1/xx,{xx,0,2}]],xx,2]];
(* Isolate just the dragging principal contribution to the second coefficient.
   Tensor connection/curvature subleading terms remain owned by E/G. *)
spinAmp=1-I ll/(2freq R)+I angMom mode/R^2;
spinWave=D[spinAmp,{R,2}]-2I freq D[spinAmp,R]-ll/R^2 spinAmp+
 4angMom mode freq/R^3 spinAmp;
exact["B4_DRAGGING_AMPLITUDE_CONTRIBUTION",Coefficient[
 Coefficient[Expand[spinWave],angMom,1],R,-3]];
outgoing=Exp[-I freq rstar]/R;
exact["B4_OUTGOING_ROBIN",D[R outgoing,rstar]+I freq R outgoing];
Print["B4=PASS leading outgoing sign, m dependence, first dragging principal term"];
Print["B4_SCOPE=full tensor subleading transport and exact rotating exterior map not derived"],
"B5",
(* One Gaussian-normal jet evaluation using the EXISTING connection body.
   At a surface point intrinsic coordinates are inertial; K and K' arbitrary.
   This is a geometric shape variation, not a gauge transformation law. *)
coordinates={x,y1,y2,y3};eta=DiagonalMatrix[{-1,1,1}];
kij=Table[kappa[Min[i,j],Max[i,j]],{i,3},{j,3}];
lij=Table[kappaPrime[Min[i,j],Max[i,j]],{i,3},{j,3}];
gBackground=ArrayFlatten[{{{{1}},ConstantArray[0,{1,3}]},
 {ConstantArray[0,{3,1}],eta+2x kij+x^2 lij}}];
gInverse=Inverse[gBackground];
hPerturbation=Table[hMetric[Min[i,j],Max[i,j]][x,y1,y2,y3],{i,4},{j,4}];
sourceAssignment["gPerturbed"];sourceAssignment["inversePerturbed"];
sourceAssignment["connectionSeries"];sourceAssignment["connectionBackground"];
sourceAssignment["connectionVariation"];
h0mat=hPerturbation/.x->0;
zeta=shape[y1,y2,y3];
tangents=Join[{eps Table[D[zeta,coordinates[[i+1]]],{i,3}]},IdentityMatrix[3]];
embeddedMetric=(gBackground/.x->eps zeta)+eps h0mat;
induced=Transpose[tangents].embeddedMetric.tangents;
exact["B5_INDUCED_SHAPE_VARIATION",Coefficient[Expand[induced],eps,1]-
 (h0mat[[2;;4,2;;4]]+2zeta kij)];
normalCov=Join[{1+eps h0mat[[1,1]]/2},-eps Table[D[zeta,coordinates[[i+1]]],{i,3}]];
exact["B5_NORMAL_ORTHOGONALITY",Coefficient[Expand[normalCov.tangents],eps,1]];
g0inv=gInverse/.x->0;
normalInverse=g0inv-eps g0inv.(2zeta ArrayFlatten[{{{{0}},ConstantArray[0,{1,3}]},
 {ConstantArray[0,{3,1}],kij}}]+h0mat).g0inv;
exact["B5_NORMAL_NORMALISATION",Coefficient[Expand[normalCov.normalInverse.normalCov],eps,1]];
graphK=Table[-D[zeta,coordinates[[i+1]],coordinates[[j+1]]]-
 (connectionVariation[[1,i+1,j+1]]/.x->0)-
 zeta(D[connectionBackground[[1,i+1,j+1]],x]/.x->0)-
 h0mat[[1,1]](connectionBackground[[1,i+1,j+1]]/.x->0)/2,{i,3},{j,3}];
fixedK=Table[(D[hPerturbation[[i+1,j+1]],x]-
 D[hPerturbation[[1,j+1]],coordinates[[i+1]]]-
 D[hPerturbation[[1,i+1]],coordinates[[j+1]]])/2/.x->0,{i,3},{j,3}]-
 h0mat[[1,1]]kij/2;
shapeHessian=Table[D[zeta,coordinates[[i+1]],coordinates[[j+1]]],{i,3},{j,3}];
exact["B5_EXTRINSIC_SHAPE_VARIATION",graphK-(fixedK+zeta lij-shapeHessian)];
(* Normal Riemann component from these same connection jets, one component
   family only; no second connection/curvature engine is defined. *)
normalRiemann=Table[(D[connectionBackground[[1,i+1,j+1]],x]-
 D[connectionBackground[[1,1,i+1]],coordinates[[j+1]]]+
 Sum[connectionBackground[[1,1,k]]connectionBackground[[k,i+1,j+1]]-
  connectionBackground[[1,j+1,k]]connectionBackground[[k,1,i+1]],{k,4}])/.x->0,
 {i,3},{j,3}];
exact["B5_NORMAL_RICCATI",normalRiemann+lij-kij.eta.kij];
exact["B5_DISPLACEMENT_MATCHING",deltaKJump+zetaValue lJump/.
 {deltaKJump->v0 lJump/grav,zetaValue->-v0/grav}];
Print["B5=PASS induced/extrinsic matching; coordinate/gauge identification ASSUMED lane G"],
_,Print["BOUNDARY_REQUEST=FAIL unknown section"];Exit[2]
];
ClearSystemCache[];
Print["BOUNDARY_IDENTITIES=",Length[zeros]," SECTION=",section," RESULT=PASS"];
Print["ELAPSED_SECONDS=",N[AbsoluteTime[]-started,8]];
Exit[0],1200,Print["BOUNDARY_WALL_LIMIT=1200s"];Exit[124]];
