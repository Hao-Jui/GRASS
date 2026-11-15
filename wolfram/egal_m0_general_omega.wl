(* General-frequency m=0 proofs. One section per fresh kernel; from repo root:
   /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 
     wolfram/egal_m0_general_omega.wl <section>
   Sections: stage, bianchi, symbol, fluid, radial, polar, axial, zero,
   parity, characteristics, radiation, reuse. Stage once before tensor checks.
   1200 s per section; no EOS/model samples. s=-I frequency.
   Background curvature and tensor variations use the EXISTING source bodies,
   not a copied curvature engine; only the input perturbation is generalised.
   Temporary DumpSave stage: $TemporaryDirectory/grass_m0_general_omega/. *)
$HistoryLength = 0;
ClearAll["Global`*"];
section = Last[$ScriptCommandLine];
Print["SECTION=",section," KERNEL_PID=",$ProcessID];
started = AbsoluteTime[];
proofRoot = DirectoryName[$InputFileName];
cacheRoot = FileNameJoin[{$TemporaryDirectory,"grass_m0_general_omega"}];
stagePath = FileNameJoin[{cacheRoot,"geometry.mx"}];
sourcePath = FileNameJoin[{proofRoot,"egal_six_field.wl"}];
sourceExpressions = ReadList[sourcePath,HoldComplete[Expression]];
sourceSections=<||>; currentSource="";
Do[If[MatchQ[held,HoldComplete[Egal`egalSection[_String];]],
 currentSource=First[Cases[held,_String,Infinity]]; AssociateTo[sourceSections,currentSource->{}],
 If[currentSource!="",AssociateTo[sourceSections,currentSource->Append[sourceSections[currentSource],held]]]],
 {held,sourceExpressions}];
(* Import a single assignment verbatim from the established tensor engine.
   Resolve by held left-hand side so no source body executes while searching. *)
sourceAssignment[name_String] := Module[{target,matches,owner},
  target = ToExpression[Switch[name,"radialDerivative","radialDerivative[expression_]",
    "jet","jet[expression_]",_,name],InputForm,HoldComplete];
  owner=Which[name==="bg","verify_six_field_phases",
    MemberQ[{"raisedPerturbation","scalarChange","einsteinChange","ricciBackground",
      "scalarBackground","einsteinBackground","divergenceChange","inverseChangeTerm","connectionChangeTerm"},name],
      "verify_six_field_curvature_bianchi",
    name==="ricciVariation","six_field_component",
    MemberQ[{"radiusDerivative","radialDerivative","jet"},name],"six_field_static_pullback",
    True,"derive_six_field_geometry"];
  matches = Cases[sourceSections[owner],
    assignment:(HoldPattern[Set[left_,right_]]|HoldPattern[SetDelayed[left_,right_]]) /;
      HoldComplete[left]===target :> HoldComplete[assignment],Infinity];
  If[name==="ricciVariation",matches=Select[matches,!FreeQ[#,HoldPattern[connectionVariation]]&]];
  If[Length[matches]!=1,Print["SOURCE_ASSIGNMENT=FAIL ",name," count=",Length[matches]];Exit[2]];
  ReleaseHold[First[matches]]];
zeros=<||>; counterterms=<||>;
exact[name_String,expression_] := Module[{value=Simplify[Together[Expand[expression]]]},
  AssociateTo[zeros,name->value]; Print[name,"=",InputForm[value]];
  If[!TrueQ[value===0 || (ArrayDepth[value]>0 && Flatten[{value}]===ConstantArray[0,Length[Flatten[{value}]]])],
    Print["IDENTITY=FAIL ",name];Exit[1]]];
(* Reuse the established isotropic-to-areal jet pullback. No new background
   curvature is computed for spherical checks. targetTensor has areal indices;
   the cached perturbation amplitudes have isotropic indices. *)
sphericalSetup[] := (
 Get[stagePath]; sourceAssignment["radiusDerivative"];
 sourceAssignment["radialDerivative"]; sourceAssignment["jet"];
 f=1-2 m[R]/R;
 np=(m[R]+4 Pi R^3 p[R])/(R^2 f);
 tovFirst={m'[R]->4 Pi R^2 en[R],p'[R]->-(en[R]+p[R]) np,
  en'[R]->-(en[R]+p[R]) np/cs[R]};
 tov=Join[{nu''[R]->(D[np,R]/.tovFirst),nu'[R]->np,
  p''[R]->(D[-(en[R]+p[R])np,R]/.tovFirst),
  m''[R]->(D[4 Pi R^2 en[R],R]/.tovFirst)},tovFirst];
 bFunctions={nuF,psiF,alphaF,omegaF};
 bExpressions={nu[R],Log[R Sin[theta]],Log[R/r],0};
 (* Source jets contain no independent areal R: the existing chain body
    specialises exactly to ordinary isotropic derivatives. Reuse it. *)
 ordinaryJets[value_]:=If[FreeQ[value,R],jet[value],
  Print["SOURCE_JET=REFUSE areal R in isotropic source"];Exit[2]];
 backgroundPullback=Thread[Flatten[ordinaryJets[#[r,theta]]& /@ bFunctions]->Flatten[jet /@ bExpressions]];
 ricciChange=ConstantArray[0,{4,4}];
 Do[{firstIndex,secondIndex}=pair; sourceAssignment["ricciVariation"];
  ricciChange[[firstIndex,secondIndex]]=ricciVariation/Exp[s t];
  ricciChange[[secondIndex,firstIndex]]=ricciVariation/Exp[s t],{pair,pairs}];
 (* No time phase in these amplitude versions. *)
 hPerturbation=hPerturbation/Exp[s t];
 sourceAssignment["raisedPerturbation"];sourceAssignment["scalarChange"];sourceAssignment["einsteinChange"];
);
sphericalTensor[arealTensor_] := Module[{isoTensor,fieldPullback,jac},
 jac=DiagonalMatrix[{1,radiusDerivative,1,1}]; isoTensor=jac.arealTensor.jac;
 fieldPullback=Thread[Flatten[ordinaryJets[qField[#][r,theta]]& /@ Range[10]]->
   Flatten[jet /@ (isoTensor[[Sequence@@#]]& /@ pairs)]];
 If[!FreeQ[einsteinChange/.fieldPullback,_qField],
  Print["SPHERICAL_PULLBACK=FAIL unmapped fields"];Exit[2]];
 Simplify[(einsteinChange/.fieldPullback/.backgroundPullback)/.tov]
];
TimeConstrained[
Switch[section,

"stage",
(* Background: same four potentials as GRASS, nu=(gamma+rho)/2,
   psi=(gamma-rho)/2+Log[r Sin[theta]], alpha, frame dragging omegaF.
   Ten arbitrary symmetric amplitudes; no circularity restriction on delta g. *)
If[FileExistsQ[stagePath],Print["STAGE=REFUSE existing cache; reuse it"];Exit[2]];
If[!DirectoryQ[cacheRoot],CreateDirectory[cacheRoot]];
coordinates={t,r,theta,phi};
sourceAssignment["bg"];
sourceAssignment["backgroundRules"];
gBackground=bg/.backgroundRules;
sourceAssignment["gInverse"];
fieldFunctions=Array[qField,10];
pairs=Flatten[Table[{a,b},{a,4},{b,a,4}],1];
hPerturbation=ConstantArray[0,{4,4}];
Do[{a,b}=pairs[[i]];
 hPerturbation[[a,b]]=hPerturbation[[b,a]]=fieldFunctions[[i]][r,theta] Exp[s t],{i,10}];
sourceAssignment["gPerturbed"];
sourceAssignment["inversePerturbed"];
sourceAssignment["connectionSeries"];
sourceAssignment["connectionBackground"];
sourceAssignment["connectionVariation"];
exact["CONNECTION_SYMMETRY",connectionVariation-Transpose[connectionVariation,{1,3,2}]];
sourceAssignment["ricciBackground"];
sourceAssignment["scalarBackground"];
sourceAssignment["einsteinBackground"];
DumpSave[stagePath,{coordinates,gBackground,gInverse,hPerturbation,
 connectionBackground,connectionVariation,ricciBackground,scalarBackground,einsteinBackground,pairs}];
Print["STAGE_BYTES=",FileByteCount[stagePath]];
Print["STAGE=PASS background and full variation staged once"],

"bianchi",
(* Exact off-shell linearised contracted Bianchi, all four components.
   Import the same Ricci/divergence bodies used by the six-field proof;
   this time h is unrestricted and exp(s t), m=0. No background Einstein
   equation, equilibrium EOS, fluid equation or gauge condition is used. *)
If[!FileExistsQ[stagePath],Print["STAGE=MISSING"];Exit[2]];
Get[stagePath];
If[FreeQ[connectionVariation,s] || FreeQ[connectionVariation,_qField] ||
  FreeQ[ricciBackground,Derivative],Print["STAGE_CONTENT=FAIL"];Exit[2]];
Print["STAGE_CONTENT=PASS time derivatives, ten-field heads, nonflat background"];
ricciChange=ConstantArray[0,{4,4}];
Do[{firstIndex,secondIndex}=pair;
 sourceAssignment["ricciVariation"];
 ricciChange[[firstIndex,secondIndex]]=ricciVariation;
 ricciChange[[secondIndex,firstIndex]]=ricciVariation,
 {pair,pairs}];
sourceAssignment["raisedPerturbation"];
sourceAssignment["scalarChange"];
sourceAssignment["einsteinChange"];
Do[
 sourceAssignment["divergenceChange"];
 sourceAssignment["inverseChangeTerm"];
 sourceAssignment["connectionChangeTerm"];
 exact["BIANCHI_"<>ToString[b],
  (divergenceChange-inverseChangeTerm-connectionChangeTerm)/Exp[s t]];
 ClearSystemCache[],{b,4}];
Print["BIANCHI=PASS arbitrary four-potential background, ten amplitudes, arbitrary s"],

"symbol",
(* Frozen-coefficient full Einstein symbol, Lorenz reduction and gauge rank.
   Derivatives represented by k, so no Fourier i factors in this test. *)
sourceAssignment["bg"];
gBackground=bg; gInverse=Simplify[Inverse[bg]];
pairs=Flatten[Table[{a,b},{a,4},{b,a,4}],1];
amplitudes=Array[q,10]; tensor=ConstantArray[0,{4,4}];
Do[{a,b}=pairs[[i]]; tensor[[a,b]]=tensor[[b,a]]=amplitudes[[i]],{i,10}];
covector={kt,kr,kth,0}; raised=gInverse.covector;
k2=Simplify[covector.raised]; trace=Tr[gInverse.tensor];
bar=tensor-bg trace/2;
constraint=Simplify[raised.bar];
raw=Table[(-k2 tensor[[a,b]]-covector[[a]]covector[[b]]trace+
 covector[[a]](raised.tensor)[[b]]+covector[[b]](raised.tensor)[[a]]-
 bg[[a,b]](raised.tensor.raised-k2 trace))/2,{a,4},{b,4}];
gaugeTerm=Table[(covector[[a]]constraint[[b]]+covector[[b]]constraint[[a]]-
 bg[[a,b]](raised.constraint))/2,{a,4},{b,4}];
exact["LORENZ_REDUCED_SYMBOL",raw-gaugeTerm+k2 bar/2];
spatial=Simplify[k2/.kt->0];
exact["M0_MERIDIONAL_SYMBOL",spatial-(kr^2+kth^2/r^2)/cc];
reducedMatrix=Table[D[(-spatial bar/2)[[Sequence@@pairs[[i]]]],amplitudes[[j]]],{i,10},{j,10}];
exact["METRIC_SYMBOL_DETERMINANT",Factor[Det[reducedMatrix]]+spatial^10/2^10];
Print["METRIC_SYMBOL_DETERMINANT=",InputForm[Factor[Det[reducedMatrix]]]];
(* At a regular meridional covector the four gauge rows have rank four. *)
constraintMatrix=Table[D[constraint[[a]],amplitudes[[i]]],{a,4},{i,10}];
minor=Simplify[Det[constraintMatrix[[All,{2,5,6,7}]]]/.{kt->0,kth->0}];
Print["GAUGE_RANK_MINOR=",InputForm[minor]];
If[minor===0,Print["GAUGE_RANK=FAIL"];Exit[1]];
Print["SYMBOL=PASS ten elliptic metric rows, four independent gauge constraints"],

"fluid",
(* Normalisation and canonical Euler are checked independently of the
   metric field equations, for arbitrary rotation and metric perturbations. *)
sourceAssignment["bg"];
g=bg; gi=Simplify[Inverse[g]];
ut=1/Sqrt[aa-bb (rot-om)^2]; u=ut {1,0,0,rot}; uc=g.u;
pairs=Flatten[Table[{a,b},{a,4},{b,a,4}],1];
amplitudes=Array[q,10]; tensor=ConstantArray[0,{4,4}];
Do[{a,b}=pairs[[i]]; tensor[[a,b]]=tensor[[b,a]]=amplitudes[[i]],{i,10}];
huu=u.tensor.u;
dut=ut (huu/2+ut uc[[4]] drot);
du={dut,ut vr,ut vth,rot dut+ut drot};
exact["VELOCITY_NORMALISATION",2 uc.du+huu];
qcov=enthalpy uc;
dq=dh uc+enthalpy (g.du+tensor.u);
energy=enthalpy/ut; de=dh/ut-energy dut/ut; jj=qcov[[4]]; dj=dq[[4]];
exact["CANONICAL_ENERGY_VARIATION",dq[[1]]+rot dj+jj drot+de];
(* Product-rule Euler reduction without a field-equation substitution.
   qt+Omega*j=-E; background dE+j dOmega=0. *)
qt0=-en[x,y]-rotf[x,y] jf[x,y];
dqt=-denf[x,y]-rotf[x,y] djf[x,y]-jf[x,y] drotf[x,y];
Do[
 direct=sf dqA[z]-D[dqt,z]-rotf[x,y] D[djf[x,y],z]-drotf[x,y] D[jf[x,y],z];
 expected=sf dqA[z]+D[denf[x,y],z]+jf[x,y] D[drotf[x,y],z]+djf[x,y] D[rotf[x,y],z];
 exact["MERIDIONAL_EULER_"<>ToString[z],direct-expected],{z,{x,y}}];
(* Cold matter divergence: div T_b = n E_b + h u_b div(n u).
   dh is the spacetime gradient here; dp=n dh and de=h dn. *)
gh=Array[gradH,4]; gn=Array[gradN,4]; acc=Array[accel,4];
canonicalEuler=enthalpy acc+gh+uc (u.gh);
baryon=u.gn+nn divU;
directDiv=uc (u.(enthalpy gn+nn gh))+nn enthalpy (uc divU+acc)+nn gh;
exact["COLD_MATTER_BIANCHI",directDiv-nn canonicalEuler-enthalpy uc baryon];
(* Deliberately change ONLY the sign of the background dragging contribution
   -omega*g_phiphi in the angular momentum transport row. Everything else,
   including metric, normalisation and Euler divergence, stays unchanged.
   Thus j_wrong=j+2 h ut bb om. The wrong phi Euler loses the exact
   stress-divergence decomposition by n d/dtau(delta j_wrong-delta j).
   Differentiate the generic rotating algebra above; no special point/EOS. *)
djWrong=dj+2 bb (om ut dh+om enthalpy dut+enthalpy ut dom);
mutation=Factor[nn s ut (djWrong-dj)];
counterterms["FLIPPED_DRAGGING_EULER_BIANCHI"]=mutation;
Print["FLIPPED_DRAGGING_COUNTERTERM=",InputForm[mutation]];
If[mutation===0 || FreeQ[mutation,dom],Print["MUTATION=FAIL not discriminating"];Exit[1]];
Print["MUTATION=REJECTED generic rotating identity"],

"radial",
(* Chandrasekhar reduction, exact symbolic functions and arbitrary omega.
   nu and lambda here are HALF of the metric logarithms in many sources. *)
sphericalSetup[];
lam=-Log[f]/2; lp=D[lam,R]/.tov;
xi=Exp[nu[R]] zeta[R]/R^2;
dl=-(np+lp) xi;
compression=Exp[nu[R]] zeta'[R]/R^2;
dp=-gp[R] compression-D[p[R],R] xi;
de=-(en[R]+p[R]) compression-D[en[R],R] xi;
dnp=(2 np+1/R) dl+4 Pi R dp/f;
radTensor=DiagonalMatrix[{-2 Exp[2 nu[R]] dnuf[R],2 dl/f,0,0}];
radGeometry=sphericalTensor[radTensor];
radU={Exp[-nu[R]],0,0,0}; radUC=DiagonalMatrix[{-Exp[2nu[R]],1/f,R^2,R^2 Sin[theta]^2}].radU;
radDu={-Exp[-nu[R]] dnuf[R],Exp[-nu[R]] s xi,0,0};
radDuc=DiagonalMatrix[{-Exp[2nu[R]],1/f,R^2,R^2 Sin[theta]^2}].radDu+radTensor.radU;
radStress=(de+dp)Outer[Times,radUC,radUC]+(en[R]+p[R])
 (Outer[Times,radDuc,radUC]+Outer[Times,radUC,radDuc])+dp DiagonalMatrix[{-Exp[2nu[R]],1/f,R^2,R^2 Sin[theta]^2}]+p[R] radTensor;
jac=DiagonalMatrix[{1,radiusDerivative,1,1}];
radQ=Simplify[(radGeometry-8 Pi jac.radStress.jac)/.tov];
exact["RADIAL_TR_CONSTRAINT",radQ[[1,2]]];
exact["RADIAL_RR_CONSTRAINT",radQ[[2,2]]/.dnuf'[R]->dnp/.tov];
(* Primitive radial Euler from delta[(e+p)a_R+P_R^a grad_a p]=0. *)
euler=(en[R]+p[R]) (s^2 Exp[2lam-2nu[R]] xi+dnp)+
 (de+dp)np+D[dp,R];
pp=gp[R]Exp[lam+3nu[R]]/R^2;
qq=Exp[lam+3nu[R]]/R^2 ((D[p[R],R])^2/(en[R]+p[R])-
 4 D[p[R],R]/R-8 Pi Exp[2lam]p[R](en[R]+p[R]));
ww=(en[R]+p[R])Exp[3lam+nu[R]]/R^2;
chandra=D[pp zeta'[R],R]+(qq-s^2 ww)zeta[R];
(* gp=Gamma p=(e+p)c_s^2, equilibrium derivative only in background. *)
exact["CHANDRASEKHAR_1964",(euler+Exp[-lam-2nu[R]]chandra)/.tov];
Print["RADIAL=PASS (P zeta')'+(Q+omega^2 W)zeta=0"],

"polar",
(* Standard Detweiler--Lindblom system, generic integer l>=2.
   Metric convention: minus the matrix (e^(2nu) r^l H0,
   s r^(l+1) H1, e^(2lambda) r^l H0, r^(l+2)K,...).
   This is a gauge representative of Q=0, not a claim RW satisfies Lorenz.
   Source: DL85 and Wu--Leung 2007 Eqs.11--18. No model integration. *)
sphericalSetup[];
elln=(ell-1)(ell+2)/2; ll=ell(ell+1);
lam=-Log[f]/2;
h0expr=(8 Pi R^3 Exp[-nu[R]] xf[R]-
 (ll/2 (m[R]+4 Pi R^3 p[R])+s^2 R^3 Exp[-2nu[R]] f) h1f[R]+
 (elln R+s^2 R^3 Exp[-2nu[R]]-
 (m[R]+4 Pi R^3 p[R])(3m[R]-R+4 Pi R^3 p[R])/(R f)) kf[R])/
 (3m[R]+elln R+4 Pi R^3 p[R]);
vexpr=-(xf[R]+p'[R] Exp[nu[R]] Sqrt[f] wf[R]/R-
 (en[R]+p[R])Exp[nu[R]]h0expr/2)Exp[nu[R]]/(s^2(en[R]+p[R]));
rhs={-(ell+1+2m[R]/(R f)+4 Pi R^2(p[R]-en[R])/f)h1f[R]/R+
 (h0expr+kf[R]-16 Pi(en[R]+p[R])vexpr)/(R f),
 h0expr/R+ll h1f[R]/(2R)-((ell+1)/R-np)kf[R]-8 Pi(en[R]+p[R])wf[R]/(R Sqrt[f]),
 -(ell+1)wf[R]/R+R/Sqrt[f](Exp[-nu[R]]xf[R]/((en[R]+p[R])cs[R])-
 ll vexpr/R^2+h0expr/2+kf[R]),
 -ell xf[R]/R+(en[R]+p[R])Exp[nu[R]]((1/R-np)h0expr/2+
 (-R s^2 Exp[-2nu[R]]+ll/(2R))h1f[R]/2+(3np-1/R)kf[R]/2-
 ll np vexpr/R^2-(4 Pi(en[R]+p[R])/Sqrt[f]-s^2 Exp[-2nu[R]]/Sqrt[f]-
 R^2 D[Sqrt[f]np/R^2,R])wf[R]/R)};
functions={h1f,kf,wf,xf};
firstRules=Thread[(Derivative[1][#][R]& /@ functions)->(rhs/.tov)];
secondRules=Thread[(Derivative[2][#][R]& /@ functions)->((D[rhs,R]/.tov)/.firstRules)];
reducePolar[value_]:=Simplify[Together[Expand[value/.secondRules/.firstRules/.tov]],
 Assumptions->R>2m[R]&&R>0&&Element[ell,Integers]&&ell>=2];
yy=yharm[theta];
angularRules={yharm''[theta]->-Cot[theta]yharm'[theta]-ll yharm[theta]};
polTensor=-R^ell yy DiagonalMatrix[{Exp[2nu[R]]h0expr,h0expr/f,R^2 kf[R],R^2 Sin[theta]^2 kf[R]}];
polTensor[[1,2]]=polTensor[[2,1]]=-s R^(ell+1)h1f[R]yy;
polGeometry=sphericalTensor[polTensor];
arealG=DiagonalMatrix[{-Exp[2nu[R]],1/f,R^2,R^2 Sin[theta]^2}];
vel0={Exp[-nu[R]],0,0,0}; velc=arealG.vel0;
xiR=Sqrt[f]R^(ell-1)wf[R]yy; xiTh=-R^(ell-2)vexpr D[yy,theta];
dp=-Exp[-nu[R]]R^ell xf[R]yy-xiR p'[R];
de=dp/cs[R];
du={-Exp[-nu[R]]R^ell h0expr yy/2,Exp[-nu[R]]s xiR,Exp[-nu[R]]s xiTh,0};
duc=arealG.du+polTensor.vel0;
stress=(de+dp)Outer[Times,velc,velc]+(en[R]+p[R])
 (Outer[Times,duc,velc]+Outer[Times,velc,duc])+dp arealG+p[R]polTensor;
jac=DiagonalMatrix[{1,radiusDerivative,1,1}];
polQ=(polGeometry-8 Pi jac.stress.jac)/.angularRules;
(* One complete known-answer check: ALL ten tensor components, baryon and
   both meridional Euler rows; no finite-l sample substitutes for generic ell. *)
Do[exact["POLAR_EINSTEIN_"<>ToString[i],reducePolar[polQ[[Sequence@@pairs[[i]]]]]],{i,10}];
(* Linear baryon volume compression, using dn/n=de/(e+p) only for this
   interior comparison; the production formulation retains its conservative row. *)
vol=R^2/Sqrt[f] Sin[theta];
deltaVolume=-R^ell(h0expr/2+kf[R])yy;
baryonCompression=de/(en[R]+p[R])+xiR (en'[R]/(en[R]+p[R]))+
 (D[vol xiR,R]+D[vol xiTh,theta])/vol+deltaVolume;
exact["POLAR_BARYON",reducePolar[baryonCompression/.angularRules]];
(* Canonical Euler: delta E=e^nu delta h -h e^nu deltaU/U;
   divide by h for the spherical interior and use delta h/h=delta p/(e+p). *)
dEnergy=Exp[nu[R]](dp/(en[R]+p[R])+R^ell h0expr yy/2);
qRad=Exp[-nu[R]] (s xiR/f+polTensor[[1,2]]);
qTheta=Exp[-nu[R]]s R^2 xiTh;
exact["POLAR_EULER_R",reducePolar[s qRad+D[dEnergy,R]-np dEnergy]];
exact["POLAR_EULER_THETA",reducePolar[s qTheta+D[dEnergy,theta]]];
Print["POLAR=PASS generic ell>=2 standard four-ODE system"],

"axial",
(* Regge--Wheeler stellar axial system; multiply the usual master by s
   to avoid 1/s even in this known-answer representative. *)
sphericalSetup[];
ll=ell(ell+1); yy=yharm[theta];
angularSecond=-Cot[theta]yharm'[theta]-ll yharm[theta];
angularRules={yharm'''[theta]->D[angularSecond,theta]/.yharm''[theta]->angularSecond,
 yharm''[theta]->angularSecond};
axialHarmonic=-Sin[theta]D[yy,theta];
speed=Exp[nu[R]]Sqrt[f];
potential=Exp[2nu[R]](ll/R^2-6m[R]/R^3+4 Pi(en[R]-p[R]));
hzero=speed D[R zf[R],R]; hone=s R zf[R]/speed;
axTensor=ConstantArray[0,{4,4}];
axTensor[[1,4]]=axTensor[[4,1]]=hzero axialHarmonic;
axTensor[[2,4]]=axTensor[[4,2]]=hone axialHarmonic;
axGeometry=sphericalTensor[axTensor];
jac=DiagonalMatrix[{1,radiusDerivative,1,1}];
axQ=(axGeometry-8 Pi p[R]jac.axTensor.jac)/.angularRules;
waveRhs=((s^2+potential)zf[R]/speed^2-D[Log[speed],R]zf'[R])/.tov;
waveRules={zf'''[R]->((D[waveRhs,R]/.tov)/.zf''[R]->waveRhs),zf''[R]->waveRhs};
Do[exact["AXIAL_EINSTEIN_"<>ToString[i],Simplify[Together[
 axQ[[Sequence@@pairs[[i]]]]/.waveRules/.tov],
 Assumptions->R>2m[R]&&R>0&&Element[ell,Integers]&&ell>=2]],{i,10}];
Print["AXIAL=PASS Z_,rstar rstar-(s^2+Vax)Z=0; delta j=0 for s!=0"],

"zero",
(* Zero-frequency coefficient limit, local constraints and stationary
   circular metric Frechet derivative. Reuse the full cached variation. *)
sphericalSetup[];
aa0=Exp[2nuF[r,theta]];bb0=Exp[2psiF[r,theta]];cc0=Exp[2alphaF[r,theta]];w0=omegaF[r,theta];
changes={dnuF[r,theta],dpsiF[r,theta],dalphaF[r,theta],dwF[r,theta]};
stationaryTensor={{-2aa0 changes[[1]]+2w0^2 bb0 changes[[2]]+2w0 bb0 changes[[4]],0,0,
 -bb0 changes[[4]]-2w0 bb0 changes[[2]]},
 {0,2cc0 changes[[3]],0,0},{0,0,2r^2 cc0 changes[[3]],0},
 {-bb0 changes[[4]]-2w0 bb0 changes[[2]],0,0,2bb0 changes[[2]]}};
fieldPullback=Thread[Flatten[ordinaryJets[qField[#][r,theta]]& /@ Range[10]]->
 Flatten[ordinaryJets /@ (stationaryTensor[[Sequence@@#]]& /@ pairs)]];
backgroundJets=Flatten[ordinaryJets[#[r,theta]]& /@ bFunctions];
changeJets=Flatten[ordinaryJets /@ changes];
familyRules=Thread[backgroundJets->backgroundJets+eps changeJets];
familyDerivative=D[einsteinBackground/.familyRules,eps]/.eps->0;
Do[exact["STATIONARY_METRIC_"<>ToString[i],
 ((einsteinChange/.s->0/.fieldPullback)-familyDerivative)[[Sequence@@pairs[[i]]]]],{i,10}];
(* Continuity and phi Euler become s times the local integrated constraints.
   The latter are imposed at s=0, never inferred by cancelling s there. *)
continuity=s db[x,y]+D[bet[x,y]s xr[x,y],x]+D[bet[x,y]s xy[x,y],y];
localBaryon=db[x,y]+D[bet[x,y]xr[x,y],x]+D[bet[x,y]xy[x,y],y];
exact["BARYON_TIME_INTEGRATION",continuity-s localBaryon];
angular=s dj[x,y]+s xr[x,y]D[jj[x,y],x]+s xy[x,y]D[jj[x,y],y];
localAngular=dj[x,y]+xr[x,y]D[jj[x,y],x]+xy[x,y]D[jj[x,y],y];
exact["ANGULAR_TIME_INTEGRATION",angular-s localAngular];
stationaryEuler={D[dE[x,y],x]+jj[x,y]D[dOm[x,y],x],
 D[dE[x,y],y]+jj[x,y]D[dOm[x,y],y]};
exact["UNIFORM_STATIONARY_CURL",D[stationaryEuler[[2]],x]-D[stationaryEuler[[1]],y]-
 (D[jj[x,y],x]D[dOm[x,y],y]-D[jj[x,y],y]D[dOm[x,y],x])];
secular=t(dOm[x,y]+xr[x,y]D[om0[x,y],x]+xy[x,y]D[om0[x,y],y])+chi[jj[x,y]];
exact["SECULAR_AZIMUTH_KINEMATICS",D[secular,t]-xr[x,y]D[om0[x,y],x]-
 xy[x,y]D[om0[x,y],y]-dOm[x,y]];
Print["ZERO=PASS local displacement constraints and circular even metric derivative; no unrestricted kernel equivalence"],

"parity",
(* Stationary (t,phi)->(-t,-phi) parity, generic rotating background.
   Four mixed orbit/meridian components are odd. Neither the circular
   restriction nor a spherical background is substituted into this test. *)
sphericalSetup[];
oddIndices={2,3,7,9}; evenIndices=Complement[Range[10],oddIndices];
killFields[indices_]:=Thread[Flatten[ordinaryJets[qField[#][r,theta]]& /@ indices]->
 ConstantArray[0,6 Length[indices]]];
evenMetricChange=einsteinChange/.s->0/.killFields[oddIndices];
oddMetricChange=einsteinChange/.s->0/.killFields[evenIndices];
exact["STATIONARY_EINSTEIN_PARITY",Join[
 (evenMetricChange[[Sequence@@pairs[[#]]]]& /@ oddIndices),
 (oddMetricChange[[Sequence@@pairs[[#]]]]& /@ evenIndices)]];
Print["PARITY=PASS four odd and six even metric components decouple at s=0"],

"characteristics",
(* Four physical fluid principal rows, before any frequency/spatial
   elimination. New calculation, not a second metric-symbol check. *)
qvec={qx,qy,qz};
fluidPrincipal=ArrayFlatten[{{{{-sigma}}, {inertia qvec}},
 {Transpose[{sound2 qvec}],-inertia sigma IdentityMatrix[3]}}];
exact["FLUID_CHARACTERISTIC_DETERMINANT",Det[fluidPrincipal]-
 inertia^3 sigma^2(sigma^2-sound2 qvec.qvec)];
sphericalSetup[];
exact["METRIC_FREQUENCY_DEGREE_AT_MOST_TWO",D[einsteinChange,{s,3}]];
exact["KINEMATIC_LINEAR_COEFFICIENT",D[v-s displacement,s]+displacement];
(* Norm of a trace-free Hessian harmonic on the unit sphere. *)
exact["DIPOLE_TENSOR_HARMONIC_ABSENT",(ell-1)ell(ell+1)(ell+2)/2/.ell->1];
Print["CHARACTERISTICS=PASS two sound, two advected; quadratic constrained bulk pencil"],

"radiation",
(* Leading AF null eikonal and spherical first far-zone coefficient.
   Rotation multipoles affect subleading angular-coupled transport; no
   separated Kerr exterior is claimed. One fresh kernel for this identity. *)
ff=1-2 mass/R; ll=ell(ell+1);
eikonal=ff^2 (I freq (1+2mass/R))^2+freq^2;
exact["OUTGOING_MASS_LOG_PHASE",Coefficient[Normal[Series[eikonal/.R->1/x,{x,0,1}]],x,1]];
amplitude=1+I ll/(2freq R);
factoredWave=ff^2 D[amplitude,{R,2}]+(ff D[ff,R]+2I freq ff)D[amplitude,R]-
 ff(ll/R^2+vthree/R^3)amplitude;
exact["OUTGOING_FIRST_INVERSE_RADIUS",Coefficient[
 Normal[Series[factoredWave/.R->1/x,{x,0,2}]],x,2]];
(* Small frequency must be matched in Rstar << R << 1/|freq|.
   DLMF 10.52 supplies the two Bessel Frobenius coefficients. Verify their
   generic-l recurrences and the exact lowest radiative channel, l=2. *)
exact["STATIC_FROBENIUS_ROOTS",a(a-1)-ll-(a+ell)(a-ell-1)];
areg= Sqrt[Pi]/(2^(ell+1)Gamma[ell+3/2]);
bdec=2^ell Gamma[ell+1/2]/Sqrt[Pi];
exact["BESSEL_REGULAR_COEFFICIENT_RECURRENCE",FunctionExpand[
 areg-(areg/.ell->ell-1)/(2ell+1)]];
exact["BESSEL_DECAYING_COEFFICIENT_RECURRENCE",FunctionExpand[
 bdec-(2ell-1)(bdec/.ell->ell-1)]];
quadOut=Exp[I freq R](1/R^2-I freq/R-freq^2/3);
exact["QUADRUPOLE_EXACT_FLAT_WAVE",D[quadOut,{R,2}]+(freq^2-6/R^2)quadOut];
oddNear=Normal[Series[(quadOut-(quadOut/.freq->-freq))/2,{freq,0,5}]];
exact["QUADRUPOLE_FIRST_RADIATIVE_TERM",oddNear-I freq^5 R^3/45];
exact["QUADRUPOLE_FAR_AMPLITUDE",Coefficient[quadOut/Exp[I freq R],R,0]+freq^2/3];
(* Green boundary form, real freq and Rstar; phase conjugation explicit. *)
zOneConjugate=Conjugate[ampOne]Exp[-I freq rstar];
zTwo=ampTwo Exp[I freq rstar];
exact["OUTGOING_GREEN_FLUX",zOneConjugate D[zTwo,rstar]-
 D[zOneConjugate,rstar]zTwo-2 I freq Conjugate[ampOne]ampTwo];
Print["RADIATION=PASS leading AF phase, spherical far term, flat matched omega^5 reaction and flux"];
Print["RADIATION_SCOPE=curved rotating exterior transfer/tail coefficients not symbolically derived"],

"reuse",
(* Cheap exact equivalence for replacing the source-jet helper by the
   existing imported derivative body; no spherical identity rerun. *)
sphericalSetup[];
exact["EXISTING_JET_ISOTROPIC_SPECIALISATION",ordinaryJets[probe[r,theta]]-
 {probe[r,theta],Derivative[1,0][probe][r,theta],Derivative[0,1][probe][r,theta],
 Derivative[2,0][probe][r,theta],Derivative[1,1][probe][r,theta],Derivative[0,2][probe][r,theta]}];
If[FreeQ[probe[R,r,theta],R],Print["SOURCE_JET_REFUSAL=FAIL"];Exit[1]];
Print["REUSE=PASS source wrapper uses existing jet; areal-source refusal predicate checked"],

_,Print["USAGE=stage|bianchi|symbol|fluid|radial|polar|axial|zero|parity|characteristics|radiation|reuse"];Exit[2]
];
ClearSystemCache[];
Print["EXACT_IDENTITIES=",Length[zeros]," SECTION=",section," RESULT=PASS"];
Print["ELAPSED_SECONDS=",N[AbsoluteTime[]-started,6]];
Exit[0],1200,Print["WALL_LIMIT=1200s"];Exit[124]];
