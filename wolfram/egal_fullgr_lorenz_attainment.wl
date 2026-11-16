(* Global Lorenz attainment, exact derivation only. From repository root:
   /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
     wolfram/egal_fullgr_lorenz_attainment.wl
   Accepted order A1,A2,A4,A3,A5,A6,A7; one geometry staging/kernel.
   Signature -+++, exp(I omega t+I mm phi), omega!=0. No new functions.
   Fredholm existence/range assertions are assumptions, not symbolic checks. *)
$HistoryLength=0;
ClearAll["Global`*"];
proofRoot=DirectoryName[$InputFileName];
started=AbsoluteTime[];
Print["ATTAINMENT_START=",DateString[]," KERNEL_PID=",$ProcessID];
(* Import IL's established selector, checker, derivatives and circular setup;
   stop before the fluid covariant-derivative assignments/checks. *)
ilHeld=ReadList[FileNameJoin[{proofRoot,"egal_il92_full_gr.wl"}],HoldComplete[Expression]];
attainmentImport=False;
Do[
 If[MatchQ[held,HoldComplete[sourcePath=_;]],attainmentImport=True];
 If[MatchQ[held,HoldComplete[duCov=_;]],Break[]];
 If[attainmentImport,ReleaseHold[held/.
   "grass_il92_full_gr_geometry.mx"->"grass_fullgr_lorenz_attainment_geometry.mx"]],
 {held,ilHeld}];
If[Length[DownValues[exact]]!=1 || Length[DownValues[div]]!=1,
 Print["ATTAINMENT_IMPORT=FAIL setup"];Exit[2]];
gaugeHeld=ReadList[FileNameJoin[{proofRoot,"egal_fullgr_gauge.wl"}],HoldComplete[Expression]];
Do[
 target=ToExpression[name,InputForm,HoldComplete];
 heldBody=Cases[Join[gaugeHeld,ilHeld],HoldPattern[Set[left_,right_]] /;
   HoldComplete[left]===target :> HoldComplete[Set[left,right]],Infinity];
 If[Length[heldBody]!=1,Print["ATTAINMENT_IMPORT=FAIL ",name];Exit[2]];
 AssociateTo[sourceSections,"derive_six_field_geometry"->
  Join[sourceSections["derive_six_field_geometry"],heldBody]],
 {name,{"dh","firstZ","secondZ","vectorOperator"}}];
TimeConstrained[
 Print["A2_COMPONENT=Ricci BEGIN"];sourceAssignment["ricciBackground"];
 Print["A2_COMPONENT=Ricci END"];
 zc=Table[zeta[b][r,theta]phase,{b,4}];
 wc=Table[eta[b][r,theta]/phase,{b,4}];
 Do[
  Print["A2_COMPONENT=",label," BEGIN"];
  Block[{zc=If[label==="z",zc,wc]},
   sourceAssignment["firstZ"];sourceAssignment["secondZ"];
   sourceAssignment["vectorOperator"];
   If[label==="z",dz=firstZ;lz=vectorOperator,dw=firstZ;lw=vectorOperator]];
  Print["A2_COMPONENT=",label," END"],{label,{"z","w"}}];
 zu=gInverse.zc;wu=gInverse.wc;
 current=gInverse.(wu.dz-zu.dw);
 Do[Print["A2_CURRENT_COMPONENT=",a," READY"],{a,4}];
 exact["A2_GREEN_GENERIC_CIRCULAR",wu.lz-zu.lw-div[current]];
 reversal=DiagonalMatrix[{-1,1,1,-1}];
 exact["A2_CIRCULAR_REVERSAL",reversal.g.reversal-g];
 exact["A2_PAIRING_SYMMETRY",reversal.gInverse-Transpose[reversal.gInverse]];
 (* A1 source falloff discriminator: the null-phase K(c) map is injective.
    Vacuum reduced metric wave form and differentiated B4 are cited inputs. *)
 minkowski=DiagonalMatrix[{-1,1,1,1}];nullPhase={1,0,0,-1};
 sourceAmplitude=Array[sourceCovector,4];
 phaseK=(Outer[Times,nullPhase,sourceAmplitude]+Outer[Times,sourceAmplitude,nullPhase]-
  minkowski((minkowski.nullPhase).sourceAmplitude))/2;
 selectedK={phaseK[[1,1]],phaseK[[1,2]],phaseK[[1,3]],phaseK[[2,2]]};
 exact["A1_OUTGOING_SOURCE_INJECTION",Det[Table[D[selectedK[[a]],sourceAmplitude[[b]]],
  {a,4},{b,4}]]-1/8];
 boutOne=ampOne Exp[-I omega rstar];boutTwo=ampTwo Exp[-I omega rstar];
 exact["A2_BILINEAR_OUTGOING_FLUX",boutOne D[boutTwo,rstar]-D[boutOne,rstar]boutTwo];
 Print["A2=PASS; partner (-omega,-m), SAME radial phase; no conjugation"];
 ClearSystemCache[],1200,Print["A2=TIMEOUT"];Exit[124]];

(* A4 before trusting A3: all integer ell by an exact ladder induction.
   DLMF 10.47.1,10.50.1,10.52; h^(2) is outgoing in this time convention. *)
TimeConstrained[
 Print["A4_COMPONENT=seed BEGIN"];
 seedReg=Sin[x]/x;seedOut=I Exp[-I x]/x;
 exact["A4_SEED_REGULAR_ODE",D[seedReg,{x,2}]+2D[seedReg,x]/x+seedReg];
 exact["A4_SEED_OUTGOING_ODE",D[seedOut,{x,2}]+2D[seedOut,x]/x+seedOut];
 exact["A4_SEED_WRONSKIAN",seedReg D[seedOut,x]-D[seedReg,x]seedOut+I/x^2];
 Print["A4_COMPONENT=generic_ladder BEGIN"];
 ladderP=ell pp[x]/x-pp'[x];ladderQ=ell qq[x]/x-qq'[x];
 odeP=-2pp'[x]/x-(1-ell(ell+1)/x^2)pp[x];
 odeQ=-2qq'[x]/x-(1-ell(ell+1)/x^2)qq[x];
 ladderRules={pp'''[x]->D[odeP,x],qq'''[x]->D[odeQ,x],
  pp''[x]->odeP,qq''[x]->odeQ};
 exact["A4_LADDER_ODE",(D[ladderP,{x,2}]+2D[ladderP,x]/x+
  (1-(ell+1)(ell+2)/x^2)ladderP)//.ladderRules];
 exact["A4_LADDER_WRONSKIAN",(ladderP D[ladderQ,x]-D[ladderP,x]ladderQ-
  (pp[x]qq'[x]-pp'[x]qq[x]))//.ladderRules];
 exact["A4_REGULAR_COEFFICIENT",-2(-a0/(2(2ell+3)))-a0/(2ell+3)];
 exact["A4_RADIAL_GREEN_JUMP",I omega(-I/(omega r^2))-1/r^2];
 Print["A4=PASS all ell>=0; W_r(j_l,h_l^(2))=-I/(omega r^2)!=0"];
 ClearSystemCache[],1200,Print["A4=TIMEOUT; STOP proposed ruling: reject attainment derivation"];Exit[124]];

TimeConstrained[
 Print["A3_COMPONENT=metric_divergence BEGIN"];
 h=hPerturbation;sourceAssignment["dh"];sourceAssignment["covH"];
 htrace=Tr[gInverse.h];hbar=h-g htrace/2;
 hbarUp=gInverse.hbar.gInverse;
 constraint=Table[Sum[gInverse[[a,c]]covH[[a,b,c]],{a,4},{c,4}],{b,4}]-grad[htrace]/2;
 Do[Print["A3_CONSTRAINT_COMPONENT=",b," READY"],{b,4}];
 surfaceCurrent=hbarUp.wc;
 bulkPair=Sum[hbarUp[[a,b]]dw[[b,a]],{a,4},{b,4}];
 exact["A3_INTEGRATION_BY_PARTS",wu.constraint-div[surfaceCurrent]+bulkPair];
 wtrace=Tr[gInverse.dw];wMetric=dw+Transpose[dw];
 wK=wMetric/2-g wtrace/2;
 exact["A3_REDUCED_FUNCTIONAL",bulkPair-Sum[(gInverse.h.gInverse)[[a,b]]wK[[a,b]],{a,4},{b,4}]];
 exact["A3_DEWITT_PAIRING",bulkPair-
  (Sum[(gInverse.h.gInverse)[[a,b]]wMetric[[a,b]],{a,4},{b,4}]-htrace Tr[gInverse.wMetric]/2)/2];
 Print["A3_FUNCTIONAL=surface(w.barh)-Integral(h^{ab} K(w)_ab); no positivity claim"];
 Print["A3_RANGE=ASSUMED (Fredholm); kernel quotient alone does not prove source compatibility"];
 ClearSystemCache[],1200,Print["A3=TIMEOUT"];Exit[124]];

(* Spherical specialisation of the SAME geometry/operator: isotropic r,
   ds^2=-a(r)^2 dt^2+b(r)^2[dr^2+r^2 dOmega^2]. No new connection engine. *)
TimeConstrained[
 Print["A5_COMPONENT=spherical_pullback BEGIN"];
 sphericalRules={gam->Function[{r,theta},1/lapse[r]],rot->Function[{r,theta},0],
  ang->Function[{r,theta},0],warp->Function[{r,theta},lapse[r]scale[r]r Sin[theta]],
  mer->Function[{r,theta},scale[r]^2]};
 g=Map[Simplify,g/.sphericalRules,{2}];gInverse=Map[Simplify,gInverse/.sphericalRules,{2}];
 connectionBackground=Map[Simplify,connectionBackground/.sphericalRules,{3}];
 christoffel=connectionBackground;
 ricciBackground=Map[Simplify,ricciBackground/.sphericalRules,{2}];
 exact["A5_SPHERICAL_METRIC",g-DiagonalMatrix[{-lapse[r]^2,scale[r]^2,
  scale[r]^2 r^2,scale[r]^2 r^2 Sin[theta]^2}]];
 harmonicSecond=-Cot[theta]yy'[theta]+(mm^2 Csc[theta]^2-ll)yy[theta];
 harmonicRules={yy'''[theta]->D[harmonicSecond,theta],yy''[theta]->harmonicSecond};
 polarCov={temporal[r]yy[theta],radial[r]yy[theta],
  angular[r]yy'[theta],I mm angular[r]yy[theta]}phase;
 axialCov={0,0,-I mm axial[r]yy[theta]/Sin[theta],axial[r]Sin[theta]yy'[theta]}phase;
 Do[
  Print["A5_COMPONENT=",parity," BEGIN"];
  zc=If[parity==="polar",polarCov,axialCov];
  sourceAssignment["firstZ"];sourceAssignment["secondZ"];sourceAssignment["vectorOperator"];
  reduced=Map[Simplify,(vectorOperator/phase)//.harmonicRules];
  If[parity==="polar",
   polarRows=Map[Simplify,{Coefficient[Expand[reduced[[1]]],yy[theta]],
    Coefficient[Expand[reduced[[2]]],yy[theta]],Coefficient[Expand[reduced[[3]]],yy'[theta]]}];
   exact["A5_POLAR_SEPARATION",reduced-
    {polarRows[[1]]yy[theta],polarRows[[2]]yy[theta],polarRows[[3]]yy'[theta],I mm polarRows[[3]]yy[theta]}],
   axialRow=Simplify[Coefficient[Expand[reduced[[4]]],yy'[theta]]/Sin[theta]];
   exact["A5_AXIAL_SEPARATION",reduced-{0,0,-I mm axialRow yy[theta]/Sin[theta],axialRow Sin[theta]yy'[theta]}]];
  Print["A5_COMPONENT=",parity," END"],{parity,{"polar","axial"}}];
 Print["A5_POLAR_ROWS=",InputForm[polarRows]];
 Print["A5_AXIAL_ROW=",InputForm[axialRow]];
 alpha=lapse'[r]/lapse[r];beta=scale'[r]/scale[r];
 waveNumber=omega^2 scale[r]^2/lapse[r]^2;
 angularPotential=waveNumber-ll/r^2-2alpha(1+r beta)/r-
  6beta/r-2scale''[r]/scale[r];
 compactPolar={temporal''[r]+(2/r+beta-alpha)temporal'[r]+
   (waveNumber-ll/r^2-4alpha/r-2alpha beta-2lapse''[r]/lapse[r])temporal[r]+
   2I omega alpha radial[r],
  radial''[r]+(2/r-beta+alpha)radial'[r]+
   (waveNumber-alpha^2-lapse''[r]/lapse[r]-(ll+2)/r^2+beta^2-
    8beta/r-3scale''[r]/scale[r])radial[r]+
   2ll(1+r beta)angular[r]/r^3+2I omega scale[r]^2 alpha temporal[r]/lapse[r]^2,
  angular''[r]+(alpha-beta)angular'[r]+angularPotential angular[r]+2(1+r beta)radial[r]/r};
 exact["A5_COMPACT_RADIAL_SYSTEM",scale[r]^2 polarRows-compactPolar];
 exact["A5_COMPACT_AXIAL_SYSTEM",scale[r]^2 axialRow-
  (axial''[r]+(alpha-beta)axial'[r]+angularPotential axial[r])];
 radialUnknowns={temporal[r],radial[r],angular[r]};
 exact["A5_POLAR_PRINCIPAL",Table[D[polarRows[[a]],D[radialUnknowns[[b]],{r,2}]],{a,3},{b,3}]-IdentityMatrix[3]/scale[r]^2];
 exact["A5_AXIAL_PRINCIPAL",D[axialRow,axial''[r]]-1/scale[r]^2];
 (* Smooth-centre indicial equations. T~r^ell; R~r^q,P~p0 r^(q+1). *)
 flatRules={lapse->Function[r,1],scale->Function[r,1]};
 spatialFlat=polarRows[[{2,3}]]/.flatRules;
 indicial=Simplify[spatialFlat/.{temporal->Function[r,0],
  radial->Function[r,rr0 r^q],angular->Function[r,pp0 r^(q+1)]}];
 (* Extract the leading centre power; omega remains arbitrary and nonzero. *)
 centreMatrix=Table[Coefficient[Coefficient[Expand[Simplify[indicial[[a]]/
  If[a==1,r^(q-2),r^(q-1)]]],r,0],{rr0,pp0}[[b]]],{a,2},{b,2}];
 exact["A5_CENTRE_SPATIAL_ROOTS",(Det[centreMatrix]/.ll->ell(ell+1))-
  (q-ell+1)(q-ell-1)(q+ell)(q+ell+2)];
 exact["A5_CENTRE_GRADIENT_BRANCH",(centreMatrix/.{q->ell-1,ll->ell(ell+1)}).{ell,1}];
 exact["A5_CENTRE_SECOND_SPATIAL_BRANCH",(centreMatrix/.{q->ell+1,ll->ell(ell+1)}).{-(ell+1),1}];
 exact["A5_CENTRE_TEMPORAL_ROOTS",q(q-1)+2q-ell(ell+1)-(q-ell)(q+ell+1)];
 exact["A5_CENTRE_AXIAL_ROOTS",q(q-1)-ell(ell+1)-(q-ell-1)(q+ell)];
 exact["A5_L0_SPATIAL_ROOTS",(centreMatrix[[1,1]]/.ll->0)-(q-1)(q+2)];
 exact["A5_L1_VECTOR_HARMONIC_PRESENT",D[Cos[theta],theta]+Sin[theta]];
 Print["A5=PASS radial orders polar6 axial2 (ell>=1); ell0 polar4 only"];
 ClearSystemCache[],1200,Print["A5=TIMEOUT"];Exit[124]];

TimeConstrained[
 Print["A6_COMPONENT=fluid_diagnostic: Delta p/H=0 ASSUMED (lane G), G1 invariant"];
 (* Existing B4 TT diagnostic: a pure outgoing gauge has n_(i a_j).
   Choose the radial direction as third axis, permitted pointwise by SO(3). *)
 ttProjector=DiagonalMatrix[{1,1,0}];normal={0,0,1};gaugeAmplitude={ax,ay,az};
 gaugeSpatial=Outer[Times,normal,gaugeAmplitude]+Outer[Times,gaugeAmplitude,normal];
 exact["A6_PURE_GAUGE_TT",ttProjector.gaugeSpatial.ttProjector-
  ttProjector Tr[ttProjector.gaugeSpatial]/2];
 Print["A6=PASS conditional on G1/E/B covariance: vector resonances are pure-gauge 15/14-row kernels"];
 ClearSystemCache[],1200,Print["A6=TIMEOUT"];Exit[124]];

TimeConstrained[
 Print["A7_COMPONENT=existing_conjugate_flux BEGIN"];
 m0Held=ReadList[FileNameJoin[{proofRoot,"egal_m0_general_omega.wl"}],HoldComplete[Expression]];
 fluxHeld=Cases[m0Held,call:HoldPattern[exact["OUTGOING_GREEN_FLUX",_]] :> HoldComplete[call],Infinity];
 If[Length[fluxHeld]!=1,Print["A7_IMPORT=FAIL flux"];Exit[2]];
 zOneConjugate=Conjugate[ampOne]Exp[I omega rstar];zTwo=ampTwo Exp[-I omega rstar];
 Block[{freq=-omega},ReleaseHold[First[fluxHeld]]];
 Print["A7_NONZERO_REAL_OMEGA_FLUX=",InputForm[-2 I omega Conjugate[ampOne]ampTwo]];
 complexFlux=Exp[I Conjugate[frequency]rstar]/rstar D[Exp[-I frequency rstar]/rstar,rstar]-
  D[Exp[I Conjugate[frequency]rstar]/rstar,rstar]Exp[-I frequency rstar]/rstar;
 exact["A7_COMPLEX_FREQUENCY_FLUX",rstar^2 complexFlux+
  I(frequency+Conjugate[frequency])Exp[I(Conjugate[frequency]-frequency)rstar]];
 Print["A7=PASS wrong sesquilinear variant has nonzero outgoing infinity flux"];
 ClearSystemCache[],1200,Print["A7=TIMEOUT"];Exit[124]];
DeleteFile[cachePath];Print["ATTAINMENT_CACHE=DELETED"];
Print["ATTAINMENT_DONE=PASS EXACT_GROUPS=",Length[zeros]," KERNEL_PID=",$ProcessID,
 " PEAK_KERNEL_BYTES=",MaxMemoryUsed[]," ELAPSED_SECONDS=",N[AbsoluteTime[]-started,8]];
Exit[0];
