(* R2,600s,estimate<=2GiB,cap6GiB. Exact rr coefficient normal form;
   reused W2 Ricci, shared jets and W7 derivative chain, no tensor rederive. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data=Get[FileNameJoin[{stage,"six_field_e_rr.wl"}]];
raw=data["ricci"]/.Thread[data["symbols"]->data["arguments"]];
Get[FileNameJoin[{DirectoryName[$InputFileName],"six_field_ordinary_jets.wl"}]];
$Assumptions=r>0&&0<theta<Pi&&Element[{r,theta,m},Reals];
kr=FullSimplify[Coefficient[raw,D[kF[r,theta],r]]];
ktt=FullSimplify[Coefficient[raw,D[kF[r,theta],{theta,2}]]];
kt=FullSimplify[Coefficient[raw,D[kF[r,theta],theta]]];
km2=FullSimplify[Coefficient[Coefficient[raw,kF[r,theta]],m,2]];
expectedKr=D[nuF[r,theta]+psiF[r,theta]+alphaF[r,theta]+Log[r],r];
expectedM2=Exp[2alphaF[r,theta]](Exp[-2psiF[r,theta]]-
  omegaF[r,theta]^2 Exp[-2nuF[r,theta]]);
If[FullSimplify[kr-expectedKr]=!=0 || ktt=!=-1/r^2 ||
  FullSimplify[km2-expectedM2]=!=0,
  Print["ROTATING_COUNT_R2=FAIL rr coefficients ",InputForm[{kr,ktt,km2}]];Exit[1]];
Print["R2_RR_COEFFICIENTS b=",InputForm[kr]," k_thth=",InputForm[ktt],
  " k_th=",InputForm[kt]," m2_k=",InputForm[km2]];
Print["R2_NORMAL_FORM=k_r=D*k_thth-(c_m2/b)*m^2*k+remaining forcing; D=1/(r^2*b), b=d_r log(r exp(nu+psi+alpha)); only where b!=0"];
Print["R2_ROTATING_DIRECTION=outward scalar forward diffusion where b>0; inward where b<0; b=0 is not radial evolution. m2 damping has sign(g^phiphi/b); ergoregion can reverse its sign. Background timelike-fluid inequality alone does not bound b."];
staticRules=Thread[data["arguments"][[1;;24]]->
  Flatten[jets/@{v[r],al[r]+Log[r Sin[theta]],al[r],0}]];
staticB=FullSimplify[kr/.staticRules];
staticM=FullSimplify[km2/.staticRules];
If[FullSimplify[staticB-(v'[r]+2al'[r]+2/r)]=!=0 ||
  FullSimplify[staticM-1/(r^2 Sin[theta]^2)]=!=0,
  Print["ROTATING_COUNT_R2=FAIL static reduction"];Exit[1]];
Get[FileNameJoin[{DirectoryName[$InputFileName],"six_field_static_pullback.wl"}]];
pullback=Join[Thread[{v[r],v'[r],v''[r]}->jet[nu[R]/2][[{1,2,4}]]],
  Thread[{al[r],al'[r],al''[r]}->jet[Log[R/r]][[{1,2,4}]]]];
tovNu=nu'[R]->2(m[R]+4Pi R^3 p[R])/(R(R-2m[R]));
arealB=FullSimplify[staticB/.pullback/.tovNu,R>2m[R]&&r>0&&R>0];
expectedB=(2-3m[R]/R+4Pi R^2 p[R])/(r Sqrt[1-2m[R]/R]);
If[FullSimplify[arealB-expectedB,R>2m[R]&&r>0&&R>0]=!=0 ||
  !TrueQ[FullSimplify[expectedB>0,R>2m[R]&&m[R]>=0&&p[R]>=0&&r>0&&R>0]],
  Print["ROTATING_COUNT_R2=FAIL TOV sign ",InputForm[arealB]];Exit[1]];
Print["R2_STATIC_TOV=PASS b=",InputForm[expectedB],
  "; D=sqrt(F)/(r*(2-3M/R+4piR^2p))>0 for F>0,M>=0,p>=0; outward scalar diffusion, inward backward diffusion"];
flat=FullSimplify[raw/.staticRules/.{v->Function[{r},0],al->Function[{r},0]}];
fieldArguments=data["arguments"][[25;;60]];
flatK=FullSimplify[flat/.fieldRules[{0,0,r^q Y[theta],0,0,0}]];
harmonic=Y''[theta]->-Cot[theta]Y'[theta]+(m^2 Csc[theta]^2-lambda)Y[theta];
flatRatio=FullSimplify[r^(2-q)flatK/Y[theta]/.harmonic];
If[FullSimplify[flatRatio-(2q+lambda)]=!=0,
  Print["ROTATING_COUNT_R2=FAIL flat harmonic ",InputForm[flatRatio]];Exit[1]];
Print["R2_FLAT_K=PASS 2r*k_r+lambda*k=0 -> q=-lambda/2,lambda=l(l+1); nonzero homogeneous k-only modes singular at centre, decaying at infinity"];
(* Eq85: reuse its existing compactified-coordinate proof unchanged.
   It exits, so keep the new R2 results before loading it. *)
ch=Coefficient[raw,D[hF[r,theta],{r,2}]];
cp=Coefficient[raw,D[pF[r,theta],{r,2}]];
If[FullSimplify[cp-2ch]=!=0,
  Print["ROTATING_COUNT_R2=FAIL h,p principal ratio"];Exit[1]];
Print["R2_EQ85_EFFECT=only the h,p second-radial forcing changes; k_r,k_thth and m2*k coefficients unchanged. Approximation is coordinate-dependent; shared Eq85 chain verifies compactification terms."];
Print["R2_MEASURED_FACTS=the rr scalar direction does not explain collocated rr accuracy failures, marched P singularity, or worsening Eq85 accuracy. It rules out backward scalar diffusion as a static outward-marching explanation. Coupled row closure and forcing/discretisation remain unproved candidates; no measured failure attributed."];
Print["R2_BVP=collocation itself is admissible for a forward parabolic self-row with regular initial/angular data; an independent terminal value generally overdetermines it. No full coupled BVP admissibility follows from this self-row or R1."];
Put[<|"b"->kr,"k_thth"->ktt,"k_th"->kt,"m2_k"->km2,
  "static_b"->staticB,"tov_b"->expectedB,"flat_indicial"->flatRatio|>,
  FileNameJoin[{stage,"rotating_count_rr.wl"}]];
Print["ROTATING_COUNT_R2=PASS exact rr normal form; static outward diffusion; Eq85 leaves k self coefficients unchanged"];
Get[FileNameJoin[{DirectoryName[$InputFileName],"verify_six_field_eq85_chain.wls"}]];
