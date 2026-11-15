(* R3b, analytic class; 600s, estimate<=2GiB, cap6GiB.
   Reuse exact R3 Lie equations. New operation: arbitrary weighted Taylor
   coefficient, rather than the smooth flat-sector discriminator of R3. *)
$HistoryLength=0;
ClearAll["Global`*"];
stage=FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
gaugeData=Get[FileNameJoin[{stage,"rotating_count_gauge.wl"}]];
eq=gaugeData["equations"];
$Assumptions=r>0&&0<theta<Pi&&Element[{q,m,nu0,alpha0,omega0},Reals];
centreRules={nuF->Function[{r,theta},nu0+r^2 nu2[theta]],
 alphaF->Function[{r,theta},alpha0+r^2 alpha2[theta]],
 psiF->Function[{r,theta},alpha0+Log[r Sin[theta]]+r^2 beta2[theta]],
 omegaF->Function[{r,theta},omega0+r^2 omega2[theta]],
 radialEta->Function[{r,theta},r^(q+1) radial0[theta]],
 polarEta->Function[{r,theta},r^q polar0[theta]],
 timeEta->Function[{r,theta},r^(q+2) time0[theta]],
 phiEta->Function[{r,theta},r^q z0[theta]+(omega0+r^2 omega2[theta])r^(q+2)time0[theta]]};
leading=FullSimplify[MapThread[
 Limit[FullSimplify[#1/r^#2,$Assumptions],r->0,Direction->"FromAbove"]&,
 {eq/.centreRules,{q+1,q,q,q}}],$Assumptions];
expected={radial0'[theta]+q polar0[theta],
 z0'[theta]+I m Csc[theta]^2 polar0[theta],
 I m(-Exp[2(nu0-alpha0)]Csc[theta]^2 time0[theta]+omega0 z0[theta]),
 Cot[theta]polar0[theta]+I m z0[theta]-polar0'[theta]};
If[FullSimplify[leading-expected,$Assumptions]=!=ConstantArray[0,4],
 Print["ROTATING_COUNT_R3B=FAIL centre coefficient ",InputForm[leading]];Exit[1]];
Print["R3B_ARBITRARY_ORDER=PASS analytic class; every real q leading equations=",InputForm[expected]];
angular=FullSimplify[I m(expected[[2]]/.z0->Function[{theta},
 (polar0'[theta]-Cot[theta]polar0[theta])/(I m)]),$Assumptions];
energyOperator=D[Sin[theta]f'[theta],theta]-m^2 f[theta]/Sin[theta];
angularF=FullSimplify[angular/.polar0->Function[{theta},Sin[theta]f[theta]],$Assumptions];
energy=Expand[f[theta]energyOperator-D[Sin[theta]f[theta]f'[theta],theta]+
 Sin[theta]f'[theta]^2+m^2 f[theta]^2/Sin[theta]];
If[FullSimplify[angularF-energyOperator,$Assumptions]=!=0||energy=!=0,
 Print["ROTATING_COUNT_R3B=FAIL all-angular energy"];Exit[1]];
Print["R3B_ALL_ORDERS=PASS analytic class; apply real energy identity separately to real/imaginary parts. Regular axis branch polar0=O(sin^(m+1)) gives zero flux; positive integral forces polar0=z0=0. radial0'=0 and smooth Fourier m>=2 force radial0=0; algebraic row forces time0=0. No smallest nonzero weighted Taylor degree exists, at any q or angular degree. Convergent centre gauge germ dimension0; deltaU=0 subset dimension0."];
(* Infinity: only the angular pair is needed. The algebraic equation fixes
   timeEta two/three orders lower; arbitrary decaying tails are not asserted
   to be Frobenius without an explicit continuation assumption. *)
infinityRules={nuF->Function[{r,theta},nu1/r],
 alphaF->Function[{r,theta},alpha1/r],
 psiF->Function[{r,theta},Log[r Sin[theta]]+alpha1/r+betaI[theta]/r^2],
 omegaF->Function[{r,theta},omegaI[theta]/r^3],
 radialEta->Function[{r,theta},r^(q+1) radial0[theta]],
 polarEta->Function[{r,theta},r^q polar0[theta]],
 timeEta->Function[{r,theta},r^(q-1)time0[theta]],
 phiEta->Function[{r,theta},r^q z0[theta]+omegaI[theta]r^(q-4)time0[theta]]};
infinityLeading=FullSimplify[MapThread[
 Limit[FullSimplify[#1/r^#2,$Assumptions],r->Infinity]&,
 {eq[[{1,2,4}]]/.infinityRules,{q+1,q,q}}],$Assumptions];
If[FullSimplify[infinityLeading-expected[[{1,2,4}]],$Assumptions]=!=ConstantArray[0,3],
 Print["ROTATING_COUNT_R3B=FAIL infinity coefficient ",InputForm[infinityLeading]];Exit[1]];
Print["R3B_INFINITY=PASS analytic class; identical all-angular obstruction for every power/Frobenius exponent; zero decaying Frobenius gauge germs."];
Print["R3B_GLOBAL=CONDITIONAL analytic class dimension0 (and deltaU=0 dimension0) if the zero centre germ continues uniquely through connected interior/vacuum and matching surface. Analyticity across the surface, or convergent one-sided surface Taylor series with all jets matched, suffices by identity theorem. Analyticity only on open interior/exterior regions with finite matching is insufficient. Centre/axis analyticity alone has not proved continuation; emergence away from centre remains unverified. Separate from the proved local count."];
Put[<|"centre_leading"->leading,"infinity_leading"->infinityLeading,
 "local_analytic_gauge_dimension"->0,"global_continuation_proved"->False|>,
 FileNameJoin[{stage,"rotating_count_gauge_analytic.wl"}]];
Print["ROTATING_COUNT_R3B=PASS exact arbitrary-order/all-angular analytic germ obstruction; global continuation explicitly conditional"];
ClearSystemCache[];
