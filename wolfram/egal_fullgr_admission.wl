(* Lane M exact M1/M2. From repo root, through Formosa's RSS watchdog -m 4.
   No numerical backgrounds, new geometry engine, or new function definition.
   Existing selector/checker and epsilon/vorticity assignments are imported.
   ASSUMED (B1,G2): Q_mer and its coupled-symbol meaning. *)
$HistoryLength=0;
ClearAll["Global`*"];
Print["ADMISSION_START=",DateString[]," KERNEL_PID=",$ProcessID];
proofRoot=DirectoryName[$InputFileName];
sourcePath=FileNameJoin[{proofRoot,"egal_six_field.wl"}];
importing=False;
Do[
 If[MatchQ[held,HoldComplete[sourceExpressions=_;]],importing=True];
 If[!FreeQ[held,HoldPattern[sphericalSetup]],Break[]];
 If[importing,ReleaseHold[held]],
 {held,ReadList[FileNameJoin[{proofRoot,"egal_m0_general_omega.wl"}],HoldComplete[Expression]]}];
If[Length[DownValues[sourceAssignment]]!=1 || Length[DownValues[exact]]!=1,Exit[2]];
sfSource=ReadList[FileNameJoin[{proofRoot,"verify_sf_velocity_discriminator.wls"}],HoldComplete[Expression]];
Do[
 heldBody=Cases[sfSource,HoldPattern[Set[left_,right_]] /;
   HoldComplete[left]===ToExpression[name,InputForm,HoldComplete] :>
   HoldComplete[Set[left,right]],Infinity];
 If[Length[heldBody]!=1,Print["SOURCE=FAIL ",name];Exit[2]];
 AssociateTo[sourceSections,"derive_six_field_geometry"->
  Join[sourceSections["derive_six_field_geometry"],heldBody]],
 {name,{"epsilon4","vorticity","generalizedOmega"}}];

TimeConstrained[
 Print["M1=BEGIN"];
 qForm=u/ss+(1-u)ss/(ss^2-kap^2);
 exact["M1_NUMERATOR",qForm-(ss^2-kap^2 u)/(ss(ss^2-kap^2))];
 nullSet=Reduce[Exists[u,0<=u<=1 && ar^2-bi^2-kap^2 u==0 && 2 ar bi==0] &&
   kap>0 && ar^2+bi^2>0 && (ar^2-bi^2!=kap^2 || 2 ar bi!=0),{ar,bi,kap},Reals];
 Print["M1_REGULAR_NULL_SET=",InputForm[nullSet]];
 If[!TrueQ[FullSimplify[Equivalent[nullSet,
   kap>0 && bi==0 && 0<ar^2<kap^2],Element[{ar,bi,kap},Reals]]],Exit[1]];
 exact["M1_KAPPA_ZERO",(qForm/.kap->0)-1/ss];
 Print["M1_POLES_KAPPA_POSITIVE=",InputForm[Solve[ss(ss^2-kap^2)==0,ss]]];
 exact["M1_POLE_ZERO_RESIDUE",Limit[ss qForm,ss->0]-u];
 exact["M1_POLE_PLUS_RESIDUE",Limit[(ss-kap)qForm,ss->kap]-(1-u)/2];
 exact["M1_POLE_MINUS_RESIDUE",Limit[(ss+kap)qForm,ss->-kap]-(1-u)/2];
 distance2=(ar^2-bi^2-kap^2 u)^2+4 ar^2 bi^2;
 exact["M1_DISTANCE_STATIONARY",D[distance2,u]/.u->(ar^2-bi^2)/kap^2];
 exact["M1_DISTANCE_CONVEX",D[distance2,{u,2}]-2 kap^4];
 minInside=2 Abs[ar bi]/Sqrt[(ar^2+bi^2)((ar^2-bi^2-kap^2)^2+4 ar^2 bi^2)];
 exact["M1_NEAR_REAL_SCALE",FullSimplify[
   Limit[minInside/bi,bi->0,Direction->"FromAbove",Assumptions->kap>0 && 0<ar^2<kap^2 && Element[ar,Reals]]-
   2/(kap^2-ar^2),kap>0 && 0<ar^2<kap^2 && Element[ar,Reals]]];
 exact["M1_IMAGINARY_AXIS_SCALE",FullSimplify[
   Limit[(bi/(kap^2+bi^2))/bi,bi->0]-1/kap^2,kap>0]];
 exact["M1_ENDPOINT_SCALE",FullSimplify[
   Limit[minInside/.ar->kap,bi->0,Direction->"FromAbove",Assumptions->kap>0]-1/kap,kap>0]];
 Print["M1=PASS"];
 ClearSystemCache[],1200,Print["M1=TIMEOUT"];Exit[124]];

TimeConstrained[
 Print["M2=BEGIN"];
 coords={t,r,theta,phi};
 lapse=aaF[r,theta]; azimuth=bbF[r,theta]; meridian=ccF[r,theta]; drag=wdF[r,theta];
 deltaRotation=rotation-drag;
 lorentz=1/Sqrt[lapse-azimuth deltaRotation^2];
 sourceAssignment["bg"];
 g=bg/.{aa->lapse,bb->azimuth,cc->meridian,om->drag};
 positivity=r>0 && lapse>0 && azimuth>0 && meridian>0 && lapse-azimuth deltaRotation^2>0;
 sourceAssignment["epsilon4"];
 epsilon4=FullSimplify[epsilon4,positivity];
 u=lorentz {1,0,0,rotation};uCov=g.u;
 duCov=Table[D[uCov[[a]],coords[[b]]],{a,4},{b,4}];
 killingCovExpr=g.{1,0,0,rotation};
 dKillingCov=Table[D[killingCovExpr[[a]],coords[[b]]],{a,4},{b,4}];
 sourceAssignment["vorticity"];sourceAssignment["generalizedOmega"];
 vorticity=FullSimplify[vorticity,positivity];
 exact["M2_NORMALISATION",Together[uCov.u+1]];
 exact["M2_RIGID_BODY_REGRESSION",FullSimplify[vorticity-2 generalizedOmega,positivity]];
 speed2=azimuth deltaRotation^2/lapse;
 derivativeCombination=Table[deltaRotation D[Log[azimuth/lapse],coord]-
   (1+speed2)D[drag,coord],{coord,{r,theta}}];
 targetW=lorentz^2 Sqrt[lapse azimuth]/(r meridian)
   {0,derivativeCombination[[2]],-derivativeCombination[[1]],0};
 exact["M2_VORTICITY_COMPONENTS",FullSimplify[vorticity-targetW,positivity]];
 kappa2=Together[vorticity.g.vorticity];
 targetKappa2=lorentz^4 lapse azimuth/meridian
   (derivativeCombination[[1]]^2+derivativeCombination[[2]]^2/r^2);
 exact["M2_KAPPA_SQUARED",FullSimplify[kappa2-targetKappa2,positivity]];
 rhoK2=azimuth/(meridian rotation^2(1-speed2))
   (derivativeCombination[[1]]^2+derivativeCombination[[2]]^2/r^2);
 exact["M2_RHO_K_SQUARED",FullSimplify[targetKappa2/(lorentz^2 rotation^2)-rhoK2,positivity]];
 grassValues={Exp[ga[r,theta]+rp[r,theta]],
   Exp[ga[r,theta]-rp[r,theta]]r^2 Sin[theta]^2,Exp[2 al[r,theta]],wd[r,theta]};
 sourceJets=Flatten[Table[{fn[r,theta],D[fn[r,theta],r],D[fn[r,theta],theta]},
   {fn,{aaF,bbF,ccF,wdF}}]];
 grassJets=Flatten[Table[{value,D[value,r],D[value,theta]},{value,grassValues}]];
 grassRules=Thread[sourceJets->grassJets];
 grassSpeed2=Exp[-2 rp[r,theta]]r^2 Sin[theta]^2(rotation-wd[r,theta])^2;
 grassRho2=Exp[ga[r,theta]-rp[r,theta]-2 al[r,theta]]/(rotation^2(1-grassSpeed2))
   (Sin[theta]^2(2(rotation-wd[r,theta])(1-r D[rp[r,theta],r])-
       (1+grassSpeed2)r D[wd[r,theta],r])^2+
    (2(rotation-wd[r,theta])(Cos[theta]-Sin[theta]D[rp[r,theta],theta])-
       (1+grassSpeed2)Sin[theta]D[wd[r,theta],theta])^2);
 exact["M2_GRASS_REGULAR_FORM",Together[(rhoK2/.grassRules)-grassRho2]];
 exact["M2_GRASS_GAMMA",(lorentz^2/.grassRules)-
   Exp[-ga[r,theta]-rp[r,theta]]/(1-grassSpeed2)];
 flatRules=Thread[Flatten[Table[{fn[r,theta],D[fn[r,theta],r],D[fn[r,theta],theta]},
   {fn,{ga,rp,al,wd}}]]->ConstantArray[0,12]];
 flatRho2=FullSimplify[grassRho2/.flatRules];
 exact["M2_FLAT_RELATIVISTIC",flatRho2-4/(1-rotation^2 r^2 Sin[theta]^2)];
 exact["M2_NEWTONIAN_KNOWN_ANSWER",Limit[flatRho2,rotation->0]-4];
 Print["M2_NEWTONIAN_RHO_K=2"];
 sphericalValues={nu[r]+alp[r],nu[r]-alp[r],alp[r],eps rotation fdrag[r]};
 sphericalJets=Flatten[Table[{value,D[value,r],D[value,theta]},{value,sphericalValues}]];
 sphericalRules=Thread[Flatten[Table[{fn[r,theta],D[fn[r,theta],r],D[fn[r,theta],theta]},
   {fn,{ga,rp,al,wd}}]]->sphericalJets];
 slowRho2=FullSimplify[Limit[(grassRho2/.rotation->eps rotation)/.sphericalRules,eps->0]];
 slowAnswer=4(1-fdrag[r])^2 Cos[theta]^2+
   (2(1-fdrag[r])(1+r alp'[r]-r nu'[r])-r fdrag'[r])^2 Sin[theta]^2;
 exact["M2_SLOW_ISOTROPIC",slowRho2-slowAnswer];
 arealRules={alp'[r]->(Exp[-lambda]-1)/r,nu'[r]->Exp[-lambda]R nuPrime/r,
   fdrag'[r]->Exp[-lambda]R fPrime/r,fdrag[r]->f};
 slowAreal=4(1-f)^2 Cos[theta]^2+
   Exp[-2 lambda](2(1-f)(1-R nuPrime)-R fPrime)^2 Sin[theta]^2;
 exact["M2_SLOW_AREAL",Together[(slowAnswer/.arealRules)-slowAreal]];
 Print["M2_SLOW_RHO_K_SQUARED=",InputForm[slowAreal]];
 Print["M2=PASS"];
 ClearSystemCache[],1200,Print["M2=TIMEOUT"];Exit[124]];
Print["ADMISSION_EXACT_GROUPS=",Length[zeros]," PASS KERNEL_PID=",$ProcessID];
Exit[0];
