(* W6: residual propagation from the linearised contracted Bianchi identity.
   E_ab = delta(R_ab-8 pi S_ab), F_ab=E_ab-g_ab Tr(E)/2. On an Einstein
   background, div(F)=-8 pi delta(div T); retain that matter defect explicitly.
   Loads the staged connection, no curvature re-derivation. <2 GiB,600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
names = {{ett,etr,etth,etph},{etr,err,erth,erph},{etth,erth,ethth,ethph},{etph,erph,ethph,ephph}};
residual = Map[#[r,theta] Exp[I m phi]&,names,{2}];
residualTrace = Sum[gInverse[[a,b]]residual[[a,b]],{a,4},{b,4}];
einsteinResidual = residual-gBackground residualTrace/2;
divergence = Table[Sum[gInverse[[a,c]](D[einsteinResidual[[a,b]],coordinates[[c]]]-
  Sum[connectionBackground[[d,c,a]]einsteinResidual[[d,b]]+
    connectionBackground[[d,c,b]]einsteinResidual[[a,d]],{d,4}]),{a,4},{c,4}],{b,4}];
(* W4 coupled-symbol check selects phiphi for p. *)
solved = {ett,etr,etth,err,erph,ephph};
constraintRows = TrueQ[SixFieldAudit`constraintRows];
If[constraintRows,solved={ett,etr,etth,erth,erph,ethph}];
solvedRules = (#->Function[{r,theta},0]& /@ solved);
unusedDivergence = Simplify[divergence /. solvedRules /. phi->0];
knownDivergence = Simplify[(divergence /. phi->0)-unusedDivergence];
(* t divergence is algebraic in etphi; phi divergence is first order in
   ethetaphi. The two remaining identities propagate erth and ephph. *)
propagated = {etph[r,theta],Derivative[0,1][ethph][r,theta],
  Derivative[0,1][erth][r,theta],Derivative[1,0][erth][r,theta]};
If[constraintRows,propagated={etph[r,theta],Derivative[1,0][err][r,theta],
  Derivative[0,1][ethth][r,theta],ephph[r,theta]}];
matterDefects = Array[matterDefect,4];
coefficientMatrix = Table[Simplify[Coefficient[unusedDivergence[[b]],propagated[[j]]]],{b,4},{j,4}];
determinant = Factor[Det[coefficientMatrix]];
If[determinant === 0,Print["SIX_FIELD_BIANCHI=FAIL propagation rank"];Exit[1]];
rightHandSide = -8 Pi matterDefects-knownDivergence-(unusedDivergence-coefficientMatrix.propagated);
relations = Thread[propagated->Simplify[LinearSolve[coefficientMatrix,rightHandSide]]];
error = Simplify[(unusedDivergence+knownDivergence+8 Pi matterDefects)/.relations];
If[error =!= ConstantArray[0,4],Print["SIX_FIELD_BIANCHI=FAIL ",InputForm[error]];Exit[1]];
Print["PROPAGATION_DETERMINANT=",InputForm[determinant]];
If[constraintRows,Print["UNUSED_COMPONENTS={tphi,rr,thetatheta,phiphi}"],
  Print["UNUSED_COMPONENTS={tphi,rtheta,thetatheta,thetaphi}"]];
Print["BIANCHI_RELATIONS=",InputForm[relations]];
Put[<|"divergence"->unusedDivergence,"relations"->relations,
  "solved_residual_forcing"->knownDivergence,"matter_defects"->matterDefects|>,
  FileNameJoin[{stage,If[constraintRows,"six_field_bianchi_constraint.wl","six_field_bianchi.wl"]}]];
Print["SIX_FIELD_BIANCHI=PASS residual propagation with explicit matter defects"];
Print["DOMAIN=m!=0,r>0,axis excluded,g^phiphi!=0; propagation chart degenerates on an ergosurface"];
Print["EXPECTATION=conditional differential propagation, not unique algebraic reconstruction; requires compatible boundary data and matter continuity; no arbitrary-trial-U zero claim"];
ClearSystemCache[];
