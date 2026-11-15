(* W5: regularity and neutral exterior conditions from the staged W2 operator.
   The flat operator is the leading operator at a smooth centre and at an
   asymptotically flat exterior. Finite-dimensional indicial sectors are
   checked against the full angular expression, not angular samples alone.
   These are necessary leading-sector conditions, not a sufficiency theorem
   for the coupled boundary problem. The static three-field discretisation
   missed G2; see records/neutral/six_field.md before reusing its candidate rows.
   Estimate <2 GiB,600 s; history disabled; run only through the owner watchdog. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
names = {"tt","tr","tth","tph","rr","rth","rph","thth","thph","phph"};
$Assumptions = r>0 && 0<theta<Pi && Element[{r,theta,q},Reals];
fail[label_, evidence_] := (Print[label,"=FAIL ",InputForm[evidence]];Exit[1]);
assert[label_, condition_, evidence_:{}] :=
  If[!TrueQ[condition],fail[label,evidence]];
zeroQ[expression_] := And@@(TrueQ[FullSimplify[#==0,$Assumptions]]& /@ Flatten[{expression}]);
Get[FileNameJoin[{DirectoryName[$InputFileName],"six_field_ordinary_jets.wl"}]];
data = Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
fieldArguments = data["arguments"][[25;;60]];
flatRules = Thread[data["arguments"][[1;;24]]->
  Flatten[jets /@ {0,Log[r Sin[theta]],0,0}]];
ricciFlat = Table[
  data = Get[FileNameJoin[{stage,"six_field_e_"<>name<>".wl"}]];
  FullSimplify[data["ricci"] /. Thread[data["symbols"]->data["arguments"]] /. flatRules,
    $Assumptions],{name,names}];
assert["BOUNDARY_FLAT_BACKGROUND",FreeQ[ricciFlat,nuF|psiF|alphaF|omegaF],ricciFlat];
(* Optional caller reuses this exact leading-operator body, without repeating
   W5's finite-sector tests. Ordinary W5 execution is unchanged. *)
If[TrueQ[RotatingCount`ExportFlatOnly],
  Put[<|"names"->names,"ricci"->ricciFlat,"arguments"->fieldArguments|>,
    FileNameJoin[{stage,"rotating_count_flat.wl"}]];
  Throw["ROTATING_COUNT_FLAT_REUSE",RotatingCount`ExportFlatOnly]];

(* Cartesian transformation tests the tensor, including its constrained zero
   components. A sin^m factor in a coordinate amplitude alone is insufficient. *)
cp = (zeta+1/zeta)/2; sp = (zeta-1/zeta)/(2 I);
jacobian = {{1,0,0,0},{0,Sin[theta]cp,Sin[theta]sp,Cos[theta]},
  {0,Cos[theta]cp/r,Cos[theta]sp/r,-Sin[theta]/r},
  {0,-sp/(r Sin[theta]),cp/(r Sin[theta]),0}};
flatTensor = (hPerturbation /. phi->0) /.
  {nuF[r,theta]->0,psiF[r,theta]->Log[r Sin[theta]],
   alphaF[r,theta]->0,omegaF[r,theta]->0};
axisCartesian[mode_, values_] := FullSimplify[
  (Transpose[jacobian].(flatTensor /. Thread[(#[r,theta]& /@ fieldFunctions)->values]).jacobian)*zeta^mode /.
    r->1 /. theta->ArcSin[x],0<x<1];
axisSmoothQ[tensor_,mode_] := Module[{polynomial,coefficient},
  polynomial = Expand[tensor];
  And@@Flatten[Table[
    coefficient = FullSimplify[Coefficient[polynomial[[a,b]],zeta,n],0<x<1];
    If[coefficient===0,True,
      (n==0 || zeroQ[Normal[Series[coefficient,{x,0,n-1}]]]) &&
      zeroQ[(coefficient /. x->-x)-(-1)^n coefficient]],
    {a,4},{b,4},{n,0,mode+2}]]];
Do[
  regularAxisValues = Sin[theta]^mode {hh,pp,kk,ll,
    Sin[theta]^2 Cos[theta]mm,Sin[theta]^2 av};
  Do[
    basisTensor = axisCartesian[mode,regularAxisValues /.
      Thread[{hh,pp,kk,ll,mm,av}->IdentityMatrix[6][[field]]]];
    assert["BOUNDARY_AXIS_CARTESIAN",axisSmoothQ[basisTensor,mode],{mode,field}],{field,6}];
  badM = axisCartesian[mode,{0,0,0,0,Sin[theta]^mode Cos[theta],0}];
  badA = axisCartesian[mode,{0,0,0,0,0,Sin[theta]^mode}];
  assert["BOUNDARY_AXIS_REFUSAL",!axisSmoothQ[badM,mode] && !axisSmoothQ[badA,mode],mode];
  Print["AXIS m=",mode," independent Cartesian-smooth factors={sin^m,sin^m,sin^m,sin^m,sin^(m+2),sin^(m+2)}; paper-factor Mhat/ahat refused"],
  {mode,2,5}];
Print["SIX_FIELD_AXIS_CARTESIAN=PASS"];

(* Exact scalar indicial polynomials, using all ten derived Ricci components. *)
Do[
  scalarValues = r^q Sin[theta]^mode {1,-1,-1,0,0,0};
  scalarEquations = FullSimplify[ricciFlat /. m->mode /. fieldRules[scalarValues],$Assumptions];
  radialPolynomial = FullSimplify[r^(2-q)scalarEquations[[1]]/Sin[theta]^mode,$Assumptions];
  assert["BOUNDARY_SCALAR_RADIAL",zeroQ[radialPolynomial-(q-mode)(q+mode+1)],{mode,radialPolynomial}];
  Do[assert["BOUNDARY_SCALAR_LIMIT",zeroQ[scalarEquations /. q->root],{mode,root}],
    {root,{mode,-mode-1}}];
  axisEquations = ricciFlat /. m->mode /. fieldRules[Sin[theta]^q {1,-1,-1,0,0,0}];
  axisPolynomial = FullSimplify[Limit[FullSimplify[
    r^2 Sin[theta]^(2-q)axisEquations[[1]],$Assumptions],theta->0,Direction->"FromAbove"]];
  assert["BOUNDARY_SCALAR_AXIS",zeroQ[axisPolynomial-(q^2-mode^2)],{mode,axisPolynomial}];
  Print["SCALAR_INDICIAL m=",mode," centre/exterior=",InputForm[Factor[radialPolynomial]],
    " axis=",InputForm[Factor[axisPolynomial]]],{mode,2,5}];
Print["SIX_FIELD_SCALAR_INDICIAL=PASS"];

(* A determinant of independent rows supplies a superset of rank-loss roots.
   Every retained null vector must also annihilate the unsampled operator. *)
indicialSystem[values_,amplitudes_,mode_] := Module[
  {expression,matrix,sampled,reduced,pivots,polynomial,roots,answer={},basis},
  expression = FullSimplify[(ricciFlat /. m->mode /. fieldRules[values]) /. r->1,
    0<theta<Pi && Element[q,Reals]];
  matrix = Table[Coefficient[expression[[component]],amplitude],
    {component,Length[names]},{amplitude,amplitudes}];
  sampled = Join@@Table[FullSimplify[matrix /. theta->ArcCos[point]],
    {point,{0,1/5,3/5,4/5,12/13}}];
  reduced = RowReduce[Transpose[sampled /. q->17]];
  pivots = Flatten[Table[Position[reduced[[i]],entry_/;entry=!=0,{1},1,Heads->False],{i,Length[reduced]}]];
  assert["BOUNDARY_INDICIAL_GENERIC_RANK",Length[pivots]===Length[amplitudes],{mode,pivots}];
  polynomial = Factor[Numerator[Together[Det[sampled[[pivots]]]]]];
  assert["BOUNDARY_INDICIAL_DETERMINANT",polynomial=!=0,{mode,polynomial}];
  roots = DeleteDuplicates[Refine[q /. Solve[polynomial==0,q],$Assumptions]];
  Do[
    basis = NullSpace[FullSimplify[sampled /. q->root]];
    If[Length[basis]>0,
      assert["BOUNDARY_INDICIAL_FULL_ANGULAR",
        And@@(zeroQ[(matrix /. q->root).#]& /@ basis),{mode,root,basis}];
      AppendTo[answer,<|"power"->root,"basis"->basis|>]],{root,roots}];
  <|"determinant"->polynomial,"modes"->answer|>];

coordinatesCartesian = {xx,yy,zz};
radiusSquared = xx^2+yy^2+zz^2;
azimuthalPolynomial[mode_] := (xx+I yy)^mode;
radialVector = {xx,yy,zz}; azimuthalVector = {-yy,xx,0};
gravityCartesian[mode_] := Join[
  {-2 H azimuthalPolynomial[mode]radiusSquared^((q-mode)/2)},
  Flatten[2 P azimuthalPolynomial[mode]radiusSquared^((q-mode)/2)IdentityMatrix[3]+
    2(K-P)azimuthalPolynomial[mode]radiusSquared^((q-mode-2)/2)Outer[Times,radialVector,radialVector]-
    I A azimuthalPolynomial[mode]radiusSquared^((q-mode-2)/2)
      (Outer[Times,radialVector,azimuthalVector]+Outer[Times,azimuthalVector,radialVector])]];
vectorCartesian[mode_] := I azimuthalPolynomial[mode](
  L0 radiusSquared^((q-mode-1)/2)radialVector+
  radiusSquared^((q-mode-3)/2)(L2 zz^2 radialVector+M0 {zz^2 xx,zz^2 yy,-(xx^2+yy^2)zz}));
cartesianToSpherical[expression_] := FullSimplify[expression /.
  Thread[coordinatesCartesian->r {Sin[theta]cp,Sin[theta]sp,Cos[theta]}],
  $Assumptions && zeta!=0];

(* Divisibility by r^2 certifies a Cartesian polynomial. Filtering the full
   null space, rather than individual generators, preserves cancellations. *)
smoothSubspace[entry_,cartesian_,amplitudes_,parity_] := Module[
  {power=entry["power"],basis=entry["basis"],parameters,cart,remainders={},
   numerator,denominator,remainder,coefficients,matrix,combinations},
  If[!IntegerQ[power] || !EvenQ[power-parity],Return[{}]];
  parameters = Array[regularCoefficient,Length[basis]];
  cart = Together[cartesian /. q->power /. Thread[amplitudes->Transpose[basis].parameters]];
  Do[
    numerator = Numerator[component]; denominator = Denominator[component];
    assert["BOUNDARY_CARTESIAN_RATIONAL",
      PolynomialQ[numerator,coordinatesCartesian] && PolynomialQ[denominator,coordinatesCartesian],
      {power,component}];
    remainder = Last[PolynomialReduce[numerator,{denominator},coordinatesCartesian]];
    If[remainder=!=0,remainders=Join[remainders,
      Last /@ CoefficientRules[Expand[remainder],coordinatesCartesian]]],{component,cart}];
  If[remainders==={},Return[basis]];
  matrix = Table[Coefficient[coefficient,parameter],{coefficient,remainders},{parameter,parameters}];
  combinations = NullSpace[matrix];
  (Transpose[basis].#&) /@ combinations];

boundaryResults = Association[];
Do[
  gravityValues = {H r^q Sin[theta]^mode,P r^q Sin[theta]^mode,
    K r^q Sin[theta]^mode,0,0,A r^(q-1)Sin[theta]^(mode+2)};
  vectorValues = {0,0,0,r^q Sin[theta]^mode(L0+L2 Cos[theta]^2),
    M0 r^(q+1)Sin[theta]^(mode+2)Cos[theta],0};
  transformedGravity = zeta^mode Transpose[jacobian].
    (flatTensor /. Thread[(#[r,theta]& /@ fieldFunctions)->gravityValues]).jacobian;
  transformedVector = zeta^mode Transpose[jacobian].
    (flatTensor /. Thread[(#[r,theta]& /@ fieldFunctions)->vectorValues]).jacobian;
  assert["BOUNDARY_CENTRE_CARTESIAN_TRANSFORM",zeroQ[
    Join[{transformedGravity[[1,1]]},Flatten[transformedGravity[[2;;4,2;;4]]]]-
      cartesianToSpherical[gravityCartesian[mode]]] &&
    zeroQ[transformedVector[[1,2;;4]]-cartesianToSpherical[vectorCartesian[mode]]],mode];
  gravity = indicialSystem[gravityValues,{H,P,K,A},mode];
  vector = indicialSystem[vectorValues,{L0,L2,M0},mode];
  regularGravity = Table[<|"power"->entry["power"],
    "basis"->smoothSubspace[entry,gravityCartesian[mode],{H,P,K,A},mode]|>,{entry,gravity["modes"]}];
  regularVector = Table[<|"power"->entry["power"],
    "basis"->smoothSubspace[entry,vectorCartesian[mode],{L0,L2,M0},mode+1]|>,{entry,vector["modes"]}];
  regularGravity = Select[regularGravity,Length[#["basis"]]>0&];
  regularVector = Select[regularVector,Length[#["basis"]]>0&];
  assert["BOUNDARY_CENTRE_GRAVITY",Length[regularGravity]>0 &&
    AllTrue[regularGravity,#["power"]>=mode&],{mode,regularGravity}];
  assert["BOUNDARY_CENTRE_VECTOR",Length[regularVector]>0 &&
    AllTrue[regularVector,#["power"]>=mode+1&],{mode,regularVector}];
  decayingGravity = Select[gravity["modes"],TrueQ[#["power"]<0]&];
  decayingVector = Select[vector["modes"],TrueQ[#["power"]<-1]&];
  assert["BOUNDARY_INFINITY_SECTORS",Length[decayingGravity]>0 && Length[decayingVector]>0,
    {mode,gravity,vector}];
  AssociateTo[boundaryResults,mode-><|"gravity"->gravity,"vector"->vector,
    "regularGravity"->regularGravity,"regularVector"->regularVector,
    "decayingGravity"->decayingGravity,"decayingVector"->decayingVector|>];
  Print["GRAVITY_INDICIAL m=",mode," determinant=",InputForm[gravity["determinant"]],
    " modes=",InputForm[gravity["modes"]]];
  Print["VECTOR_INDICIAL m=",mode," determinant=",InputForm[vector["determinant"]],
    " modes=",InputForm[vector["modes"]]];
  Print["CENTRE_REGULAR m=",mode," gravity=",InputForm[regularGravity],
    " vector=",InputForm[regularVector]];
  Print["INFINITY_DECAY m=",mode," gravity=",InputForm[decayingGravity],
    " vector=",InputForm[decayingVector]],{mode,2,5}];
Print["SIX_FIELD_CENTRE_INFINITY_INDICIAL=PASS"];

equatorialBasis = {(1-mu^2)^(m/2),(1-mu^2)^(m/2),(1-mu^2)^(m/2),
  (1-mu^2)^(m/2),mu(1-mu^2)^((m+2)/2),(1-mu^2)^((m+2)/2)};
assert["BOUNDARY_EQUATOR",zeroQ[Join[D[equatorialBasis[[{1,2,3,4,6}]],mu] /. mu->0,
  {equatorialBasis[[5]] /. mu->0}]],equatorialBasis];
principal = Get[FileNameJoin[{stage,"six_field_principal.wl"}]];
assert["BOUNDARY_OPEN_K",principal["coefficients"]["rr"][[3,4]]===0 &&
  principal["coefficients"]["rr"][[3,2]]=!=0,principal["coefficients"]["rr"][[3,{2,4}]]];
Print["BOUNDARY_ROWS=centre regular branch; h,p,Mhat neutral decay at infinity; k centre datum only, outer rr equation; Lhat/ahat angular regularity; equator even derivatives zero and Mhat zero"];
Print["BOUNDARY_SCOPE=flat leading indicial sectors; smooth finite centre matter and decaying asymptotic background are lower-order; higher angular sectors retain the same parity/axis restrictions"];
Put[boundaryResults,FileNameJoin[{stage,"six_field_boundary.wl"}]];
Print["SIX_FIELD_BOUNDARY=PASS"];
ClearSystemCache[];
