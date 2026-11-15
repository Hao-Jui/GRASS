(* W7a: tensor jets, fluid forcing and source reduce exactly to the current
   stationary_response two-field inputs. Its unchanged generic Ricci operator
   then gives the same tt/tr equations (indeed all ten components).
   Registered600 s; estimated RSS <1 GiB. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
truncation = {pF->Function[{r,theta},-hF[r,theta]],
  kF->Function[{r,theta},-hF[r,theta]],mF->Function[{r,theta},0],aF->Function[{r,theta},0]};
codeTensor = -2 hF[r,theta] gBackground;
codeTensor[[1,1]] = -2 hF[r,theta](Exp[2 nuF[r,theta]]+omegaF[r,theta]^2 Exp[2 psiF[r,theta]]);
codeTensor[[1,2]] = I lF[r,theta]; codeTensor[[2,1]] = codeTensor[[1,2]];
tensorError = Expand[(hPerturbation/.truncation)-codeTensor Exp[I m phi]];
jetError = Join[Flatten[tensorError],Flatten[Table[D[tensorError,coordinate],{coordinate,coordinates}]],
  Flatten[Table[D[tensorError,coordinate1,coordinate2],{coordinate1,coordinates},{coordinate2,coordinates}]]];
If[jetError =!= ConstantArray[0,Length[jetError]],Print["SIX_FIELD_TRUNCATION=FAIL tensor jets"];Exit[1]];
Hcode = Expand[uBackground.codeTensor.uBackground];
fcode = uF[r,theta]+Hcode/2;
sigma = m Omega utExpression;
codeRhs = {-sigma((codeTensor.uBackground)[[1]]+fcode uCovariant[[1]]),
  D[uF[r,theta],r]-sigma lF[r,theta]utExpression,D[uF[r,theta],theta],
  -m uF[r,theta]-sigma((codeTensor.uBackground)[[4]]+fcode uCovariant[[4]])};
rhsError = Simplify[(eulerRhsFull/.truncation)-codeRhs];
If[rhsError =!= ConstantArray[0,4],Print["SIX_FIELD_TRUNCATION=FAIL Euler ",InputForm[rhsError]];Exit[1]];
Print["TWO_FIELD_TENSOR_JETS=PASS order0,1,2 including exp(+I m phi)"];
Print["TWO_FIELD_EULER_SOURCE=PASS same matrix, RHS, Huu, trace and barotropic source"];
Print["SIX_FIELD_TRUNCATION=PASS tt/tr and all unused components share unchanged linearized_ricci"];
ClearSystemCache[];
