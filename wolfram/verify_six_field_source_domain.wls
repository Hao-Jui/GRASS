(* W2 domain discriminator: finite rotating vacuum and singular static Euler.
   Reads staged expressions only. Estimated RSS <0.5 GiB; registered600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
stage = FileNameJoin[{DirectoryName[$InputFileName],"stage"}];
data = Get[FileNameJoin[{stage,"six_field_e_tt.wl"}]];
values = ConstantArray[0,73];
values[[{25,31,37,43,49,55,61}]] = {3,5,7,11,13,17,19}/100;
values[[{67,68,69,70,73}]] = {13/10,Pi/3,3,2/25,0};
rules = Thread[data["symbols"]->values];
vacuum = Quiet[Activate[data["expression_unbranched"] /. rules]];
Print["ORIGINAL_VACUUM_NONFINITE=",!FreeQ[vacuum,Indeterminate|ComplexInfinity|DirectedInfinity]];
branchedVacuum = Quiet[Activate[data["expression"] /. rules]];
vacuumError = Simplify[branchedVacuum-(data["ricci"]/.rules)];
Print["BRANCHED_VACUUM_MINUS_RICCI=",vacuumError];
Get[FileNameJoin[{stage,"six_field_geometry.mx"}]];
staticMatrix = eulerMatrixFull /. {Omega->0,omegaF->Function[{r,theta},0]};
Print["STATIC_EULER_DETERMINANT=",Simplify[Det[staticMatrix]]];
If[FreeQ[vacuum,Indeterminate|ComplexInfinity|DirectedInfinity] || vacuumError =!= 0 ||
  Simplify[Det[staticMatrix]] =!= 0,
  Print["SIX_FIELD_SOURCE_DOMAIN=FAIL discriminator assumptions"];Exit[1]];
Print["SIX_FIELD_SOURCE_DOMAIN=PASS vacuum bypass; static source avoids singular Euler inverse"];
ClearSystemCache[];
