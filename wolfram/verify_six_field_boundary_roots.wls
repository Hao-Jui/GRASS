(* Harness discriminator for verify_six_field_boundary.wls:94,125.
   Candidates: a genuine noninteger exponent, or an integer wrapped in a
   condition already implied by the unchanged assumptions.
   Estimate <0.2 GiB,600 s; history disabled; owner watchdog only. *)
$HistoryLength = 0;
ClearAll["Global`*"];
$Assumptions = r>0 && 0<theta<Pi && Element[{r,theta,q},Reals];
conditionalRoot = ConditionalExpression[2,Element[r,Reals]&&Element[theta,Reals]];
refinedRoot = Refine[conditionalRoot,$Assumptions];
unresolvedRoot = ConditionalExpression[2,unresolvedParameter>0];
Print["BOUNDARY_ROOT_ORIGINAL_INTEGER=",IntegerQ[conditionalRoot]];
Print["BOUNDARY_ROOT_REFINED=",InputForm[refinedRoot]];
If[IntegerQ[conditionalRoot] || refinedRoot=!=2 ||
  Refine[unresolvedRoot,$Assumptions]=!=unresolvedRoot ||
  Refine[ConditionalExpression[2,r<0],$Assumptions]===2,
  Print["SIX_FIELD_BOUNDARY_ROOT_DISCRIMINATOR=FAIL"];Exit[1]];
Print["SIX_FIELD_BOUNDARY_ROOT_DISCRIMINATOR=PASS integer recovered only under justified condition"];
ClearSystemCache[];
