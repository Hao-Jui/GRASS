(* Harness discriminator for verify_six_field_boundary.wls:90.
   Candidates: sampled matrix rank loss, or Position selecting List heads.
   Exact 5x4 input of known rank; estimate <0.2 GiB,600 s. *)
$HistoryLength = 0;
ClearAll["Global`*"];
sampled = {{1,2,0,0},{0,1,1,0},{0,0,1,1},{0,0,0,1},{1,0,0,1}};
reduced = RowReduce[Transpose[sampled]];
originalPivots = Flatten[Table[
  Position[reduced[[i]],entry_/;entry=!=0,{1},1],{i,Length[reduced]}]];
elementPivots = Flatten[Table[
  Position[reduced[[i]],entry_/;entry=!=0,{1},1,Heads->False],{i,Length[reduced]}]];
Print["BOUNDARY_PIVOT_RANK=",MatrixRank[sampled]];
Print["BOUNDARY_PIVOT_ORIGINAL=",InputForm[originalPivots]];
Print["BOUNDARY_PIVOT_ELEMENTS=",InputForm[elementPivots]];
If[MatrixRank[sampled]=!=4 || originalPivots=!={0,0,0,0} ||
  Length[elementPivots]=!=4 || Det[sampled[[elementPivots]]]===0,
  Print["SIX_FIELD_BOUNDARY_PIVOT_DISCRIMINATOR=FAIL"];Exit[1]];
Print["SIX_FIELD_BOUNDARY_PIVOT_DISCRIMINATOR=PASS rank loss excluded; default Position selects head0"];
ClearSystemCache[];
