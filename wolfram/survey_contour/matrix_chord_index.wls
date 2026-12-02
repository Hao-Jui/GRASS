(* 30 s. Generalized-eigenvalue chords retain turns lost by the scalar determinant. *)
$HistoryLength = 0;
left = IdentityMatrix[5]; left[[2,1]]=3; left[[5,2]]=I;
rel = (1+I) IdentityMatrix[5]; rel[[1,3]]=2-I;
right = left.rel;
eig = Eigenvalues[Inverse[left].right];
angle = Total[Arg /@ eig];
chord = (1-u) left+u right;
bad = DiagonalMatrix[{-2,1,1,1,1}];
checks = {Expand[Det[chord]/Det[left]-(1+I u)^5]===0,
  AllTrue[eig, (Abs[Arg[#]]<Pi/2)&],
  angle===5 Pi/4, Arg[Det[right]/Det[left]]===-3 Pi/4,
  angle-Arg[Det[right]/Det[left]]===2 Pi,
  Det[(2 left+left.bad)/3]===0};
ClearSystemCache[];
If[And @@ checks, Print["PASS matrix_chord_index"]; Exit[0],
  Print["FAIL matrix_chord_index ",checks]; Exit[1]];
