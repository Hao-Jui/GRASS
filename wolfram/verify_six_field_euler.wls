(* W3: canonical Euler system with all six fields. Reuse the W1 tensor.
   Nearest identity: verify_stationary_euler.wls:4-27. Estimate <0.5 GiB,600 s. *)
$HistoryLength = 0;
Get[FileNameJoin[{DirectoryName[$InputFileName],"verify_six_field_phases.wls"}]];
u = {ut,0,0,Omega ut}; uc = bg.u;
w = {{0,-rt,-qt,0},{rt,0,0,rp},{qt,0,0,qp},{0,-rp,-qp,0}};
rows = DiagonalMatrix[{-I,-1,-1,-I}];
cols = DiagonalMatrix[{1,I,I,1}];
matrix = rows.(I sig bg+Transpose[w]).cols;
H = Expand[u.tensor.u]; f = U+H/2;
rhs = Simplify[rows.(-{0,Ur,Utheta,I m U}-I sig (tensor.u+f uc))];
expectedMatrix = {{sig bg[[1,1]],rt,qt,sig bg[[1,4]]},
  {rt,sig cc,0,rp},{qt,0,sig r^2 cc,qp},{sig bg[[4,1]],rp,qp,sig bb}};
expectedRhs = {-sig ((tensor.u)[[1]]+f uc[[1]]),
  Ur-sig ut (ll-av bb (Omega-om)/sn^2),Utheta-sig ut mm/sn,
  -m U-sig ((tensor.u)[[4]]+f uc[[4]])};
normalization = FullSimplify[ut(rhs[[1]]+Omega rhs[[4]])+sig H/2,
  ut^2(aa-bb(Omega-om)^2)==1 && sig==m Omega ut];
If[Simplify[matrix-expectedMatrix] =!= ConstantArray[0,{4,4}] ||
    Simplify[rhs-expectedRhs] =!= ConstantArray[0,4] || normalization =!= 0,
  Print["SIX_FIELD_EULER=FAIL ",InputForm[{matrix-expectedMatrix,rhs-expectedRhs,normalization}]];Exit[1]];
Print["SIX_FIELD_EULER=PASS"];
Print["RHS=",InputForm[rhs]];
Print["H_UU=",InputForm[Factor[H]],"; TRACE=",InputForm[Simplify[Tr[Inverse[bg].tensor]]]];
If[!DirectoryQ[FileNameJoin[{DirectoryName[$InputFileName],"stage"}]],
  CreateDirectory[FileNameJoin[{DirectoryName[$InputFileName],"stage"}]]];
Put[{matrix,rhs},FileNameJoin[{DirectoryName[$InputFileName],"stage","six_field_euler.wl"}]];
ClearSystemCache[];
