(* Wall 30 s. Reconstruct the full shifted inverse times the mass matrix
   for a confluent arrow pencil, using nilpotent chain inverses. The check
   compares every inverse column, including the trailing mass block. *)
$HistoryLength = 0;
nodes = {1/3, -2/3};
p = 3; fields = 2; width = p fields;
jordan = DiagonalMatrix[{1, 1}, 1];
chain[node_, shift_] := KroneckerProduct[(node-shift) IdentityMatrix[p] + jordan, IdentityMatrix[fields]];
(* J^k has ones exactly on superdiagonal k. Integer Table indices avoid
   asking Sum to evaluate MatrixPower of the singular J at a symbolic k. *)
back[node_, shift_] := KroneckerProduct[
  Table[If[j < i, 0, (-1)^(j-i)/(node-shift)^(j-i+1)], {i, p}, {j, p}],
  IdentityMatrix[fields]];
blocks[m_] := With[{zero = ConstantArray[0, {width, width}]},
  ArrayFlatten[{{First[m], zero}, {zero, Last[m]}}]];
coupling = Join[ConstantArray[0, {width-fields, fields}], IdentityMatrix[fields]];
column = Join[coupling, coupling];
row = Table[(i + 2 j + Mod[i j, 5])/17, {i, fields}, {j, 2 width}];
mass = DiagonalMatrix[Join[ConstantArray[1, 2 width], {2/5, -3/7}]];
a = ArrayFlatten[{{blocks[chain[#, 0] & /@ nodes], column}, {row, {{2, 3}, {1, 4}}}}];
check[shift_] := Module[{top, tInv, leftMass, rightMass, endBlock, lastRows, candidate, reference, checks},
  top = blocks[chain[#, shift] & /@ nodes];
  tInv = blocks[back[#, shift] & /@ nodes];
  leftMass = Take[mass, 2 width]; rightMass = Drop[mass, 2 width];
  endBlock = Take[a-shift mass, -fields, -fields];
  lastRows = LinearSolve[endBlock-row.tInv.column, rightMass-row.tInv.leftMass];
  candidate = Join[tInv.(leftMass-column.lastRows), lastRows];
  reference = LinearSolve[a-shift mass, mass];
  checks = {
    Normal[top.tInv] === IdentityMatrix[2 width],
    Normal[tInv.top] === IdentityMatrix[2 width],
    Normal[candidate] === Normal[reference],
    Normal[(a-shift mass).candidate] === Normal[mass]};
  If[!TrueQ[And @@ checks], Print["shift ", shift, " chain / inverse / rhs checks ", checks]];
  And @@ checks
];
(* A shift at a support can have invertible full pencil and singular chain.
   Conversely the chains can all be regular while the trailing pivot vanishes. *)
atSupport = First[nodes];
regularChains = blocks[chain[#, 2] & /@ nodes];
singularFull = ArrayFlatten[{{regularChains, column},
  {row, row.LinearSolve[regularChains, column]}}];
checks = {check[I/4], check[1/3 + 1/1024],
  Det[chain[atSupport, atSupport]] == 0 && Det[a-atSupport mass] != 0,
  Det[regularChains] != 0 && Det[singularFull] == 0};
ClearSystemCache[];
If[And @@ checks, Print["PASS support_chains"]; Exit[0],
  Print["FAIL support_chains ", checks]; Exit[1]];
