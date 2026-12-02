(* 30 s. A normalized Parseval Gram upper count, and its slack on a zero-free shear. *)
$HistoryLength = 0;
h0 = IdentityMatrix[2]; h1 = DiagonalMatrix[{-4,-1/4}];
gram = ConjugateTranspose[h0].h0 + ConjugateTranspose[h1].h1;
energy = Det[gram]/Abs[Det[h0]]^2;    (* exp(2 U) at R=1 *)
poly = Expand[Det[h0+z h1]];
roots = Sort[z /. Solve[poly==0,z]];
inner = Select[roots,Abs[#]<1/2&];
known = Times @@ ((1/Abs[#])^2 & /@ inner);
direction = {{1},{1}};
compressed = Det[Transpose[direction].gram.direction]/Det[Transpose[direction].direction];
shear = {{0,16},{0,0}};
shearEnergy = Det[h0+Transpose[shear].shear];
checks = {roots === {1/4,4}, inner === {1/4}, energy === (17/4)^2,
  known === 16, known<=energy, energy/known < (1/(1/2))^2,
  1<=compressed<=energy,
  Expand[Det[h0+z shear]] === 1, shearEnergy > (1/(1/2))^2};
ClearSystemCache[];
If[And @@ checks, Print["PASS jensen_gram"]; Exit[0],
  Print["FAIL jensen_gram ",checks]; Exit[1]];
