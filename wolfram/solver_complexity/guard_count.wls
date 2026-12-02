(* Wall 30 s including startup. Counts on the counterclockwise unit circle.
   For fits Rj=Wj/hj, a uniform bound ||Rp^-1 (Rg-Rp)|| < 1 on the boundary
   keeps the relative determinant nonzero along its straight homotopy.
   Winding counts det(Wg) minus det(Wp) as n times the count difference of
   the scalar denominators. Zeros are counted with algebraic multiplicity. *)
$HistoryLength = 0;

(* Independent exact zero count for these rational-coefficient polynomials.
   FactorList separates repeated factors before Solve enumerates each root. *)
inside[p_] := Total[Function[term,
    term[[2]] Count[z /. Solve[term[[1]] == 0, z], root_ /; TrueQ[Abs[root] < 1]]
  ] /@ Rest[FactorList[Expand[p]]]];

rp = {{z-1/4, 1+z}, {0, z-2}};
hp = z-3;
wp = hp rp;
hg = z;
error = {{0, 1/5}, {1/3, 0}};
wg = rp . (hg IdentityMatrix[2] + error);
rg = wg/hg;
(* Compare rational functions by a polynomial identity. Cancel on separate
   summands can leave a common-denominator cancellation unperformed. *)
zeroRationalQ[expr_] := Expand[Numerator[Together[expr]]] === 0;
relative = Inverse[rp] . rg;
relativeGap = relative - (IdentityMatrix[2]+error/z);
ratioGap = Det[wg]/Det[wp] - (hg/hp)^2 Det[relative];
primaryDet = (z-1/4) (z-2);

(* On |z|=1 the induced infinity norm equals the largest row absolute sum
   of error; the bound is uniform and also holds along the homotopy. *)
normBound = Max[Total[Abs[#]] & /@ error];
homotopyGap = Det[IdentityMatrix[2] + t (relative-IdentityMatrix[2])] -
  (1-t^2/(15 z^2));
primaryCount = inside[Det[wp]];
guardCount = inside[Det[wg]];
denominatorChange = inside[hg] - inside[hp];

(* A genuine extra guard root at 1/2 with no change in the denominator count.
   At the boundary point z=1 the sufficient norm bound fails. *)
hb = z-3/2;
wb = rp . DiagonalMatrix[{z-1/2, hb}];
badErrorAtOne = (Inverse[rp] . (wb/hb) - IdentityMatrix[2]) /. z -> 1;
badNorm = Max[Total[Abs[#]] & /@ badErrorAtOne];
badCount = inside[Det[wb]];
checks = {
  zeroRationalQ[ratioGap],
  Dimensions[relativeGap] === {2, 2} && AllTrue[Flatten[relativeGap], zeroRationalQ],
  zeroRationalQ[homotopyGap], normBound === 1/3,
  {primaryCount, guardCount, denominatorChange} === {1, 3, 1},
  guardCount === primaryCount + 2 denominatorChange,
  guardCount =!= primaryCount,
  badNorm === 2, badCount === 2,
  badCount =!= primaryCount + 2 (inside[hb]-inside[hp]),
  Expand[Det[wp] - (z-3)^2 primaryDet] === 0,
  Expand[Det[wg] - (z^2-1/15) primaryDet] === 0,
  !zeroRationalQ[Det[wg]/Det[wp] - Det[relative]],
  !zeroRationalQ[Det[IdentityMatrix[2] + t (relative-IdentityMatrix[2])] -
    (1+t^2/(15 z^2))]};
Print["primary/guard counts ", {primaryCount, guardCount}, " norm bound ", normBound,
  " guard-only count ", badCount, " failing boundary norm ", badNorm];
(* This check neither encloses a GRASS fit on its actual contour nor establishes
   the positions, ordering, filter decisions or polishing of individual roots. *)
ClearSystemCache[];
If[And @@ checks, Print["PASS guard_count"]; Exit[0],
  Print["FAIL guard_count ", checks, " exact residuals ",
    InputForm[Together /@ Join[{ratioGap, homotopyGap}, Flatten[relativeGap]]]]; Exit[1]];
