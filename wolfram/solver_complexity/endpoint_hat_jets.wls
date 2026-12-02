(* Wall 30 s including startup. PG:647-674,679-701. The scalar proof applies entrywise
   to each matter block and to each independently weighted EOS product. *)
$HistoryLength = 0;

(* Raw derivatives of c(point)/c(target) times a material jet, at any lambda.
   ratio is its value and shift is phase(target) - phase(point). *)
carry[ratio_, shift_, v_] := ratio {
  v[[1]], v[[2]] + shift v[[1]], v[[3]] + 2 shift v[[2]] + shift^2 v[[1]]};
material = {m0, m1, m2};
directJet = carry[rp ri, dp + di, material];
endpointJet = carry[rp, dp, material];
localGaps = Join[
  carry[ri, di, endpointJet] - directJet,
  carry[ri, di, (xp - sn) endpointJet + (sn - si) endpointJet] - (xp - si) directJet];

(* An independent clipped five-tap stencil. Two points share one cell, both exterior
   halo endpoints contribute, and each row has its own nodal subtraction. The direct
   oracle differentiates the original point sum, without calling carry. *)
nodes = {0, 1/12, 1/5, 1/3, 1/2, 7/10, 4/5, 9/10};
cells = {2, 2, 3, 4, 5, 6, 7};
fractions = {1/5, 4/5, 1/3, 3/4, 2/7, 1/2, 3/5};
points = MapThread[(1 - #2) nodes[[#1]] + #2 nodes[[#1+1]] &, {cells, fractions}];
weights = Table[(p+1) {1-fractions[[p]], fractions[[p]]}, {p, Length[points]}];
receivers = Range[4, 6];
kernel = {1/90, -23/180, 37/30, -23/180, 1/90};
phase[y_] := y + y^2;
amplitude[y_] := (1-y) (1+I y);
chi[y_, t_] := amplitude[y] Exp[-t phase[y]];
block[p_, t_] := (3+p) + I (p+1) t + (p^2-2) t^2;
nodal[i_, t_] := (i-1) + i t + I t^2;
jets[expr_] := Table[D[expr, {v, d}] /. v -> 0, {d, 0, 2}];
direct[i_, first_] := jets[Total[Flatten[Table[
  With[{n = cells[[p]]+e-1},
    If[Abs[n-i] <= 2,
      kernel[[n-i+3]] weights[[p,e]] chi[points[[p]],v]/chi[nodes[[i]],v] *
        block[p,v] If[first, points[[p]]-nodes[[i]], 1], 0]],
  {p, Length[points]}, {e, 2}]]] - If[first, 0, nodal[i,v]]];

(* Visit the two endpoints first, with one anchored moment pair at each. *)
z = yMoment = ConstantArray[0, {Length[nodes], 3}];
Do[
  With[{n = cells[[p]]+e-1, x = points[[p]]},
    contribution = weights[[p,e]] carry[amplitude[x]/amplitude[nodes[[n]]],
      phase[nodes[[n]]] - phase[x], jets[block[p,v]]];
    z[[n]] += contribution;
    yMoment[[n]] += (x-nodes[[n]]) contribution],
  {p, Length[points]}, {e, 2}];
pooled[i_, first_, allowed_, translate_] := Total[Table[
  kernel[[n-i+3]] carry[amplitude[nodes[[n]]]/amplitude[nodes[[i]]],
    phase[nodes[[i]]] - phase[nodes[[n]]],
    If[first, yMoment[[n]] + translate (nodes[[n]]-nodes[[i]]) z[[n]], z[[n]]]],
  {n, Select[allowed, Abs[#-i] <= 2 &]}]] - If[first, {0,0,0}, jets[nodal[i,v]]];
allNodes = Range[Length[nodes]];
reference = Table[direct[i, first], {i, receivers}, {first, {False, True}}];
candidate = Table[pooled[i, first, allNodes, 1], {i, receivers}, {first, {False, True}}];
(* The last control gives the mixed second-derivative product coefficient one. *)
clipped = pooled[First[receivers], False, receivers, 1];
untranslated = pooled[First[receivers], True, allNodes, 0];
wrongSecond = With[{i = First[receivers]}, candidate[[1,1,3]] - Total[Table[
  kernel[[n-i+3]] amplitude[nodes[[n]]]/amplitude[nodes[[i]]] *
    (phase[nodes[[i]]] - phase[nodes[[n]]]) z[[n,2]], {n, i-2, i+2}]]];
checks = {
  And @@ (TrueQ[Expand[#] === 0] & /@ localGaps),
  candidate === reference,
  clipped =!= reference[[1,1]],
  untranslated =!= reference[[1,2]],
  wrongSecond =!= reference[[1,1,3]]};
Print["algebra stencil halo translation second-derivative ", checks];
ClearSystemCache[];
If[And @@ checks, Print["PASS endpoint_hat_jets"]; Exit[0],
  Print["FAIL endpoint_hat_jets"]; Exit[1]];
