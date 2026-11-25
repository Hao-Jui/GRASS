(* Structural-floor identities (records/qnm/structural_floors.md). Usage: wolframscript -file egal_structural_floors.wl <1..3> *)
If[Last[$ScriptCommandLine] === "1", (
(* Structural floor 1. Exact finite checks of the graph and elimination arguments. *)
$HistoryLength = 0;
passed = True;
check[name_, value_] := (Print[If[TrueQ[value], "PASS ", "FAIL "], name];
  passed = passed && TrueQ[value]);

(* A terminal-slab separator. A fourth-step edge is a refusal control. *)
nr = 14; width = 3;
id[i_, h_] := (i - 1) width + h;
layer[q_] := Quotient[q - 1, width] + 1;
vertices = Range[nr width];
edges = UndirectedEdge @@@ Select[Subsets[vertices, {2}], Function[pair,
  With[{i = First[pair], j = Last[pair]},
    layer[i] == layer[j] || (Mod[i - j, width] == 0 && layer[j] - layer[i] <= 3)]]];
paths = Flatten[Table[Table[id[i, h], {i, res, nr, 3}], {res, 3}, {h, width}], 1];
check["3b disjoint terminal paths",
  Length[paths] == 3 width && Sort[Flatten[paths]] === vertices &&
  AllTrue[paths, Function[path, layer[First[path]] <= 3 && layer[Last[path]] >= nr - 2 &&
    AllTrue[Partition[path, 2, 1], MemberQ[edges, UndirectedEdge @@ #] &]]]];
strip = Graph[vertices, edges];
cut = Select[vertices, 6 <= layer[#] <= 8 &];
separated = VertexDelete[strip, cut];
check["three internal slices separate the terminals",
  AllTrue[Tuples[{Range[3 width], Range[(nr - 3) width + 1, nr width]}],
    GraphDistance[separated, First[#], Last[#]] === Infinity &]];
bridged = EdgeAdd[separated, UndirectedEdge[id[5, 1], id[9, 1]]];
check["fourth-step bridge defeats this cut", GraphDistance[bridged, id[1, 1], id[nr, 1]] < Infinity];

(* Native block layout M=GV, with unnormalized lower diagonal and unit upper. *)
bi[i_] := Quotient[i - 1, 2];
g = Table[Which[bi[i] < bi[j], 0, i == j, 8 + i, True, (i + 2 j + I (i - j))/11], {i, 10}, {j, 10}];
v = Table[Which[bi[i] == bi[j], KroneckerDelta[i, j], bi[i] < bi[j], (2 i - j + I j)/13,
  True, 0], {i, 10}, {j, 10}];
m = g . v; prefix = Range[2]; active = Range[3, 8];
schur = m[[active, active]] - m[[active, prefix]] .
  LinearSolve[m[[prefix, prefix]], m[[prefix, active]]];
check["active three-slice Schur front", schur === g[[active, active]] . v[[active, active]]];
check["uneliminated principal block differs", schur =!= m[[active, active]]];

(* One exact common angular split, with noncommuting blocks inside the sectors. *)
x = {{1, 1, 1, 1}, {1, -1, 1, -1}, {1, 1, -1, -1}, {1, -1, -1, 1}}/2;
d1 = DiagonalMatrix[{1, 2, 4, 5}]; d2 = {{1, 2, 0, 0}, {3, 1, 0, 0}, {0, 0, 1, 4}, {0, 0, 5, 3}};
a1 = x . d1 . Transpose[x]; a2 = x . d2 . Transpose[x];
check["native angular coupling can hide common sectors",
  Transpose[x] . a1 . x === d1 && Transpose[x] . a2 . x === d2 &&
  a2[[1 ;; 2, 3 ;; 4]] =!= ConstantArray[0, {2, 2}] && a1 . a2 =!= a2 . a1];
ClearSystemCache[];
Print["FLOOR1 ", If[passed, "PASS", "FAIL"]]; Exit[If[passed, 0, 1]]
)];
If[Last[$ScriptCommandLine] === "2", (
(* Structural floor 2. Exact parametric solves and derivative-state checks. *)
$HistoryLength = 0;
passed = True;
check[name_, value_] := (Print[If[TrueQ[value], "PASS ", "FAIL "], name];
  passed = passed && TrueQ[value]);
zeroMatrix[m_] := AllTrue[Flatten[m], Together[#] === 0 &];

x = {{1, 2, 1, 0}, {2, -1, 0, 0}, {1, 1, 2, 0}, {0, 0, 0, 1}};
diag[z_] := DiagonalMatrix[{2 + z, 3 + 2 z, 6 - 3 z, 7}];
a[z_] := x . diag[z] . Inverse[x];
b = {{1, 2}, {3, I}, {-2, 3}, {1, -1}};
change = a[1] - a[0];
check["full interior update and invariant outer row",
  MatrixRank[change[[1 ;; 3, 1 ;; 3]]] === 3 && Last[change] === {0, 0, 0, 0} &&
  MatrixRank[change] === 3];
u = x . Inverse[diag[z]] . Inverse[x] . b;
check["common transform solves for every regular shift", zeroMatrix[a[z] . u - b]];
check["old inverse alone fails", !zeroMatrix[a[1] . LinearSolve[a[0], b] - b]];
pivotExample = {{1 + z, 1}, {1, 2 + z}};
check["a pivot can vanish while the matrix is invertible",
  ((pivotExample[[1, 1]] /. z -> -1) === 0) && ((Det[pivotExample] /. z -> -1) === -1)];

(* Fixed projection row P for the proposed directional dual experiment. *)
c = {{1 + z^2, 2 - I z, z, 4}};
p = c . Inverse[a[z]];
check["first directional dual RHS", zeroMatrix[D[p, z] . a[z] - (D[c, z] - p . D[a[z], z])]];
check["second directional dual RHS", zeroMatrix[D[p, {z, 2}] . a[z] -
  (D[c, {z, 2}] - 2 D[p, z] . D[a[z], z] - p . D[a[z], {z, 2}])]];
check["lambda equals i omega in a state jet", zeroMatrix[D[u /. z -> I w, w] - I (D[u, z] /. z -> I w)] &&
  zeroMatrix[D[u /. z -> I w, {w, 2}] + (D[u, {z, 2}] /. z -> I w)]];
ClearSystemCache[];
Print["FLOOR2 ", If[passed, "PASS", "FAIL"]]; Exit[If[passed, 0, 1]]
)];
If[Last[$ScriptCommandLine] === "3", (
(* Structural floor 3. Root-local defect, meromorphic count and finite-jet ambiguity. *)
$HistoryLength = 0;
passed = True;
check[name_, value_] := (Print[If[TrueQ[value], "PASS ", "FAIL "], name];
  passed = passed && TrueQ[value]);
zeroMatrix[m_] := AllTrue[Flatten[m], Together[#] === 0 &];

a = {{2 + z, 1 - I}, {I, 3 - z}}; b = {{1, z}, {I z, 2}}; c = {{z, 2}, {1, I}};
d = {{1, I}, {0, 2}}; uh = {{z, 1}, {1 + I, 0}}; zh = {{0, 1}, {I, z}};
rp = b - a . uh; rd = c - zh . a;
s = d + c . Inverse[a] . b; corrected = d + c . uh + zh . rp;
check["signed exact primal/dual residual identity", zeroMatrix[s - corrected - rd . Inverse[a] . rp]];
check["wrong correction sign is detected", !zeroMatrix[s - (d + c . uh - zh . rp) - rd . Inverse[a] . rp]];
h = ArrayFlatten[{{a, -b}, {c, d}}];
check["bordered determinant meromorphic identity", Together[Det[h] - Det[a] Det[s]] === 0];

z0 = 1/3; zp = -1/4;
hs = {{z - zp, -1}, {zp - z0, 1}};
ss = Together[Det[hs]/(z - zp)]; logarithmicDerivative = Together[D[ss, z]/ss];
check["one zero and one pole have winding zero together",
  Abs[z0] < 1 && Abs[zp] < 1 && Residue[logarithmicDerivative, {z, z0}] === 1 &&
  Residue[logarithmicDerivative, {z, zp}] === -1];
check["coincident bordered/metric zero can be removable",
  Together[Det[{{z - zp, -1}, {0, 1}}]/(z - zp)] === 1];

nodes = {-1, 0, 1}; target = 1/4 + I/16;
product = Times @@ ((z - #)^3 & /@ nodes);
hidden = 1 - product/(product /. z -> target);
check["same finite Hermite jets can hide another zero",
  AllTrue[nodes, Function[q, (hidden /. z -> q) === 1 &&
    (D[hidden, z] /. z -> q) === 0 && (D[hidden, {z, 2}] /. z -> q) === 0]] &&
  (hidden /. z -> target) === 0];

(* Real rational scalar example of the residual and contraction obligations.
   For f(z)=z-1/64+z^2 and inverse derivative 1 at zero, |1-f'|<=2r. *)
radius = 1/8; contraction = 2 radius; defect = 1/64;
solutions = z /. Solve[z - 1/64 + z^2 == 0, z];
check["inclusion and uniqueness on the closed complex disk",
  contraction < 1 && defect < (1 - contraction) radius &&
  Count[solutions, q_ /; TrueQ[Abs[q] <= radius]] === 1];
check["overlarge box fails the contraction test", 2 (3/4) >= 1];
ClearSystemCache[];
Print["FLOOR3 ", If[passed, "PASS", "FAIL"]]; Exit[If[passed, 0, 1]]
)];
