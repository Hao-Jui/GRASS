(* Fastest-algorithm study identities (records/qnm/fastest_algorithm_design.md). Usage: wolframscript -file egal_fastest_algorithm.wl <1..3> *)
section = ToExpression[Last[$ScriptCommandLine]];
If[section === 1, (
(* fastest_algorithm_1.wl: two-sided functional remainder (records/qnm/fastest_algorithm_design.md, section 5).
   Identity: with U = A^-1 B, Y = C A^-1 and any approximations Uh, Yh,
     D + C Uh + Yh (B - A Uh) - (D + C U) = -(Y - Yh) A (U - Uh).
   Exact rational arithmetic on a random instance; one identity; prints PASS/FAIL and sets the exit code. *)
$HistoryLength = 0;
SeedRandom[20261124];
n = 7; nt = 3;
rnd[r_, c_] := Table[RandomInteger[{-9, 9}]/RandomInteger[{1, 9}] + I RandomInteger[{-9, 9}]/RandomInteger[{1, 9}],
  {r}, {c}];
a = rnd[n, n];
While[Det[a] == 0, a = rnd[n, n]];
b = rnd[n, nt]; c = rnd[nt, n]; d = rnd[nt, nt];
uh = rnd[n, nt]; yh = rnd[nt, n];
u = Inverse[a] . b;
y = c . Inverse[a];
model = d + c . uh + yh . (b - a . uh);
exact = d + c . u;
gap = Simplify[model - exact + (y - yh) . a . (u - uh)];
ok = AllTrue[Flatten[gap], # === 0 &];
Print[If[ok, "PASS", "FAIL"], " two-sided remainder identity"];
Exit[If[ok, 0, 1]]
)];
If[section === 2, (
(* fastest_algorithm_2.wl: the exterior enters dS/dlambda only through the derivative of its Schur complement
   (records/qnm/fastest_algorithm_design.md, section 5).
   A(l) = [[Aff, Afe], [Aef, Aee]] quadratic in l; b, c supported on the f block and linear in l.
   s(l) = c . (A^-1)_ff . b. With W = Afe Aee^-1 Aef, K = Aff - W, u = K^-1 b, y = c K^-1:
     s = c . u   and   s' = c' . u + y . (b' - (Aff' - W') u).
   Exact rational coefficients, symbolic l; one identity; prints PASS/FAIL and sets the exit code. *)
$HistoryLength = 0;
SeedRandom[20261125];
nf = 2; ne = 2;
rq := RandomInteger[{-5, 5}]/RandomInteger[{1, 4}];
quad[r_, c_] := Table[rq + rq l + rq l^2, {r}, {c}];
lin[r_, c_] := Table[rq + rq l, {r}, {c}];
aff = quad[nf, nf]; afe = quad[nf, ne]; aef = quad[ne, nf]; aee = quad[ne, ne];
b = lin[nf, 1]; c = lin[1, nf];
full = ArrayFlatten[{{aff, afe}, {aef, aee}}];
sFull = (c . Inverse[full][[1 ;; nf, 1 ;; nf]] . b)[[1, 1]];
w = afe . Inverse[aee] . aef;
k = aff - w;
u = Inverse[k] . b;
y = c . Inverse[k];
sSchur = (c . u)[[1, 1]];
dsClaim = (D[c, l] . u + y . (D[b, l] - (D[aff, l] - D[w, l]) . u))[[1, 1]];
ok = Together[sFull - sSchur] === 0 && Together[D[sFull, l] - dsClaim] === 0;
Print[If[ok, "PASS", "FAIL"], " exterior Schur derivative identity"];
Exit[If[ok, 0, 1]]
)];
If[section === 3, (
(* fastest_algorithm_3.wl: no fill reaches the farthest sub-diagonal block before it is used
   (records/qnm/fastest_algorithm_design.md, proposal 3).
   Block-banded matrix, half bandwidth p = 3 blocks, eliminated as factor_block_banded does
   (perturbation_grid_mod.f90:1051-1090): for pivot b, upper part W = D_b^-1 [A_b,b+1 .. A_b,b+3],
   then row j = b+1..b+3 gets  A_j,(b+1..b+3) -= A_j,b W.
   Claim: when pivot b is processed, the multiplier A_(b+3),b still equals its assembled value.
   Exact rational arithmetic; one identity; prints PASS/FAIL and sets the exit code. *)
$HistoryLength = 0;
SeedRandom[20261126];
nb = 9; s = 2; p = 3; n = nb s;
blk[i_] := (i - 1) s + 1 ;; i s;
a = Table[0, {n}, {n}];
Do[If[Abs[i - j] <= p,
   a[[blk[i], blk[j]]] = Table[RandomInteger[{-9, 9}]/RandomInteger[{1, 5}], {s}, {s}] +
     If[i == j, 40 IdentityMatrix[s], 0]], {i, nb}, {j, nb}];
original = a;
ok = True;
Do[
  If[b + p <= nb, ok = ok && a[[blk[b + p], blk[b]]] === original[[blk[b + p], blk[b]]]];
  hi = Min[nb, b + p];
  If[hi > b,
   cols = (b s + 1) ;; (hi s);
   w = Inverse[a[[blk[b], blk[b]]]] . a[[blk[b], cols]];
   a[[blk[b], cols]] = w;
   Do[a[[blk[j], cols]] = a[[blk[j], cols]] - a[[blk[j], blk[b]]] . w, {j, b + 1, hi}]],
  {b, nb}];
(* The elimination itself must reproduce the matrix: L (D W) = A, checked through a solve. *)
rhs = Table[RandomInteger[{-9, 9}], {n}];
x = rhs;
Do[
  Do[x[[blk[b]]] = x[[blk[b]]] - a[[blk[b], blk[j]]] . x[[blk[j]]], {j, Max[1, b - p], b - 1}];
  x[[blk[b]]] = Inverse[a[[blk[b], blk[b]]]] . x[[blk[b]]], {b, nb}];
Do[Do[x[[blk[b]]] = x[[blk[b]]] - a[[blk[b], blk[j]]] . x[[blk[j]]], {j, b + 1, Min[nb, b + p]}], {b, nb - 1, 1, -1}];
ok = ok && (original . x === rhs);
Print[If[ok, "PASS", "FAIL"], " farthest sub-diagonal block is unfilled at use"];
Exit[If[ok, 0, 1]]
)];
