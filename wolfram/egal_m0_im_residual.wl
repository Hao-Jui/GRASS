(* m = 0 Im residual identities (records/qnm/qnm_m0_im_residual.md). Usage: wolframscript -file egal_m0_im_residual.wl <1..4> *)
If[Last[$ScriptCommandLine] === "1", (
(* Source and jet terms in the defect on a nested grid. *)
$HistoryLength = 0;
(* a,b and c,d are coefficients and jets at a shared row. sh and sf
   include explicit stress and the field-dependent matter response. *)
coarseDefect = a c - sh;
terms = {a (c - d), hat - sh, sf - hat, (a - b) d};
onFineSolution = sf -> b d;
good = Expand[(Total[terms] - coarseDefect) /. onFineSolution] === 0;
wrongSign = Expand[(Total[terms] - 2 terms[[2]] - coarseDefect) /. onFineSolution] =!= 0;
sameMesh = Expand[Total[terms] /. {b -> a, c -> d, sf -> sh}] === 0;
ok = good && wrongSign && sameMesh;
Print[If[ok, "PASS", "FAIL"], " nested row defect, reversed-stress control, equal mesh"];
Exit[If[ok, 0, 1]]
)];
If[Last[$ScriptCommandLine] === "2", (
(* Coarse hat integrated with resolved fine-grid load, including the mass normalisation. *)
$HistoryLength = 0;
hat[t_] := Max[0, 1 - Abs[t]];
check[q_Integer, r_Integer] := Module[{a, b, x0, c, sf, whole, pieces},
  a = r/q; b = (r + 1)/q;
  c = hat[a] + (hat[b] - hat[a]) (x0 - a)/(b - a);
  sf = Sum[hat[k/q] Piecewise[{{1 - q (x0 - a), k == r}, {q (x0 - a), k == r + 1}}, 0],
    {k, -q, q}];
  whole = Integrate[(1 + x0 + x0^2) c, {x0, a, a + z (b-a)}];
  (* A fine normalized hat load is q times its physical integral. *)
  pieces = Integrate[q (1 + x0 + x0^2) sf, {x0, a, a + z (b-a)}]/q;
  Simplify[whole == pieces, 0 < z <= 1] && !TrueQ[Expand[whole - q pieces] == 0]];
ok = And @@ Flatten[Table[check[q, r], {q, {2, 3}}, {r, -q, q-1}]];
Print[If[ok, "PASS", "FAIL"], " nested linear hats on every possible cut subcell"];
Exit[If[TrueQ[ok], 0, 1]]
)];
If[Last[$ScriptCommandLine] === "3", (
(* A frozen physical load acts on the same trial even when the pole is repolished. *)
$HistoryLength = 0;
x = {1 + I, 2 - 3 I}; y = {2 + I, 1 - I}; d = {3 - I, 1 + 2 I};
inject = Outer[Times, d, Conjugate[x]]/(Conjugate[x].x);
right = TrueQ[Expand[inject.x - d] == {0, 0}];
wrong = TrueQ[Outer[Times, d, x].x/(Conjugate[x].x) != d];
map = {{2, 1 - I}, {1, 3 - I}}; den = 3 + 2 I;
pred = -Conjugate[y].map.inject.x/den;
pair = TrueQ[pred == -Conjugate[y].map.d/den];
path = Expand[(fA-f0)+(fAB-fA) - ((fB-f0)+(fAB-fB))] === 0;
ok = right && wrong && pair && path;
Print[If[ok, "PASS", "FAIL"], " frozen-load action, complex conjugation and reversed order"];
Exit[If[ok, 0, 1]]
)];
If[Last[$ScriptCommandLine] === "4", (
(* The physical radial derivative at a nonuniform row with seven fixed abscissas. *)
$HistoryLength=0;
s[r_]=r/(a+r);
lower=(1-u)^2/a;
curv=-2(1-u)^3/a^2;
chain=FullSimplify[D[f[s[r]],{r,2}] == (lower^2 f''[u]+curv f'[u] /. u->s[r]), a>0 && r>0];
moments[nodes_]:=Module[{z,card,weights},
  card=Table[Product[If[j==k,1,(z-nodes[[j]])/(nodes[[k]]-nodes[[j]])],{j,Length[nodes]}],{k,Length[nodes]}];
  weights=Table[D[card,{z,q}]/.z->0,{q,1,2}];
  And@@Flatten@Table[weights[[q]].(If[d==0,ConstantArray[1,Length[nodes]],nodes^d])==If[q==d,d!,0],{q,1,2},{d,0,6}]
];
ok=chain && And@@(moments /@ {{-3,-2,-1,0,1,2,3},{-6,-4,-2,0,1,2,3},{-3,-2,-1,0,2,4,6}});
Print[If[TrueQ[ok],"PASS","FAIL"]," radial chain rule and polynomial derivatives at both mesh transitions"];
Exit[If[TrueQ[ok],0,1]]
)];
