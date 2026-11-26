(* NOT RUN here. Dispatcher wall 30 s under the RSS watchdog. *)
$HistoryLength = 0;
a = {{3+I,1,0},{1+I,4,1-I},{I,1,-3}};
b = {{2,I},{1+I,3},{0,1}};
c = {{1,I,3},{2-I,0,1}};
l = {{2,0,0},{0,-1,I},{0,-I,3}};
d = {{2,I},{-I,3}};
u = LinearSolve[a,b];
s = d+c.u;
e = c+ConjugateTranspose[b].l;
bp = -LinearSolve[l,ConjugateTranspose[c]];
bw = 2 b-bp;
pair = Simplify[c+ConjugateTranspose[bp].l];
wrong = Simplify[c+ConjugateTranspose[bw].l-2 e];
zero = ConstantArray[0,{2,2}];
With[{anti = Function[m, (m-ConjugateTranspose[m])/(2 I)]},
  gap = Simplify[anti[s]-anti[d]-ConjugateTranspose[u].anti[l.a].u-anti[e.u]];
  ok = gap===zero && pair===ConstantArray[0,{2,3}] && wrong===pair &&
    Simplify[anti[s]-ConjugateTranspose[u].anti[l.a].u]=!=zero;
];
Print["SCHUR_GAP=",gap," PAIRED_GAP=",pair," WRONG_LOAD_GAP=",wrong];
Exit[If[ok,0,1]];
