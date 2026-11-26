(* NOT RUN. Wall 30 s under the repository Wolfram RSS watchdog. *)
$HistoryLength = 0;
a0 = {{3 + I, 1, 0}, {1 + I, 4, 1 - I}, {I, 1, -3}};
a1 = a0 + {{0, 0, 0}, {0, 1/20, 0}, {0, 0, -I/10}};
b0 = {{2, I}, {1 + I, 3}, {0, 1}};
b1 = b0 + {{0, 0}, {0, I/12}, {1/2, 0}};
c0 = {{1, I, 3}, {2 - I, 0, 1}};
c1 = c0 + {{0, 0, 1/3}, {0, 0, -I/6}};
d0 = {{2, I}, {-I, 3}};
d1 = d0 + {{I/17, 0}, {0, 0}};
l = {{2, 0, 0}, {0, -1, I}, {0, -I, 3}};
ah[m_] := (m - ConjugateTranspose[m])/(2 I);

u0 = LinearSolve[a0, b0];
u1 = LinearSolve[a1, b1];
e0 = c0 + ConjugateTranspose[b0].l;
e1 = c1 + ConjugateTranspose[b1].l;
s0 = d0 + c0.u0;
s1 = d1 + c1.u1;
frozenB = ah[ConjugateTranspose[b1 - b0].l.u0];
frozenC = ah[(c1 - c0).u0];
response = ah[e1.(u1 - u0)];
green = ah[ConjugateTranspose[u1].l.b1 - ConjugateTranspose[u0].l.b0];
gap = Simplify[ah[s1 - s0] - ah[d1 - d0] - frozenB - frozenC - response - green];
Print["FINITE_MIXED_WORK_GAP=", gap];
Exit[If[gap === ConstantArray[0, {2, 2}] && frozenB =!= frozenC, 0, 1]];
