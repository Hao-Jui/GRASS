$HistoryLength = 0;

(* A noncommuting quadratic operator and distinct grid and quadrature phases. *)
a = {{2 + l + l^2, 1 - l}, {3 l, 3 + 2 l^2}};
bAffine = {{1 + l, 2 - 3 l}, {4 l - 2, l}};
cAffine = {{2 - l, 4 l}, {1 - l, 2 + 2 l}};
gridPhase = DiagonalMatrix[{1/3, 2/5}];
quadPhase = DiagonalMatrix[{2/3, 1/5}];
inverseChi = DiagonalMatrix[{3 Exp[l/3], 5 Exp[2 l/5]/2}];
chi = DiagonalMatrix[{Exp[-2 l/3]/2, 2 Exp[-l/5]/3}];
gram = {{2, 1}, {1, 3}};
direct = {{1, 2}, {3, 4}} + l^2 gram;

b = inverseChi . bAffine;
b1 = inverseChi . D[bAffine, l] + gridPhase . b;
b2 = gridPhase . (2 inverseChi . D[bAffine, l] + gridPhase . b);
c = cAffine . chi;
c1 = (D[cAffine, l] - cAffine . quadPhase) . chi;
c2 = (cAffine . quadPhase . quadPhase - 2 D[cAffine, l] . quadPhase) . chi;

inverse = Inverse[a];
u = inverse . b;
u1 = inverse . (b1 - D[a, l] . u);
u2 = inverse . (b2 - 2 D[a, l] . u1 - D[a, {l, 2}] . u);
s = direct + c . u;
s1 = 2 l gram + c1 . u + c . u1;
s2 = 2 gram + c2 . u + 2 c1 . u1 + c . u2;

zeroMatrix[x_] := AllTrue[Flatten[x], PossibleZeroQ[Together[#]] &];
checks = zeroMatrix /@ {b1 - D[b, l], b2 - D[b, {l, 2}], c1 - D[c, l],
  c2 - D[c, {l, 2}], u1 - D[u, l], u2 - D[u, {l, 2}], s1 - D[s, l], s2 - D[s, {l, 2}]};
Print["DISPLACEMENT_DERIVATIVES ", checks];
Exit[If[And @@ checks, 0, 1]];
