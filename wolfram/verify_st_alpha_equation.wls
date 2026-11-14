(* Scalar-field terms of the KEH alpha equation.
   Metric: ds^2 = -e^(g+p) dt^2 + e^(2a) (dr^2 + r^2 dth^2) + e^(g-p) r^2 sin^2 th (dph - w dt)^2,
   with DEF scalar f: R_mn = 8 pi (T_mn - g_mn T/2) + 2 f_m f_n + 2 V g_mn.
   alpha follows from R_{r th} and R_rr - R_{th th}/r^2; perfect-fluid and V terms cancel there.
   Compares d alpha/d mu (w = 0) with spin_integration_mod update_alpha_potential:
   GR part (temp3..temp7) validates the variable map, scalar part tests temp9.
   2026-11-14: GR part exact; scalar part is -inv_denom (numer (X^2 - m1 Y^2) - 2 m1 (1+Gr) X Y).
   The pre-fix temp9 had the cross term with the wrong sign and without inv_denom. *)
$HistoryLength = 0;
xs = {t, r, th, ph};
gg = g[r, th]; pp = p[r, th]; aa = a[r, th]; ff = f[r, th];
met = DiagonalMatrix[{-Exp[gg + pp], Exp[2 aa], Exp[2 aa] r^2, Exp[gg - pp] r^2 Sin[th]^2}];
inv = Inverse[met];
chr = Table[Sum[inv[[i, l]] (D[met[[l, j]], xs[[k]]] + D[met[[l, k]], xs[[j]]] - D[met[[j, k]], xs[[l]]]), {l, 4}]/2,
  {i, 4}, {j, 4}, {k, 4}];
ric[j_, k_] := Sum[D[chr[[i, j, k]], xs[[i]]] - D[chr[[i, j, i]], xs[[k]]] +
  Sum[chr[[i, i, l]] chr[[l, j, k]] - chr[[i, k, l]] chr[[l, j, i]], {l, 4}], {i, 4}];
e1 = ric[2, 3] - 2 D[ff, r] D[ff, th];
e2 = ric[2, 2] - ric[3, 3]/r^2 - 2 (D[ff, r]^2 - D[ff, th]^2/r^2);
second = {Derivative[2, 0][a][r, th], Derivative[1, 1][a][r, th], Derivative[0, 2][a][r, th]};
Print["second derivatives of a in e1, e2 (expect 0): ",
  Simplify[{Coefficient[Expand[e1], #] & /@ second, Coefficient[Expand[e2], #] & /@ second}]];
ar = Derivative[1, 0][a][r, th]; at = Derivative[0, 1][a][r, th];
sol = Solve[{e1 == 0, e2 == 0}, {ar, at}];
Print["number of solutions: ", Length[sol]];
alphaTh = at /. First[sol];
(* code variables: Gr = r g_r, Gm = g_mu, Grr = r d_r(r g_r), Gmm = d_mu((1-mu^2) g_mu), Grm = d_mu(r g_r),
   Rr = r p_r, Rm = p_mu, X = r f_r, Y = f_mu; mu = cos th *)
sn = Sqrt[1 - mu^2];
rules = {
  Derivative[1, 0][g][r, th] -> Gr/r, Derivative[0, 1][g][r, th] -> -sn Gm,
  Derivative[2, 0][g][r, th] -> (Grr - Gr)/r^2, Derivative[0, 2][g][r, th] -> Gmm + mu Gm,
  Derivative[1, 1][g][r, th] -> -sn Grm/r,
  Derivative[1, 0][p][r, th] -> Rr/r, Derivative[0, 1][p][r, th] -> -sn Rm,
  Derivative[1, 0][f][r, th] -> X/r, Derivative[0, 1][f][r, th] -> -sn Y};
alphaMu = Simplify[((-alphaTh/Sin[th]) /. rules) /. th -> ArcCos[mu], -1 < mu < 1];
m1 = 1 - mu^2; numer = -mu + m1 Gm; invDenom = 1/(m1 (1 + Gr)^2 + numer^2);
codeGR = -(Rm + Gm)/2 - invDenom ((Grr + Gr^2 - Gmm - Gm numer) numer/2 +
  ((Rr + Gr)^2 - m1 (Rm + Gm)^2) numer/4 - m1 ((Rr + Gr) (Rm + Gm)/2 + Grm + Gr Gm) (1 + Gr) + mu Gr (1 + Gr));
oldScalar = -invDenom numer (X^2 - m1 Y^2) - 2 m1 X (1 + Gr) Y;
codeScalar = -invDenom (numer (X^2 - m1 Y^2) - 2 m1 X (1 + Gr) Y);
exactScalar = Simplify[alphaMu - (alphaMu /. {X -> 0, Y -> 0}), -1 < mu < 1];
Print["GR part: exact - code (expect 0): ", Simplify[(alphaMu /. {X -> 0, Y -> 0}) - codeGR, -1 < mu < 1]];
Print["scalar part exact: ", exactScalar];
Print["scalar: exact - code temp9 (expect 0): ", Simplify[exactScalar - codeScalar, -1 < mu < 1]];
Print["scalar: exact - pre-fix temp9 (expect nonzero): ", Simplify[exactScalar - oldScalar, -1 < mu < 1]];
