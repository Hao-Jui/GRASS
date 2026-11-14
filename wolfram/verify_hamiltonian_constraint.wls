(* Hamiltonian constraint diagnostic (constraint_mod hamiltonian) for the stationary axisymmetric metric
   ds^2 = -e^(ga+rho) dt^2 + e^(2 al) (dr^2 + r^2 dth^2) + e^(ga-rho) r^2 sin^2 th (dph - om dt)^2.
   Transcription of the code operators (ope_eq_mod): lap2 = f_rr + f_r/r + f_thth/r^2,
   laplacian = 3D flat, divr(x) = x/r, scal(x,y) = x_r y_r + x_th y_th/r^2; L = ga - rho.
   Checks 2 G_nn = ricci - KK + e^(-2 al) mu d_mu L / r^2 (fixed code) against the Einstein tensor.
   Transcription from the 2026-11-14 independent audit; pre-fix code used ricci + KK and no mu term. *)
$HistoryLength = 0;
coords = {t, r, th, ph};
ga = gaF[r, th]; rho = rhoF[r, th]; al = alF[r, th]; om = omF[r, th];
g = {{-Exp[ga + rho] + Exp[ga - rho] r^2 Sin[th]^2 om^2, 0, 0, -om Exp[ga - rho] r^2 Sin[th]^2},
     {0, Exp[2 al], 0, 0}, {0, 0, Exp[2 al] r^2, 0},
     {-om Exp[ga - rho] r^2 Sin[th]^2, 0, 0, Exp[ga - rho] r^2 Sin[th]^2}};
ginv = Simplify[Inverse[g]];
Gam = Simplify[Table[Sum[ginv[[a, d]] (D[g[[d, b]], coords[[c]]] + D[g[[d, c]], coords[[b]]] -
  D[g[[b, c]], coords[[d]]]), {d, 4}]/2, {a, 4}, {b, 4}, {c, 4}]];
Ric = Simplify[Table[Sum[D[Gam[[a, b, c]], coords[[a]]], {a, 4}] - Sum[D[Gam[[a, b, a]], coords[[c]]], {a, 4}] +
  Sum[Gam[[a, a, d]] Gam[[d, b, c]], {a, 4}, {d, 4}] - Sum[Gam[[a, c, d]] Gam[[d, b, a]], {a, 4}, {d, 4}],
  {b, 4}, {c, 4}]];
Rs = Simplify[Tr[ginv . Ric]];
nup = {1, 0, 0, om}/Exp[(ga + rho)/2];
twoGnn = Simplify[2 (nup . Ric . nup + Rs/2)];
L = ga - rho;
lap2[x_] := D[x, {r, 2}] + D[x, r]/r + D[x, {th, 2}]/r^2;
lap3[x_] := D[x, {r, 2}] + 2 D[x, r]/r + (D[x, {th, 2}] + Cot[th] D[x, th])/r^2;
scal[x_, y_] := D[x, r] D[y, r] + D[x, th] D[y, th]/r^2;
ricci = -2 Exp[-2 al] (lap2[al] + lap3[L]/2 + scal[L, L]/4 + D[L, r]/(2 r));
KK = Exp[-2 al] Exp[-2 rho] r^2 Sin[th]^2 scal[om, om]/2;
muTerm = Exp[-2 al] Cos[th] (-D[L, th]/Sin[th])/r^2;
ass = {r > 0, 0 < th < Pi};
Print["2 G_nn - (ricci - KK + mu term), fixed code (expect 0): ", Simplify[twoGnn - (ricci - KK + muTerm), ass]];
Print["2 G_nn - (ricci + KK), pre-fix code (expect nonzero): ", Simplify[twoGnn - (ricci + KK), ass]];
