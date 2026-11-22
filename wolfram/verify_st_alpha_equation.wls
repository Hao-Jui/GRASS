(* 2026-11-22: production no longer integrates this first-order equation; update_alpha_potential solves
   the psi Poisson equation of verify_psi_equation.wls. The transcription below is of the code up to 371cb34.
   KEH alpha equation, GR (with frame dragging) and DEF scalar terms, against a literal
   transcription of spin_integration_mod update_alpha_potential (temp1..temp9), s_pwr = 1,
   r = re s/(1-s), ww = re omega (scaled during the update).
   Metric: ds^2 = -e^(ga+rho) dt^2 + e^(2 al) (dr^2 + r^2 dth^2) + e^(ga-rho) r^2 sin^2 th (dph - om dt)^2,
   R_ab = 2 kk f_a f_b + 2 V g_ab + 8 pi (T_ab - T g_ab/2), kk = 1; the (rr - thth/r^2) and
   (r th) parts of fluid and V vanish. Transcription from the 2026-11-14 independent audit.
   2026-11-14: fixed code exact (GR and scalar); pre-fix temp9 (cross term sign, no inv_denom)
   and pre-fix temp1 (extra s on the omega_mu^2 term) both fail. *)
$HistoryLength = 0;
coords = {t, r, th, ph};
ga = gaF[r, th]; rho = rhoF[r, th]; al = alF[r, th]; om = omF[r, th]; f = fF[r, th];
g = {{-Exp[ga + rho] + Exp[ga - rho] r^2 Sin[th]^2 om^2, 0, 0, -om Exp[ga - rho] r^2 Sin[th]^2},
     {0, Exp[2 al], 0, 0}, {0, 0, Exp[2 al] r^2, 0},
     {-om Exp[ga - rho] r^2 Sin[th]^2, 0, 0, Exp[ga - rho] r^2 Sin[th]^2}};
ginv = Simplify[Inverse[g]];
Gam = Simplify[Table[Sum[ginv[[a, d]] (D[g[[d, b]], coords[[c]]] + D[g[[d, c]], coords[[b]]] -
  D[g[[b, c]], coords[[d]]]), {d, 4}]/2, {a, 4}, {b, 4}, {c, 4}]];
Ric[b_, c_] := Sum[D[Gam[[a, b, c]], coords[[a]]], {a, 4}] - Sum[D[Gam[[a, b, a]], coords[[c]]], {a, 4}] +
  Sum[Gam[[a, a, d]] Gam[[d, b, c]], {a, 4}, {d, 4}] - Sum[Gam[[a, c, d]] Gam[[d, b, a]], {a, 4}, {d, 4}];
E1 = Simplify[Ric[2, 2] - Ric[3, 3]/r^2] - 2 kk (D[f, r]^2 - D[f, th]^2/r^2);
E2 = Simplify[Ric[2, 3]] - 2 kk D[f, r] D[f, th];
rule = {Derivative[1, 0][alF][r, th] -> AR, Derivative[0, 1][alF][r, th] -> AT};
E1s = E1 /. rule; E2s = E2 /. rule;
Print["alpha appears only through AR, AT (expect True): ", FreeQ[{E1s, E2s}, alF]];
daExact = -AT/Sin[th] /. First[Solve[{E1s == 0, E2s == 0}, {AR, AT}]];

sv = r/(r + re); drds = (r + re)^2/re;
Ds[x_] := drds D[x, r]; Dm[x_] := -D[x, th]/Sin[th];
mu = Cos[th]; m1 = 1 - mu^2;
gs = Ds[ga]; gm = Dm[ga]; rs = Ds[rho]; rm = Dm[rho]; ss = Ds[f]; sm = Dm[f];
ww = re om; wws = Ds[ww]; wwm = Dm[ww]; gsm = Dm[gs];
s1 = sv (1 - sv); sg = sv; sgratio = sv/(1 - sv); sg4 = sv^4;
gss = s1 Ds[gs] + (1 - 2 sv) gs; gmm = m1 Dm[gm] - 2 mu gm;  (* caches as stored *)
ecache = Exp[-rho];
numer = -mu + m1 gm; onep = 1 + s1 gs; invden = 1/(m1 onep^2 + numer^2);
temp1[kfac_] := 2 sg^2 sgratio m1 wws wwm onep - (sg4 wws^2 - (kfac wwm sgratio)^2 m1) numer;
temp3 = s1 gss + (s1 gs)^2; temp4 = gm numer;
temp5 = ((s1 (rs + gs))^2 - m1 (rm + gm)^2) numer;
temp6 = s1 m1 ((rs + gs) (rm + gm)/2 + gsm + gs gm) onep;
temp7 = s1 mu gs onep; temp8 = m1 ecache^2;
temp9new = -invden (numer ((s1 ss)^2 - m1 sm^2) - 2 m1 s1 onep sm ss);
temp9old = -invden numer ((s1 ss)^2 - m1 sm^2) - 2 m1 s1 onep sm ss;
daCode[t9_, kfac_] := -(rm + gm)/2 - invden ((temp3 - gmm - temp4) numer/2 + temp5/4 - temp6 + temp7 +
  temp8 temp1[kfac]/4) + t9;

test = {gaF -> Function[{r, th}, (3/10) Sin[r] Cos[th]^2 + r^2/7], rhoF -> Function[{r, th}, (1/5) Cos[2 r] + r Sin[th]^2/9],
        alF -> Function[{r, th}, r Cos[th]/11], omF -> Function[{r, th}, (2/5) Exp[-r/3] (1 + Cos[th]^2/4)],
        fF -> Function[{r, th}, (1/3) Exp[-r^2/5] (1 + Sin[th]^2/2 + r/7)]};
pts = {{r -> 13/10, th -> 7/10, re -> 9/10}, {r -> 3/10, th -> 22/10, re -> 17/10}, {r -> 41/10, th -> 14/10, re -> 1}};
num[e_] := Table[N[(e /. test) /. p, 30], {p, pts}];
ass = {r > 0, re > 0, 0 < th < Pi};
dGR = daCode[0, 1] - (daExact /. kk -> 0);
dScal = (temp9new - (daExact - (daExact /. kk -> 0))) /. kk -> 1;
Print["GR part, fixed code - exact (expect 0): ", TimeConstrained[Simplify[dGR, ass], 600, "TIMEOUT"]];
Print["scalar part, fixed temp9 - exact (expect 0): ", TimeConstrained[Simplify[dScal, ass], 600, "TIMEOUT"]];
Print["pre-fix temp1, numeric at 3 points (expect nonzero): ", num[daCode[0, sg] - (daExact /. kk -> 0)]];
Print["pre-fix temp9, numeric at 3 points (expect nonzero): ",
  num[(temp9old - (daExact - (daExact /. kk -> 0))) /. kk -> 1]];
