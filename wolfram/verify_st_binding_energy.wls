(* Terms of the scalar-tensor binding energy |W| = Mp + E_phi + T - M (analysis_mod mass_radius).
   Einstein metric ds^2 = -e^(g+p) dt^2 + e^(2a) (dr^2 + r^2 dth^2) + e^(g-p) r^2 sin^2 th (dph - w dt)^2,
   Jordan metric = A^2 times it. Checks:
   (1) Jordan proper-energy measure ut_J sqrt(-g_J) = A^3 ut sqrt(-g);
   (2) rho_phi sqrt(gamma), rho_phi = (gamma^ij f_i f_j + 2 V)/(8 pi), in code variables
       X = r f_r, Y = f_mu, mu = cos th, per dr dth dph;
   (3) radial Jacobians for r = r_e x^n, x = s/(1-s): r^2 dr = r_e^3 mass_weight ds,
       dr = r_e^3 grad_weight ds, r d_r = s (1-s)/n d_s. *)
$HistoryLength = 0;
gg = g[r, th]; pp = p[r, th]; aa = a[r, th]; ww = w[r, th]; ff = f[r, th];
met = {{-Exp[gg + pp] + Exp[gg - pp] r^2 Sin[th]^2 ww^2, 0, 0, -Exp[gg - pp] r^2 Sin[th]^2 ww},
  {0, Exp[2 aa], 0, 0}, {0, 0, Exp[2 aa] r^2, 0},
  {-Exp[gg - pp] r^2 Sin[th]^2 ww, 0, 0, Exp[gg - pp] r^2 Sin[th]^2}};
(* (1) fluid four-velocity u = ut (1, 0, 0, Om) in both frames *)
utE = 1/Sqrt[-({1, 0, 0, Om}.met.{1, 0, 0, Om})];
utJ = 1/Sqrt[-({1, 0, 0, Om}.(AA^2 met).{1, 0, 0, Om})];
sqrtgE = Sqrt[-Det[met]]; sqrtgJ = Sqrt[-Det[AA^2 met]];
Print["(1) ut_J sqrt(-g_J) / (A^3 ut sqrt(-g)) (expect 1): ",
  Simplify[utJ sqrtgJ/(AA^3 utE sqrtgE), {AA > 0, r > 0, 0 < th < Pi, Element[{gg, pp, aa, ww, Om}, Reals],
    -({1, 0, 0, Om}.met.{1, 0, 0, Om}) > 0}]];
(* (2) spatial metric of the t = const slice *)
gam = met[[2 ;; 4, 2 ;; 4]];
grad = {D[ff, r], D[ff, th], 0};
rhoSqrt = Simplify[(grad.Inverse[gam].grad + 2 V) PowerExpand[Sqrt[Det[gam]]]/(8 Pi), {r > 0, 0 < th < Pi}];
code = (Exp[(gg - pp)/2] (X^2 + (1 - mu^2) Y^2) + 2 V r^2 Exp[2 aa + (gg - pp)/2]) Sin[th]/(8 Pi);
Print["(2) rho_phi sqrt(gamma) - code integrand (expect 0): ",
  Simplify[(rhoSqrt /. {Derivative[1, 0][f][r, th] -> X/r, Derivative[0, 1][f][r, th] -> -Sin[th] Y}) -
    (code /. mu -> Cos[th]), {r > 0, 0 < th < Pi}]];
(* (3) radial map *)
rOf = re (s/(1 - s))^n;
massWeight = (s/(1 - s))^(3 n - 1)/(1 - s)^2 n;
gradWeight = n (s/(1 - s))^(n - 1)/((1 - s)^2 re^2);
Print["(3a) r^2 dr/ds - re^3 mass_weight (expect 0): ",
  Simplify[rOf^2 D[rOf, s] - re^3 massWeight, {0 < s < 1, n > 0, re > 0}]];
Print["(3b) dr/ds - re^3 grad_weight (expect 0): ", Simplify[D[rOf, s] - re^3 gradWeight, {0 < s < 1, n > 0, re > 0}]];
Print["(3c) r / (dr/ds) - s (1-s)/n (expect 0): ", Simplify[rOf/D[rOf, s] - s (1 - s)/n, {0 < s < 1, n > 0, re > 0}]];
