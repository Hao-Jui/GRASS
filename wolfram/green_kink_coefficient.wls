(* One identity: the leading error of a nodal Green split whose evaluation node goes wholly to the outer sum.
   out(k) = B(s_k) Sum_{j<k} w_j a_j phi_j + A(s_k) Sum_{j>=k} w_j b_j phi_j with interior weights h. Euler-Maclaurin
   at the split node gives out - exact = (h^2/12) (B a' - A b') phi(s_k) + O(h^4) when B a = A b (kernel continuity).
   Routes of src/theory/spin_integration_mod.f90 (s_pwr = 1, r = s/(1-s), J = dr/ds):
   rho :327-355, psi :309, gama :281, omega :295. Claim: B a' - A b' = N (J/r)^2 with N the Green normalisation.
   Pre-registered wall 60 s. *)
$HistoryLength = 0;
r = s/(1 - s); J = D[r, s];
routes = {
  {"rho",   J r^(2 n),       J r^(-2 n - 1), r^(-2 n - 1), r^(2 n),     4 n + 1},
  {"psi",   J r^(2 n - 1),   J r^(-2 n - 1), r^(-2 n),     r^(2 n),     4 n},
  {"gama",  J r^(2 n - 1),   J r^(1 - 2 n),  r^(-2 n),     r^(2 n - 2), 2 (2 n - 1)},
  {"omega", J r^(2 n),       J r^(1 - 2 n),  r^(-2 n - 1), r^(2 n - 2), 4 n - 1}};
check[{name_, a_, b_, B_, A_, norm_}] := Module[{continuity, kink},
  continuity = Simplify[B a - A b, Assumptions -> 0 < s < 1 && n >= 0];
  kink = Simplify[(B D[a, s] - A D[b, s])/(J/r)^2 - norm, Assumptions -> 0 < s < 1 && n >= 0];
  Print[name, " continuity ", continuity === 0, " kink ", kink === 0];
  continuity === 0 && kink === 0];
ok = And @@ (check /@ routes);
(* Euler-Maclaurin on a test case: rho n = 0, phi = r^2 Exp[-r^2] J-free source S = Exp[-r^2], h -> error/h^2. *)
exact[x_] := NIntegrate[rr^2 Exp[-rr^2], {rr, 0, x/(1 - x)}, WorkingPrecision -> 30]/(x/(1 - x)) +
   NIntegrate[rr Exp[-rr^2], {rr, x/(1 - x), Infinity}, WorkingPrecision -> 30];
split[h_, k_] := Module[{sj, rj, f},
  sj[j_] := j h; rj[j_] := sj[j]/(1 - sj[j]);
  f[j_] := If[j == 0, 0, rj[j]^2 Exp[-rj[j]^2]];
  (1/rj[k]) (Sum[h f[j]/(1 - sj[j])^2, {j, 1, k - 1}]) +
   Sum[h f[j]/(sj[j] (1 - sj[j])), {j, k, Round[1/h] - 1}]];
ratio = Table[With[{h = 1/m, k = Round[3 m/10]},
    N[(split[h, k] - exact[k h])/(h^2/12 Exp[-(k h/(1 - k h))^2]/(1 - k h)^4), 12]], {m, {100, 200, 400}}];
Print["ratio to (h^2/12) J^2 S at s = 0.3: ", ratio];
ok = ok && Abs[Last[ratio] - 1] < 10^-3;
Print["GREEN_KINK_COEFFICIENT ", ok];
Exit[If[ok, 0, 1]];
