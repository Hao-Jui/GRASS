(* surface_metric_rows S-A1 (2026-11-26, base e1b2807): where the background second derivatives enter the reduced
   metric rows, and their surface kink in terms of the matter, on the static isotropic sphere.
   Rows exactly as src/perturbation/stationary_metric_mod.f90:482-547 (linearized_ricci) and
   src/qnm/qnm_metric_rows_mod.f90:55-72 (rows = dR - grad_(a C_b), C^c = g^ab dGamma^c_ab), in partial-derivative
   form; matter block of the displacement closure at xi = 0 as displacement_point / trace_reversed_stress
   (displacement_qnm_mod.f90:1397-1457, stationary_metric_mod.f90:461-477): delta n = -n (h_uu/2 + tr h/2),
   delta e = (e+p) delta n / n, delta p = cs2 delta e, delta u^t = u^t h_uu/2, rows -8 pi dTbar.
   Background: ds^2 = -e^(2 nu) dt^2 + e^(2 al) (dr^2 + r^2 dOmega^2) (GRASS gamma+rho = 2 nu, gamma-rho = 2 al = 2 alpha).
   Perturbation: the radial sector h = e^(lam t) {Htt, Htr, Hrr, r^2 K, r^2 sin^2 K}.
   Wall: 120 s per section; run only through Formosa developer/wolfram_run.sh -m 4. *)
$HistoryLength = 0;

SetAttributes[verifyIdentity, HoldRest];
verifyIdentity[label_String, wallSeconds_Integer, residuals_] := Module[{result},
  result = TimeConstrained[Check[residuals, $Failed], wallSeconds, $Aborted];
  ClearSystemCache[];
  Which[
    result === $Aborted, Print["FAIL ", label, " (timeout)"]; Exit[1],
    result === $Failed, Print["FAIL ", label, " (evaluation message)"]; Exit[1],
    VectorQ[Flatten[{result}], Function[residual, residual === 0]], Print["PASS ", label],
    True, Print["FAIL ", label, " residuals: ", InputForm[Short[result, 5]]]; Exit[1]
  ]
];

x = {t, r, th, ph};
g = DiagonalMatrix[{-E^(2 nu[r]), E^(2 al[r]), E^(2 al[r]) r^2, E^(2 al[r]) r^2 Sin[th]^2}];
gi = Inverse[g];
dg[a_, b_, c_] := D[g[[a, b]], x[[c]]];
conn = Table[Sum[gi[[a, d]] (dg[d, c, b] + dg[d, b, c] - dg[b, c, d])/2, {d, 4}], {a, 4}, {b, 4}, {c, 4}];
hm = {{Htt[r], Htr[r], 0, 0}, {Htr[r], Hrr[r], 0, 0}, {0, 0, r^2 K[r], 0}, {0, 0, 0, r^2 Sin[th]^2 K[r]}};
h = E^(lam t) hm;
dh[a_, b_, c_] := D[h[[a, b]], x[[c]]];
cgi = -gi . h . gi;
dconn = Table[Sum[gi[[a, d]] (dh[d, c, b] + dh[d, b, c] - dh[b, c, d])/2 +
  cgi[[a, d]] (dg[d, c, b] + dg[d, b, c] - dg[b, c, d])/2, {d, 4}], {a, 4}, {b, 4}, {c, 4}];
dricci = Table[Sum[D[dconn[[c, a, b]], x[[c]]] - D[dconn[[c, a, c]], x[[b]]], {c, 4}] +
  Sum[dconn[[c, c, d]] conn[[d, a, b]] + conn[[c, c, d]] dconn[[d, a, b]] - dconn[[c, b, d]] conn[[d, a, c]] -
    conn[[c, b, d]] dconn[[d, a, c]], {c, 4}, {d, 4}], {a, 4}, {b, 4}];
cup = Table[Sum[gi[[a, b]] dconn[[c, a, b]], {a, 4}, {b, 4}], {c, 4}];
cdown = g . cup;
gradC = Table[(D[cdown[[b]], x[[a]]] + D[cdown[[a]], x[[b]]])/2 - Sum[conn[[c, a, b]] cdown[[c]], {c, 4}], {a, 4}, {b, 4}];
second = {Derivative[2][nu][r] -> n2, Derivative[2][al][r] -> a2};
rows = Simplify[(dricci - gradC) E^(-lam t) /. second];
pairs = {{1, 1}, {1, 2}, {2, 2}, {3, 3}};
unknowns = {Htt[r], Htr[r], Hrr[r], K[r]};
firstJets = Flatten[{D[unknowns, r], D[unknowns, {r, 2}]}];

(* (1) The second background derivatives multiply only the values of h (the value-jet block t = 1). *)
verifyIdentity["(1) nu'' and al'' enter the reduced rows linearly and only through the values of h", 120,
  Flatten[Table[{Simplify[D[rows[[p[[1]], p[[2]]]], {n2, 2}]], Simplify[D[rows[[p[[1]], p[[2]]]], {a2, 2}]],
    Simplify[D[rows[[p[[1]], p[[2]]]], n2, a2]],
    Table[Simplify[D[D[rows[[p[[1]], p[[2]]]], s], j]] /. {n2 -> 0, a2 -> 0}, {s, {n2, a2}}, {j, firstJets}]},
    {p, pairs}]]];

curvature = Table[{Simplify[D[rows[[p[[1]], p[[2]]]], n2]], Simplify[D[rows[[p[[1]], p[[2]]]], a2]]}, {p, pairs}];
Print["CURVATURE_COEFFICIENT (row; d/dnu'', d/dal''): ", InputForm[curvature]];

(* Background Einstein tensor and stress; solve G_tt, G_thth = 8 pi T for nu'', al'' (G_rr carries no second
   derivative in isotropic coordinates). *)
bricci = Table[Sum[D[conn[[c, a, b]], x[[c]]] - D[conn[[c, a, c]], x[[b]]], {c, 4}] +
  Sum[conn[[c, c, d]] conn[[d, a, b]] - conn[[c, b, d]] conn[[d, a, c]], {c, 4}, {d, 4}], {a, 4}, {b, 4}];
scalar = Sum[gi[[a, b]] bricci[[a, b]], {a, 4}, {b, 4}];
einstein = Simplify[(bricci - scalar g/2) /. second];
ucov = {-E^(nu[r]), 0, 0, 0}; ucon = gi . ucov;
stress = (e + p) Outer[Times, ucov, ucov] + p g;
verifyIdentity["(2) G_rr carries no second background derivative in isotropic coordinates", 120,
  {Simplify[D[einstein[[2, 2]], n2]], Simplify[D[einstein[[2, 2]], a2]]}];
sol = First[Solve[{einstein[[1, 1]] == 8 Pi stress[[1, 1]], einstein[[3, 3]] == 8 Pi stress[[3, 3]]}, {n2, a2}]];
n2sol = Simplify[n2 /. sol]; a2sol = Simplify[a2 /. sol];
Print["FIELD_EQUATIONS nu'' = ", InputForm[n2sol], "  al'' = ", InputForm[a2sol]];
verifyIdentity["(3) the field-equation second derivatives are affine in (e, p) with first-derivative coefficients", 120,
  {Simplify[D[n2sol, {e, 2}]], Simplify[D[a2sol, {e, 2}]], Simplify[D[n2sol, e, p]], Simplify[D[a2sol, e, p]]}];
n2e = Simplify[D[n2sol, e]]; a2e = Simplify[D[a2sol, e]];
Print["KINK_PER_E nu''_e = ", InputForm[n2e], "  al''_e = ", InputForm[a2e]];
(* Hand check: R_tt = N D^2 N = 4 pi N^2 (e+3p) and the Hamiltonian constraint D^2 psi = -2 pi psi^5 e, psi^4 = e^(2 al). *)
verifyIdentity["(4) kink per unit e: nu''_e = 4 pi e^(2 al), al''_e = -4 pi e^(2 al)", 60,
  {Simplify[n2e - 4 Pi E^(2 al[r])], Simplify[a2e + 4 Pi E^(2 al[r])]}];

(* Vacuum coefficient kink per unit e and the matter block kink per unit e (e+p -> e, p -> 0, cs2 -> 0 at d^q). *)
vacuumKink = Table[Simplify[curvature[[k, 1]] n2e + curvature[[k, 2]] a2e], {k, 4}];
huu = Sum[ucon[[a]] ucon[[b]] hm[[a, b]], {a, 4}, {b, 4}];
trh = Sum[gi[[a, b]] hm[[a, b]], {a, 4}, {b, 4}];
dn = -nn (huu/2 + trh/2); de = (e + p) dn/nn; dp = cs2 de;
ducon = ucon huu/2; ducov = g . ducon + hm . ucon;
dstress = (de + dp) Outer[Times, ucov, ucov] + (e + p) (Outer[Times, ducov, ucov] + Outer[Times, ucov, ducov]) +
  (de - dp) g/2 + (e - p) hm/2;
matterRows = -8 Pi dstress;
matterKink = Table[Simplify[D[matterRows[[q[[1]], q[[2]]]] /. {p -> 0, cs2 -> 0}, e]], {q, pairs}];
Print["VACUUM_KINK_PER_E (tt, tr, rr, thth) = ", InputForm[vacuumKink]];
Print["MATTER_KINK_PER_E (tt, tr, rr, thth) = ", InputForm[matterKink]];
Print["TOTAL_KINK_PER_E (tt, tr, rr, thth) = ", InputForm[Simplify[vacuumKink + matterKink]]];
verifyIdentity["(5) the vacuum kink is a value-jet matter term: free of h derivatives, linear in Htt, Hrr, K", 60,
  Flatten[Table[D[vacuumKink[[k]], j], {k, 4}, {j, firstJets}]]];
