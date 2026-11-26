(* green_jets W2 (2026-11-26, base 5178af0): second-order (s, theta) jets of the evaluator's point relations,
   src/theory/green_evaluation_mod.f90:253-310:
   gama e^(gama/2) = Gg, rho = -Gr e^(-gama/2), omega = Go e^(-gama/2) e^rho / re,
   alpha = gaxis(s) - (gama + rho)/2 + psi (rotating), alpha = (gama - rho)/2 (sphere).
   The chain-rule formulas checked here are the ones coded in the scratch evaluator.
   v2: section (4) uses FullSimplify; Simplify left G^2 - 4 e^(2W) W^2 = 0 (W = ProductLog[G/2]) unreduced (v1 log kept).
   Wall: 60 s per section; run only through Formosa developer/wolfram_run.sh -m 4. *)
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

vars = {s, th};
gamaExact = 2 ProductLog[Gg[s, th]/2];
domain = Gg[s, th] > -2/E;

verifyIdentity["(0) gama = 2 W(G/2) solves gama e^(gama/2) = G", 60,
  {Simplify[gamaExact Exp[gamaExact/2] - Gg[s, th], domain]}];

(* Coded jets: phi1 = e^(g/2)(1+g/2), phi2 = e^(g/2)(1+g/4); g_a = G_a/phi1; g_ab = (G_ab - phi2 g_a g_b)/phi1. *)
phi1[g_] := Exp[g/2] (1 + g/2);
phi2[g_] := Exp[g/2] (1 + g/4);
gamaJet1[a_] := D[Gg[s, th], a]/phi1[gamaExact];
gamaJet2[a_, b_] := (D[Gg[s, th], a, b] - phi2[gamaExact] gamaJet1[a] gamaJet1[b])/phi1[gamaExact];

verifyIdentity["(1) gama first and second jets", 60,
  Flatten[{Table[Simplify[D[gamaExact, a] - gamaJet1[a], domain], {a, vars}],
    Table[Simplify[D[gamaExact, a, b] - gamaJet2[a, b], domain], {a, vars}, {b, vars}]}]];

(* rho = -Gr E, E = e^(-g/2): E_a = -E g_a/2, E_ab = E (g_a g_b/4 - g_ab/2). *)
rhoExact = -Gr[s, th] Exp[-gamaExact/2];
eJet0 = Exp[-gamaExact/2];
eJet1[a_] := -eJet0 gamaJet1[a]/2;
eJet2[a_, b_] := eJet0 (gamaJet1[a] gamaJet1[b]/4 - gamaJet2[a, b]/2);
rhoJet1[a_] := -(D[Gr[s, th], a] eJet0 + Gr[s, th] eJet1[a]);
rhoJet2[a_, b_] := -(D[Gr[s, th], a, b] eJet0 + D[Gr[s, th], a] eJet1[b] + D[Gr[s, th], b] eJet1[a] +
  Gr[s, th] eJet2[a, b]);

verifyIdentity["(2) rho first and second jets", 60,
  Flatten[{Table[Simplify[D[rhoExact, a] - rhoJet1[a], domain], {a, vars}],
    Table[Simplify[D[rhoExact, a, b] - rhoJet2[a, b], domain], {a, vars}, {b, vars}]}]];

(* omega = Go F / re, F = e^(rho - g/2): F_a = F (rho_a - g_a/2), F_ab = F ((rho_a - g_a/2)(rho_b - g_b/2) + rho_ab - g_ab/2). *)
omegaExact = Go[s, th] Exp[rhoExact - gamaExact/2]/re;
fJet0 = Exp[rhoExact - gamaExact/2];
fJet1[a_] := fJet0 (rhoJet1[a] - gamaJet1[a]/2);
fJet2[a_, b_] := fJet0 ((rhoJet1[a] - gamaJet1[a]/2) (rhoJet1[b] - gamaJet1[b]/2) + rhoJet2[a, b] - gamaJet2[a, b]/2);
omegaJet1[a_] := (D[Go[s, th], a] fJet0 + Go[s, th] fJet1[a])/re;
omegaJet2[a_, b_] := (D[Go[s, th], a, b] fJet0 + D[Go[s, th], a] fJet1[b] + D[Go[s, th], b] fJet1[a] +
  Go[s, th] fJet2[a, b])/re;

verifyIdentity["(3) omega first and second jets", 60,
  Flatten[{Table[Simplify[D[omegaExact, a] - omegaJet1[a], domain], {a, vars}],
    Table[Simplify[D[omegaExact, a, b] - omegaJet2[a, b], domain], {a, vars}, {b, vars}]}]];

(* alpha: the axis trace depends on s only, so its theta jets vanish; the rest is linear. *)
alphaExact = 2 ProductLog[Gaxis[s]/2] - (gamaExact + rhoExact)/2 + psi[s, th];
alphaJet2[a_, b_] := If[a === s && b === s,
  (D[Gaxis[s], s, s] - phi2[2 ProductLog[Gaxis[s]/2]] (D[Gaxis[s], s]/phi1[2 ProductLog[Gaxis[s]/2]])^2)/
    phi1[2 ProductLog[Gaxis[s]/2]], 0] - (gamaJet2[a, b] + rhoJet2[a, b])/2 + D[psi[s, th], a, b];
verifyIdentity["(4) alpha second jets (rotating) and the sphere form", 60,
  Flatten[{Table[FullSimplify[D[alphaExact, a, b] - alphaJet2[a, b], domain && Gaxis[s] > -2/E], {a, vars}, {b, vars}],
    Table[Simplify[D[(gamaExact - rhoExact)/2, a, b] - (gamaJet2[a, b] - rhoJet2[a, b])/2, domain],
      {a, vars}, {b, vars}]}]];

Print["ALL PASS field_map_jets"];
