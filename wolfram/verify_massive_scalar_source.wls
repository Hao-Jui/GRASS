(* Massive-scalar source (spin_integration_mod build_source_terms, is_massive_scalar branch).
   With psi = f e^(ga/2) and Box f = (m + Q) f, Q = -2 pi B (e-3p) A^4, the code solves
   r^2 (lap_flat psi - m psi) = S. The curvature bracket must be r^2 (lap ga/2 + |grad ga|^2/4)
   written with the caches as stored: gss = d_s(s1 g_s), gmm = d_mu(m1 g_mu) (:80, :86).
   s_pwr = 1, r = re s/(1-s). Transcription from the 2026-11-14 independent audit.
   2026-11-14: fixed bracket exact; pre-fix bracket (plain second derivatives assumed) fails. *)
$HistoryLength = 0;
ga = gaF[r, th]; al = alF[r, th]; f = fF[r, th];
sqrtg = Exp[ga + 2 al] r^2 Sin[th];
box = (D[sqrtg Exp[-2 al] D[f, r], r] + D[sqrtg Exp[-2 al] D[f, th]/r^2, th])/sqrtg;
frr = First[Solve[(box /. Derivative[2, 0][fF][r, th] -> FRR) == (m + Q) f, FRR]];
lapflat[x_] := D[x, {r, 2}] + 2 D[x, r]/r + (D[x, {th, 2}] + Cot[th] D[x, th])/r^2;
sv = r/(r + re); drds = (r + re)^2/re;
Ds[x_] := drds D[x, r]; Dm[x_] := -D[x, th]/Sin[th];
mu = Cos[th]; m1 = 1 - mu^2; s1 = sv (1 - sv); s2 = (sv/(1 - sv))^2;
gs = Ds[ga]; gm = Dm[ga];
gssC = s1 Ds[gs] + (1 - 2 sv) gs; gmmC = m1 Dm[gm] - 2 mu gm;
e2as2 = Exp[2 al] re^2 s2; scalp = f Exp[ga/2];
massTerms = -re^2 s2 scalp m + e2as2 scalp (Q + m);
fixedBracket = (s1 gssC + s1 gs + gmmC)/2 + (s1^2 gs^2 + m1 gm^2)/4;
oldBracket = s1 (1 - sv) gs + s1^2 (gssC/2 + gs^2/4) + m1 (gmmC/2 + gm^2/4) - mu gm;
fin[e_] := Simplify[e /. Derivative[2, 0][fF][r, th] -> (FRR /. frr), {r > 0, re > 0, 0 < th < Pi}];
Print["fixed bracket: S - r^2 (lap psi - m psi) (expect 0): ",
  fin[massTerms + scalp fixedBracket - r^2 (lapflat[scalp] - m scalp)]];
Print["pre-fix bracket: S - r^2 (lap psi - m psi) (expect nonzero): ",
  fin[massTerms + scalp oldBracket - r^2 (lapflat[scalp] - m scalp)] =!= 0];
