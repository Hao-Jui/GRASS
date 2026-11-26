(* NOT RUN. Wall limit 30 s under the RSS watchdog. *)
$HistoryLength = 0;
Clear[r, rad, xi, a, qrr, nuR, lambdaR, alpha, rp, x, native, terms, differentiated, gap];
rad = r Exp[alpha[r]];
rp = D[rad, r];
x = rp xi[r] + a[r];
native = qrr[r] - D[a[r], r]/rp - lambdaR[r] a[r] + (nuR[r] + lambdaR[r]) x;
terms = {qrr[r], nuR[r] x, lambdaR[r] rp xi[r], D[xi[r], r], D[rp, r] xi[r]/rp, -D[x, r]/rp};

(* Replace just the paired gradients, with the common geometric value of R_r. *)
differentiated = terms + {0, dn x, dl rp xi[r], 0, drp xi[r]/rp, -(drp xi[r] + da)/rp};
gap = FullSimplify[
  {native - Total[terms], Total[differentiated - terms] - (dn x + dl rp xi[r] - da/rp)},
  r > 0 && rp > 0
];
Print["TR_PAIRED_PRODUCT ", gap];
Exit[If[gap === {0, 0}, 0, 1]];
