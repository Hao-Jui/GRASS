(* NOT RUN. Dispatcher wall 30 s under the RSS watchdog. *)
$HistoryLength = 0;
Clear[r, rp, q, a, qrr, nu, la, x, g, an, ln, dg, wa, wl];

x = rp[r] q[r] + a[r];
lag = qrr[r] - D[a[r], r]/rp[r] - la[r] a[r] + (nu[r] + la[r]) x;
byProduct = qrr[r] + nu[r] x + la[r] rp[r] q[r] + D[q[r], r] +
    (D[rp[r], r] q[r] - D[x, r])/rp[r];
jetGap = ((lag /. {nu[r] -> nu[r] + an, la[r] -> la[r] + ln,
      a'[r] -> a'[r] + dg}) - lag) - (an x + ln rp[r] q[r] - dg/rp[r]);

(* A jump in X enters the derivative term with a minus sign. *)
removedJump = 0 - (-(wa + wl)/2 (xr - xl));
gap = FullSimplify[{lag - byProduct, jetGap, removedJump - (wa + wl) (xr - xl)/2}, rp[r] > 0];
Print["TR_CONSTRAINT_PRODUCT ", gap];
Exit[If[gap === {0, 0, 0}, 0, 1]];
