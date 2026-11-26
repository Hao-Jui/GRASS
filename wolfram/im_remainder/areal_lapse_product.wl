(* NOT RUN. Dispatcher wall 30 s under the RSS watchdog. *)
$HistoryLength = 0;
Clear[r, x, a, nu, rp, f, vol, b];

(* Differentiate the four flux products. The test expressions stand for their conjugates. *)
gauge = a[r]/rp[r];
phi = nu[r] gauge;
split = FullSimplify[
  D[vol[r] x[r] f[r], r] + D[vol[r] gauge f[r], r] -
  D[vol[r] (x[r] + gauge) (f[r] - phi), r] - D[vol[r] (x[r] + gauge) phi, r]
];

(* The real logarithmic derivative and real prefactor cancel the gauge self-work. *)
ag = ar[r] + I ai[r];
test = (ar[r] - I ai[r])/rp[r];
tmp = ComplexExpand[Im[Expand[D[vol[r] test nu[r] ag/rp[r], r]]]];
self = FullSimplify[tmp];
Print["AREAL_LAPSE_PRODUCT ", {split, self}];
Exit[If[{split, self} === {0, 0}, 0, 1]];
