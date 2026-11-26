(* NOT RUN. Dispatcher wall 30 s under the RSS watchdog. *)
$HistoryLength = 0;
Clear[r, h, u, g, n, cs, xi, dxi, tr, f, df, ellDiff, gammaDiff, rhoDiff, alphaDiff];

beta = n[r] u[r] g[r];
energy = h[r]/u[r];
logV = FullSimplify[D[beta energy, r]/(beta energy)];
logRate = logV /. {n'[r] -> numberSlope n[r] ell, h'[r] -> h[r] ell};
expectedRate = (1 + numberSlope) ell + g'[r]/g[r];

(* Terms quadratic in the same divergence have zero imaginary work. Compare the linear metric terms. *)
weak = cs tr (dxi + d xi) + xi df;
ellDiff = -(gammaDiff + rhoDiff)/2;
deltaDiv = gammaDiff + 2 alphaDiff + (1 + 1/cs) ellDiff;
jet = Expand[(weak /. {d -> d + deltaDiv, df -> df + 2 ellDiff f}) - weak];
expectedJet = xi (cs tr ((1 - (1 + 1/cs)/2) gammaDiff -
  (1 + 1/cs) rhoDiff/2 + 2 alphaDiff) + 2 ellDiff f);
gap = FullSimplify[{logRate - expectedRate, jet - expectedJet}, cs > 0];
Print["WEAK_BACKGROUND_JETS ", gap];
Exit[If[gap === {0, 0}, 0, 1]];
