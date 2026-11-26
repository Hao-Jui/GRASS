(* NOT RUN. Wall limit 30 s under the RSS watchdog. *)
$HistoryLength = 0;
Clear[area, mass, lapse, pressure, density, lambdaR, nuR, matter, gap];
lapse = 1 - 2 mass[area]/area;
lambdaR = -D[Log[lapse], area]/2;
nuR = (mass[area] + 4 Pi area^3 pressure[area])/(area^2 lapse);
matter = 4 Pi area (density[area] + pressure[area])/lapse;
gap = FullSimplify[
  (nuR + lambdaR - matter) /. mass'[area] -> 4 Pi area^2 density[area],
  area > 0 && lapse > 0
];
Print["TOV_CONNECTION_PAIR ", gap];
Exit[If[gap === 0, 0, 1]];
