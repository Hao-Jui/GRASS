(* green_jets W4 (2026-11-26, base 5178af0): reference jets of the TOV star in isotropic radius ri for P1.
   ds^2 = -e^(2 nu) dt^2 + e^(2 alpha)(dri^2 + ri^2 dOmega^2), alpha = log(R/ri), dri/dR = ri/(R w), w = sqrt(1-2m/R),
   m' = 4 pi R^2 e, nu'_R = (m + 4 pi R^3 p)/(R(R - 2m)), p' = -(e+p) nu'_R (archived tov_map.f90 conventions).
   Coded harness formulas: X = (m/R + 4 pi R^2 p)/w, nu_r = X/ri, nu_rr = (R w/ri) X'(R)/ri - X/ri^2,
   alpha_r = (w - 1)/ri, alpha_rr = (R w/ri) w'(R)/ri - (w - 1)/ri^2, with X' and w' from the TOV equations;
   exterior: nu = log((1 - M/(2ri))/(1 + M/(2ri))), alpha = 2 log(1 + M/(2ri)).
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

dom = R > 0 && R > 2 m[R] && ri[R] > 0;
w[R_] := Sqrt[1 - 2 m[R]/R];
tov = {Derivative[1][m][R] -> 4 Pi R^2 e[R],
  Derivative[1][p][R] -> -(e[R] + p[R]) (m[R] + 4 Pi R^3 p[R])/(R (R - 2 m[R])),
  Derivative[1][ri][R] -> ri[R]/(R w[R])};
nuR = (m[R] + 4 Pi R^3 p[R])/(R (R - 2 m[R]));
dRdri = R w[R]/ri[R];
(* d/dri of a function of R along the star: dRdri d/dR, with the TOV relations substituted. *)
dri[expr_] := Simplify[(dRdri D[expr, R]) /. tov, dom];

xCoded = (m[R]/R + 4 Pi R^2 p[R])/w[R];
xPrime = Simplify[D[xCoded, R] /. tov, dom];
wPrime = Simplify[D[w[R], R] /. tov, dom];
nuRCoded = xCoded/ri[R];
nuRRCoded = dRdri xPrime/ri[R] - xCoded/ri[R]^2;
alphaRCoded = (w[R] - 1)/ri[R];
alphaRRCoded = dRdri wPrime/ri[R] - (w[R] - 1)/ri[R]^2;

verifyIdentity["(1) nu_r and alpha_r against the chain rule", 60,
  {Simplify[nuR dRdri - nuRCoded, dom],
   Simplify[dri[Log[R] - Log[ri[R]]] - alphaRCoded, dom]}];

verifyIdentity["(2) nu_rr and alpha_rr against differentiating the first derivatives", 60,
  {Simplify[dri[nuRCoded] - nuRRCoded, dom], Simplify[dri[alphaRCoded] - alphaRRCoded, dom]}];

(* Exterior: with m = M, p = e = 0, R(ri) = ri (1 + M/(2 ri))^2 and the closed forms agree with the coded ones. *)
verifyIdentity["(3) exterior Schwarzschild in isotropic radius", 60,
  Module[{rule, nuExt, alExt, big},
    big = r (1 + M/(2 r))^2;
    rule = {m[R] -> M, p[R] -> 0, e[R] -> 0, ri[R] -> r, R -> big};
    nuExt = Log[(1 - M/(2 r))/(1 + M/(2 r))]; alExt = 2 Log[1 + M/(2 r)];
    {Simplify[(nuRCoded /. rule) - D[nuExt, r], r > M/2 && M > 0],
     Simplify[(nuRRCoded /. rule) - D[nuExt, {r, 2}], r > M/2 && M > 0],
     Simplify[(alphaRCoded /. rule) - D[alExt, r], r > M/2 && M > 0],
     Simplify[(alphaRRCoded /. rule) - D[alExt, {r, 2}], r > M/2 && M > 0]}]];

Print["ALL PASS tov_isotropic_jets"];
