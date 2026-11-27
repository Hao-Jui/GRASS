(* Wall: 50 s including startup. Endpoint evaluation norm for x^beta (1-x)^alpha. *)
$HistoryLength = 0;

(* Ratio K_n/K_(n-1), and the nth term divided by K_(n-1), from Gamma[z+1]=z Gamma[z]. *)
ratio = (n + beta + 1) (n + alpha + beta + 1)/(n (n + alpha));
term = (beta + 1) (2 n + alpha + beta + 1)/(n (n + alpha));
telescopes = Together[ratio - 1 - term] === 0;
gaps = Flatten[Table[
  actual = Total[Table[
    (2 j + a + b + 1) Gamma[j + 1] Gamma[j + a + b + 1] JacobiP[j, a, b, -1]^2/
      (Gamma[j + a + 1] Gamma[j + b + 1]), {j, 0, degree}]];
  closed = Gamma[degree + b + 2] Gamma[degree + a + b + 2]/
    (Gamma[degree + 1] Gamma[degree + a + 1] (b + 1) Gamma[b + 1]^2);
  FullSimplify[actual - closed], {a, {0, 1, 7/3}}, {b, {1/2, 3/2, 9/2}}, {degree, {0, 1, 5, 12}}]];
Print["ENDPOINT_CHRISTOFFEL ", telescopes, " ", Count[gaps, 0], "/", Length[gaps]];
If[telescopes && AllTrue[gaps, PossibleZeroQ], Print["PASS endpoint_christoffel"]; Exit[0], Exit[1]];
