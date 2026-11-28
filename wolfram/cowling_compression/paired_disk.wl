(* The dispatcher runs this check with run_all.sh. *)
$HistoryLength = 0;
failures = 0;
check[name_, statement_] := If[TrueQ[statement],
  Print["PASS ", name], Print["FAIL ", name]; failures++];

map[x_] := (x - a)/(1 - a x);
check["Möbius product", Together[
  1/(1 - s v) - (1 - a^2)/((1 - a s) (1 - a v) (1 - map[s] map[v]))
] === 0];
check["unit-circle pole map", Together[map[v] map[1/v] - 1] === 0];
check["paired geometric denominator", Together[
  1/(1 - v q) - (1 + v q)/(1 - v^2 q^2)
] === 0];
check["Cauchy to disk", Together[
  2 q/(1 - q^2) (1/(1 - v q) + 1/(1 - q/v) - 1) -
    1/((q + 1/q)/2 - (v + 1/v)/2)
] === 0];
check["finite geometric remainder", Together[
  (1 - r tail)/(1 - r) - (1 - tail)/(1 - r) - tail
] === 0];
check["angular monotonicity", Together[
  D[(t^2 - 2 a t c + a^2)/(1 - 2 a t c + a^2 t^2), c] +
  2 a t (1 - a^2) (1 - t^2)/(1 - 2 a t c + a^2 t^2)^2
] === 0];

ClearSystemCache[];
diskBound[name_, extent_, cap_, centre_, rate_] := Module[
  {angle, numerator, denominator, polynomial},
  angle = 8 extent^2 t/(1 + t)^2 - 1;
  numerator = t^2 - 2 centre t angle + centre^2;
  denominator = 1 - 2 centre t angle + centre^2 t^2;
  polynomial = Expand[Cancel[(1 + t)^2 (numerator - rate^2 denominator)]];
  check[name <> " squared radius cap", (1 + cap)^2 < 4 extent^2 cap];
  check[name <> " disk factor", Reduce[0 <= t <= cap && polynomial > 0, t, Reals] === False];
];
diskBound["rotating", 105204/100000, 5261/10000, 264/1000, 305/1000];
diskBound["MPA1", 101419/100000, 7144/10000, 402/1000, 439/1000];

ClearSystemCache[];
y = w - centre;
g = 1/Sqrt[y^2 - half^2];
q = half/(y + 1/g);
conditions = Element[{w, centre, half}, Reals] && half > 0 && w > centre + half;
zero[expression_] := FullSimplify[expression, Assumptions -> conditions] === 0;
check["prefactor first derivative", zero[D[g, w] + y g^3]];
check["prefactor second derivative", zero[D[g, {w, 2}] + g^3 - 3 y^2 g^5]];
check["disk coordinate first derivative", zero[D[q, w] + q g]];
check["disk coordinate second derivative", zero[D[q, {w, 2}] - q (g^2 - D[g, w])]];
Clear[q, g, y];
s = q[w]^2;
b = 1/(1 - a s);
check["Möbius first derivative", Together[D[map[s], w] - (1 - a^2) b^2 D[s, w]] === 0];
check["Möbius second derivative", Together[D[map[s], {w, 2}] -
  (1 - a^2) (b^2 D[s, {w, 2}] + 2 a b^3 D[s, w]^2)] === 0];
Print[failures, " failed"];
Exit[If[failures == 0, 0, 1]];
