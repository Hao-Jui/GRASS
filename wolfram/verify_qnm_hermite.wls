$HistoryLength = 0;

(* The metric derivatives are formed in the unscaled rows. *)
metric = Expand[D[a[x] u[x] - b[x], {x, 2}] -
  (a[x] u''[x] + 2 a'[x] u'[x] + a''[x] u[x] - b''[x])];
source = FullSimplify[D[Exp[p x] f[x], {x, 2}] -
  Exp[p x] (f''[x] + 2 p f'[x] + p^2 f[x])];
projection = FullSimplify[D[Exp[-p x] m[x] y[x], {x, 2}] -
  Exp[-p x] ((m''[x] - 2 p m'[x] + p^2 m[x]) y[x] +
    2 (m'[x] - p m[x]) y'[x] + m[x] y''[x])];
pole = FullSimplify[D[1/(a + b x - p), {x, 2}] - 2 b^2/(a + b x - p)^3];

(* Each column of N - F(x) D and its first two x derivatives. *)
columns = {(f0 - f[x])/(x - t), (f0 - f[x])/(x - t)^2 + f1/(x - t),
  (f0 - f[x])/(x - t)^3 + f1/(x - t)^2 + f2/(2 (x - t))};
delta = x - t;
gap = f0 - f[x];
expected = {
  {gap/delta, -gap/delta^2 - f'[x]/delta,
    2 gap/delta^3 + 2 f'[x]/delta^2 - f''[x]/delta},
  {gap/delta^2 + f1/delta, -2 gap/delta^3 - (f1 + f'[x])/delta^2,
    6 gap/delta^4 + 2 (f1 + 2 f'[x])/delta^3 - f''[x]/delta^2},
  {gap/delta^3 + f1/delta^2 + f2/(2 delta),
    -3 gap/delta^4 - (2 f1 + f'[x])/delta^3 - f2/(2 delta^2),
    12 gap/delta^5 + 6 (f1 + f'[x])/delta^4 + (f2 - f''[x])/delta^3}};
loewner = FullSimplify[Table[D[columns[[j]], {x, d}], {j, 3}, {d, 0, 2}] - expected];
If[{metric, source, projection, pole} === {0, 0, 0, 0} && loewner === ConstantArray[0, {3, 3}],
  Print["PASS metric, phase, pole and confluent Loewner derivatives"]; Exit[0],
  Print[{metric, source, projection, pole, loewner}]; Exit[1]];
