(* Identities behind records/qnm/query_noise_design.md. One section per identity; exits 1 on any failure.
   Run: ~/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/query_noise/scalar_pair.wl *)
$HistoryLength = 0;
ok = True;
check[name_, value_] := (Print[name, ": ", value]; If[value =!= True, ok = False]);

(* 1. Confluent barycentric form of aaa_fit / hermite_matrix_value, two support nodes, three weights per node:
   N - S d = - sum_jk w_kj (S(t) - T_(k-1)[S; x_j](t))/(t - x_j)^k for every weight vector (the Loewner columns),
   so the model interpolates S, S', S'' at the support for any weights and its error is the Loewner residual / d. *)
s[t_] := Sum[c[i] t^i, {i, 0, 7}];
taylor[k_, x_, t_] := Sum[Derivative[i][s][x] (t - x)^i/i!, {i, 0, k - 1}];
den[t_] := Sum[w[k, j]/(t - x[j])^k, {k, 1, 3}, {j, 1, 2}];
num[t_] := Sum[(w[1, j]/(t - x[j]) + w[2, j]/(t - x[j])^2 + w[3, j]/(t - x[j])^3) s[x[j]] +
    (w[2, j]/(t - x[j]) + w[3, j]/(t - x[j])^2) s'[x[j]] + (w[3, j]/(t - x[j])) s''[x[j]]/2, {j, 1, 2}];
loewner[t_] := Sum[w[k, j] (s[t] - taylor[k, x[j], t])/(t - x[j])^k, {k, 1, 3}, {j, 1, 2}];
check["1a error identity", Together[num[t] - s[t] den[t] + loewner[t]] === 0];
model[t_] = Together[num[t]/den[t]];
check["1b Hermite interpolation at a support node",
  Simplify[{model[x[1]] - s[x[1]], model'[x[1]] - s'[x[1]], model''[x[1]] - s''[x[1]]}] === {0, 0, 0}];
ClearSystemCache[];

(* 2. A zero of d with rank-one numerator (a genuine pole): n-1 zeros of det N stay at the pole, one moves. *)
g = Array[gg, {3, 3}]; u = Array[uu, 3]; v = Array[vv, 3];
check["2 rank-one pole", Simplify[Det[tau g + a Outer[Times, u, v]] -
    tau^2 Det[g] (tau + a v . Inverse[g] . u)] === 0];
ClearSystemCache[];

(* 3. Scalar pair of the fitted part, N(z) = lambda N'(z) = lambda M, with an exact polynomial part P added
   (pencil N + d P, slope M + d' P): the n zeros are tau = -lambda/(1 + theta_i), theta_i = eig(d' M^-1 P);
   without P they are the n-fold zero tau = -lambda. *)
mm = Array[m3, {2, 2}]; pp = Array[p3, {2, 2}];
theta = Eigenvalues[d1 Inverse[mm] . pp];
check["3 zeros with the exact part", Simplify[
    (Det[lambda mm + tau (mm + d1 pp)] /. tau -> -lambda/(1 + #)) & /@ theta] === {0, 0}];
check["3b n-fold zero without it", Factor[Det[lambda mm + tau mm]] === Factor[(lambda + tau)^2 Det[mm]]];
ClearSystemCache[];

(* 4. The pair test: T = M^-1 N(z), lam = tr T/n, spread = |T - lam I|_F. Schur: sum |mu_i - lam|^2 <= spread^2,
   so spread < |lam| leaves no eigenvalue at zero; a rank-r T (r < n) has spread >= sqrt(n - r) |lam|. *)
SeedRandom[20261128];
schur = Table[Module[{n = RandomInteger[{2, 9}], t, lam}, t = RandomComplex[{-1 - I, 1 + I}, {n, n}];
    lam = Tr[t]/n; Total[Abs[Eigenvalues[t] - lam]^2] <= Norm[t - lam IdentityMatrix[n], "Frobenius"]^2 (1 + 10^-12)],
   {200}];
check["4a Schur bound, 200 random matrices", And @@ schur];
low = Table[Module[{n = RandomInteger[{2, 9}], r, t, lam}, r = RandomInteger[{1, n - 1}];
    t = RandomComplex[{-1 - I, 1 + I}, {n, r}] . RandomComplex[{-1 - I, 1 + I}, {r, n}]; lam = Tr[t]/n;
    Norm[t - lam IdentityMatrix[n], "Frobenius"] >= Sqrt[n - r] Abs[lam] (1 - 10^-12)], {200}];
check["4b rank-deficient numerators fail the pair test, 200 random", And @@ low];
Print[If[ok, "ALL PASS", "FAILURE"]];
Exit[If[ok, 0, 1]];
