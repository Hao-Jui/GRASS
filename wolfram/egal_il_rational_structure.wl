(* IL closure: rational structure of the rest-space inverse Q(s) and of the metric response at a node pole.
   Research check 2026-11-21 (records/qnm/il_algorithm_research.md). Wall: 60 s. *)
$HistoryLength = 0;
report[name_, ok_] := Print[name, ": ", If[TrueQ[ok], "PASS", "FAIL"]];

(* Section 1: Q(s) = (s I + i K)^-1 on the rest space, K v = k x v, kappa^2 = k.k
   (potential_closure_mod.f90:95-101 with rotation_vector = vorticity/2). *)
k = {k1, k2, k3}; kap2 = k . k;
K = {{0, -k3, k2}, {k3, 0, -k1}, {-k2, k1, 0}};
id = IdentityMatrix[3];
num[s_] := s^2 id - I s K - Outer[Times, k, k];
det[s_] := s (s^2 - kap2);
report["1a inverse closed form", Simplify[(s id + I K) . num[s] - det[s] id] == ConstantArray[0, {3, 3}]];
report["1b determinant", Simplify[Det[s id + I K] - det[s]] === 0];
ClearSystemCache[];

(* Section 2: partial fractions Q = P0/s + Pp/(s - kappa) + Pm/(s + kappa), rank-one orthogonal projectors. *)
rule = {k1 -> kap Sin[th] Cos[ph], k2 -> kap Sin[th] Sin[ph], k3 -> kap Cos[th]};
kk = k /. rule; Kk = K /. rule;
P0 = Outer[Times, kk, kk]/kap^2;
Pp = (id - P0 - I Kk/kap)/2; Pm = (id - P0 + I Kk/kap)/2;
Qs = (num[s] /. rule)/(s (s^2 - kap^2));
zero = ConstantArray[0, {3, 3}];
report["2a partial fractions", Simplify[Qs - (P0/s + Pp/(s - kap) + Pm/(s + kap))] == zero];
report["2b idempotent", Simplify[{P0 . P0 - P0, Pp . Pp - Pp, Pm . Pm - Pm}] == {zero, zero, zero}];
report["2c orthogonal", Simplify[{P0 . Pp, P0 . Pm, Pp . Pm}] == {zero, zero, zero}];
report["2d complete", Simplify[P0 + Pp + Pm - id] == zero];
report["2e rank one", MatrixRank[P0 /. {kap -> 1.3, th -> 0.7, ph -> 0.4}] == 1 &&
  MatrixRank[Pp /. {kap -> 1.3, th -> 0.7, ph -> 0.4}] == 1 && MatrixRank[Pm /. {kap -> 1.3, th -> 0.7, ph -> 0.4}] == 1];
ClearSystemCache[];

(* Section 3: a numerator linear in lambda over a node pole reduces to constant + residue:
   (w0 + l w1)/(al (l - lk)) = w1/al + (w0 + lk w1)/(al (l - lk)); quadratic numerator likewise. *)
report["3a linear numerator", Simplify[(w0 + l w1)/(al (l - lk)) - (w1/al + (w0 + lk w1)/(al (l - lk)))] === 0];
report["3b quadratic numerator", Simplify[(w0 + l w1 + l^2 w2)/(al (l - lk)) -
  ((w1 + w2 (l + lk))/al + (w0 + lk w1 + lk^2 w2)/(al (l - lk)))] === 0];

(* Section 4: metric response at a rank-one node pole. (Ar + a b^T/eps) u = Br + a beta/eps has
   u = Ar^-1 Br + Ar^-1 a (beta - b.Ar^-1 Br)/(eps + g), g = b.Ar^-1 a: the pole of u sits at eps = -g, not at 0. *)
Ar = Array[ar, {3, 3}]; av = Array[aa, 3]; bv = Array[bb, 3]; Br = Array[br, 3];
g = bv . Inverse[Ar] . av;
uClosed = Inverse[Ar] . Br + Inverse[Ar] . av (beta - bv . Inverse[Ar] . Br)/(eps + g);
uDirect = Inverse[Ar + Outer[Times, av, bv]/eps] . (Br + av beta/eps);
report["4 shifted pole of the metric response", Simplify[uDirect - uClosed] == {0, 0, 0}];
Print["DONE"];
