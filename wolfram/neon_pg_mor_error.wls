(* Pre-registered wall: 30 s.
   Identity: Petrov-Galerkin / two-sided rational Krylov exact primal-dual error identity
   and double-order (2q) Hermite moment matching for S(lam) = D(lam) + C(lam) M(lam)^-1 B(lam).
   Verified symbolically on an exact rational generic bordered system of size N=5, Nd=2, K=2,4. *)

ClearAll["Global`*"];

SeedRandom[20261125];
Ndim = 5; Nd = 2;

(* Generic rational polynomial matrices M(lam) = M0 + lam M1 + lam^2 M2, B(lam) = B0 + lam B1, C(lam) = C0 + lam C1 *)
randMat[r_, c_] := Table[RandomInteger[{-3, 3}]/RandomInteger[{1, 3}], {r}, {c}];
M0 = randMat[Ndim, Ndim] + 5 IdentityMatrix[Ndim];
M1 = randMat[Ndim, Ndim];
M2 = randMat[Ndim, Ndim];
B0 = randMat[Ndim, Nd]; B1 = randMat[Ndim, Nd];
C0 = randMat[Nd, Ndim]; C1 = randMat[Nd, Ndim];
D0 = randMat[Nd, Nd];   D2 = randMat[Nd, Nd];

M[s_] := M0 + s M1 + s^2 M2;
B[s_] := B0 + s B1;
Cmat[s_] := C0 + s C1;
Dmat[s_] := D0 + s^2 D2;
Strue[s_] := Dmat[s] + Cmat[s] . Inverse[M[s]] . B[s];

(* Part 1: Primal-dual exact quadratic error identity at an arbitrary shift sHat = 7/5,
   using an arbitrary K=2 basis V, W (non-square, non-exact). *)
s0 = 1/2;
U0 = Inverse[M[s0]] . B[s0];
Y0 = Inverse[Transpose[M[s0]]] . Transpose[Cmat[s0]];
V = U0; (* 5 x 2 *)
W = Y0; (* 5 x 2 *)

sHat = 7/5;
Mhat = Transpose[W] . M[sHat] . V;
Bhat = Transpose[W] . B[sHat];
Chat = Cmat[sHat] . V;
Shat = Dmat[sHat] + Chat . Inverse[Mhat] . Bhat;

cR = {3/2, -5/7};
cL = {2/3, 4/5};
uHat = V . (Inverse[Mhat] . Bhat . cR);
wHat = W . (Inverse[Transpose[Mhat]] . Transpose[Chat] . cL);
rU = B[sHat] . cR - M[sHat] . uHat;
rW = Transpose[Cmat[sHat]] . cL - Transpose[M[sHat]] . wHat;

lhs = cL . (Strue[sHat] - Shat) . cR;
rhs = rW . Inverse[M[sHat]] . rU;
chkErr = Simplify[lhs - rhs] === 0;

(* Part 2: Double-order Hermite matching at s0 for q=2 (V = [U(s0), U'(s0)], W = [Y(s0), Y'(s0)]):
   Strue^(k)(s0) == Shat^(k)(s0) for k = 0, 1, 2, 3 (order 2q = 4)! *)
U1 = Inverse[M[s0]] . (B1 - (M1 + 2 s0 M2) . U0);
Y1 = Inverse[Transpose[M[s0]]] . (Transpose[C1] - Transpose[M1 + 2 s0 M2] . Y0);
Vq2 = Join[U0, U1, 2]; (* 5 x 4 *)
Wq2 = Join[Y0, Y1, 2]; (* 5 x 4 *)
Shatq2[s_] := Dmat[s] + (Cmat[s] . Vq2) . Inverse[Transpose[Wq2] . M[s] . Vq2] . (Transpose[Wq2] . B[s]);

diffSer = Series[Strue[s0 + eps] - Shatq2[s0 + eps], {eps, 0, 4}];
coeffs = Table[Simplify[Map[SeriesCoefficient[#, k] &, diffSer, {2}]], {k, 0, 4}];
chkMatch03 = And @@ Table[coeffs[[k + 1]] === ConstantArray[0, {Nd, Nd}], {k, 0, 3}];
chkNonZero4 = coeffs[[5]] =!= ConstantArray[0, {Nd, Nd}];

Print["IDENTITY_PRIMAL_DUAL_EXACT: ", chkErr];
Print["IDENTITY_HERMITE_2Q_MATCH (orders 0..3 == 0): ", chkMatch03];
Print["ORDER_4_NONZERO (confirms non-triviality): ", chkNonZero4];

If[And[chkErr, chkMatch03, chkNonZero4],
  Print["PASS"]; Exit[0],
  Print["FAIL"]; Exit[1]
];
