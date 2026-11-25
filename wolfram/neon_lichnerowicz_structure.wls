(* Pre-registered wall: 60 s.
   Identity: For a general stationary axisymmetric circular metric
   ds^2 = (-e^(gamma+rho) + w^2 r^2 sin^2(th) e^(gamma-rho)) dt^2
          - 2 w r^2 sin^2(th) e^(gamma-rho) dt dphi
          + r^2 sin^2(th) e^(gamma-rho) dphi^2
          + e^(2 alpha) (dr^2 + r^2 dth^2)
   and outgoing carrier chi(r) = f(r) Exp[-lam phi(r)], the Lorenz-reduced
   linearized Ricci operator E_ab[h] = dR_ab - grad_(a C_b) divided by chi
   acting on h_ab = chi * Sum_k u_k(r,th) B_{k,ab}(r,th) has:
     (1) d_rr coefficient = -1/2 g^{rr} I_10 (independent of lam),
     (2) d_{r,th} coefficient = 0 identically,
     (3) d_{th,th} coefficient = -1/2 g^{th,th} I_10 (independent of lam),
     (4) d_th coefficient independent of lam,
     (5) d/dlam (d_r coefficient) = +g^{rr} phi'(r) I_10 (scalar * I_10),
     (6) 1/2 d^2/dlam^2 (u coefficient) = -1/2 (g^{tt} + g^{rr} phi'(r)^2) I_10.
   Verified at a generic symbolic/rational background point (exact rational arithmetic). *)

ClearAll["Global`*"];

(* Exact rational values for metric potentials and all derivatives up to 2nd order
   at a generic point (r, th) so no accidental cancellation can occur. *)
r0 = 7/3; mu0 = 3/5; sn0 = 4/5; (* sin(th)=4/5, cos(th)=3/5 *)
{f1, f2, f3, w0} = {11/10, 13/7, 17/11, 2/9};
{df1r, df1t} = {3/13, -5/17};
{df2r, df2t} = {7/19, 11/23};
{df3r, df3t} = {-2/11, 3/29};
{dwr, dwt}   = {5/31, -7/37};
{d2f1rr, d2f1rt, d2f1tt} = {1/7, -2/9, 3/11};
{d2f2rr, d2f2rt, d2f2tt} = {-4/13, 5/17, -6/19};
{d2f3rr, d2f3rt, d2f3tt} = {7/23, -8/29, 9/31};
{d2wrr, d2wrt, d2wtt}    = {-1/11, 2/13, -3/17};

(* Metric and 1st/2nd coordinate derivatives in (t, r, th, phi) = (1, 2, 3, 4) *)
(* Use symbolic functions of (r, th) and substitute exact rationals after differentiation *)
gSym = {
  {-F1[r, th] + W[r, th]^2 F2[r, th], 0, 0, -W[r, th] F2[r, th]},
  {0, F3[r, th], 0, 0},
  {0, 0, r^2 F3[r, th], 0},
  {-W[r, th] F2[r, th], 0, 0, F2[r, th]}
};

subs = {
  Derivative[2, 0][F1][r, th] -> d2f1rr, Derivative[1, 1][F1][r, th] -> d2f1rt, Derivative[0, 2][F1][r, th] -> d2f1tt,
  Derivative[2, 0][F2][r, th] -> d2f2rr, Derivative[1, 1][F2][r, th] -> d2f2rt, Derivative[0, 2][F2][r, th] -> d2f2tt,
  Derivative[2, 0][F3][r, th] -> d2f3rr, Derivative[1, 1][F3][r, th] -> d2f3rt, Derivative[0, 2][F3][r, th] -> d2f3tt,
  Derivative[2, 0][W][r, th]  -> d2wrr,  Derivative[1, 1][W][r, th]  -> d2wrt,  Derivative[0, 2][W][r, th]  -> d2wtt,
  Derivative[1, 0][F1][r, th] -> df1r,   Derivative[0, 1][F1][r, th] -> df1t,
  Derivative[1, 0][F2][r, th] -> df2r,   Derivative[0, 1][F2][r, th] -> df2t,
  Derivative[1, 0][F3][r, th] -> df3r,   Derivative[0, 1][F3][r, th] -> df3t,
  Derivative[1, 0][W][r, th]  -> dwr,    Derivative[0, 1][W][r, th]  -> dwt,
  F1[r, th] -> f1, F2[r, th] -> f2, F3[r, th] -> f3, W[r, th] -> w0,
  Sin[th] -> sn0, Cos[th] -> mu0, r -> r0
};

coords = {t, r, th, phi};
gVal = gSym /. subs;
giSym = Simplify[Inverse[gSym]];
giVal = giSym /. subs;

dgVal = Table[D[gSym, coords[[c]]] /. subs, {a, 4}, {b, 4}, {c, 4}];
(* Note: Table index order: dgVal[[a,b,c]] = d_c g_ab *)
dgVal = Transpose[Table[D[gSym, coords[[c]]] /. subs, {c, 4}], {3, 1, 2}];
dgiVal = Transpose[Table[D[giSym, coords[[c]]] /. subs, {c, 4}], {3, 1, 2}];
ddgVal = Transpose[Table[D[gSym, coords[[c]], coords[[d]]] /. subs, {c, 4}, {d, 4}], {3, 4, 1, 2}];

Gam = Table[
  Sum[1/2 giVal[[a, d]] (dgVal[[d, c, b]] + dgVal[[d, b, c]] - dgVal[[b, c, d]]), {d, 4}],
  {a, 4}, {b, 4}, {c, 4}
];

(* Evaluate Lorenz-reduced metric rows for a symbolic perturbation h_ab(r,th) exp(lam t + I m phi) *)
evalRows[hMat_, dhArr_, ddhArr_] := Module[
  {dgi, ddgi, dGam, ddGam, tr, dtr, Cvec, dC, gradC, dRic},
  dgi = -giVal . hMat . giVal;
  ddgi = Table[
    -dgiVal[[All, All, k]] . hMat . giVal
    - giVal . dhArr[[All, All, k]] . giVal
    - giVal . hMat . dgiVal[[All, All, k]],
    {k, 4}
  ];
  ddgi = Transpose[ddgi, {3, 1, 2}];
  dGam = Table[
    Sum[1/2 (giVal[[a, d]] (dhArr[[d, c, b]] + dhArr[[d, b, c]] - dhArr[[b, c, d]])
      + dgi[[a, d]] (dgVal[[d, c, b]] + dgVal[[d, b, c]] - dgVal[[b, c, d]])), {d, 4}],
    {a, 4}, {b, 4}, {c, 4}
  ];
  ddGam = Table[
    Sum[1/2 (
        dgiVal[[a, d, k]] (dhArr[[d, c, b]] + dhArr[[d, b, c]] - dhArr[[b, c, d]])
      + giVal[[a, d]] (ddhArr[[d, c, b, k]] + ddhArr[[d, b, c, k]] - ddhArr[[b, c, d, k]])
      + ddgi[[a, d, k]] (dgVal[[d, c, b]] + dgVal[[d, b, c]] - dgVal[[b, c, d]])
      + dgi[[a, d]] (ddgVal[[d, c, b, k]] + ddgVal[[d, b, c, k]] - ddgVal[[b, c, d, k]])
    ), {d, 4}],
    {a, 4}, {b, 4}, {c, 4}, {k, 4}
  ];
  dRic = Table[
    Sum[ddGam[[c, a, b, c]] - ddGam[[c, a, c, b]]
      + Sum[dGam[[c, c, d]] Gam[[d, a, b]] + Gam[[c, c, d]] dGam[[d, a, b]]
          - dGam[[c, b, d]] Gam[[d, a, c]] - Gam[[c, b, d]] dGam[[d, a, c]], {d, 4}], {c, 4}],
    {a, 4}, {b, 4}
  ];
  tr = Table[Sum[giVal[[p, q]] dGam[[c, p, q]], {p, 4}, {q, 4}], {c, 4}];
  dtr = Table[Sum[dgiVal[[p, q, k]] dGam[[c, p, q]] + giVal[[p, q]] ddGam[[c, p, q, k]], {p, 4}, {q, 4}], {c, 4}, {k, 4}];
  Cvec = gVal . tr;
  dC = Table[(dgVal[[All, All, k]] . tr + gVal . dtr[[All, k]]), {k, 4}];
  dC = Transpose[dC];
  gradC = Table[1/2 (dC[[b, a]] + dC[[a, b]]) - Sum[Gam[[c, a, b]] Cvec[[c]], {c, 4}], {a, 4}, {b, 4}];
  dRic - gradC
];

(* Flat cylindrical helicity basis B_k(r,th) matching qnm_tensor_grid_mod.f90:66-134 *)
Jcyl = {
  {1, 0, 0, 0},
  {0, Sin[th], 0, Cos[th]},
  {0, r Cos[th], 0, -r Sin[th]},
  {0, 0, 1, 0}
};
rhoCyl = r Sin[th];
Bflat = Table[ConstantArray[0, {4, 4}], {10}];
Bflat[[1, 1, 1]] = 1;
Bflat[[2, 1, 4]] = 1; Bflat[[2, 4, 1]] = 1;
Bflat[[3, 4, 4]] = 1;
Bflat[[4, 2, 2]] = 2; Bflat[[4, 3, 3]] = 2 rhoCyl^2;
Bflat[[5, 1, 2]] = 1; Bflat[[5, 2, 1]] = 1; Bflat[[5, 1, 3]] = I rhoCyl; Bflat[[5, 3, 1]] = I rhoCyl;
Bflat[[6, 1, 2]] = 1; Bflat[[6, 2, 1]] = 1; Bflat[[6, 1, 3]] = -I rhoCyl; Bflat[[6, 3, 1]] = -I rhoCyl;
Bflat[[7, 4, 2]] = 1; Bflat[[7, 2, 4]] = 1; Bflat[[7, 4, 3]] = I rhoCyl; Bflat[[7, 3, 4]] = I rhoCyl;
Bflat[[8, 4, 2]] = 1; Bflat[[8, 2, 4]] = 1; Bflat[[8, 4, 3]] = -I rhoCyl; Bflat[[8, 3, 4]] = -I rhoCyl;
Bflat[[9, 2, 2]] = 1; Bflat[[9, 3, 3]] = -rhoCyl^2; Bflat[[9, 2, 3]] = I rhoCyl; Bflat[[9, 3, 2]] = I rhoCyl;
Bflat[[10, 2, 2]] = 1; Bflat[[10, 3, 3]] = -rhoCyl^2; Bflat[[10, 2, 3]] = -I rhoCyl; Bflat[[10, 3, 2]] = -I rhoCyl;

frameSym = Table[Simplify[Jcyl . Bflat[[k]] . Transpose[Jcyl]], {k, 10}];

(* Inverse helicity map *)
Jinv = {
  {1, 0, 0, 0},
  {0, sn0, mu0/r0, 0},
  {0, 0, 0, 1},
  {0, mu0, -sn0/r0, 0}
};
rho0 = r0 sn0;
helComp[T_] := Module[{c = Jinv . T . Transpose[Jinv]},
  {
    c[[1, 1]], c[[1, 4]], c[[4, 4]], 1/4 (c[[2, 2]] + c[[3, 3]]/rho0^2),
    1/2 (c[[1, 2]] - I c[[1, 3]]/rho0), 1/2 (c[[1, 2]] + I c[[1, 3]]/rho0),
    1/2 (c[[4, 2]] - I c[[4, 3]]/rho0), 1/2 (c[[4, 2]] + I c[[4, 3]]/rho0),
    1/4 (c[[2, 2]] - c[[3, 3]]/rho0^2 - 2 I c[[2, 3]]/rho0),
    1/4 (c[[2, 2]] - c[[3, 3]]/rho0^2 + 2 I c[[2, 3]]/rho0)
  }
];

(* Outgoing carrier chi = exp(L(r)), L'(r) = a0 - lam*p1, L''(r) = b0 - lam*p2 *)
mMode = 2;
a0 = -3/11; p1 = 13/9; b0 = 5/19; p2 = -7/13;
ls = a0 - lam p1;
lsd = b0 - lam p2;
(* Unit jets of chi*u / chi for jet t = 1..6: (u, u_r, u_th, u_rr, u_rth, u_thth) *)
Tmat = {
  {1, 0, 0, 0, 0, 0},
  {ls, 1, 0, 0, 0, 0},
  {0, 0, 1, 0, 0, 0},
  {ls^2 + lsd, 2 ls, 0, 1, 0, 0},
  {0, 0, ls, 0, 1, 0},
  {0, 0, 0, 0, 0, 1}
};

(* Build the 6 block matrices M_t(lam) of size 10x10 *)
Mblocks = Table[ConstantArray[0, {10, 10}], {6}];
Do[
  F0 = TrigExpand[frameSym[[k]]] /. subs;
  Fr = TrigExpand[D[frameSym[[k]], r]] /. subs;
  Ft = TrigExpand[D[frameSym[[k]], th]] /. subs;
  Frr = TrigExpand[D[frameSym[[k]], r, r]] /. subs;
  Frt = TrigExpand[D[frameSym[[k]], r, th]] /. subs;
  Ftt = TrigExpand[D[frameSym[[k]], th, th]] /. subs;
  Do[
    {s1, s2, s3, s4, s5, s6} = Tmat[[All, jt]];
    hM  = s1 F0;
    hMr = s2 F0 + s1 Fr;
    hMt = s3 F0 + s1 Ft;
    hMrr = s4 F0 + 2 s2 Fr + s1 Frr;
    hMrt = s5 F0 + s2 Ft + s3 Fr + s1 Frt;
    hMtt = s6 F0 + 2 s3 Ft + s1 Ftt;
    dhA = ConstantArray[0, {4, 4, 4}];
    dhA[[All, All, 1]] = lam hM;
    dhA[[All, All, 2]] = hMr;
    dhA[[All, All, 3]] = hMt;
    dhA[[All, All, 4]] = I mMode hM;
    ddhA = ConstantArray[0, {4, 4, 4, 4}];
    ddhA[[All, All, 2, 2]] = hMrr;
    ddhA[[All, All, 2, 3]] = hMrt; ddhA[[All, All, 3, 2]] = hMrt;
    ddhA[[All, All, 3, 3]] = hMtt;
    Do[ddhA[[All, All, c, 1]] = lam dhA[[All, All, c]]; ddhA[[All, All, 1, c]] = lam dhA[[All, All, c]], {c, 4}];
    Do[ddhA[[All, All, c, 4]] = I mMode dhA[[All, All, c]]; ddhA[[All, All, 4, c]] = I mMode dhA[[All, All, c]], {c, 2, 4}];
    res = evalRows[hM, dhA, ddhA];
    Mblocks[[jt, All, k]] = Expand[helComp[res]];
  , {jt, 6}];
, {k, 10}];

I10 = IdentityMatrix[10];
chk1 = Simplify[Mblocks[[4]] - (-1/2 giVal[[2, 2]] I10)] === ConstantArray[0, {10, 10}];
chk2 = Simplify[Mblocks[[5]]] === ConstantArray[0, {10, 10}];
chk3 = Simplify[Mblocks[[6]] - (-1/2 giVal[[3, 3]] I10)] === ConstantArray[0, {10, 10}];
chk4 = Simplify[D[Mblocks[[3]], lam]] === ConstantArray[0, {10, 10}];
chk5 = Simplify[D[Mblocks[[2]], lam] - (giVal[[2, 2]] p1 I10)] === ConstantArray[0, {10, 10}];
chk6 = Simplify[1/2 D[Mblocks[[1]], {lam, 2}] - (-1/2 (giVal[[1, 1]] + giVal[[2, 2]] p1^2) I10)] === ConstantArray[0, {10, 10}];
chkDeg = Simplify[D[Mblocks, {lam, 3}]] === ConstantArray[0, {6, 10, 10}];

(* Check nonzero counts in A0(t=1,2,3) and A1(t=1) *)
A1t1 = Simplify[Coefficient[Mblocks[[1]], lam, 1]];
A0t1 = Simplify[Coefficient[Mblocks[[1]], lam, 0]];
A0t2 = Simplify[Coefficient[Mblocks[[2]], lam, 0]];
A0t3 = Simplify[Mblocks[[3]]];
nnz[mat_] := Count[Flatten[mat], x_ /; x =!= 0];

Print["IDENTITY_1 (t=4 d_rr == -1/2 g^rr I10): ", chk1];
Print["IDENTITY_2 (t=5 d_rth == 0): ", chk2];
Print["IDENTITY_3 (t=6 d_thth == -1/2 g^thth I10): ", chk3];
Print["IDENTITY_4 (d/dlam t=3 d_th == 0): ", chk4];
Print["IDENTITY_5 (d/dlam t=2 d_r == +g^rr phi' I10): ", chk5];
Print["IDENTITY_6 (1/2 d^2/dlam^2 t=1 u == -1/2(g^tt + g^rr phi'^2) I10): ", chk6];
Print["IDENTITY_DEG (degree <= 2 in lam): ", chkDeg];
Print["NNZ out of 100: A0(t=1)=", nnz[A0t1], " A0(t=2)=", nnz[A0t2], " A0(t=3)=", nnz[A0t3], " A1(t=1)=", nnz[A1t1]];

If[And[chk1, chk2, chk3, chk4, chk5, chk6, chkDeg],
  Print["PASS"]; Exit[0],
  Print["FAIL"]; Exit[1]
];
