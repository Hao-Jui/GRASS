$HistoryLength = 0;
(* Exact quasi-isotropic Kerr check of Yagi et al. (2014), Eqs. 60--65. *)
rb = 1/x + 1 + (1 - a^2) x/4;
delta = rb^2 - 2 rb + a^2;
sigma = rb^2 + a^2 u^2;
aa = (rb^2 + a^2)^2 - a^2 delta (1 - u^2);
nu = Normal@Series[Log[delta sigma/aa]/2, {x, 0, 5}];
om = Normal@Series[2 a rb/aa, {x, 0, 5}];
(* Positive exterior branch; avoid the nonanalytic Sqrt[x^-2] at x=0. *)
bb = 1-(1-a^2) x^2/4;
branchOK = TrueQ[Expand[bb^2-delta x^2] == 0];
q2 = Simplify[5 Integrate[Coefficient[nu, x, 3] LegendreP[2, u], {u, 0, 1}]];
q4 = Simplify[9 Integrate[Coefficient[nu, x, 5] LegendreP[4, u], {u, 0, 1}]];
w2 = Simplify[7/12 Integrate[(1-u^2) Coefficient[om, x, 5] D[LegendreP[3,u],u], {u,0,1}]];
b0 = Simplify[Coefficient[bb, x, 2]];
b2 = Simplify[Coefficient[Coefficient[bb, x, 4], u, 2]/4];
m2 = -(1+4 b0+3 q2)/3;
s3 = -3 (2 a+8 a b0-5 w2)/10;
m4 = 19/105-6 a^2/35+32 b0/21+8 q2/7+16 b0^2/5+24 b0 q2/7-q4-64 b2/35;
actual = Simplify[{b0,b2,q2,q4,w2,m2,s3,m4}];
expected = {-(1-a^2)/4,0,2 a^2/3,-8 a^4/35,-4 a^3/15,-a^2,-a^3,a^4};
Print["Kerr coefficients and GH moments: ", actual];
ok = branchOK && And @@ Thread[Simplify[actual-expected] == ConstantArray[0,8]];
Print["Kerr/Schwarzschild identities: ", ok];
ClearSystemCache[];
Exit[If[TrueQ[ok],0,1]];
