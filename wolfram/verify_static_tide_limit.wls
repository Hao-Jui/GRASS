(* Static (Omega=0) l=2 limit of the neutral-mode metric gauge
   (stationary_metric_mod.f90:191-216: h_tt=+2h g_tt, h_ij=-2h g_ij, tt equation
   retained) against the exact static even-parity problem (Hinderer 2008). *)
$HistoryLength = 0;
coords = {t, r, th, ph};
Y = If[TrueQ[SixFieldAudit`exportRW],Sin[th]^2 Exp[2 I ph],(3 Cos[th]^2 - 1)/2];
gB = DiagonalMatrix[{-Exp[nu[r]], 1/(1 - 2 m[r]/r), r^2, r^2 Sin[th]^2}];
hP = DiagonalMatrix[{Exp[nu[r]] H0[r] Y, H2[r] Y/(1 - 2 m[r]/r), r^2 K[r] Y,
    r^2 Sin[th]^2 K[r] Y}];
gF = gB + eps hP;
lin[x_] := Normal[Series[x, {eps, 0, 1}]];
gi = lin[1/Diagonal[gF]];
gam = Table[lin[gi[[a]]/2 (D[gF[[a, b]], coords[[c]]] + D[gF[[a, c]], coords[[b]]] -
      D[gF[[b, c]], coords[[a]]])], {a, 4}, {b, 4}, {c, 4}];
ric = Table[lin[Sum[D[gam[[a, b, c]], coords[[a]]] - D[gam[[a, a, b]], coords[[c]]] +
      Sum[gam[[a, a, d]] gam[[d, b, c]] - gam[[a, c, d]] gam[[d, a, b]], {d, 4}],
     {a, 4}]], {b, 4}, {c, 4}];
dP = (e[r] + p[r]) H0[r]/2;
eF = e[r] + eps Y dP/cs2[r]; pF = p[r] + eps Y dP;
uLow = {-Sqrt[-gF[[1, 1]]], 0, 0, 0};
src = lin[8 Pi ((eF + pF) Outer[Times, uLow, uLow] + (eF - pF)/2 gF)];
nuP = 2 (m[r] + 4 Pi r^3 p[r])/(r (r - 2 m[r]));
first = {m'[r] -> 4 Pi r^2 e[r], p'[r] -> -(e[r] + p[r]) nuP/2,
   e'[r] -> -(e[r] + p[r]) nuP/(2 cs2[r])};
bg = Join[{nu''[r] -> (D[nuP, r] /. first), nu'[r] -> nuP,
    m''[r] -> (D[4 Pi r^2 e[r], r] /. first)}, first];
eqs = (ric - src) /. bg;
If[Simplify[eqs /. eps -> 0, Exp[nu[r]] > 0] =!= ConstantArray[0, {4, 4}],
  Print["BACKGROUND=FAIL"]; Exit[1]];
Print["BACKGROUND=PASS"];
e1 = Simplify[Coefficient[eqs, eps, 1], Exp[nu[r]] > 0];
eqTT = Simplify[e1[[1, 1]]/Y];
eqRR = Simplify[e1[[2, 2]]/Y];
eqRTh = Simplify[e1[[2, 3]]/D[Y, th]];
eqAng = Simplify[e1[[3, 3]] - e1[[4, 4]]/Sin[th]^2];

(* Reuse the independent areal-coordinate operator for the six-field W7
   pullback check. The usual derivation and numerical checks are unchanged. *)
If[TrueQ[SixFieldAudit`exportRW],
  Put[<|"coordinates"->coords,"harmonic"->Y,"background"->gB,
    "tensor"->hP,"equations"->e1,"background_rules"->bg|>,
    FileNameJoin[{DirectoryName[$InputFileName],"stage","six_field_rw_areal.wl"}]];
  Print["SIX_FIELD_RW_REFERENCE=PASS staged independent areal operator"];Exit[0]];

(* Exact problem: reproduce Hinderer's master equation. *)
same = {H0 -> H, H2 -> H};
kP = K'[r] /. First[Solve[(eqRTh /. same) == 0, K'[r]]];
kPP = D[kP, r] /. bg;
sol = First[Solve[{(eqTT /. same /. {K''[r] -> kPP, K'[r] -> kP}) == 0,
     (eqRR /. same /. {K''[r] -> kPP, K'[r] -> kP}) == 0}, {K[r], H''[r]}]];
elam = 1/(1 - 2 m[r]/r);
hinderer = -H'[r] (2/r + elam (2 m[r]/r^2 + 4 Pi r (p[r] - e[r]))) -
   H[r] (-6 elam/r^2 + 4 Pi elam (5 e[r] + 9 p[r] + (e[r] + p[r])/cs2[r]) - nuP^2);
exact = Simplify[H''[r] /. sol];
If[Simplify[eqAng /. same] =!= 0 || Simplify[kP - H'[r] - H[r] nuP] =!= 0 ||
   Simplify[exact - hinderer] =!= 0,
  Print["HINDERER_MASTER=FAIL"]; Print[Simplify[exact - hinderer]]; Exit[1]];
Print["HINDERER_MASTER=PASS  (H0=H2, K'=H'+H nu', master ODE)"];

(* Code gauge: one scalar, K=H0=H2=H; only the tt equation is solved. *)
code = {H0 -> H, H2 -> H, K -> H};
trunc = Simplify[H''[r] /. First[Solve[(eqTT /. code) == 0, H''[r]]]];
Print["TRUNCATED_MINUS_EXACT_Hpp=", InputForm[Simplify[trunc - exact]]];
Print["OMITTED_r_theta=", InputForm[Simplify[eqRTh /. code]]];
Print["OMITTED_rr=", InputForm[Simplify[(eqRR /. code) /. H''[r] -> trunc]]];
ClearSystemCache[];

(* k2 from the two exterior solutions r^2(1+..) and r^-3(1+..), units M=1. *)
nTerms = 14;
exteriorK2[rhs_, y_, compactness_] := Module[{vac, aC, bC, hd, hg, res, cl, sb, sa, r0 = 200,
    big = 1/compactness, lop, fd, fg, kappa, bvars, avars},
  vac = rhs /. {e[r] -> 0, p[r] -> 0, m[r] -> 1};
  aC = Simplify[Coefficient[vac, H'[r]]]; bC = Simplify[Coefficient[vac, H[r]]];
  lop[f_] := D[f, {r, 2}] - aC D[f, r] - bC f;
  bvars = Array[bb, nTerms]; avars = Join[Array[aa, 4], {logc}, Array[aa, nTerms - 5, 6]];
  hd = r^-3 (1 + Sum[bb[k] r^-k, {k, nTerms}]);
  cl = CoefficientList[Normal[Series[lop[hd] /. r -> 1/u, {u, 0, nTerms + 5}]], u];
  If[Simplify[cl[[6]]] =!= 0, Print["INDICIAL_DECAYING=FAIL"]; Exit[1]];
  sb = First[Solve[Thread[cl[[7 ;; nTerms + 6]] == 0], bvars]];
  hd = hd /. sb;
  hg = r^2 (1 + Sum[If[k == 5, 0, aa[k]] r^-k, {k, nTerms}]);
  res = lop[hg] + logc (2 D[hd, r]/r - hd/r^2 - aC hd/r);
  cl = CoefficientList[Normal[Series[res /. r -> 1/u, {u, 0, nTerms}]], u];
  If[Simplify[cl[[1]]] =!= 0, Print["INDICIAL_GROWING=FAIL"]; Exit[1]];
  sa = First[Solve[Thread[cl[[2 ;; nTerms + 1]] == 0], avars]];
  hg = (hg + logc Log[r] hd) /. sa;
  {fd, fg} = Table[NDSolveValue[{f''[x] == (aC f'[x] + bC f[x] /. r -> x),
      f[r0] == (s /. r -> r0), f'[r0] == (D[s, r] /. r -> r0)}, f, {x, big, r0},
     WorkingPrecision -> 40, PrecisionGoal -> 18, AccuracyGoal -> 30, MaxSteps -> Infinity],
    {s, {hd, hg}}];
  kappa = -(big fg'[big] - y fg[big])/(big fd'[big] - y fd[big]);
  {kappa/(2 big^5), (logc /. sa) compactness^5/2}];
closedK2[y_, c_] := 8 c^5/5 (1 - 2 c)^2 (2 + 2 c (y - 1) - y)/
   (2 c (6 - 3 y + 3 c (5 y - 8)) + 4 c^3 (13 - 11 y + c (3 y - 2) + 2 c^2 (1 + y)) +
     3 (1 - 2 c)^2 (2 - y + 2 c (y - 1)) Log[1 - 2 c]);

(* n=1 polytrope p=rho^2, e=rho+p (K=1). *)
toStar[q_] := Simplify[q /. {p[r] -> rho^2, e[r] -> rho + rho^2,
     cs2[r] -> 2 rho/(1 + 2 rho)}] /. {H'[r] -> hh'[x], H[r] -> hh[x], m[r] -> mf[x],
    rho -> rf[x], r -> x};
star[rhs_, rhoc_] := Module[{x0 = 10^-8, s, xs},
  s = NDSolve[{mf'[x] == 4 Pi x^2 (rf[x] + rf[x]^2),
     rf'[x] == (-(1 + 2 rf[x]) nuP/4 /. {p[r] -> rf[x]^2, m[r] -> mf[x], r -> x}),
     hh''[x] == toStar[rhs], mf[x0] == 4 Pi x0^3 (rhoc + rhoc^2)/3,
     rf[x0] == rhoc, hh[x0] == x0^2, hh'[x0] == 2 x0,
     WhenEvent[rf[x] == 0, "StopIntegration"]}, {mf, rf, hh}, {x, x0, 100},
    WorkingPrecision -> 30, PrecisionGoal -> 14, AccuracyGoal -> 40, MaxSteps -> Infinity];
  xs = (rf /. First[s])["Domain"][[1, 2]];
  {(mf[xs] /. First[s])/xs, xs (hh'[xs] /. First[s])/(hh[xs] /. First[s])}];
Print["rhoc  C  y_exact  y_code  k2_closed  k2_exact  k2_code  code/exact-1  log_ambiguity"];
worst = 0;
Do[
  {cE, yE} = star[exact, rc]; {cT, yT} = star[trunc, rc];
  {kE, lE} = exteriorK2[exact, yE, cE]; {kT, lT} = exteriorK2[trunc, yT, cT];
  kC = closedK2[yE, cE];
  worst = Max[worst, Abs[kE/kC - 1], Abs[lE], Abs[cT/cE - 1]];
  Print[InputForm[N[{rc, cE, yE, yT, kC, kE, kT, kT/kE - 1, lT}, 8]]],
  {rc, {1/10000, 1/100, 3/100, 6/100, 128/1000, 2/10}}];
newton = (15/Pi^2 - 1)/2;
Print["NEWTONIAN_n1_k2=", N[newton, 8]];
If[!NumericQ[worst] || worst > 10^-8, Print["EXTERIOR_MACHINERY=FAIL ", N[worst]]; Exit[1]];
Print["EXTERIOR_MACHINERY=PASS  (exact route vs Hinderer closed form, max ", N[worst, 3], ")"];
