(* Stergioulas & Friedman 1998 (gr-qc/9705056): metric perturbation functions
   Eqs. (48)-(57), line element (58), gauge (71)-(74), truncated gauge (88)-(91).
   Coordinates (t, r, theta, phi); A=e^{2nu}, B=e^{2psi}, Cc=e^{2alpha}. *)
$HistoryLength = 0;
form[v_] := {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}} + Outer[Times, v, v];
sym[i_, j_, v_] := Normal[SparseArray[{{i, j} -> v, {j, i} -> v}, {4, 4}]];
dphi = {-(om + eps y), -eps a, -eps b, 1};
(* Eq. (58) *)
line = -A (1 + 2 eps h) form[{1, 0, 0, 0}] + B (1 + 2 eps w) form[dphi] +
   Cc ((1 + 2 eps k) form[{0, 1, 0, 0}] + r^2 (1 + 2 eps p) form[{0, 0, 1, 0}]) +
   eps (sym[2, 3, q] + sym[1, 2, L] + sym[1, 3, M]);
background = line /. eps -> 0;
first = Simplify[D[line, eps] /. eps -> 0];
(* Eqs. (48)-(57) *)
printed = {{-2 h A + (2 y om + 2 w om^2) B, L + a om B, M + b om B, -B (y + 2 om w)},
   {0, 2 k Cc, q, -a B}, {0, 0, 2 p r^2 Cc, -b B}, {0, 0, 0, 2 w B}};
printed = printed + Transpose[printed] - DiagonalMatrix[Diagonal[printed]];
If[Simplify[first - printed] =!= ConstantArray[0, {4, 4}],
  Print["EQ48_57_VS_EQ58=FAIL ", InputForm[Simplify[first - printed]]]; Exit[1]];
Print["EQ48_57_VS_EQ58=PASS"];
(* Gauge (71)-(74): h_rth=0, h_thph=0, h_tph=-om h_phph, h_phph=h_thth B/(r^2 Cc) *)
gauge = Solve[{printed[[2, 3]] == 0, printed[[3, 4]] == 0,
    printed[[1, 4]] == -om printed[[4, 4]],
    printed[[4, 4]] == printed[[3, 3]] B/(r^2 Cc)}, {q, b, y, w}];
If[gauge =!= {{q -> 0, b -> 0, y -> 0, w -> p}}, Print["GAUGE71_74=FAIL ", gauge]; Exit[1]];
Print["GAUGE71_74=PASS  (q=0, b=0, y=0, w=p)"];
full = Simplify[printed /. First[gauge]];
Print["FULL_GAUGE_TENSOR=", InputForm[full]];
If[Complement[Variables[full], {A, B, Cc, r, om}] =!= Sort[{h, p, k, L, M, a}],
  Print["SIX_FUNCTIONS=FAIL"]; Exit[1]];
Print["SIX_FUNCTIONS=PASS  (h, p, k, L, M, a)"];
(* Truncated gauge: (89) h=-k=-p, (90) M=a=0 *)
truncated = Simplify[full /. {k -> -h, p -> -h, M -> 0, a -> 0}];
code = {{-2 h (A + om^2 B), L, 0, 2 om h B}, {L, -2 h Cc, 0, 0},
   {0, 0, -2 h r^2 Cc, 0}, {2 om h B, 0, 0, -2 h B}};
eq91 = {{-2 h (A - om^2 B), L, 0, -2 om h B}, {L, -2 h Cc, 0, 0},
   {0, 0, -2 h r^2 Cc, 0}, {-2 om h B, 0, 0, -2 h B}};
If[Simplify[truncated - code] =!= ConstantArray[0, {4, 4}],
  Print["TRUNCATED_VS_CODE=FAIL"]; Exit[1]];
Print["TRUNCATED_VS_CODE=PASS  (stationary_metric_mod gauge = Eqs. 48-57 with 71-74, 89, 90)"];
Print["EQ91_MINUS_DEFINITIONS=", InputForm[Simplify[eq91 - truncated]]];
(* Eq. (89): h_tt/(g_tt+2 om g_tph) = h_rr/g_rr = h_thth/g_thth, up to the overall sign *)
ratio[t_] := Simplify[{t[[1, 1]]/(background[[1, 1]] + 2 om background[[1, 4]]),
    t[[2, 2]]/background[[2, 2]], t[[3, 3]]/background[[3, 3]]}];
Print["EQ89_RATIOS_DEFINITIONS=", InputForm[ratio[truncated]]];
Print["EQ89_RATIOS_EQ91=", InputForm[ratio[eq91]]];
If[! FreeQ[ratio[truncated], om] || FreeQ[ratio[eq91], om],
  Print["EQ89_DISCRIMINATOR=FAIL"]; Exit[1]];
Print["EQ89_DISCRIMINATOR=PASS  (definitions give om-independent ratios; printed Eq. 91 does not)"];
(* Non-rotating limit: Regge-Wheeler polar form with H0=-2h, H2=2k, K=2p *)
static = Simplify[full /. {om -> 0, L -> 0, M -> 0, a -> 0}];
If[static =!= DiagonalMatrix[{-2 h A, 2 k Cc, 2 p r^2 Cc, 2 p B}],
  Print["STATIC_LIMIT=FAIL"]; Exit[1]];
Print["STATIC_LIMIT=PASS  (diagonal: -2h g_tt-part, 2k g_rr, 2p g_thth, 2p g_phph)"];
