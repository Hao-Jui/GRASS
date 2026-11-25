(* Surface-row design identities and model problem (records/qnm/surface_rows_design.md). Usage: wolframscript -file egal_surface_rows.wl <1..3>; section 3 takes ~20 min *)
If[Last[$ScriptCommandLine] === "1", (
(* surface_rows_1.wl : the deconvolution kernel is a polynomial in the second central difference, and
   kernel x (three-point second difference) is a central second-derivative stencil.
   Identity (records/qnm/surface_rows_design.md, section 1):
     m_K(delta^2) = sum_{n=0..K} c_n delta^(2n),  c_n = (-1)^n 2 (n!)^2/(2n+2)!
     m_4 = production kernel (1627/1260, -4343/25200, 43/1400, -109/25200, 1/3150)
     m_K reproduces p(0) from unit hat averages for degree <= 2K+1
     m_2 delta^2 = seven-point stencil (2,-27,270,-490,270,-27,2)/180   (ope_eq_mod.f90:275)
     m_4 delta^2 = eleven-point stencil, NOT the seven-point one (wrong variant must differ).
   Exact rational arithmetic; wall 60 s. Prints PASS/FAIL, exit code 0/1. *)
$HistoryLength = 0;
c[n_] := (-1)^n 2 (n!)^2/(2 n + 2)!;
d2 = e - 2 + 1/e;                                  (* delta^2 in the shift e *)
kernel[K_] := Expand[Sum[c[n] d2^n, {n, 0, K}]];
weights[poly_, R_] := Table[Coefficient[poly, e, k], {k, -R, R}];
production = {1/3150, -109/25200, 43/1400, -4343/25200, 1627/1260, -4343/25200, 43/1400, -109/25200, 1/3150};
ok1 = weights[kernel[4], 4] === production;
hatMoment[d_, k_] := Integrate[(1 - Abs[y]) (d + y)^k, {y, -1, 1}];
reproduces[K_] := And @@ Table[
    Sum[Coefficient[kernel[K], e, d] hatMoment[d, k], {d, -K, K}] === If[k == 0, 1, 0], {k, 0, 2 K + 1}];
ok2 = reproduces[4] && reproduces[2];
ok2fail = Sum[Coefficient[kernel[2], e, d] hatMoment[d, 6], {d, -2, 2}] =!= 0;   (* degree 6 is not reproduced *)
seven = {2, -27, 270, -490, 270, -27, 2}/180;
ok3 = weights[Expand[kernel[2] d2], 3] === seven;
eleven = weights[Expand[kernel[4] d2], 5];
ok4 = eleven[[{5, 6, 7}]] =!= seven[[{3, 4, 5}]] && Total[eleven] === 0;    (* wrong variant: m_4 is not the 7-point dual *)
gap = Expand[kernel[4] d2 - kernel[2] d2 - (c[3] d2^4 + c[4] d2^5)] === 0;   (* gap = -delta^8/560 + delta^10/3150 *)
Print["m_2 weights (offsets -2..2): ", weights[kernel[2], 2]];
Print["checks: production kernel ", ok1, ", reproduction ", ok2, ", degree-6 defect ", ok2fail,
  ", seven-point dual ", ok3, ", eleven-point differs ", ok4, ", gap ", gap];
If[ok1 && ok2 && ok2fail && ok3 && ok4 && gap, Print["PASS surface_rows_1"]; Exit[0], Print["FAIL surface_rows_1"]; Exit[1]]
)];
If[Last[$ScriptCommandLine] === "2", (
(* surface_rows_2.wl : the matched-kernel row cancels identically on a singular field.
   Identity (records/qnm/surface_rows_design.md, section 1): for u = (xs-x)_+^(a+2)/((a+1)(a+2)), f = u'' =
   (xs-x)_+^a on the unit grid x_j = j, surface xs = theta in (0,1], and <f>_j the exact unit hat average,
     sum_{d=-2..2} m_2(d) <f>_(i+d)  ==  seven-point second difference of the NODAL values u_j     (every row i)
   for a in {0, 1/4, 2} (density-response jump, Gamma = 1.8 tail, smooth tail) and theta in {1/10, 1/2, 1}.
   Wrong variant: the production nine-hat kernel m_4 against the same seven-point stencil leaves an O(1) row gap.
   Exact integrals, 40-digit comparison; wall 120 s. Prints PASS/FAIL, exit code 0/1. *)
$HistoryLength = 0;
m2 = {1/90, -23/180, 37/30, -23/180, 1/90};
m4 = {1/3150, -109/25200, 43/1400, -4343/25200, 1627/1260, -4343/25200, 43/1400, -109/25200, 1/3150};
seven = {2, -27, 270, -490, 270, -27, 2}/180;
(* exact hat average of (xs-x)_+^a about node j: the two linear pieces, each clipped at the surface *)
piece[j_, lo_, hi_, sign_, a_, xs_] := Module[{top = Min[hi, xs]},
   If[top <= lo, 0, Integrate[(1 + sign (x - j)) (xs - x)^a, {x, lo, top}]]];
hat[j_, a_, xs_] := piece[j, j - 1, j, 1, a, xs] + piece[j, j, j + 1, -1, a, xs];
u[j_, a_, xs_] := If[j < xs, (xs - j)^(a + 2)/((a + 1) (a + 2)), 0];
rowGap[kern_, R_, i_, a_, xs_] := Sum[kern[[d + R + 1]] hat[i + d, a, xs], {d, -R, R}] -
   Sum[seven[[k + 4]] u[i + k, a, xs], {k, -3, 3}];
cases = Flatten[Table[{a, th}, {a, {0, 1/4, 2}}, {th, {1/10, 1/2, 1}}], 1];
matched = Max[Table[Max[Table[Abs[N[rowGap[m2, 2, i, cs[[1]], cs[[2]]], 40]], {i, -7, 5}]], {cs, cases}]];
wrong = Min[Table[Max[Table[Abs[N[rowGap[m4, 4, i, cs[[1]], cs[[2]]], 40]], {i, -7, 5}]], {cs, cases}]];
Print["largest matched-kernel row gap over 9 cases, rows -7..5: ", N[matched, 6]];
Print["smallest (over cases) largest row gap of the nine-hat kernel: ", N[wrong, 6]];
If[matched < 10^-30 && wrong > 10^-4, Print["PASS surface_rows_2"]; Exit[0], Print["FAIL surface_rows_2"]; Exit[1]]
)];
If[Last[$ScriptCommandLine] === "3", (
(* surface_rows_3.wl : 1-D model of the surface rows; reproduces the defect and tests the cures.
   Problem (records/qnm/surface_rows_design.md, section 4), x in [0,1], nodes x_j = j h, h = 1/n, surface
   xs = (3n/5 + theta) h, d = (xs-x)_+, q = 5/4 (Gamma = 1.8 tail):
       a(x) u'' + c(x) u = f,     a = 1/(1+x/2),   c = 1 + x + c0 phi''(x),   phi = d^(q+2)/((q+1)(q+2)),
   exact u = 1 + x - x^3/3 + d^(q+1) (so u'' ~ d^(q-1), the background curvature phi'' = d^q is a kink), f from u.
   Every scheme is exact on the polynomial part; the errors measured are those of the singular parts only.
   Rows i = 1..n-1 (exact Dirichlet values outside), principal part a_i x seven-point stencil in all variants:
     pt    : c_i = exact c(x_i),                 right side = nine-hat deconvolved moment of f   (fine-donor limit)
     inj   : c_i from seven-point phi'' at h/2,   same right side          (production with background_refinement 2)
     con   : c_i from seven-point phi'' at h,     same right side          (proposal P0: receiver-spacing jets)
     con7  : as con with the five-hat kernel m_2                          (P0 + P1: matched kernel)
     weak  : five-hat moments of f/a, c/a, c/a (x-x_i) times a_i: value and first-derivative columns (P2)
   Observable: nodal error at x = 0.3 (far field), amplitude = max over theta in {1/8,3/8,5/8,7/8,1}.
   Pre-registered predictions (PASS needs all): order of pt in [q+0.6, q+1.4]; inj/pt in [0.3,1.0] at n = 200;
   con/pt <= 0.1 at n = 200 and order(con) >= order(pt)+0.7; weak/pt <= 0.1 at n = 200.
   A FAIL of the first or third falsifies the attribution of section 1 (term T6) and with it proposal P0.
   34-digit arithmetic, dense solves of size <= 199; pre-registered wall 30 min, RSS < 2 GiB. Exit code 0/1. *)
$HistoryLength = 0;
prec = 34; q = 5/4; pw = 4; c0 = 1; nG = 24;
glx = Sort[y /. NSolve[LegendreP[nG, y] == 0, y, WorkingPrecision -> 60]];
glw = 2/((1 - glx^2) (D[LegendreP[nG, y], y] /. y -> glx)^2);
m2 = {1/90, -23/180, 37/30, -23/180, 1/90};
m4 = {1/3150, -109/25200, 43/1400, -4343/25200, 1627/1260, -4343/25200, 43/1400, -109/25200, 1/3150};
seven = {2, -27, 270, -490, 270, -27, 2}/180;
first7 = {-1, 9, -45, 0, 45, -9, 1}/60;
us[x_] := 1 + x - x^3/3;
(* integrands {f, f/a, c/a, x c/a} at x with depth d (0 outside the fluid) *)
g4[x_, d_] := Module[{ia = 1 + x/2, u, upp, c, f},
   u = us[x] + d^(q + 1); upp = -2 x + q (q + 1) d^(q - 1); c = 1 + x + c0 d^q; f = upp/ia + c u;
   {f, f ia, c ia, x c ia}];

run[n_, theta_] := Module[{h = 1/n, xs, depth, uex, phi, cex, fd, segment, cell, cells, hatv, dk, solve, j0, out},
   xs = (3 n/5 + theta)/n;
   depth[x_] := Max[xs - x, 0];
   uex[x_] := us[x] + depth[x]^(q + 1);
   phi[x_] := depth[x]^(q + 2)/((q + 1) (q + 2));
   cex[x_] := 1 + x + c0 depth[x]^q;
   fd[x_, hh_] := Sum[seven[[k + 4]] phi[x + k hh], {k, -3, 3}]/hh^2;
   (* endpoint moments of g4 on [l,r] inside cell [xk, xk+h]: wet part by x = xs - tau^pw (polynomial in tau) *)
   segment[l_, r_, xk_, wet_] := Module[{t0, t1, taus, ws, xn, ds, vals, lam},
     If[wet,
      t0 = N[(xs - r)^(1/pw), prec + 10]; t1 = N[(xs - l)^(1/pw), prec + 10];
      taus = t0 + (t1 - t0) (glx + 1)/2; ws = (t1 - t0)/2 glw pw taus^(pw - 1); ds = taus^pw; xn = xs - ds,
      xn = l + (r - l) (glx + 1)/2; ws = (r - l)/2 glw; ds = ConstantArray[0, nG]];
     vals = MapThread[g4, {xn, ds}]; lam = (xn - xk)/h;
     {Total[(ws (1 - lam)) vals]/h, Total[(ws lam) vals]/h}];
   cell[k_] := Module[{l = k h, r = (k + 1) h},
     Which[r <= xs, segment[l, r, l, True], l >= xs, segment[l, r, l, False],
      True, segment[l, xs, l, True] + segment[xs, r, l, False]]];
   cells = Association[Table[k -> cell[k], {k, -6, n + 5}]];
   hatv[j_] := cells[j - 1][[2]] + cells[j][[1]];
   dk[ker_, R_, j_] := Sum[ker[[d + R + 1]] hatv[j + d], {d, -R, R}];
   solve[variant_] := Module[{mat = ConstantArray[0, {n - 1, n - 1}], b = ConstantArray[0, n - 1], xi, ai, cv, cf,
      rhs, dv, coef, sol},
     Do[
      xi = i h; ai = 1/(1 + xi/2); cf = 0;
      Switch[variant,
       "pt", cv = cex[xi]; rhs = dk[m4, 4, i][[1]],
       "inj", cv = 1 + xi + c0 fd[xi, h/2]; rhs = dk[m4, 4, i][[1]],
       "con", cv = 1 + xi + c0 fd[xi, h]; rhs = dk[m4, 4, i][[1]],
       "con7", cv = 1 + xi + c0 fd[xi, h]; rhs = dk[m2, 2, i][[1]],
       "weak", dv = dk[m2, 2, i]; rhs = ai dv[[2]]; cv = ai dv[[3]]; cf = ai (dv[[4]] - xi dv[[3]])];
      b[[i]] += rhs;
      Do[
       coef = ai seven[[k + 4]]/h^2 + cf first7[[k + 4]]/h + If[k == 0, cv, 0];
       If[1 <= i + k <= n - 1, mat[[i, i + k]] += coef, b[[i]] -= coef uex[(i + k) h]],
       {k, -3, 3}],
      {i, 1, n - 1}];
     sol = LinearSolve[N[mat, prec], N[b, prec]];
     j0 = Round[3 n/10];
     sol[[j0]] - N[uex[j0 h], prec]];
   out = Association[Table[v -> solve[v], {v, {"pt", "inj", "con", "con7", "weak"}}]];
   ClearSystemCache[]; out];

thetas = {1/8, 3/8, 5/8, 7/8, 1};
sizes = {50, 100, 200};
errors = Association[Table[n -> Table[run[n, th], {th, thetas}], {n, sizes}]];
variants = {"pt", "inj", "con", "con7", "weak"};
amp[v_, n_] := Max[Abs[#[v]] & /@ errors[n]];
order[v_] := Log[2, amp[v, 100]/amp[v, 200]];
Do[Print["n = ", n, "  signed far-field error per theta ", thetas, ":"];
  Do[Print["   ", v, "  ", N[#[v] & /@ errors[n], 5]], {v, variants}], {n, sizes}];
Do[Print[v, ": amplitude n=200 ", N[amp[v, 200], 5], ", order 100->200 ", N[order[v], 4]], {v, variants}];
ratio[v_] := amp[v, 200]/amp["pt", 200];
Print["ratios to pt at n=200: inj ", N[ratio["inj"], 4], ", con ", N[ratio["con"], 4], ", con7 ", N[ratio["con7"], 4],
  ", weak ", N[ratio["weak"], 4]];
ok = (q + 6/10 <= order["pt"] <= q + 14/10) && (3/10 <= ratio["inj"] <= 1) && (ratio["con"] <= 1/10) &&
   (order["con"] >= order["pt"] + 7/10) && (ratio["weak"] <= 1/10);
If[TrueQ[ok], Print["PASS surface_rows_3"]; Exit[0], Print["FAIL surface_rows_3"]; Exit[1]]
)];
