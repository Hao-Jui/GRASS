# Spectral EOS generator (Lindblom 2010) and eos/SLy_SR.dat — 2026-11-16

**2026-12-01: the generator's one form attaches the HP04 SLy crust below p0 (upward anchoring); see the last
section.** The sections up to it describe the earlier x < 0 cubic continuation (`legacy` form).

**Below p0 this table is NOT SLy and NOT from the paper.** The paper fits only
p >= p0 (x = ln(p/p0) >= 0). The rows with x < 0 (e/c^2 = 7.85e13 .. 2.05e14,
1334 of 5931 rows) are the same Table I cubic evaluated at x < 0, a modelling
choice ruled by the dispatcher for a TEST table (reversible by the generator
parameter `gamma_start`). The loader needs 1.1 < Gamma <= 2 at the join row and
the paper's Gamma(x >= 0) >= 2.68, so some continuation is unavoidable.

Start HEAD 37d2359; generator commit 1e2fa8a. Nothing built or run outside
eos/SR_Lindblom (no GRASS build, no stellar model, loader not exercised).

## Source (arXiv:1009.0738v2, 21 Oct 2010, L. Lindblom)
Read from the arXiv PDF with `pdftotext`; superscripts in Table I are flattened
by the extraction ("1.64 x 1033") and were read as 10^33, 10^14 (corroborated by
eos/SLy_analytic_4000.dat: p = 1.6487e33 at e = 2.065e14).
- Eq.(2) Gamma = (eps+p)/p dp/deps; Eq.(3) deps/dp = (eps+p)/(p Gamma).
- Eq.(5) x = log(p/p0); Eq.(6) Gamma(x) = exp(sum_k gamma_k x^k), natural log.
- Eq.(7) eps(p) = eps0/mu(p) + (1/mu(p)) int_{p0}^{p} mu(p')/Gamma(p') dp'.
- Eq.(8) mu(p) = exp[-int_{p0}^{p} dp'/(p' Gamma(p'))].
- Eq.(9) v^2 = c^2 (deps/dp)^-1, so c_s^2 = Gamma p/(eps+p).
- Eq.(13) h(p) = int_0^p dp'/(eps+p'); Eq.(14)-(19) enthalpy form (not used).
- Eq.(20) Delta^2 = (1/N) sum_i [log(eps_fit(x_i)/eps_i)]^2 over tabulated p0 <= p_i <= pmax.
- Table I, SLy (p-form, 4 coefficients; highest order tabulated):
  `SLy 0.0208 0.0076 0.0028 0.0010 0.0002 0.9865 0.1110 -0.0301 0.0022 1.64e33 2.05e14 6.73`
  = dP4 dS2 dS3 dS4 dS5 g0 g1 g2 g3 p0[dyn/cm^2] eps0/c^2[g/cm^3] xmax.
- Table II, SLy: `0.0089 0.0035 0.0017 0.0006 1.0077 0.2084 -0.1266 0.0203 0.0314 3.22`;
  only h0 = 0.0314 is used (text: h0 is the enthalpy at the Table I (p0, eps0)).
- Paper's quoted SLy residual: dS4 = 0.0010 (p-form). The enthalpy form (Eqs.14-19) was not
  used: continued below h0 its mu~ reaches 0 at h = 0.01675 with Gamma = 2.27 > 2 [M, scratch].

## Implementation (eos/SR_Lindblom, 4 files, commit 1e2fa8a)
- n = n0/mu(p) (d ln n = dx/Gamma, hand-derived; first law and Eq.(13) checked below),
  n0 = (e0 + p0/c^2)/(MB exp(h0)); h_G = (e + p/c^2)/(n MB); c_s^2 = Gamma p/(eps+p).
  MB = 1.6749286e-24 g exactly, h_G -> ln h_G = Eq.(13) h. SLy_analytic_4000 has
  (e+p/c^2)/(n h) = 1.660034e-24 g (HANDOFF 2026-11-16), so n differs by ~0.9 % at equal e.
- Rows: 5931, uniform in x = ln(p/p0) from x_start (Gamma = gamma_start = 1.8,
  x_start = -2.146535) to x_end = 7.4; e strictly increasing.
- Quadrature: composite 8-point Gauss-Legendre per row interval (dx = 1.6e-3) through
  `gauss_legendre` / `integrate_at_gauss_nodes` (src/tool/spectral_hub_mod.f90:55, :218) and
  src/core/precision_mod.f90, compiled unmodified by the makefile, no copy.
- Procedures added (nearest existing body): `adiabatic_index` (none; PWP_Read
  `get_eos_parameters` is a piecewise selector), `solve_start` (downward scan for the first Gamma = gamma_start crossing below p0, then bisection;
  src brent_mod not linked),
  `advance`/`advance_span`/`build_table` (none), `validate_table`, `write_table` (PWP_Read
  `write_eos_table` piecewisepoly.F90:283: other quantities, 12-digit format cannot meet 1e-12),
  `check_table.F90` (reads the written file). Search: `rg "(subroutine|function) \w*(integr|quad|gauss|legendre|rk4|ode)\w*" src`.
- Output ES25.17 (PWP_Read: 5ES18.11). Columns e [g/cm^3], p [dyn/cm^2], h_G, n [1/cm^3], c_s^2 [c^2].
- Options: `name= gamma3= gamma_start= x_end= out=`; rows are validated (finite, strictly
  increasing, h(1) > 1, Gamma(first) in (1.1, 2]) before any file is written.

## Table SLy_SR.dat (untracked: *.dat is gitignored)
- 5931 rows (file 5932 lines), md5 b410e54ed448987d4e0eb38f06e2e024 (regeneration reproduces it).
- First row (what the GRASS tail joins to): e = 7.8452836014454e13, p = 1.9169714909302e32,
  h = 1.0208157086173, n = 4.6009141616791e37, c_s^2 = 4.8804400201693e-3, Gamma = 1.8
  (table forward 5-point: 1.800000000073).
- First row with p >= p0 (p = 1.64170e33): e = 2.05080e14, ln h_G = 0.0314091; interpolated
  ln h_G(p0) = 3.14000e-02 = printed h0.
- At the paper's xmax (x = 6.73): e = 2.8516e15, c_s^2 = 0.98790.
- Last row: e = 4.1794074944281e15, p = 2.6830144651933e36, h = 2.8255881337597,
  n = 1.5138772162923e39, c_s^2 = 1.1920103463672.
- c_s^2 crosses 1 at e = 2.91500770e15 g/cm^3 (p = 1.42994e36); rows above are acausal
  (reference SLy_analytic_4000 crosses at 3.02e15 and ends at c_s^2 = 1.109). No bar (ruling).

## Checks (each once; `./check_table ../SLy_SR.dat ../SLy_analytic_4000.dat`)
1. Identities, 5-point index stencils on the file, rows uniform in x (dx deviation 4.9e-12):
   - Gamma_table/Gamma_spectral - 1: max 2.92e-11 at row 5398 (bar 1e-6). Discriminator: the
     gamma_3-removed table read with the full coefficients gives 5.89e-1.
   - first law de/dn vs (e+p/c^2)/n: max 7.39e-13 at row 5653 (bar 1e-8).
   - (e+p/c^2)/(n h MB) - 1: max 3.33e-16 over all rows (bar 1e-12; tautological by construction).
   - Eq.(13): max |ln h_G - ln h_G(1) - Simpson int dp/(eps+p)| = 2.66e-15 (independent of n).
   - step halving (generator, nsub 1 vs 2): max |ln e1/e2| 1.9e-14, |ln n1/n2| 2.1e-14.
2. Largest change of the secant dp/de between adjacent intervals: 1.20e-3 at row 720
   (e = 1.37884e14); bar 2 %. (MPA1: factor 2.1.)
3. Known answer: ln(e_SR(p0)/2.05e14) = -1.2e-8 (printed reference reproduced; the SLy_analytic_4000
   table has e = 2.061e14 at p0, ln ratio +5.3e-3). Against SLy_analytic_4000 [report only]:
   - |ln p_SR - ln p_ref| at fixed e, common range (5885 rows): max 2.226e-1, rms 4.62e-2.
     x < 0 (1334 rows): max 2.226e-1, rms 9.61e-2. 0 <= x <= 6.73 (4180 rows): max 1.525e-2,
     rms 7.61e-3. Signed value nearest x = 0: +1.39e-2.
   - Paper Eq.(20) analogue, ln(eps_SR/eps_ref) at fixed p, p0 <= p <= p0 e^6.73, 311 reference
     rows: rms 2.654e-3, max 5.61e-3, versus the paper's dS4 = 0.0010 (factor 2.65; STOP
     trigger rms > 5e-3 not reached). Likely contributors, not separated by a run: 3-digit
     printed p0, eps0, h0; the paper's SLy tabulation may differ from SLy_analytic_4000 (not verified).
4. gamma_3 removed (`./spectral_eos gamma3=0`): the same two measures become rms 2.52e-1 (all),
   2.86e-1 (paper range, max 7.97e-1) and Eq.(20) analogue rms 1.878e-1, max 5.27e-1, versus
   production 4.62e-2, 7.61e-3, 2.654e-3. The reduced set is the table's gamma_0..2, not the
   re-optimised 3-parameter fit (paper dS3 = 0.0028). Its c_s^2 stays < 1 to e = 9.5e15.
5. Refusals (exit 1, no file written): `name=Foo` (unknown EOS), `gamma3=1000` (non-finite),
   `x_end=-5` (non-monotone, column 1 at row 2), `gamma3=abc`, `bogus=1`.
6. Edges: first row h - 1 = 2.082e-2, Gamma = 1.8 in (1.1, 2]; last row e = 4.18e15 >= 4e15;
   c_s^2 > 1 above 2.915e15 (see above).

## Regenerate
`cd eos/SR_Lindblom && make && ./spectral_eos && ./check_table ../SLy_SR.dat ../SLy_analytic_4000.dat`
(0.14 s, 2.8 MB peak RSS under `/usr/bin/time -l`). Build products are ignored by .gitignore.

## Limits (check_table also takes `name=<EOS>` and `ref=none`; see the database section below)
- Not run: the GRASS loader on this table (join Gamma from the PCHIP end slope, `tail_a > 0`),
  any stellar model, the paper's 5-coefficient fit (coefficients not tabulated). The other 33
  database rows (below) are checked at generator level only, and only SLy has a reference table.
- The n0 normalisation uses the printed h0 = 0.0314 (3 digits); SLy_analytic_4000 gives
  ln h = 0.0309 at p0. This rescales n and h by < 0.1 %; e, p, c_s^2 are unaffected.

## Database: all 34 rows of Tables I and II (continuation, commit fc904ed)
`setup_spectral_eos` (spectral_eos_mod.F90:46-115) has one case per EOS in the paper's order and
spelling: Table I gamma_0..3, p0, eps0/c^2 and Table II h0, emitted by awk from the parsed rows
(no hand typing). The SLy case is unchanged: eos/SLy_SR.dat md5 still b410e54ed448987d4e0eb38f06e2e024
(regenerated after the change). Extra tools, labelled disposable: disposable_parse_tables.awk (T1),
disposable_check_enthalpy_form.F90 (T3, 93 lines); both deleted from the tree 2026-12-02 (owner), last present at
commit 43be2f2 under `eos/SR_Lindblom/`.
- T1: Tables extracted twice (`pdftotext -layout`, raw), parsed as a token stream (14 numeric
  tokens per Table I row, 10 per Table II row, no token dropped, no U+2212 in the tables). 34 rows
  in each table and mode; the layout and raw parses are identical (empty diff) and the EOS names and
  order of Tables I and II are identical. Both modes read the same PDF text layer: this tests the
  parsing, not the paper's own digits.
- T2: exponents are flattened ("1.64 x 1033" = 1.64e33, "2.05 x 1014" = 2.05e14). PAL6 prints
  "3.01 x 10" with its exponent "33" detached (above/below the row in raw/layout), read as 3.01e33.
  Window: 5e32 <= p0 <= 1e34 dyn/cm^2 (p0 is the pressure at rho0 = 2e14 g/cm^3) and
  1.9e14 <= eps0/c^2 <= 2.2e14 g/cm^3. Found p0 8.10e32 (WFF3) .. 5.49e33 (PS), eps0/c^2 2.02e14 ..
  2.06e14, exponents 33 and 14 on all rows; no row outside. Informational only: p at eps0 in the 21
  local eos/*.dat of the same names vs printed p0 gives ln ratios -0.002 (PAL6), -0.012 (MS2) .. +0.41
  (ALF2); those files are not the paper's tabulations (SLy.dat is 6 % off, SLy_analytic_4000 0.5 %), so
  no row was judged on it.
- T3: enthalpy form (Eqs. 14, 17-19, Table II gamma, trapezoid on 40000 h points) against the pressure
  form (Eqs. 6-8, Table I) over p0 <= p <= min(xmax I, p(h_max)). Rule fixed before the run: a row
  is UNRESOLVED if rms ln(eps_h/eps_p) > 3 (dS4_I + dS4_II). Result: rms/(dS4_I + dS4_II) from 0.07 to
  0.94 (AP3 0.94, PAL6 0.88, AP4 0.78); no row flagged and none left out, none exceeds 1 either.
  Largest absolute gaps: GS1 rms 2.85e-2, max 0.144 (its dS4 sum 0.071, phase transition); ALF2 max
  2.2e-2; every other max < 2.0e-2. Detection power (SLy, one Table II digit changed): gamma_2
  -0.1266 -> -0.1276 gives ratio 1.37 (from 0.39), gamma_1 +0.01 gives 5.33, gamma_3 +0.0005 gives
  1.02, gamma_0 +0.001 gives 0.37 (below the fit residual, undetected). p0 and eps0 enter both forms
  identically, so T3 cannot test them; they rest on T1 and T2.

Per-EOS generator run (scratch, once each; bars 1a <= 1e-6, 1b <= 1e-8, 1c <= 1e-12, check 2 <= 2 %).
Columns: T3 rms ln(eps_h/eps_p) / ratio to (dS4_I + dS4_II); x_start (Gamma = 1.8); first-row e
[g/cm^3]; x of c_s^2 = 1 ('<' inside, '>' beyond the paper's xmax; none up to x_end = 7.4); largest
secant dp/de change.
| EOS | T3 | x_start | e first | c_s^2=1 | secant |
|---|---|---|---|---|---|
| PAL6 | 8.8e-04 / 0.88 | stop: Gamma never falls to 1.8 below p0 |
| SLy | 1.1e-03 / 0.39 | -2.147 | 7.845e+13 | 6.77 > | 1.20e-03 |
| AP1 | 7.7e-03 / 0.27 | stop: Gamma(p0) < 1.8 |
| AP2 | 3.1e-03 / 0.32 | -0.380 | 1.654e+14 | 7.02 < | 1.03e-03 |
| AP3 | 3.3e-03 / 0.94 | -1.275 | 1.110e+14 | 5.91 < | 1.18e-03 |
| AP4 | 2.2e-03 / 0.78 | -1.559 | 9.483e+13 | 6.13 < | 1.12e-03 |
| FPS | 1.4e-03 / 0.20 | stop: Gamma never falls to 1.8 below p0 |
| WFF1 | 3.8e-03 / 0.29 | -0.336 | 1.705e+14 | 6.25 < | 1.07e-03 |
| WFF2 | 2.9e-03 / 0.24 | -0.711 | 1.431e+14 | 6.15 < | 1.12e-03 |
| WFF3 | 2.5e-03 / 0.21 | stop: Gamma never falls to 1.8 below p0 |
| BBB2 | 5.3e-03 / 0.14 | -0.303 | 1.752e+14 | 6.77 < | 1.28e-03 |
| BPAL12 | 2.0e-03 / 0.22 | stop: Gamma never falls to 1.8 below p0 |
| ENG | 2.5e-03 / 0.09 | -1.061 | 1.261e+14 | 6.38 < | 1.32e-03 |
| MPA1 | 2.9e-03 / 0.55 | -2.048 | 8.185e+13 | none | 1.27e-03 |
| MS1 | 8.6e-04 / 0.12 | stop: Gamma never falls to 1.8 below p0 |
| MS2 | 5.7e-04 / 0.71 | stop: Gamma never falls to 1.8 below p0 |
| MS1b | 1.1e-03 / 0.17 | stop: Gamma never falls to 1.8 below p0 |
| PS | 4.1e-03 / 0.07 | stop: Gamma never falls to 1.8 below p0 |
| GS1 | 2.9e-02 / 0.40 | stop: Gamma never falls to 1.8 below p0 |
| GS2 | 9.0e-03 / 0.11 | stop: Gamma never falls to 1.8 below p0 |
| BGN1H1 | 1.0e-02 / 0.11 | -2.839 | 8.253e+13 | 6.15 < | 3.04e-03 |
| GNH3 | 1.3e-03 / 0.08 | -2.681 | 6.797e+13 | 6.13 > | 1.49e-03 |
| H1 | 1.8e-03 / 0.10 | -1.719 | 1.002e+14 | 6.14 > | 2.75e-03 |
| H2 | 1.4e-03 / 0.10 | -1.041 | 1.310e+14 | 5.94 > | 3.44e-03 |
| H3 | 1.3e-03 / 0.08 | -1.580 | 1.081e+14 | 6.19 > | 2.57e-03 |
| H4 | 1.6e-03 / 0.12 | -1.316 | 1.158e+14 | 6.28 > | 1.77e-03 |
| H5 | 2.7e-03 / 0.24 | -0.888 | 1.375e+14 | 6.03 > | 3.02e-03 |
| H6 | 2.0e-03 / 0.08 | -2.780 | 6.667e+13 | 6.60 > | 1.49e-03 |
| H7 | 1.8e-03 / 0.15 | -1.124 | 1.224e+14 | 6.22 > | 2.24e-03 |
| PCL2 | 2.0e-03 / 0.12 | -1.883 | 9.305e+13 | 6.26 > | 2.48e-03 |
| ALF1 | 5.1e-03 / 0.07 | stop: Gamma never falls to 1.8 below p0 |
| ALF2 | 9.3e-03 / 0.18 | stop: Gamma(p0) < 1.8 |
| ALF3 | 2.9e-03 / 0.11 | -0.864 | 1.347e+14 | none | 1.15e-03 |
| ALF4 | 1.3e-03 / 0.07 | stop: Gamma never falls to 1.8 below p0 |
- 20 EOS build and pass (max over them: 1a 2.2e-10, 1b 5.0e-12, 1c 4.4e-16, check 2 3.44e-3 (H2)); h(1) > 1
  and Gamma_start are validated by the generator before writing. SLy repeats the earlier numbers.
- 14 EOS stay in the database and the generator stops (exit 1, no file) with a message:
  "Gamma(p0) is below gamma_start" for AP1 (Gamma(p0) = 1.51) and ALF2 (1.59); "Gamma(x) does not fall to
  gamma_start on -12 <= x < 0" for PAL6, FPS, WFF3, BPAL12, MS1, MS2, MS1b, PS, GS1, GS2, ALF1, ALF4.
  Their Table I cubic has Gamma(p0) >= 2.37 and stays above 1.8 down to x = -12. They need another
  closure (not designed; gamma_start cannot reach them).
- AP2, AP3, AP4, WFF1, WFF2, BBB2, ENG, BGN1H1 reach c_s^2 = 1 inside their own fitted range (x < xmax);
  MPA1 and ALF3 stay causal to x_end = 7.4. Report only.
- 34 scratch tables were generated outside eos/ and deleted; eos/ holds only SLy_SR.dat from this lane.

The opt-in quadratic Γ surface and its radial F measurements are recorded in [sr_quadratic_gamma.md](sr_quadratic_gamma.md).

## HP04 SLy crust below p0, upward anchoring (2026-12-01, worktree sr_hp from dev 1bb033c)
Owner request: attach the analytic HP04 SLy crust to the SR core smoothly and regenerate MPA1_SR.dat.
Owner rulings, 2026-12-01, in order: first "downward SR anchoring" (core = published fit, crust rows carry a
density rescale; landed on dev as 38385c7), then "use Upward-anchored for the eos builder", after the crust
offset showed in the sound-speed figure. The upward anchoring is the one form, restored on dev 19f01bd.
Lane commits: c98b0f3 moves the HP04 fit and its row builder to `eos/Potekhin/potekhin_fit.F90` (`fit_rows`;
eos/SLy_HP.dat rebuilt byte-identical, md5 579eaef5cccd8a128f9c55a43d577f21, again after the restore);
d3db634 adds the crust form (`attach_crust`, `crust_window_weight`, `fit_density`); 3fcd0c8 retires the
other forms; 0296180 grades the core grid at the junction. Kept from the downward commit: the Table I cubic is
evaluated only inside the window, and check_table's stencils span the junction.
- Gamma: x = ln(p/p0) >= 0 is the Table I cubic, unchanged. For x < 0,
  ln Gamma = ln Gamma_HP + (1 - w(-x/delta)) (ln Gamma_SR - ln Gamma_HP), delta = 0.5,
  w(t) = (1 - tanh((1/t - 1/(1-t))/2))/2 on 0 < t < 1, 1 above (C-infinity), so p < p0 e^-0.5 is pure crust
  (the cubic is not evaluated there: at x ~ -30 it overflows for PS, GS1, H2, H5, ALF1, ALF2).
  Gamma_HP = (1 + p/(rho c^2)) d zeta/d xi from HP04 Eq. 14 (xi = log10 rho by Brent inversion).
- Rows: the HP04 rows (433 per decade in log10 rho from 1e5 g/cm^3, n normalised so the Gamma_s = 1.58425
  polytrope ends at h_s = 1; the same rows as SLy_HP.dat) up to the last row below the window. The crust state
  there, carried up to p0 by the first-law integrals, replaces the printed e0 and h0 (crust-exact): e(p0) is
  an output. The core is `build_table` from that row, on a grid in x that starts with the crust's step
  (1.235e-2 for MPA1) and shrinks by 1/0.8 per row to the uniform 1.325e-3 (5931 rows to x = 7.4).
  Written by `write_eos_table` with Gamma_s = 1.58425.
- delta = 0.5 (Step 0, MPA1, p0 1.51e33, e0 2.04e14): window bottom p0 e^-0.5 = 9.16e32 dyn/cm^2 at
  rho_HP 1.63e14 > SLy crust-core edge 1.285e14 (x_cc = -1.015); largest row-to-row change of
  d ln c_s^2/d ln p in the blend 3.5e-3 (delta 0.25: 1.2e-2; 0.75-1.0: 2.9-4.8e-3; kink floor 2e-2);
  e(p0)/e0 - 1 = -2.40, -2.70, -3.04, -3.44 % for delta 0.25, 0.5, 0.75, 1.0. Gamma(p0): HP 2.6196,
  Table I 2.7774. Known answer: SLy e_HP(1.64e33)/2.05e14 - 1 = +0.53 % (the recorded +5.3e-3).
- Grid: with a uniform core grid the 9.26x spacing jump at the junction made the loader's PCHIP node slope
  (eos_mod.f90:307) kink: `eos_kink_enthalpies` (perturbation_grid_mod.f90:420-449) flagged the junction row
  (change 0.401, floor 2e-2), while the exact column-5 d ln c_s^2/d ln p changed by at most 1.07e-3 there.
  The change scales as ~0.048 (spacing ratio - 1); the 0.8 grading brings it to 8.7e-3.

Table eos/MPA1_SR.dat (untracked): 9919 rows, header `9919 1.58425 0`, md5 be6d9bb443251314e85415578052c06c.
Rows 1-3989 are SLy_HP rows 1-3989 bitwise; e(p0) = 1.98496e14 (-2.698 % against the published 2.04e14).
**Superluminal: c_s^2 > 1 for 2.211e15 < e < 2.491e15 g/cm^3 (maximum 1.00098)**; the published fit with its
own e0 (the downward anchoring and the previous MPA1_SR) peaks at 0.9897. The maximum-mass star (e_c ~ 2.04e15) has
its centre below that range.

Both anchorings, measured once each, MPA1, same Gamma, window and graded grid (spheres: GRASS 801x41 cold GR,
one thread):
| | upward (crust exact, production) | downward (published core) |
|---|---|---|
| crust e vs SLy_HP at p = 1e30, 1e28, 1e25 | 0, 0, 0 | +2.81, +2.83, +2.83 % |
| crust n vs SLy_HP after the n constant | 0 (constant 1) | <= 8e-14 (constant 1.02834) |
| e(p0) / published e0 - 1 | -2.70 % | 0 |
| p(e) at 5e14, 1e15, 2e15 vs the previous MPA1_SR | +9.62, +6.64, +3.43 % | <= 1e-11 |
| max c_s^2; e range with c_s^2 >= 1 | 1.00098; 2.211e15 .. 2.491e15 | 0.98971; none |
| R_circ at M = 1.7630557 (previous MPA1_SR: 12.0177 km) | 12.7295 km | 12.4698 km |
| M_max (e_c scan 1.8 .. 2.8e15, parabola) | 2.5008-2.5011 at e_c 2.03-2.06e15 | 2.4498-2.4504 at e_c 2.12-2.13e15 |
MPA1_qtail has R_circ 12.4937 km at Mb = 2. The upward table's Mb = 2 sphere: M 1.767760, R_circ 12.7293 km.

Checks (each once; `./check_table ../MPA1_SR.dat ../SLy_HP.dat name=MPA1`, exit 0):
1. First law, 5-point Lagrange derivatives in ln p, stencils across the junction: n form 2.07e-11 crust,
   7.90e-11 core; h form core 1.40e-10 (bar 1e-9 on these). The crust h form gives 5.80e-9, unbarred: those
   rows are SLy_HP's (rounding where ln h ~ 1e-5). Core grid row 1 vs the last crust row: e 2.2e-16,
   h 4.4e-16, n 5.6e-16, c_s^2 2.4e-15. Step halving: ln e, ln n 1.2e-14. Gamma from the rows vs column 5:
   3.7e-8 crust, 2.1e-8 core (unbarred).
2. Crust rows vs the generator's and vs SLy_HP.dat: 0 (e, p, n; n factor 1.0000000000000000). Bar 1e-12.
3. Core Gamma vs Table I (p >= p0): column 5 6.7e-16, from the rows 8.7e-11 (bar 1e-6). Shifts vs the
   previous MPA1_SR (GRASS loader): e(p0) -2.698 %; p at e = 5e14, 1e15, 2e15: +9.62, +6.64, +3.43 %.
4. Kink rule (scratch copy of `eos_kink_enthalpies`): junction change 8.7e-3, not flagged; only row 1 is
   flagged, as in SLy_HP and every crusted table.

All 34 names, once each into scratch (exit 0 for all; `write_eos_table` largest ln(dp/de) change 1.3494e-2
for all, in the shared crust at neutron drip, as in SLy_HP). e(p0)/e0 - 1 and the warnings (24 names shift
by more than 5 %):
| EOS | e(p0)/e0 - 1 | warning |
|---|---|---|
| PAL6 | +28.75 % | c_s^2 not monotone in window |
| SLy | +0.35 % |  |
| AP1 | -4.32 % | c_s^2 not monotone in window |
| AP2 | -3.00 % | c_s^2 not monotone in window |
| AP3 | -0.70 % |  |
| AP4 | -0.47 % |  |
| FPS | -13.18 % |  |
| WFF1 | -10.03 % | c_s^2 not monotone in window |
| WFF2 | -5.72 % |  |
| WFF3 | -28.29 % | window bottom below 1.285e14 |
| BBB2 | -3.63 % | c_s^2 not monotone in window |
| BPAL12 | +16.23 % |  |
| ENG | -7.14 % |  |
| MPA1 | -2.70 % |  |
| MS1 | +47.85 % | c_s^2 not monotone in window |
| MS2 | +41.72 % |  |
| MS1b | +27.27 % |  |
| PS | +49.68 % | c_s^2 not monotone in window |
| GS1 | +21.09 % | c_s^2 not monotone in window |
| GS2 | +34.98 % |  |
| BGN1H1 | +10.78 % |  |
| GNH3 | +35.39 % |  |
| H1 | +28.26 % |  |
| H2 | +25.34 % |  |
| H3 | +26.87 % |  |
| H4 | +28.48 % |  |
| H5 | +26.31 % |  |
| H6 | +30.73 % |  |
| H7 | +30.05 % |  |
| PCL2 | +24.42 % |  |
| ALF1 | -4.02 % |  |
| ALF2 | +6.46 % | c_s^2 not monotone in window |
| ALF3 | -1.66 % |  |
| ALF4 | -2.24 % |  |
The kink rule and stars were run for MPA1 only.

Regenerate: `cd eos/Potekhin && make && ./a.out name=SLy` (SLy_HP.dat), then
`cd eos/SR_Lindblom && make && ./spectral_eos name=MPA1 && ./check_table ../MPA1_SR.dat ../SLy_HP.dat name=MPA1`.
Both makefiles needed `lapack_interfaces_mod` before `spectral_hub_mod` (broken since 96c24be; fixed in c98b0f3, d3db634).

Retired in 3fcd0c8 (owner ruling 2026-12-01): the `legacy`, `quadratic_gamma_v1` and `sly_causal` forms and
their arguments. Tables only they build stay untouched: SLy_SR, SLy_SRq, MPA1_SRq, MPA1_SR22, the previous
MPA1_SR and MPA1_qtail (built from its rows). Tracked users: tests/qnm/potential_qnm_mpa1.nml (MPA1_SR) and
tests/qnm/dirac_qnm_sly.nml (SLy_SRq), neither registered in tests/CMakeLists.txt; comments at
perturbation_grid_mod.f90:24,26,30 cite measurements on SLy_SRq and MPA1_SR (history).
