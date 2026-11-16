# Spectral EOS generator (Lindblom 2010) and eos/SLy_SR.dat — 2026-11-16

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
  `get_eos_parameters` is a piecewise selector), `solve_start` (bisection; src brent_mod not linked),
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

## Limits
- Not run: the GRASS loader on this table (join Gamma from the PCHIP end slope, `tail_a > 0`),
  any stellar model, the paper's 5-coefficient fit (coefficients not tabulated), other EOS rows
  (SLy only in `setup_spectral_eos`).
- The n0 normalisation uses the printed h0 = 0.0314 (3 digits); SLy_analytic_4000 gives
  ln h = 0.0309 at p0. This rescales n and h by < 0.1 %; e, p, c_s^2 are unaffected.
