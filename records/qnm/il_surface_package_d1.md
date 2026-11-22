# IL surface package: D1 measurements

2026-11-21. Tree `0694803` (prototype behind `surface_parts`, design `il_surface_package_design.md`), base `2187a79`.
Harness: the S3 driver (`split_driver.f90` of the trial-jet lane) rebuilt on this tree, frozen 1601 donor (variant J),
spherical m = +2, MDIV 41, 8 rays, trials (8,1), pointwise Muller roots at 1e-12 unless stated. Errors are signed and
relative to OscillationTub (MPA1_SR 1930.496640 Hz / 154.033036 ms, SLy_SRq 2395.367965 / 129.283379, N1
2160.241528 / 149.396239). V0 reproduced the S3 roots (MPA1 401 bitwise, SLy and N1 401 to 4e-12 relative).

## Damping-time error (%), cumulative parts

| EOS, SDIV | V0 base | V1 T1 density | V2 +T2 pressure/velocity | V3 +T3 matter | V4 +(c) one-sided |
|---|---:|---:|---:|---:|---:|
| MPA1 201 | -4.927 | -0.3841 | -0.0807 | -0.1245 | -0.0842 |
| MPA1 401 | -2.556 | -0.1052 | -0.0366 | -0.0461 | -0.0426 |
| MPA1 801 | -0.6351 | -0.0243 | -0.00806 | -0.0105 | -0.0105 |
| SLy 201 | -3.668 | -0.0455 | +0.0959 | +0.0841 | +0.1093 |
| SLy 401 | -2.086 | +0.0340 | +0.0181 | +0.0197 | +0.0204 |
| SLy 801 | +0.0895 | +0.0076 | +0.0039 | +0.0043 | +0.0043 |
| N1 201 | -0.4565 | -0.2944 | -0.0862 | -0.1039 | -0.1048 |
| N1 401 | -0.1146 | -0.0716 | -0.0195 | -0.0239 | -0.0240 |
| N1 801 | -0.0282 | -0.0171 | -0.00404 | -0.00515 | -0.00515 |

V4 orders (201->401 / 401->801): MPA1 0.98 / 2.02, SLy 2.42 / 2.25, N1 2.13 / 2.22; no sign change in V4.
Frequency error (%) V4 vs V0: MPA1 -0.0044 / -0.0025 / +0.0007 vs -0.165 / -0.092 / -0.021; SLy -0.00019 /
-0.00010 / +0.00012 vs -0.086 / -0.054 / +0.0034; N1 +0.00037 / +0.00031 / +0.00030 vs -0.0020 / -0.00028 / +0.00015.

## Attribution checks

- MPA1 201: the support diagnostic puts the Γ = 1.8 tail join in cell [100, 101] with the cut at node 101 (201) and in
  [199, 200] with the cut at 201 (401): the tail and the join kink lie inside the last cell at 201 and span about two
  cells at 401. The V4 201 error is below the h^2 line through 401/801 (-0.084 vs -0.17). Increments: T2 +0.303 /
  +0.0686 / +0.0162 (orders 2.14, 2.08), T3 -0.0438 / -0.0095 / -0.0024 (2.20, 1.98), (c) +0.0403 / +0.0035 /
  -0.00003 (high order). Intermediate grids 161/321 are refused by the driver's nested-node check.
- N1 Re floor: trials (10,1) at 801 give +2.961e-4 % (8,1: +2.958e-4); a frozen 3201 donor at 801 gives +7.17e-5 %
  (Im -5.65e-3 %). The 1601 background carries about +2.2e-4 % of the N1 Re error; V2 Re is flat (+2.88e-4 /
  +2.86e-4 / +2.87e-4). The base Re error crosses zero between 401 and 801. With the 3201 donor for both: Re
  base -5.07e-4 / -7.73e-5 %, V4 +8.87e-5 / +7.17e-5 % at 401 / 801; Im base -0.1137 / -0.0287 %, V4 -0.0231 /
  -0.00565 %.
- Coefficient form vs pointwise (V4 MPA1 201): Re 5.4e-14, Im 1.1e-12 relative.

## Other bars

- N1 rotating 0.99, 6 rays, own frozen-801 reference: V4 201 Re +2.0e-5 %, Im -2.01e-2 %; 401 +3.8e-6 %, +7.68e-3 %
  (base -2.11e-3 / +0.536 and -3.52e-4 / +0.0968). V4 801 vs base 801: Re +1.0e-4 %, Im -0.024 %.
- Survey N1 0.99 at 201 (form route) against the own 401 list: 11/0/0 for m = +2 and -2, 0 incomplete; 22.2 s
  (base 23.8 s).
- Routes outside IL: the seven raw-stream sentinels of the trial-jet lane (m = 0 basis, spherical and rotating
  displacement, radial and axisymmetric neutral, stationary sigma, static tide) are cmp-identical to the base. A first
  build differed in the displacement and sigma streams: moving the default `cell` statement of
  `surface_density_moments` into an if/else changed gfortran's FMA placement; restored to the base statement order.
- `test_qnm_surface_moments` 48/48: power integrals 7.3e-14 against Beta and Gauss references, kernel exact through
  degree 8 (5.9e-15 relative, degree-9 gap 3.9e-3), slope weights 4.4e-15, products leave the moments bitwise.

Not built: (b) (registered branch not triggered as designed), (d) (SLy passes). Resources: 81 locked jobs, 1531 s
wall / 1523 s CPU, peak 1.37 GiB, zero swapouts. Harness and logs: session scratch `.../scratchpad/ils` (not
preserved).

## D2 landing (accepted design)

Rulings 2026-11-21 (dispatcher): MPA1 is judged on 401->801 (order 2.02); the pre-registered 201->401 bar is MISSED
(0.98), attributed to the tail join inside the last cell at 201 and about two cells at 401, the 201 error lying below the
h^2 line through 401/801 (-0.084 vs -0.17) and per-term orders 2.0-2.2 on 401->801. N1 frequency "not worse" is judged
with the 3201 donor for both (8.9e-5 vs 5.1e-4 % at 401, 7.2e-5 vs 7.7e-5 % at 801); with the 1601 donor the package
gives 3.15e-4 vs 2.80e-4 % (401) and 2.96e-4 vs 1.47e-4 % (801), the base error crossing zero between 401 and 801.

Switches removed (the package is the IL route). The MPA1 401 root moves by 4e-14 / 7e-14 relative (Re / Im) from the
switched V4 build (statement order). Re-pins, IL rows only:

| Pin | Old | New |
|---|---|---|
| survey and band root 1 | 1.6617239655478 + 8.2228914687261e-4 i | 1.6617639032511 + 8.193898370124e-4 i |
| root 2 (l = 4 f) | 2.4863472506778 + 1.0401718585582e-7 i | 2.4863861941925 + 1.0906875432e-6 i |
| root 3 | 3.5738425603564 + 1.9707572491833e-4 i | 3.5737107323928 + 2.2084959541704e-4 i |
| root 4 (l = 4 p1) | 4.8580899212022 + 1.2290729140402e-8 i | 4.8579819582997 - 3.346861161651e-7 i |
| rotating 401 x 8 own-donor reference | 1.4154196516676 + 3.4312717111824e-4 i | 1.4154261607951 + 3.4273869686212e-4 i |
| rotating CI Im bar (2x measured 201x6 vs 401x8 gap) | 1.7e-3 | 7.4e-3 (gap 3.70e-3; Re gap 3.10e-4, bar 6.6e-4 kept) |

The rotating CI gap grows because the own-201 equilibrium donor shifts Im by -0.39 % (own 201x6 3.41470e-4 vs frozen
1601 donor 3.42817e-4), which the base's surface error used to offset; with frozen donors the package's 201 rotating
Im error against its own 801 is -0.020 % (base +0.536 %). Bar change pending an owner ruling (precedent `214a538`).

Finding (measured, not barred): weakly damped l = 4 modes of spherical N1 (frozen 1601, 8 rays) carry a
radiation-independent Im error with the package. l = 4 f Im at 201/401/801: base 1.041e-7 / 9.19e-8 / 9.02e-8, package
1.091e-6 / 2.17e-7 / 1.06e-7; l = 4 p1: base 1.25e-8 / 2.99e-7 / 3.49e-7, package -3.35e-7 / 2.91e-7 / 3.57e-7 (sign
flip at 201, also in the 201x6 own-donor survey pin above). Placing the phase of the source moments at the receiving
node (R_i[S]/chi(s_i), the C-equation form) instead of at the product points gives l = 4 f Im 6.85e-8 / 8.85e-8 at 201 /
401 and the l = 2 f damping error -0.073 / -0.020 % (package -0.105 / -0.024 %); measured on the pointwise route with
the matter moments unchanged. Proposed as a design revision.

W3/W4 (dispatcher run, `wolfram/egal_il_surface_moments.wl`): all checks True. Measured there: the primitives branch of
the power integrals loses precision just above each cutoff by cancellation, internal moments worst 1.14e-14 (f = 0.251,
Q = 4, k = 2) and returned mu_k worst 6.7e-12 (f = 0.501, Q = 2.25, k = 7). [assumption] The effect on roots is far below
the 1e-4 % discretisation level (tail-part weights only). Reopen when an IL pin or root comparison needs better than
1e-10 relative. Cutoffs unchanged.

Rows run once under the suite lock: 8/8 (`test_qnm_surface_moments`, `test_qnm_sampled_roots`, `test_potential_qnm`,
`_survey`, `_survey_rational`, `_rotating` and the two fixtures); the seven outside-IL sentinels cmp-identical.

## Revision measured: source-moment phase at the receiving node (not landed)

`il_surface_package_evidence/revision_node_phase.patch` on `32c5095`, pointwise route, matter moments unchanged.
Damping-time error (%) at 201 / 401 / 801: MPA1 -0.263 / -0.0604 / -0.0124 (orders 2.12 / 2.28); SLy -0.0708 /
+0.0091 / +0.0040 (sign change 201->401, order 1.21 on 401->801); N1 -0.0728 / -0.0199 / -0.0046 (1.87 / 2.10).
Rotating 0.99 Im vs own 801: +0.059 / +0.0148 % (package -0.020 / +0.0077). l = 4 f Im 6.85e-8 / 8.85e-8 / 8.99e-8, l = 4
p1 2.70e-7 / 3.59e-7 / 3.65e-7 (positive, converging). It removes the radiation-independent Im error and passes the
MPA1 order bar, but fails the SLy sign and order bars; neither variant passes every bar and the l = 4 check. Not built
in the coefficient route. Roots of all rows: `il_surface_package_roots.tsv`.

## Revision (owner-funded, last for the l = 4 defect): one C-equation phase form, design

Notation: chi(y) = (1-y) exp(-lambda phi(y)) with the phase lambda of the route (outgoing; pointwise also incoming);
S(y) the unphased sources (C units); M(y) the code's matter block at y, which acts on u-jets at y and equals
M_C[chi u](y)/chi(y); rho_i(y) = chi(y)/chi(s_i), dphi_i(y) = phi(y)-phi(s_i). Row identity on the support, both routes:
row_i = { R_i[S - chi M J_u] } / chi(s_i) with R_i[f] = f(s_i) + <f>_i - sum_d W(d) f(s_(i+d)), i.e. all moments,
products and the Pi-subtraction act on C-equation quantities and chi is evaluated at the product points xi (matter,
rho_i(xi)), at the kernel nodes s_(i+d) (rho_i(s_(i+d)) on the stored nodal rows times chi(s_(i+d)) and on the nodal
matter) and once at the receiving node s_i. Sources: (1/chi(s_i)) [sum_xi w S(xi) - sum_d W(d) S(s_(i+d))]; matter:
Z_t = sum_xi w rho_i(xi) M_t(xi) - sum_d W(d) rho_i(s_(i+d)) M_t(s_(i+d)), F_t the same with (y - s_i), onto jets 1-5.
D2 was the consistent u-equation form R_i[(S - M_C C)/chi]: u = C/chi carries exp(lambda phi), so for real omega the
moment and kernel errors of the near zone are complex and Im picks up a radiation-independent part (l = 4 f 1.09e-6 at
201). The measured node-phase variant was inconsistent: sources in C form, matter still in u form. d/dlambda: rows get
+phi(s_i) x(row correction) from 1/chi(s_i); products S'(xi) (pole form); kernel rows d[rho_k sol_k] = rho_k (dsol_k -
dphi_i(s_k) sol_k); matter d rho_i(y) = -dphi_i(y) rho_i(y), d^2 rho_i(y) = dphi_i(y)^2 rho_i(y), so dZ = sum w (rho M' +
rho' M) - sum W (rho_k M'_k + rho'_k M_k) and d^2Z = sum w (rho M'' + 2 rho' M' + rho'' M) - (same over the nodes).

## Revision measurements (one run each, frozen 1601 donor unless stated) and stop

OscillationTub l = 4 reference (scratch copy of the N1 run, `make clean`; the l = 2 run first reproduced the archived
`neutral_N1_K100_f.dat` line exactly, 2160.241484 Hz / 149.396252 ms; then `L = 4`, Muller 1e-10, checked at 1e-13):
l = 4 f 2.4859365830 + 8.99582e-8 i, l = 4 p1 4.8571776289 + 3.654599e-7 i (Im changes 1.3e-5 / 1.8e-6 relative between
the two tolerances). Errors below are against these.

| Bar | Base | D2 `32c5095` | Revision |
|---|---|---|---|
| MPA1 damping % 201/401/801 | -4.93 / -2.56 / -0.635 | -0.0842 / -0.0426 / -0.0105 | -0.259 / -0.0602 / -0.0124 |
| MPA1 orders 201->401 / 401->801 | 0.95 / 2.01 | 0.98 / 2.02 | 2.10 / 2.28 |
| SLy damping % 201/401/801 | -3.67 / -2.09 / +0.0895 | +0.109 / +0.0204 / +0.0043 | -0.0689 / +0.0092 / +0.0040 |
| SLy orders / sign | 0.81 / 4.54, reversal | 2.42 / 2.25, none | 2.90 / 1.21, reversal 201->401 (FAIL) |
| N1 damping % 201/401/801 | -0.457 / -0.115 / -0.0282 | -0.105 / -0.0240 / -0.0052 | -0.0728 / -0.0199 / -0.0046 |
| N1 frequency %, 3201 donor, 401/801 | -5.07e-4 / -7.73e-5 | +8.87e-5 / +7.17e-5 | +8.79e-5 / +7.16e-5 |
| N1 rotating Im vs own 801, 201/401 | +0.536 / +0.0968 | -0.0201 / +0.0077 | +0.0585 / +0.0148 |
| l = 4 f Im 201/401/801 (error at 401) | 1.04e-7 / 9.19e-8 / 9.02e-8 (+2.21 %) | 1.09e-6 / 2.17e-7 / 1.06e-7 (+142 %) | 6.86e-8 / 8.86e-8 / 8.99e-8 (-1.56 %) |
| l = 4 p1 Im 201/401/801 (error at 401) | 1.25e-8 / 2.99e-7 / 3.49e-7 (-18.3 %) | -3.35e-7 / 2.91e-7 / 3.57e-7 (-20.4 %) | 2.70e-7 / 3.59e-7 / 3.65e-7 (-1.71 %) |
| spherical survey m = +-2, Im < 0 roots per sign, 201 / 401 | 3 / 3 (max |Im| 4.0e-5 / 9.4e-6) | 7 / 3 | 5 / 4 (max |Im| 1.8e-6 / 2.9e-7) (FAIL) |
| rotating survey 201 vs own 401 | 11/0/0 | 11/0/0 | 11/0/0 |
| form vs pointwise MPA1 201 | - | 5.4e-14 / 1.1e-12 | 3.3e-14 / 1.7e-13 |

The survey negatives are overtones with three to five radial nodes (base 7.13, 10.32, 10.53; revision 6.79, 8.58,
8.84, 10.32, 10.53), whose physical Im lies below the discretisation error of every version. Seven outside-IL
sentinels cmp-identical; IL rows 8/8 with the revision re-pins below. Stop (Continuation 3, item 4): the SLy sign and
401->801 order bars and the spherical survey sign bar fail; no further variants.

| Pin (revision) | D2 | Revision |
|---|---|---|
| root 1 | 1.6617639032511 + 8.193898370124e-4 i | 1.6617638088645 + 8.1912774728e-4 i |
| root 2 (l = 4 f) | 2.4863861941925 + 1.0906875432e-6 i | 2.4863857194332 + 6.8476198107e-8 i |
| root 3 | 3.5737107323928 + 2.2084959541704e-4 i | 3.5737103574670 + 2.2087108116435e-4 i |
| root 4 (l = 4 p1) | 4.8579819582997 - 3.346861161651e-7 i | 4.8579819410940 + 2.6972015452515e-7 i |
| rotating 401x8 reference | 1.4154261607951 + 3.4273869686212e-4 i | 1.4154261788705 + 3.4276546193057e-4 i |
| rotating CI Im bar | 7.4e-3 | 6.0e-3 (gap 2.99e-3 > 1.7e-3, 2x gap per `214a538`; Re gap 3.10e-4) |

SLy_SRq with a frozen 3201 donor (own spherical equilibrium, M 8.002223e-2 vs 8.002211e-2 at 1601): damping error base
-3.669 / -2.089 / +0.0867 %, revision -0.0698 / +0.0057 / +0.0012 % at 201 / 401 / 801; revision orders 3.61 / 2.26.
The 1.21 order on 401->801 with the 1601 donor is that donor's floor (about -0.003 % in both grids); the 201->401 sign
change remains on the 3201 background.
