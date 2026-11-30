# Covariant product-rule oracle and χ=.55 F clock

_Measurements on GRASS `65e34bb`, 2026-11-30._

## Six-point oracle

The N=1, K=100 rotating fixture used the equilibrium from `test_potential_qnm_rotating` at axis ratio .99,
SDIV×MDIV 201×41 and QNM grid 201×6. The surface-cut point is the wet node at s=.495 on ray 3,
where the fitted surface is at s=.499123717. The nearest-axis and nearest-equator rays have μ=.98156 and .12523.
[Fixture](../../tests/qnm/potential_qnm_rotating.nml) · [Design](qnm_perf_stage3_astra.md)

The product rule used ten static curvature evaluations per point with λ=m=0 and `max_jet=1`.
It used the covariant gradient of the static carrier times the helicity frame, including dᵣ(1−s).
Incoming reverses the radial phase derivatives. The t and φ derivatives retain λ and im.
Native unit rows used the production 6+3+1 jet schedule at λ=1, −1, 2. Before comparison, outgoing
packing matched `vacuum_node_terms` on all 18 point/m pairs exactly ([M] max absolute difference 0).

[M] Max component defect divided by max absolute native entry for that coefficient block. Absolute defect applies at zero norm.

| Point (radial node, ray) | m | Outgoing λ⁰ / λ¹ / λ² | Incoming λ⁰ / λ¹ / λ² |
|---|---:|---:|---:|
| wet (50,3) | 0 | 1.740e-16 / 1.120e-15 / 1.032e-14 | 3.479e-16 / 1.120e-15 / 9.557e-15 |
| wet (50,3) | 2 | 3.540e-16 / 1.081e-14 / 4.812e-14 | 3.540e-16 / 1.081e-14 / 7.350e-14 |
| wet (50,3) | -2 | 3.540e-16 / 1.081e-14 / 4.812e-14 | 3.540e-16 / 1.081e-14 / 7.350e-14 |
| first (2,3) | 0 | 3.827e-16 / 3.246e-13 / 5.580e-11 | 3.827e-16 / 3.246e-13 / 2.826e-11 |
| first (2,3) | 2 | 3.042e-16 / 6.034e-13 / 1.507e-10 | 3.356e-16 / 6.034e-13 / 9.348e-11 |
| first (2,3) | -2 | 3.042e-16 / 6.034e-13 / 1.507e-10 | 3.356e-16 / 6.034e-13 / 9.348e-11 |
| last (200,3) | 0 | 7.431e-16 / 2.220e-16 / 1.765e-11 | 9.647e-16 / 2.220e-16 / 3.072e-11 |
| last (200,3) | 2 | 7.431e-16 / 2.220e-16 / 1.859e-11 | 9.647e-16 / 2.220e-16 / 3.072e-11 |
| last (200,3) | -2 | 7.431e-16 / 2.220e-16 / 1.859e-11 | 9.647e-16 / 2.220e-16 / 3.072e-11 |
| cut-cell (100,3) | 0 | 2.809e-16 / 1.873e-15 / 8.267e-15 | 2.809e-16 / 1.873e-15 / 1.488e-14 |
| cut-cell (100,3) | 2 | 2.165e-16 / 3.898e-15 / 2.790e-14 | 2.717e-16 / 3.898e-15 / 1.617e-14 |
| cut-cell (100,3) | -2 | 2.165e-16 / 3.898e-15 / 2.790e-14 | 2.717e-16 / 3.898e-15 / 1.617e-14 |
| near-axis (50,6) | 0 | 1.504e-16 / 1.726e-14 / 6.531e-14 | 1.504e-16 / 1.726e-14 / 1.306e-13 |
| near-axis (50,6) | 2 | 2.163e-16 / 6.090e-14 / 3.920e-13 | 2.107e-16 / 6.090e-14 / 9.843e-13 |
| near-axis (50,6) | -2 | 2.163e-16 / 6.090e-14 / 3.920e-13 | 2.107e-16 / 6.090e-14 / 9.843e-13 |
| near-equator (50,1) | 0 | 4.002e-16 / 3.113e-15 / 1.223e-14 | 2.668e-16 / 3.113e-15 / 8.788e-15 |
| near-equator (50,1) | 2 | 1.652e-16 / 9.195e-15 / 2.636e-14 | 2.563e-16 / 9.195e-15 / 5.082e-14 |
| near-equator (50,1) | -2 | 1.652e-16 / 9.195e-15 / 2.636e-14 | 2.563e-16 / 9.195e-15 / 5.082e-14 |

[M] All twelve 1e−12 misses were in λ². Each row gives the largest discrepancy for its point, m and carrier.
Jet 1 is the value. The largest was an off-diagonal entry of the native quadratic fit.

| Point | m | Carrier | (row, column, jet) | Defect | Native entry | Product-rule entry |
|---|---:|---|---|---:|---:|---:|
| first | 0 | out | (9,9,1) | 5.580e-11 | 1.544969940034e+00-3.97e-18i | 1.544969940120e+00+0.00e+00i |
| last | 0 | out | (2,4,1) | 1.765e-11 | -2.764811536905e-16+0.00e+00i | 0.000000000000e+00+0.00e+00i |
| first | 2 | out | (9,10,1) | 1.507e-10 | 2.328306436539e-10-5.55e-17i | 0.000000000000e+00+0.00e+00i |
| last | 2 | out | (5,5,1) | 1.859e-11 | 1.566152859449e-05+1.82e-23i | 1.566152859478e-05+0.00e+00i |
| first | -2 | out | (10,9,1) | 1.507e-10 | 2.328306436539e-10+5.55e-17i | 0.000000000000e+00+0.00e+00i |
| last | -2 | out | (6,6,1) | 1.859e-11 | 1.566152859449e-05-1.82e-23i | 1.566152859478e-05+0.00e+00i |
| first | 0 | in | (4,9,1) | 2.826e-11 | 4.365574655246e-11+1.18e-17i | 5.551115123126e-17+0.00e+00i |
| last | 0 | in | (1,4,1) | 3.072e-11 | 4.810966451071e-16+0.00e+00i | 0.000000000000e+00+0.00e+00i |
| first | 2 | in | (6,6,1) | 9.348e-11 | 1.544969939976e+00+0.00e+00i | 1.544969940120e+00+0.00e+00i |
| last | 2 | in | (1,4,1) | 3.072e-11 | 4.810966451071e-16+0.00e+00i | 0.000000000000e+00+0.00e+00i |
| first | -2 | in | (5,5,1) | 9.348e-11 | 1.544969939976e+00+0.00e+00i | 1.544969940120e+00+0.00e+00i |
| last | -2 | in | (1,4,1) | 3.072e-11 | 4.810966451071e-16+0.00e+00i | 0.000000000000e+00+0.00e+00i |

[M] At held-out λ=.17−.62i, the maximum over 36 seeded random-jet comparisons with a direct curvature
action was 1.370e−15 for the product rule and 1.762e−15 for the native fit, scaled by the largest direct row.
The λ² misses are consistent with cancellation in the native coefficient fit. The λ² tensor before projection
is a scalar times the input frame, which makes the off-diagonal λ² entries analytically zero.

[M] Reversing the tφ cross term in the scalar wave operator gave a maximum defect of .153807 in λ¹
on the near-equator point, m=+2, outgoing. The correct defect there was 9.195e−15, a factor of 1.673e13
smaller. The wrong maximum was also 2.549e11 times the largest correct λ¹ defect across m=±2 and both signs.

[M] Native and row-skip classifier control output matched exactly. Both statuses were `NEUTRAL_OK`.
Lorenz was finite at ω=.9+.1i (1.52134022448) and NaN at ω=.9+4i. TT was finite in both cases (.32402539194).
The skip requested `unit_gradient` to preserve admission of all six unit jets and retained the native contracted evaluation.
The six-point oracle took .76 s wall and 45.5 MiB peak RSS.

## Seeded MPA1_SR χ=.55 F row

One archived seed ω=2.3065059751716168+1.5763673007337749e−4i, QNM grid 801×16, trials (8,3).
The restart, Green state, metadata and EOS matched the four archived SHA-256 hashes. The prior F vector came from
the v3 f-500 row. The scratch Green replay adapter used the current four-argument EOS-rule signature.
[Archived row](seeded_newton_deferral.md#rows-m) · [Driver archive](seeded_newton_deferral_evidence.tar.zst)

| Scope | Wall (s) |
|---|---:|
| [M] `vacuum_node_terms` | 6.003901 |
| [M] Rest of `prepare_displacement_qnm`, total 7.760723 s less vacuum | 1.756822 |
| [M] Standalone `classify_qnm_root` | 3.683730 |
| [M] Projection preparation, root 2.491749 s and TT 2.513493 s | 5.005242 |
| [M] One forward column on the seed LU | 0.113308 |
| [M] One column of `subtract_metric_derivative`, including surface terms | 0.008142 |
| [M] TT readout at Re ω, including its projection preparation | 5.373469 |
| [M] Row including the extra probes | 32.862 |
| [M] `/usr/bin/time -l` including watchdog | 32.91 |

[M] The added probes took .122590 s. The forward column used zero new LUs and agreed with its batch column
to 8.77e−14. The derivative action agreed exactly with its batch column. Row CPU was 32.421 s,
peak RSS was 6,021,775,360 bytes (5.608 GiB), and swapout pages stayed at 498201.
[A] Implied ceiling is 0.9 × 6.003901 = 5.403511 s, or 16.44% of measured row wall, before replacement work.

[M] Three Newton steps, status 0 and zero equatorial and ray nodes. The restart round-trip was byte-identical.
ω=2.3064232520950960+1.5892460749758979e−4i, with signed changes (−2.429e−13,+5.555e−14) from the archive.
TT width was 1.5802820899535116e−4 (Δ=+2.136e−17). rcond was 7.990224e−8 (relative Δ=+1.004e−13),
reduced residual 1.056e−15, and prior overlap .999194851. Isolation changed from 1.057e12 to 3.863e11.
The archived run took 30.630 s and 5.949 GiB. The single timed replay leaves the cause of those differences unverified.

## Evidence

Scratch directory is
`/private/tmp/claude-501/-Users-horay-ptmp-GRASS/a68909b8-7087-4509-85a8-ff66bbbc2839/scratchpad/prodrule/`.
It contains the driver, `oracle.log`, `classifier-{native,skip}.log`, `clock-row.log`, `donor.sha256` and patches.
`timers.patch` reproduced both instrumented sources when applied to the pristine inputs.
Commands, with `$evidence` set to that directory, were
`bash "$evidence/locked.sh" bash "$evidence/oracle-run.sh"` and
`bash "$evidence/locked.sh" bash -ec 'bash "$1/clock-link.sh" > "$1/clock-link.log" 2>&1; bash "$1/clock-run.sh" > "$1/clock-row.log" 2>&1' bash "$evidence"`.

The only new Fortran procedure is driver-local `native_samples`.
`rg -n 'qnm_node_block|vacuum_node_terms|unit_gradient|helicity_components' src tests/qnm` found the nearest
body in `qnm_tensor_grid_mod.f90:748–784`, whose radial carrier is fixed to outgoing.
The driver reused the native fit and Horner evaluation, frame projection and metric-row gradient.

Verdict: identity holds on the six tested points at held-out action precision. The native λ² coefficient comparison misses the 1e−12 bar at two nodes.
