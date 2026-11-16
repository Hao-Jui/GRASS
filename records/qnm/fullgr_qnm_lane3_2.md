# Full-GR QNM lane 3, continued — surface half weight after the F1 STOP — 2026-11-16

Continuation of [fullgr_qnm_lane3.md](fullgr_qnm_lane3.md) (same labels). Dispatcher ruling on the F1 STOP:
option 1 accepted as reuse of the static-tide treatment; cause A (surface node) accepted, B and C excluded.

## Reuse of the precedent

Precedent: `solve_static_tide` gives the finite density-response jump weight `source_weight` (default 0.5,
validated 0 < w <= 1) at a node aligned with the surface, `abs(s(i)-0.5_wp) < 1.e-4_wp*(s(2)-s(1))`
(stationary_f_mode_mod.f90:413-419, :460, :471-473), through `stationary_point%density_response_weight`
(stationary_metric_mod.f90:15), read only by `stationary_response` where `de` is scaled (:443, static-tide points
only); radial_qnm_mod.f90:112-113, :274 uses the same field in its own row body. The IL closure cannot call that
mechanism: `evaluate_potential_closure` forms delta rho from `density_response` alone
(potential_closure_mod.f90:159) and never reads `density_response_weight`; changing that pointwise body is shared
code outside this ruling. So the same weight and the same alignment test are applied where the closure point is
built: `grid_point` in `evaluate_potential_qnm` multiplies `point%geometry%density_response` by
`setup%surface_weight` at an aligned node (potential_qnm_mod.f90:310-321); `prepare_potential_qnm` takes the
optional `surface_source_weight` with the precedent's default and validation. No shared code touched, so F7 is not
re-run. Quadrature nodes are interior Gauss nodes (x < s_surface) and never aligned.

Scope: the density response only, as the precedent. At the aligned node e+p = 1.6e-9 against (e+p)/c_s^2 = 3.09, so
every other stress term there (delta p = H V, H delta u, p h, (e-p) h/2) is 5e-10 of the density term. Measured once
at 201 x 6 (`surface` mode), removing the whole node and removing only its density response give roots differing by
1.2e-11 (Re) and 1.4e-12 (Im) relative, the Muller tolerance: the two scopes coincide, the precedent's is kept.
Gamma < 2 tables (density response -> 0 at the surface) are unaffected by the weight; not tested.

## F1 after the fix [M] (pre-registered, each once; bars unchanged)

| Run | omega | Re gap | Im gap | iterations | Lorenz ratio | peak, wall |
|---|---|---:|---:|---:|---:|---|
| 201 x 6 (surface mode, from the old 201 root) | 1.6617129003 + 8.2220573e-4 i | 1.60e-4 | 3.50e-3 | 3 | 1.30e-3 | 0.83 GB, 66 s (3 roots) |
| 201 x 8 (Kelvin -> Cowling -> scan -> Muller) | 1.6617129003 + 8.2220573e-4 i | 1.60e-4 | 3.50e-3 | 4 | 1.30e-3 | 1.46 GB, 102 s |
| 401 x 8 (from the 201 root) | 1.6615020571 + 8.2010808e-4 i | 3.33e-5 | 9.35e-4 | 2 | 6.24e-4 | 2.92 GB, 113 s |

F1 at 401 x 8: Re 3.33e-5 <= 1.03e-3 (1e-3 + allowance 3.0e-5) and Im 9.35e-4 <= 0.1: PASS. Observed order from
201/401: Re 2.27 (ratio 4.81), Im 1.90 (ratio 3.74); two points only, no order claim beyond them. The Lorenz ratio
falls 2.09x (1.30e-3 -> 6.24e-4) and dropped 10x at 201 with the weight. 801 x 8 not run: its registered condition
(401 Re gap missing or within 10 % of the bar, or a 201-401 change above the bar; here 1.27e-4) is not met.
At 401: reduced residual 6.5e-15, band residual 9.7e-13, rcond 5.82e-7 (equal at omega(1 +- 1e-3)), isolation
2.9e10, admission margin 0.3075, interior Delta p/H 0.146, TT 0.732. F3, F4, F6 not re-run (ruling); their verdicts
in the parent record hold, their numbers are on the full-weight surface node.

CI bars by the accepted rule: twice the 201 x 6 gaps (3.2e-4, 7.0e-3) is below the F1 bars, so the CI row asserts
the F1 bars; the separate CI bar fields were removed.

## Deferred (not implemented)

- Sub-cell surface rule for rotating stars, whose surface crosses polar rays between nodes (the alignment test
  only weights a node at s = 0.5): stage 4; reopen when the first rotating run shows first-order convergence.
- The m >= 2 neutral SF solver collocates its density response at the aligned node with full weight
  (stationary_f_mode_mod.f90:125-131): reported only; it belongs to the other session.
- The m = 0 displacement closure (parent record) would apply the same precedent at its own point construction if
  its density source jumps at an N = 1 surface.

## Landing run [M] (once, at ddfc3d8, under /tmp/GRASS-suite.lock.d)

`ctest --test-dir build-qnm3 -R '^(test_potential_qnm|test_qnm_tensor_grid|test_qnm_pointwise|`
`physical_f_mode_relativistic|test_m0_radial|test_m0_radial_qnm)$'` (rows in reach of the shared edits and the new
row, plus the `lapack_interfaces_mod` sentinels; fixtures pulled in): `100% tests passed, 0 tests failed out of 8`,
132.5 s, 0.83 GB peak. test_potential_qnm 50.6 s.

## Final gate table

| Gate | Result |
|---|---|
| F1 (401 x 8) | PASS: Re 3.33e-5 (bar 1.03e-3), Im 9.35e-4 (bar 0.1); 201: 1.60e-4, 3.50e-3; order 2.27 / 1.90 |
| F2 (401 x 8) | PASS: reduced residual 6.5e-15 (<= 1e-8); Lorenz ratio 1.30e-3 -> 6.24e-4; margin 0.3075 |
| F3 (201 x 8, full-weight surface) | PASS: 3.35e-12 |
| F4 (401 x 8, full-weight surface) | PASS: incoming flips Im (21 x bar); matter off misses Re by 133 x |
| F5 (CI) | PASS: six refusals |
| F6 (401 x 8, full-weight surface) | reported: rcond 5.8e-7 -> 7.3e-11 over Im omega r_e 1e-3 -> 1; outer node 3e-10 |
| F7 | PASS (byte rows identical; shared code unchanged since) |
