# Rational-surrogate search stage for the m=0 band survey: design

_2026-11-20. Design only. Code read at dev `d19b867` (QNM sources identical to `a45e41b`). `GRASS.wt/qnm_speed3`
has no commits past `a45e41b`; its uncommitted diff (floors on demand, first admissible trial, certify retry) was
read, and the design is independent of it because the stage calls `certify` unchanged. Line numbers are dev's._

Evidence: a disposable NumPy replay on the archived 300-sample dumps of `records/qnm/qnm_rational_surrogate.md`
(sphere (8,0), nt=9; axis 0.80 (5,2), nt=32; band [0.3, 11.6]; MD5 `74f7655d…`, `e95c47b1…`), scored against the
W-8 certified roots. Pool nodes are rounded to the nearest dump node (at most 0.019), as in the scratch record.
Files beside this record: `replay_design.py`, `run_variants.sh`, `variants.txt`, `logs/`, `bench/zggev_bench.f90`.

## Decisions
1. **Fit:** set-valued AAA on the Gram-diagonal-scaled pencils; half fits at τ_h = 1e-7, final fit at τ_f = 1e-9.
2. **Sampling:** landed degree-6 Lobatto nodes only. Start with 5 of 7 per window, raise a flagged window to 7, cap 6W+1 = 49.
3. **Roots:** shift-invert barycentric spectrum (ZGEEV, order nt(m−1)), union-ellipse filter, existing polish and certify.
4. **Completeness:** disjoint interleaved half fits check each other (held-out, disagreement, root match). 0 extra true calls.
5. **Fallback:** a failed check at the cap, or a certification refusal, sends the window to landed `survey_window`; its nodes are cached.
6. **Unstable:** rays unchanged on the landed path (`qnm_mode_mod.f90:893–908`); only landed leaves can be incomplete.
7. **Integration:** rule 4 (`band=`) of `sampled_qnm_roots`, called by `survey_qnm_band` in place of `:888–892`.
8. **Cost [P]:** sphere 90.9 → 65.9 s, axis 232.1 → 184.9 s (47 and 140 s without upfront floors). Axis floor ≥ 50.3 s.
9. **Bars:** parity with dev at the larger certification tolerance, all/0/0, fewer calls, level-0 identity, probe rows.
10. **Risk:** a root all three fits miss with held-out ≤ 1e-5. Falsifier: a dev root missing outside a fallback window.

## Q1 Fit

Set-valued AAA (one weight vector for all entries) on `D S D`, `D = diag(G)^(-1/2)`, exactly as `take_sample`
(`qnm_mode_mod.f90:487–503`) returns them. Rejected: scalar probes u^H S v, whose zeros are not those of det S, and
vector fitting, which needs starting poles. After compression the matrix AAA costs under 1 ms per greedy step, so
probes save nothing.

[M] E1: fit on the 150 even dump nodes, held-out error on the 150 odd ones (`logs/e1.log`).

| tol | sphere scaled m / held-out | sphere unscaled | axis scaled | axis unscaled | poles within 0.05 of band (s/a, scaled) |
|---|---|---|---|---|---|
| 1e-8 | 23 / 9.8e-9 | 23 / 7.5e-9 | 27 / 5.0e-9 | 24 / 9.0e-9 | 0 / 0 |
| 1e-9 | 29 / 6.7e-10 | 28 / 6.7e-10 | 30 / 7.2e-10 | 28 / 9.2e-10 | 0 / 0 |
| 1e-10 | 31 / 7.7e-11 | 32 / 8.6e-11 | 36 / 6.4e-11 | 33 / 9.0e-11 | 0 / 0 |
| 1e-11 | 43 / 8.1e-12 | 39 / 8.2e-12 | 41 / 1.6e-11 | 41 / 2.2e-11 | 6 / 2 |
| 1e-12 | 56 / 7.2e-12 | 53 / 6.2e-12 | 90 / 1.6e-11 | 69 / 2.7e-11 | 15 / 36 |

The sample-noise plateau is about 7e-12 (sphere) and 1.6e-11 (axis): below it held-out error stops falling and
spurious poles appear next to the band. Scaling changes m by at most 3 and leaves accuracy unchanged, so the scaled
form is kept for reuse. τ_f = 1e-9 sits 60–140× above the plateau. τ_f = 1e-10 would let more roots pass on the first
certification call (4/6 and 16/31 against 2/6 and 7/32), but it is only 6× above the axis plateau, which is marginal,
so it stays a setting. Certification tolerance is unchanged (`tolerance_min`, floor rule); the surrogate never certifies.

`aaa_fit`, with real nodes t = (ω − c)/h over the whole band:
- Divide the samples D (nt²×N) by s = max_j ‖D_j‖_F. Compress with `ZGESVD('N','S')`: C = diag(σ)·VT (K×N,
  K = min(nt², N)). The map is unitary across entries, so residuals and Loewner singular values are unchanged.
  [M] E1C: same support, same gap 6.078e-10 / 7.079e-10, weights equal to 2e-7.
- Greedy loop from the mean column. While max_i ‖C_i − r_i‖ > τ and m < m_cap, add the argmax node and form
  L((i,e),j) = (C(e,i) − C(e,z_j))/(t_i − t_{z_j}) over non-support i, of size (N−m)K × m. Call `ZGESVD('N','A')`,
  take w = conjg(VT(m,:)), re-evaluate. Caps: m ≤ |half| − 1 for half fits, m ≤ N − 2 for the final fit.
- The surrogate keeps the uncompressed scaled support pencils: R(t) = Σ w_j Y_j/(t−t_j) / Σ w_j/(t−t_j), and Y_j at a
  support node. Sizes: N ≤ 49, Loewner at most 48·49 × 30.

## Q2 Sampling

Window k has the limits of `survey_qnm_band:889–890`, c_k = (lo+hi)/2, h_k = (hi−lo)/2. Its node j is
`c_k + h_k*(2*x(d+1−j)−1)`, with x from `chebyshev_lobatto_points(d+1)` and d = `degrees(1)` = 6. This is the
`segment_samples:526–532` expression, so the nodes are bitwise the landed coarse nodes. Level 0 is `mod(j,d/2)=0`
(3/window), level 1 adds `mod(j,d/3)=0` (5/window), level 2 is all j (7/window). Requires `mod(degrees(1),6)=0`.
Start at level 1, or at `rational_max_level` if lower. Each pass:
1. Sample the sorted union X, merging shared endpoints (cache hits within `cache_ulps`). Split by rank:
   A = X(1:2:), B = X(2:2:). Fit R_A and R_B at τ_h.
2. Held-out error e_k: the largest ‖R_A − S‖_F/s over B-nodes in [lo_k, hi_k], and likewise R_B over A-nodes.
   Disagreement d_k: the largest ‖R_A − R_B‖_F/s at window k's unsampled next-level nodes (surrogate only).
3. Flag window k if max(e_k, d_k) > η = 1e-5, or if the polished roots of R_A and R_B in it fail the landed match
   (equal counts, bidirectional within `match_fraction*h_k`, as `:395–404`).
4. If nothing is flagged, fit R on X at τ_f. Flag windows with a non-support residual above τ_f, or whose R roots fail
   the same match against R_A or R_B. Stop when nothing is flagged.
5. A flagged window goes up one level; at the maximum level it is marked for fallback and excluded. At most 3 passes.

Stop rule: no flag and the final fit accepted. Most samples before fallback: 6W+1 = 49, the coarse set the landed path
samples anyway. η bar [M]: unflagged windows reached at most 6.8e-6 (sphere N=33, window 7). Caught failures had
4.0e-5 (axis N=33 window 7, τ_h = 1e-6), 1.5e-4 to 2.9e-3 (axis N=35 overfit) and 0.1–1.2 (17 nodes).

[M] E2 replay of the chosen rule (`logs/e2-*-tau_half=1e-7_start=1.log`):

| Model | Passes: N (flagged) | Samples | Final m | Found/missed/false | Fallback | Max pre-cert gap | gap ≤ 1e-10 |
|---|---|---:|---:|---:|---|---:|---:|
| Sphere | 33 (window 4) → 35 (none) | 35 | 25 | 6/0/0 | none | 5.6e-8 | 2/6 |
| Axis 0.80 | 33 (all 8) → 49 (none) | 49 | 30 | 32/0/0 | none | 5.3e-9 | 7/32 |

Sensitivity [M]: at τ_h = 1e-6 the sphere is unchanged and the axis uses 47 samples, with window 7 falling back (7/7
cached). Starting at all 49 sends sphere window 7 to fallback, because one half fit has a spurious root at
10.287+0.019i (7/7 cached). Every replay outcome was a correct root or a fallback window; none was lost silently.

Why the scratch failures cannot occur:
- **17 nodes at 1e-8 (22/10/10):** one fit used m = 16 of 17 nodes, so its residual was checked at a single node
  (held-out 8.6e-4). Here no fit is used without held-out validation by the disjoint half. At 17 nodes the halves (9/8)
  give held-out 0.1–1.2 and every window is flagged [M]. The final fit keeps at least 2 non-support nodes and is built
  only after both halves pass.
- **1e-4 misses:** those fits stop at m = 8–11 with held-out about 5e-5 (record R2: 17/1e-4 gave 18/14/14). The
  loosest tolerance here is τ_h = 1e-7, and η = 1e-5 refuses 5e-5. With the final tolerance forced to 1e-4 (wrong
  variant) the replay gives 21/11/10 before certification, the candidates displaced beyond the 1e-3·h locality.
  Certification refuses them, the refusal sends the window to fallback, and the landed path finds the roots.

## Q3 Root extraction

`barycentric_spectrum` uses the record's reduction, which removes the common-block kernel. With δ_j = 1/(t_j − σ),
K_j = w_j δ_j Y_j and C = Σ_j K_j = −N(σ), form M of order nt(m−1) with blocks
M_ij = δ_i δ_ij I − (δ_i − δ_m) C⁻¹K_j, i, j = 1..m−1, using ZGETRF/ZGETRS for C⁻¹[K_1 … K_{m−1}]. Call
`ZGEEV('N','N')`, keep |θ| > 128ε, and set t = σ + 1/θ, ω = c + h t. Use σ = 0.11+0.23i (t units); on ZGETRF
info ≠ 0 or a non-finite entry, retry with σ = −0.27−0.19i; if both fail, the whole band falls back.

[M] E3B: in-ellipse candidates equal those of the (m+1)·nt arrowhead ZGGEV pencil, 6/6 and 32/32; unpolished
eigenvalues differ by at most 4.7e-7, the same as between the two shifts. [M] Accelerate, one thread, ZGEEV / ZGGEV:
0.847 / 4.480 s at order 992, 0.412 / 1.930 s at 704, 0.081 / 0.427 s at 384. ZGEEV is 5.3× faster at the axis
final size, so `polynomial_pencil` + ZGGEV is not reused for this rule.

Filter: keep candidates inside any landed window's Bernstein ellipse (`window_ellipse`, `:653` applied per window).
Polish with the existing `polish_all` (`:687`): Muller on the smallest eigenvalue of (R(ω), scaled G) through
`model_mu`. Refuse moves beyond `locality_fraction*h_k`; deduplicate at `duplicate_tolerance`. Spurious pole–zero
pairs: none within 0.05 of the band down to τ = 1e-10 (E1); any that survives must still pass polish and true
certification, so no false root can be returned. [M] The chosen rule refused 0 candidates; the sphere max-level-1
variant refused 7 of 15 final candidates and sent window 4 to fallback. The det A zero 5.2155+0.4218i appears as the
surrogate pole 5.21555+0.42170i and causes no fallback (sphere 6/0/0). No pole-based rule is used.

## Q4 Completeness

The independent check is the pair of disjoint half fits. Each validates the other on true samples it never saw (e_k);
they are compared at every unsampled next-level pool node (d_k); their roots must match in every window; and the final
fit's roots must match both. True-evaluation cost: 0. The indirect cost is enough nodes for two fits (33–49, against
the 17 one fit needed in the scratch record). Certification refusal is a further trigger (Q5). Not gates: the argument
principle on the surrogate (it checks the eigensolver, not the approximation) and the node-count sequence (sphere
F/H only). Node counts stay in the result.

## Q5 Fallback

Per-window triggers, all failed checks: e_k or d_k above η at the maximum level; R_A and R_B roots not matching; final
roots not matching R_A or R_B; final residual above τ_f at the maximum level; certification refusing a candidate.
The whole band falls back on a refused sample, both shifts failing, or ZGESVD/ZGEEV info ≠ 0. A fallback window drops
its rational roots and runs `survey_window([lo_k, hi_k], 0)` (`:915–949`), bisection included. Its sampled coarse
nodes are cache hits (`sample_survey_pencil:458–465`, same context and direction): 7/7 at level 2, 5/7 at level 1,
3/7 at level 0. So the landed result is the worst case and the sample count never exceeds dev's.

## Q6 Unstable side

Ruling applied: the stage replaces only the real-band search. The ray loop `qnm_mode_mod.f90:893–908` (`ray_limits`,
`rays_if_no_nodeless`, per-ray floor, `survey_window(ray_limits,0)` with `direction = ±i`) is unchanged, so the unstable
F (f = 0, Im ω = −0.1527) and the `rays_if_no_nodeless` decision (`displacement_qnm_mod.f90:139–140`) behave as in dev.
Incomplete windows come only from landed leaves (fallback windows and rays). A dev-incomplete real window that passes
every rational check returns status 0 instead of 5; the lane reports it with that window's e_k, d_k and match numbers.

## Q7 Integration (all in `qnm_mode_mod.f90` unless noted)

- `qnm_survey_settings` (`:23–35`): `logical :: rational_search = .true.`, `integer :: rational_max_level = 2`,
  `real(wp) :: rational_tolerances(2) = [1.e-7_wp, 1.e-9_wp], rational_held_out = 1.e-5_wp`. Validate at `:821–834`:
  finite, positive, level in 0..2, `mod(degrees(1),6)=0` when on.
- `qnm_survey_result` (`:38–46`): `integer :: rational_samples = 0` and `integer, allocatable :: fallback_windows(:)`
  (window indices). `sampled_qnm_report` (`:105–114`): `logical :: rational = .false.`, `complex(wp), allocatable ::
  support(:), weights(:)`, `integer, allocatable :: fallback(:)`; `info%model(:,:,1:m)` holds the support pencils.
- `sampled_qnm_roots` (`:267`): optional `band(2)`, rule 4, survey required; the `:320` count check covers four rules.
  New internal `rational_band` driver, `aaa_fit` and `window_index` (Re ω interval; the outer windows take the ellipse
  overhang). `model_mu` (`:661`) calls `barycentric_matrix_value` when `info%rational`. `model_roots` (`:634`) calls
  `barycentric_spectrum` with the union-ellipse filter for rule 4. Polish start offsets and the certify finite
  difference use the global `info%half` (5.65e-6, adequate). Locality in `polish:682` and `certify:769` becomes
  `locality*window_half`, with `window_half = abs(info%half)` for rules 1–3 (identity) and h_k for rule 4.
  Certification runs per window; one refusal drops that window's rational roots and marks it for fallback.
- Module procedures beside `polynomial_matrix_value` / `polynomial_pencil`: pure `barycentric_matrix_value(values,
  nodes, weights, t)` and `barycentric_spectrum(values, nodes, weights, shift, t, status)`.
- `survey_qnm_band` `:888–892`: if `rational_search`, call rule 4 once on `band`, then for k = 1..W in ascending order
  either run `survey_window(window k)` (fallback) or append window k's rational roots sorted by Re ω; otherwise run
  the landed loop. `append_roots`, moved from `survey_window:941–948`, serves both paths. Rays follow, unchanged.
- `src/tool/lapack_interfaces_mod.f90`: interface blocks for `zgesvd` and `zgeev`. No other source file changes;
  nothing is deleted (the landed path stays as fallback and as `rational_search=.false.`).
- `tests/qnm/test_qnm_band_survey.f90:146–181`: the probes set `rational_search=.false.` (they pin landed call counts).
- Call order: trial selection → floors (dev; on demand after speed 3) → rule 4 → per-window append or fallback → rays.

## Q8 Cost

Per-call [M] from the W-8 phases: sphere sample 0.820 s, cert 1.168 s, floor 0.480 s, prep 5.97 s; axis 1.082, 1.386,
0.741, 5.92 s. Certification calls [P] = roots + roots with pre-cert gap above 1e-10.
CPU [P]: axis spectra (orders 480, 448, 640, 576, 928) about 1.7 s from the bench, 2.5 s with polish and AAA; sphere 0.3 s.

| Model | Dev calls floor/search/cert, wall | Rational calls floor/search/cert [P] | Wall [P] (dev floors) | No upfront floors [P] |
|---|---|---|---:|---:|
| Sphere | 40/67/9, 90.85 s [M] | 40/35/10 | 19.2+28.7+11.7+6.0+0.3 = 65.9 | 46.7 |
| Axis 0.80 | 60/93/56, 232.05 s [M] | 60/49/57 | 44.5+53.0+79.0+5.9+2.5 = 184.9 | 140.4 |
| Unstable [P] | 50/125/16, 154.3 s (12 windows) | 50/49–89/13 | 6+0.78·(112…152) = 93–125 | −39 |
| SLy_SRq [P] | 40/85/8, 100.8 s (12 windows) | 40/35–49/8 | 6+0.71·(83…97) = 65–75 | −28 |

Unstable: real band 35–49, plus up to 26 if the near-axis window [4.54, 5.95] fails a check (degree 12 adds 6; two
bisection children add 10 coarse and up to 12 fine). Rays unchanged: 14 samples, about 3 certification calls. The last
column removes all floor calls (50 and 40). Per-call averages are (wall − 6 s)/calls from `qnm_survey_degree6.md:110–113`.
Reused samples per fallback window: 7 at level 2 (every η = 1e-5 replay), 5 at level 1, 3 at level 0.

Certification limit at axis 0.80: 32 roots × ≥ 1 checked call × 1.386 s = 44.4 s, plus 5.9 s setup = 50.3 s. That
leaves 9.7 s, about 9 samples, below the 33-node start. 60 s is out of reach there; certification belongs to speed step 3.

## Q9 Acceptance bars (implementation lane, Codex sol)

- **A1 parity.** 401×8, N1 K100, band [0.3, 11.6]: sphere e_c = 2e15; axis 0.80; unstable e_c = 2.616481053e15 with
  rays [0.02, 0.60]; SLy_SRq. Compare each against the same tree with `rational_search=.false.`, matching one-to-one
  within 1e-3·h. Bars: complex relative gap |Δω|/|ω_dev| ≤ the larger of the two per-root certification tolerances;
  equal pole and equator nodes; found/missed/false = all/0/0; incomplete windows ⊆ dev's (a cleared one is reported per
  Q6); survey calls below dev's on each model; samples ≤ 49. Print `rational_samples`, `fallback_windows`, survey calls.
- **A2 identity.** `rational_max_level = 0` on the sphere: every window falls back (3 cached each), and root lines,
  estimates and survey call counts are byte-identical to `rational_search=.false.`.
- **A3 wrong variant.** `rational_tolerances(2) = 1e-4` on axis 0.80: `fallback_windows` non-empty and A1 still holds at
  32/32. If no window falls back, or a dev root is missing, the design is refuted.
- **CTest rows**, once, serialised under the suite lock. `test_qnm_band_survey`: CI 201×6 pins unchanged (shooting 2e-3,
  scratch 1e-9), plus two new checks on the 2×2 probe diag((ω−z_k)/(ω−p)), z = 1.2−1e-4i and 1.7−1e-5i, p = 1.5+0.2i,
  band [1, 2]. (a) Defaults: both roots within 1e-12, no fallback, ≤ 49 samples. (b) `rational_max_level=0`: every
  window falls back and both roots are still returned; this must fail if the fallback route is removed.
  `test_qnm_sampled_roots` and the speed-1 B3 list (`qnm_survey_speed1.md:79`): printed root digits identical to dev,
  since rules 1–3 change only through the `window_half` refactor.

## Q10 Risks and falsifiers

- **A root all three fits miss:** falsified by any dev root missing outside a fallback window (A1).
- **Replay approximations** (grid rounding; band end 11.6 instead of the production 11.537): counts may shift by one
  level. Cheapest check: A1 prints the levels per window.
- **Noise plateau above 1e-10** on tabulated EOS or (5,0): τ_f becomes unreachable and windows fall back (safe, slower).
  Cheapest check: the final m and gap for SLy_SRq in A1.
- **Certification calls above dev** (predicted 57 against 56 at axis): cost, not accuracy; check the A1 count.
- **Cubic ZGEEV growth:** the cap m ≤ 47 gives order ≤ 1472 at nt=32, about 3.5 s [P]; check the A1 CPU time.
- **Bitwise cache reuse:** node expressions diverging by more than 8 ulps make A2 fail at once.

## Reuse search and added routines

Searches: `rg -n -i 'aaa|barycentr|loewner|froissart|rational' src tests -g '*.f90'`; `rg -n 'zgesvd|zgeev|zheev|dgesvd\('
src tests`; `rg -n 'function .*matrix_value|subroutine .*pencil\(|subroutine model_(roots|mu)|subroutine (polish|certify|keep|take_sample)\(' src tests`.

| Added | Nearest body | Why it cannot serve |
|---|---|---|
| `aaa_fit` | `segment_model:548`, `circle_model:589` | Polynomial coefficients cannot place the near-axis poles that force landed splits. `toolkit_mod.f90:109–155` and `spectral_hub_mod.f90:175` are real scalar Lagrange forms with fixed weights. |
| `barycentric_matrix_value` | `polynomial_matrix_value:1006` | Clenshaw/Horner has no shared rational denominator. |
| `barycentric_spectrum` | `polynomial_pencil:1026` + ZGGEV `:644` | A polynomial linearisation cannot carry 1/(t−t_j); ZGGEV on the arrowhead is 5.3× slower [M]. |
| `rational_band`, `window_index` | window rule `:360–415` | Nested Chebyshev degrees have no disjoint cross-validation. Reuses `take_sample`, `polish_all`, `certify`, `keep` unchanged. |
| `append_roots` | moved from `survey_window:941–948` | Not new; both paths call it. |
| `zgesvd`, `zgeev` interfaces | `dgesvd`/`zggev` (`lapack_interfaces_mod.f90:92,110`) | Real-only, or QZ (Q3 timing). Null-vector call pattern follows `axisymmetric_neutral_mod.f90:522–524`. |

Deviations from the production route, each justified above: rational model instead of the windowed Chebyshev model
(poles); disjoint cross-validation instead of the nested 6/12 match (AAA supports do not nest); ZGEEV instead of ZGGEV
(measured); rays keep the landed path. Nodes, cache, polish, certification, node counts and floors are the production
routines. The Celephais direct quadratic eigensolve is not used.

## Reproduction
From this directory, with `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=VECLIB_MAXIMUM_THREADS=1`:
```sh
python3 replay_design.py e1
/bin/sh run_variants.sh
python3 replay_design.py e2 sphere tau_half=1e-7 start=1; python3 replay_design.py e3b rotating
gfortran -O2 bench/zggev_bench.f90 -framework Accelerate -o bench/zggev_bench && bench/zggev_bench
```
[M] E1 77.65 s, 5.34 GB peak RSS (dense AAA at τ = 1e-12, m = 90); E2 rotating 6.85 s, 0.27 GB; bench 18.24 s, 0.17 GB.
No GRASS build or run.
