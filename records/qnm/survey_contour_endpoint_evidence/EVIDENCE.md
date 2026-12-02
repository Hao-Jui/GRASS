# SLy_HP contour endpoint experiment

2026-12-02. Source 2f38e9513e77b2b1057132cc62107ae95e1d2ca7, clean detached checkout.
Plan
1. Preflight local dependencies, input hashes, lock, memory, and build the pinned static library in scratch.
2. Use the archived driver's warm start and native projection selection. Expose private coefficients and solved RHS in a scratch copy. Check the fixtures before any physical matrix.
3. Stream native rows in their original coordinates and enclose arithmetic independently. Form the prescribed cap and fixed scale. Use block complex LU and explicit triangular factors. Verify the native and reconstructed metric solve residuals and Schur overlap at A.
4. Price and record the singleton residual. Proceed to B on a pass only, with the fixed permutation, full-segment curvature, and phase budget. Stop at the registered limits.

Expected memory
Native factors 16*(7*401*160^2+2*401*160^2)+ borders and setup; estimated <4 GiB for the native pass.
One complex pilot factor 16*(7*401*160^2+2*64003*67+67^2) = 1287041456 bytes. Reserve <8 GiB including setup and work arrays. Stream replay and old factors. Hard cap 10 GiB.
Serial library build estimated <0.6 GiB peak (one compiler, one linker/archiver, no tests or LTO). One thread for runs.

Preflight

```text
2f38e9513e77b2b1057132cc62107ae95e1d2ca7
## HEAD (no branch)
lrwxr-xr-x  1 horay  admin  35 Oct 16  2025 /opt/homebrew/include/mpfr.h -> ../Cellar/mpfr/4.2.2/include/mpfr.h
lrwxr-xr-x  1 horay  admin  38 Oct 16  2025 /opt/homebrew/lib/libmpfr.dylib -> ../Cellar/mpfr/4.2.2/lib/libmpfr.dylib
MD5 (/Users/horay/ptmp/GRASS/src/para_panel.f90) = f5f4daa0a2a4d041726db809cb61afdb
MD5 (/Users/horay/ptmp/GRASS/eos/SLy_HP.dat) = 579eaef5cccd8a128f9c55a43d577f21
MD5 (/private/tmp/grass-contour-endpoint.q4N3MV/input/survey_time_timed.f90) = a4948d143d94cf2507ce155cfb315dfb
MD5 (/private/tmp/grass-contour-endpoint.q4N3MV/input/scratch_timing_mod.f90) = d473937660563665f03972d63fefc450
MD5 (/private/tmp/claude-501/-Users-horay-ptmp-GRASS/a68909b8-7087-4509-85a8-ff66bbbc2839/scratchpad/slyhp_fmode/gamma158/rotation/Res/res.rst) = cfbffa2e986105adc9214259a5a683fc
MD5 (/private/tmp/grass-solver-cost.5knLNT/survey/run.log) = 70bd4656131cb3f7d6f17bb53210a3ea
MD5 (/private/tmp/grass-solver-cost.5knLNT/production-rows-a072664/row4-fixed-release/survey/run.log) = f5dd28e6e3b11d23c26d22415cf6f1e1
```

Initial configure omitted tests/CI sources used to declare the inactive CI target. Reconfigured with the unchanged CMakeLists and read-only source links for tests/eos.

The archived driver is used through the warm shoot. Source expressions for the independent interval replay are lifted mechanically from pinned native arithmetic in scratch.

## Arithmetic contract

- The exact target is the analytic pencil of the native frozen post-setup coefficients. Source expressions are reused for native centres and mechanically lifted in a separate interval replay. MPFR (already installed) only encloses log/exp and the real sine/cosine at a reduced interval endpoint, with the global Lipschitz constant 1 covering argument uncertainty. Basic operations use binary64 nearest arithmetic widened by one adjacent representable value per operation. The infinity node is capped directly and its unused native carrier is kept outside all wet-support arithmetic.
- The 67-column source enters as minus B, the weak return as plus C. The cap uses wet sources, product points, projection sites and nonzero wet-halo stencil support. The positive metric row divisors come from the native max-component rule frozen at A. Trial scales are 1. These arithmetic values define the fixed chart.
- Ordinary complex LU uses within-shell pivoting and a trailing dense 67-by-67 Schur factor. The pencil and error envelope are streamed on replay. A metric pivot is refused if its fill exceeds the shell layout.
- Factor values are treated as exact binary64 numbers. For an inner dimension k the signed product residual uses 2*gamma(4k+4) times an outward L1 product majorant plus (16k+16)*tiny for underflow. These allowances and assembly radii are added outwards. Signed binary64 residuals and pivot statistics are diagnostic only. The reported relative residual uses the complex infinity norm.
- The comparison recurrence uses upper off-diagonal moduli, lower diagonal moduli, and outward positive accumulation. The comparison vector is exactly ones. A separate metric recurrence drops only the trial block to test the Neumann inverse bound for the Schur check. Native and reconstructed metric solve residuals include the coordinate-transport interval and are propagated to componentwise Schur bounds only when the metric contraction is certified.

The first proof link was checked for either a missing library symbol or a generated local-call mismatch. The undefined `_closure_terms_` came from the generated call in `proof/gen_shadow.pl` (the copied native callback is `surface_terms`), confirmed by the generated Fortran and `nm -u proof/obj/shadow.o`. Fixed the scratch call name before any experiment run.

## Controls and build

```text
cd /private/tmp/grass-contour-endpoint.q4N3MV
/bin/zsh -f ./run-locked.zsh "$PWD/build-grass.log" /bin/zsh -f "$PWD/build-grass.zsh"
/bin/zsh -f ./run-locked.zsh "$PWD/build-prototype.log" /bin/zsh -f "$PWD/build-controls.zsh"
/bin/zsh -f ./run-locked.zsh "$PWD/controls.log" /bin/zsh -f "$PWD/run-controls.zsh"
FIXTURE 1 exact residual=   9.7656250000000000E-04 true comparison=   4.8828125000000000E-04 q=   4.8828125000832841E-04
FIXTURE 2 exact residual=   4.0000000000000000E+00 true comparison=   2.0000000000000000E+00 q=   2.0000000000000155E+00
controls_exit 0
controls.log.time:        0.07 real         0.00 user         0.00 sys
controls.log.time:             6799360  maximum resident set size
build-prototype.log.time:       11.27 real        10.92 user         0.38 sys
build-prototype.log.time:           499466240  maximum resident set size
build-grass.log.time:       64.42 real        60.23 user         3.14 sys
build-grass.log.time:           507002880  maximum resident set size
controls.log.watch:max_swap_used_growth_bytes 0
build-grass.log.watch:max_swap_used_growth_bytes 0
build-prototype.log.watch:max_swap_used_growth_bytes 0
MD5 (proof/bounds.f90) = b70acfc2733ad6aacadbc3767adc64af
MD5 (proof/gen_shadow.pl) = 242cf5085e387fd242dd48912358cdc8
MD5 (proof/displacement_qnm_mod.f90) = 2b14f614c931c0baeaa078856c4fe3b2
MD5 (proof/factor.f90) = ddbafab5a9433043e75474ef9f8f836a
MD5 (proof/endpoint.f90) = d1caa9fe579a02ff7ca9e4fb4a00d87b
MD5 (proof/driver.f90) = 57a7fb50967d296c6a8d8e170f4179d5
```

## Endpoint A

```text
cd /private/tmp/grass-contour-endpoint.q4N3MV
/bin/zsh -f ./run-locked.zsh "$PWD/endpoint-a.log" /bin/zsh -f "$PWD/run-physical.zsh"
./contour SLy_HP 0.100 1.0 2.0 401
MD5 (Res/res.rst) = cfbffa2e986105adc9214259a5a683fc
MD5 (eos/SLy_HP.dat) = 579eaef5cccd8a128f9c55a43d577f21
SURVEY_SETUP SDIV refinement rays surrogate   401    1   16  2  1.0000E-01
TRIALS grid metric trial 401 16 64003 67  seconds      7.20556
ENDPOINT_A hz re(z) im(z) r_e    1.8515625000000000E+02   0.0000000000000000E+00   1.4240411550521334E-01   2.3479448843682402E-01
NATIVE_S seconds       1.316153 max element    4.827231105858077E+02
PHASE_CAP       0.348086706303
NATIVE_REPLAY outside exact enclosure / max restored-entry discrepancy / width 0    4.1723251342773623E-07    1.0483860969543459E-03
ORIGINAL_ACTION max discrepancy bound / max width     7.2439895878099173E-09    6.7905057221651088E-07
ALLOCATED_FACTOR disk bytes 1283014720 1718580696  assembly seconds     139.283193
FACTOR seconds / min pivot / growth / stored nonzeros    2.4657879999999999E+00   8.9962016465048589E-03   9.1437150477915496E-0170604180
FILL stored / before nnz / extra nnz 80188420 16043022 54561158
SCHUR plain max difference     1.0118128597309595E-11
PORT_INVERSE_MAX     3.8423789405135693E+02
ENDPOINT_Q q_A / metric_q / lower peak / metric lower peak     4.9704841820817563+110    3.4970903070698102E+92    1.9210248177602489E+37    1.2389731254745541E+37
ENDPOINT_RESIDUAL plain relative / max plain row / assembly radius / dot rounding     1.5085087747903310E-14    4.3956697520689648E-11    1.1008280443183164E-11    1.7601361630318296E-07
VERIFY_SECONDS     160.563427
EQUIVALENCE_REFUSED metric comparison cannot bound the Schur residual
STOP_A
endpoint_exit 0
      312.07 real       308.56 user         1.60 sys
          3238477824  maximum resident set size
memory_free_start_pct 64
peak_rss_bytes 3238477824
max_swap_used_growth_bytes 0
min_memory_free_pct 55

MD5 (run-a/endpoint-a-unfactored.stream) = 6acfa8ab178f3ba1ace55bfb4c68d614
MD5 (run-a/endpoint-a-factors.stream) = fc20076b80ec9ebef33d786bcea7004f
```

**CLOSED at A.** The Fortran field `4.9704841820817563+110` is `4.9704841820817563e110`. The outward absolute triangular recurrence dominates. Its forward pass alone reached `1.9210e37` and the backward pass yielded the displayed upper bound. The largest residual allowance entering the recurrence was dot-product rounding (`1.7601e-7` maximum row, before triangular amplification) versus assembly uncertainty (`1.1008e-11` maximum row). These row-scale diagnostics are distinct from the plain infinity-norm relative factor residual `1.5085e-14`.

The independent row enclosures contained all native and equilibrated evaluations. The original-coordinate action intervals overlapped. The native and reconstructed Schur returns differed by `1.0118e-11` in plain floating point. The metric comparison `3.4971e92` refused the verified inverse used to propagate the residual, so componentwise Schur overlap and its width remain unverified. This is a failure of the prescribed sufficient certificate. No work on B or the edge was performed.

Complex factor allocation was 1,283,014,720 bytes (1.195 GiB), within the preflighted shell layout with 80,188,420 allocated slots. Numerical nonzeros rose from 16,043,022 to 70,604,180. Peak process RSS was 3,238,477,824 bytes (3.016 GiB). Swap growth was zero. Opening case wall/user/system were 312.07/308.56/1.60 s (including scratch I/O) against the approximate 60 s estimate. Assembly, factor and verification were 139.283, 2.466 and 160.563 s respectively. Setup took 7.206 s and the separate native Schur return 1.316 s.

The scratch driver omitted optional `Cont/` export directories. The resulting output-only failures return locally at `src/core/analysis_mod.f90:179–183`, `src/theory/spin_integration_mod.f90:667–671` and `src/core/miscellaneous_mod.f90:133–141`. The equilibrium and both pencils were read from live state, with the 401×16 grid and 67 trials checked before assembly.

Scratch accessors are `contour_setup`, `contour_native_solve`, `contour_borders` and `contour_window` (the native displacement bodies own the coefficients). The main numerical additions are `shadow_window`, `factor_bordered`, `subtract_product`, `compare_triangular` and `verify_schur` with scalar interval primitives. Reuse search `rg -n 'assemble_qnm_field_band|factor_block_banded|apply_block_inverse|displacement_projection_matrix|displacement_surface_matter|apply_displacement_grid_phase' src` identified the native row and border owners. The nearest factor/solve bodies are `src/perturbation/perturbation_grid_mod.f90:1155` and `:1235`; the real embedding there does not retain ordinary complex triangular pivots. No production functions added.

Final checkout and panel verification

```text
git rev-parse HEAD
git --no-optional-locks status --porcelain=v1 --branch
/sbin/md5 /Users/horay/ptmp/GRASS/src/para_panel.f90 src/para_panel.f90
2f38e9513e77b2b1057132cc62107ae95e1d2ca7
## HEAD (no branch)
MD5 (/Users/horay/ptmp/GRASS/src/para_panel.f90) = f5f4daa0a2a4d041726db809cb61afdb
MD5 (src/para_panel.f90) = f5f4daa0a2a4d041726db809cb61afdb
```
