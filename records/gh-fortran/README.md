# GH Fortran port evidence — 2026-11-13

Baseline: e8f49a3. Production extraction now lives entirely in
`src/theory/gh_moments_mod.f90`; formulas and the public equilibrium wrapper
are unchanged. The independent numeric entry is `compute_gh_moments`.
`iso_c_binding` supplies only the intrinsic real-kind constant used to retain
the former accumulator precision; there is no foreign procedure or C++ link.

## Executed checks

- `/usr/bin/time -l /bin/sh /private/tmp/grass-gh-port-baseline.sh` built the
  saved C++ unit test, generated identical-input comparison fixtures and built
  and ran the GR uniform equilibrium at SDIV=401, MDIV=41, MPA1,
  GRASS_E_CENTER=0.8e15. Numerical commands completed; the timing wrapper then
  exited 1 because sandboxed `sysctl kern.clockrate` was denied. It recorded
  14.36 s wall and 13.61 s total CPU, but no peak RSS. No numerical failure
  occurred and this baseline was not rerun merely for resource statistics.
- `/usr/bin/time -l /bin/sh /private/tmp/grass-gh-port-fortran-build.sh`
  configured a fresh Fortran-only CMake tree and built production `grass`,
  `test_gh_moments`, `test_gh_binding` and `test_gr_uniform` with Release,
  deployment target 26.4 and `-j1`. CTest passed both GH tests, 2/2.
  Measured 24.46 s wall, 23.21 s total CPU, 135,970,816 B peak RSS, zero swaps.
- `/usr/bin/time -l /bin/sh /private/tmp/grass-gh-port-compare.sh` compared 46
  cases using exactly the same saved double inputs. All status codes and
  node counts matched exactly; maximum absolute difference 1.262545623603728e-12,
  maximum scaled difference `abs(new-old)/(1+abs(old))` 1.2625456236034534e-12,
  below the existing 2e-10 test tolerance. Includes Kerr/Schwarzschild, signs,
  unit rescaling, nonzero B2, powers 1/2/8, degrees 1/3/8, fit truncation,
  invalid inputs and rank failure. C++ long double had 53 mantissa bits here.
  The baseline and new GR uniform properties files are byte-identical,
  including all GH values, spreads and fitted coefficients. Measured 0.96 s
  wall, 0.53 s total CPU, 71,090,176 B peak RSS, zero swaps.
- `/usr/bin/time -l /bin/sh /private/tmp/grass-gh-port-make-check.sh` built a
  fresh Make production executable and ran `make ... all test-unit` against
  the frozen CI panel. All unit targets passed, including both GH tests.
  Separately compiled precision/CI parameters/GH and both GH programs with
  `-O0 -g -fcheck=all -finit-real=nan`; both passed. This checks the new
  array-shape refusals, empty/scalar inputs, power/degree boundaries, NaN/Inf,
  stale-output clearing and rank failure under runtime bounds checks.
  Measured 25.18 s wall, 23.28 s total CPU, 134,266,880 B peak RSS, zero swaps.

Compilation estimates were below 512 MiB, fixtures below 32 MiB, and the
401x41 equilibrium below 256 MiB (approximately 16,441 nodes times 100 double
arrays = 13.2 MB plus other workspace). Jobs ran sequentially with
OMP_NUM_THREADS=1 and VECLIB_MAXIMUM_THREADS=1. Preflight found 5,560 MiB
existing swap and a morning Jetsam report; no memory-heavy job was stacked.

The first comparison link attempt used `bin/libgrass_ci.a`, but CMake emits
the CI archive at `build/libgrass_ci.a`. The link-only failure is retained in
`comparison-link-path.log`; correcting the verified path required no source
or numerical change. Debug warnings concern deliberate exact comparisons
against coordinate endpoints and scalar-field zero; the old behavior is
preserved. Other archive warnings report existing symbol-free modules.

## Reproduction and scope

The compact logs and before/after properties are retained here. Captured log
trailing spaces and final blank lines were normalized; numerical text is
unchanged and the properties files still compare byte-for-byte. The disposable
[comparison recipe](compare_implementations.sh) reconstructs the historical
C++ oracle from Git, builds the current committed Fortran library and compares
the same 46 cases. It generates C++ files only in its temporary directory;
the production build needs no C++ compiler/runtime. The assembled recipe was
shell-syntax checked; its component commands were executed above, but the
assembled recipe was not rerun as a redundant whole.

For normal checks, use `ctest --test-dir build --output-on-failure -R
'^test_gh_(moments|binding)$'` or `make test-unit`. The legacy name
`test_gh_binding` now tests the Fortran parameter wrapper.

Falsifiers checked: changed critical GH numerical behavior, accepted malformed
shapes or nonfinite inputs, stale outputs after refusal, changed equilibrium
properties, C++ source/build requirements or a C++ runtime dependency in the
new executable. None occurred. Allocation exhaustion was not deliberately
forced. Other equilibrium/EOS/theory combinations and quad builds were not
rerun; neither formulas nor the equilibrium solver changed. Neutral solvers
are planned only, with no neutral numerical result claimed.
