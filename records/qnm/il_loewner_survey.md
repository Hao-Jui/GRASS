# IL survey with a Hermite–Loewner metric model

Base for the retest is `214a538` (surface density moments). The model samples the outgoing
coefficient-form pencil on nine global Chebyshev–Lobatto frequencies. It fits
\(M=S-D\) and restores the exact Cowling pencil \(D\) at every model evaluation.
The full evaluator returns both \(\lambda=i\omega\) derivatives from the existing
metric factorization. The second derivative uses one additional backsolve with
right-hand side \(b''-2A'U'-A''U\).

The archived H experiment returned 11, 15 and 12 candidates on A, B and C at
K = 9 with either jet order. Its largest candidate gaps across the three bands
were \(5.46\times10^{-5}\) for Hermite-1 and \(1.57\times10^{-5}\) for Hermite-2.
The nominated H2 and H1 guard each draw from the same nine full snapshots per
band, or 27 metric LUs for A–C. The guard uses no extra full snapshots. See the
[reproduced H data](il_surrogate_repro.md#reproduction).

## Survey rule

The full and Cowling samples, including derivatives, are Gram-diagonal scaled
and transformed to the normalized band coordinate. `aaa_fit` shares support
selection, SVD and barycentric evaluation with value-only AAA. Confluence
supplies pole terms up to order three and matches the value and both derivatives
at nonsupport nodes through the equations for \(N-MQ\), \((N-MQ)'\) and
\((N-MQ)''\), where \(Q\) is the barycentric denominator. Complex reflection
applies `-conjg` to the pencil and both \(\lambda\) derivatives.

A refused or invalid full sample, failed fit or H2 normalized off-support training
residual above `rational_held_out` (default \(10^{-5}\)) returns the band to
native windows. A model failure at a scan point or during the existing
certification can return that window to native sampling. The reported Loewner
condition is that of the selected column-equilibrated support fit. The global
training residual cannot locate an inaccurate window. The reproduced condition
on A was \(2.94\times10^{12}\) and the measured C error varied with K, so neither
condition nor a model-size change is a certificate.

The main scan uses 400 real points. The guard uses the same sampler and fitter
with the first derivative, on a half-mesh-shifted scan. It matches guard candidates
one-to-one to retained roots within 2% of one window half-width. An unmatched
guard candidate sets the corresponding window incomplete and the survey status
to `NEUTRAL_BRANCH_LOST`. Both fits share the nine samples and can share a blind
spot. G5 is the only test of the guard's detection of a withheld proposal.

## Second caller interface

An existing `survey_qnm_band` caller can supply `split=` with this explicit
interface, in addition to its existing trial, evaluation and node callbacks.

```fortran
subroutine survey_split(state, omega, status, factorizations, pencil, pencil_dlambda, pencil_dlambda2, &
    exact, exact_dlambda, exact_dlambda2)
  import :: wp
  class(*), intent(inout) :: state
  complex(wp), intent(in) :: omega
  integer, intent(out) :: status, factorizations
  complex(wp), allocatable, intent(out), optional :: pencil(:,:), pencil_dlambda(:,:), pencil_dlambda2(:,:)
  complex(wp), allocatable, intent(out), optional :: exact(:,:), exact_dlambda(:,:), exact_dlambda2(:,:)
end subroutine survey_split
```

All requested matrices are in the unscaled basis of the selected trial and the
frequency convention of that caller. First and second derivatives are with
respect to \(\lambda\). A training evaluation requests all outputs. An
evaluation with only `exact` requests D at zero metric LUs. With no cheap part,
leave every `exact*` output unallocated and the survey takes \(D=0\). With D
present, both requested D derivatives must be allocated. `factorizations`
counts actual metric LUs even on failure. `status` uses `neutral_result_mod`.
Displacement currently supplies the existing three callbacks.

## Callback-free identity

The original `8043f3c` comparison changed three `SURVEY_ROOT` lines and
`SURVEY_SURFACE_WEIGHT`, which derives its shift from the first certified root.
The tolerance and cap defaults were unchanged. Isolated scratch replacements in
the same Release build gave:

| Replacement in the original Loewner tree | Non-timing lines different from base |
|---|---:|
| Original value-only `aaa_fit`, including the original SVD workspaces | 4 |
| Original `rational_mu`, with the Hermite callback built separately | 4 |
| Original value-only `barycentric_matrix_value` at its native call sites | 0 |
| Shared accumulator with separate repeated-pole preparation | 0 |

The first two controls reproduced the same four lines. The third isolates the
extended `barycentric_matrix_value` (`a68c804:src/qnm/qnm_mode_mod.f90:1746`).
Adding the higher-order branch changed GFortran's optimized native evaluation
inside `rational_mu` (`otool -tvV` showed a different floating-point instruction
sequence). The fix keeps the simple-pole loop and accumulates repeated-pole
derivative terms as a numerator correction, with the same denominator and
scalar weight evaluation for both forms.

## Rebase

`git rebase 214a538` yielded three conflict hunks:

1. `potential_qnm_mod.f90` `evaluate_potential_form` block allocation and node
   inclusion. Kept the Cowling bypass and included dev's density-only nodes.
2. Same routine, source and phase derivatives. Kept `(sources+density_rhs)/chi`.
   The first and second regular pole derivatives run inside the fluid condition.
   Density-only nodes enter the phase derivatives with zero regular derivatives
   and no reads from uninitialized fluid slopes. This fix was folded into the
   evaluator commit. The survey commit then replayed the same two conflicts and
   reproduced the previously resolved final tree byte for byte.
3. `test_potential_qnm.f90` namelist. Kept `pointwise_search`, `survey_measure`
   and `survey_hermite_samples`.

The dev namelists `potential_qnm_survey.nml`, `qnm_sampled_roots.nml` and
`potential_qnm_rotating.nml` are byte-identical to `214a538`. G5's pin came
from this base's reflected band.

## Reproduction

Use separate git archives, copy `tests/CI/para_panel.f90` to `src/para_panel.f90`
in each archive, configure `cmake -S "$export" -B "$export/build"
-DCMAKE_BUILD_TYPE=Release` and build with `-j 1`. CTests set one BLAS thread.
The measurement harness is available from `git show
816cc70:tests/qnm/il_loewner_gates.sh`, with the matching `il_loewner_run.sh` and
`il_loewner_compare.awk` in that commit. They were removed from the final tree.
The runner holds `/tmp/GRASS-suite.lock.d`, uses `/usr/bin/time -l` and watches
process-tree RSS. Raw logs are in `/tmp/grass-il-rebase.b8Fz5n/logs`.

Use harness modes `base` and `new` on the respective archives. The G1
`form-second` mode registers a separate scratch CTest. G2 runs base then new
with `ctest --test-dir "$export/build" -V -j 1 -R '^il_loewner_(a|bc|d)$'`.
Inputs are N1_K100, `e_c=2e15`, 401 radial nodes, eight rays, `m=2`, trial
`(8,1)`. Rotation starts from sphere and advances by axis steps of 0.04.
A and D use the single-band entry point. B and C use the background entry
point. Direct bands are `[0.3,11.5]` and C starts at the reflected cutoff.
G5 patches the scratch pre-certification proposal list once. The three
sentinels use the G7 capture for the new side of the stdout comparison.

## Rebased gates

G1 passed all six relative Frobenius checks of the second lambda derivative.
One LU per analytic sample, 50 assertions passed and 57.71 s including fixtures.

| Band | Signed frequencies | Relative Frobenius gaps |
|---|---|---|
| A | 1.5, 7.5 | `7.78485422e-13`, `1.15569607e-10` |
| B | 1.5, 7.5 | `1.58979756e-12`, `5.69809838e-10` |
| C | −3.0, −7.5 | `5.19181381e-13`, `5.54991768e-11` |

| Band | Found / missed / extra | Max relative frequency gap | Metric LUs base → new | Survey wall s base → new | Speedup |
|---|---:|---:|---:|---:|---:|
| A, spherical | 11/0/0 | `8.603317e-11` | 54 → 29 | 62.667561 → 43.272525 | 1.4482× |
| B, 0.88 direct | 15/0/0 | `9.983519e-11` | 67 → 38 | 76.981336 → 56.097205 | 1.3723× |
| C, 0.88 reflected | 12/0/0 | `9.011795e-11` | 61 → 30 | 65.503827 → 41.398538 | 1.5823× |
| D, 0.80 direct | 17/0/0 | `9.041665e-11` | 66 → 42 | 74.939468 → 60.233170 | 1.2442× |

G2 pairs roots one-to-one with both node counts equal. Every retained root
passed `certify` at `1e-10`. All four bands had zero fallback and incomplete
windows. A–C used 97 metric LUs versus 182. The owner withdrew the speed bar.
Quiet-machine timing repeats are the dispatcher's.

| Band | Equilibrated Loewner condition | Training gap for M | Held-out relative Frobenius gap for S |
|---|---:|---:|---:|
| A | `2.912868e12` | `1.758169e-8` | `8.881386e-7` |
| B | `1.296340e7` | `4.515828e-6` | `1.218025e-6` |
| C | `3.562383e8` | `6.519222e-8` | `1.495443e-7` |
| D | `9.685411e6` | `5.619935e-6` | `3.104908e-6` |

Held-out S uses Gram-diagonal scaling at certifier evaluations.

G5 used the C base pin `2.288741504533624+0.006056801502360446i`. The scratch
attack removed `2.288737677909974+0.006057195478998665i` before certification.
It returned 11/1/0 and `NEUTRAL_BRANCH_LOST` with the correct incomplete window
`[2.163643496146574,3.330688059128252]`, 28 LUs and 43.202721 s. Extra guard LUs
were zero against the 4.65-LU budget (15% of 31 LUs saved on nominal C).

G6 stops landing. `test_qnm_band_survey.f90:292` printed a `SURVEY_SPECTRUM`
gap of `5.746E-16 → 5.768E-16`. This was the only non-timing difference across
the three sentinels. The body and address-normalized instructions of
`barycentric_spectrum` matched. The runtime cause remains unisolated. Hold
landing and isolate the spectrum-probe drift before retesting the strict gate.
G7 passed 8/8 targeted CTests and both fixtures. Peak rebased RSS 902,692,864 B.
The G4 starved and table-EOS measurements remain in `816cc70` on the older
operator. The full suite and quiet timing repeats are left to the dispatcher.

## Reused bodies and source identity

Search `rg -n 'call (survey_qnm_band|aaa_fit|evaluate_potential_form|rigid_admission)|barycentric_matrix_value\(' src tests -g '*.f90'`
and `rg -n 'Loewner|confluent|barycentric|secant' src tests wolfram -g '*.f90' -g '*.wls'`.
The extracted `certify` body is byte-identical to `214a538` and `8043f3c`. SHA-256
`7004ff09e1f616cc1ba0117c9300bbf76bd2bd782c19a280c85ebb0359bb9b25`.

| Added routine | Nearest body and reuse |
|---|---|
| `subtract_metric_derivative` | Extracted from `evaluate_potential_form` to apply first- and second-order metric terms on the same packing. |
| `evaluate_potential_survey_split` | Adapts `evaluate_potential_survey_trial` to extra outputs of `evaluate_potential_qnm`. Coefficient-form Cowling uses the same weak projection. |
| `confluent_loewner_rows`, `loewner_weights` | The value-only `aaa_fit` rows lack derivative constraints. Both paths use the extracted SVD. |
| `hermite_band`, `scan_hermite_model` | `rational_band` lacks the derivative fit and exact callback. These helpers reuse `aaa_fit`, `rational_mu` and `muller_qnm_root`. |
| `evaluate_hermite_pencil`, `hermite_matrix_value` | `barycentric_matrix_value` owns the shared sum. The repeated-pole kernels contribute a numerator correction. The pencil evaluator adds the exact callback output. |
| `mark_incomplete` | Extracted the existing `survey_window` update so guard and native refusal use the same result field. |
| Test `second_form_check`, `split_cowling_check` | Extend `test_potential_qnm.f90` `route_check` to the second derivative and Cowling shortcut. |
| Test `prepare_known_trial`, `evaluate_known_trial`, `known_nodes`, `known_split` | Use `test_qnm_sampled_roots.f90` `known_pencil` to test D absent and forced split refusal. |

Codex ran `wolfram/verify_qnm_hermite.wls` under the RSS watchdog before rebasing.
It passed the `A U-b` second derivative, both phase signs, the pole second
derivative and all nine confluent entries. The independent `derivative_audit`
agent checked the metric backsolve and reflected derivatives.
