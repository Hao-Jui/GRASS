# IL QNM batch 1

Detached base `df6ec45`. Release with the CI panel, gfortran 15.2.0 and Accelerate.
Reference surveys use 401 × 8, MDIV 41 and one thread. The nested identity uses 201 × 8.
Walls are single-run loaded-host measurements. Re gaps are relative to the reference magnitude and Im gaps are absolute.
The selected proposals are from `il_math_study.md` §2.1 and `il_math_study_2.md` §§2.5 and 2.7, use 1.

## 1. Corrected certification

| Base route in `qnm_mode_mod.f90` | Reaching callers | Accepted frequency |
|---|---|---|
| Seed `:561` → `certify` at `:1059` | Seeded IL and displacement solvers, synthetic fixtures | Model finite difference drove acceptance. Publish the exact step for outgoing coefficient-form IL and the measured model step for displacement. |
| Window and circle `:621,650` → `certify_all` at `:1051` | IL and displacement windows, displacement rays, analytic and refusal fixtures | Same acceptance and caller rule. |
| Hermite and rational bands `:1214,1603` | IL, displacement and synthetic band surveys | Same acceptance and caller rule, including the fallback windows at `:1855`. |
| Newton `:416–423` | Direct outgoing IL at `potential_qnm_mod.f90:2116` | Exact slope, already returns the next frequency. |
| Muller `:357–365` | Model polish at `:1015,1018`, IL at `potential_qnm_mod.f90:2134`, displacement at `displacement_qnm_mod.f90:1214` | Quadratic interpolation, already evaluates the update. |

In the table, line numbers are at `df6ec45` and paths are under `src/qnm/`. The shared rule is now at
`qnm_mode_mod.f90:1153–1160`. Synthetic and other model-only IL callers retain the evaluated frequency.
The eigenvector, margin, rcond, status and step estimate describe the evaluated point within the prescribed
relative stop tolerance of the reported point. Floor certificates above the stop tolerance retain their evaluated
frequency. The Hermite refit uses those evaluated frequencies as cache keys. Applying the correction before the
refit used 35 LUs in place of 27, so the superseded spherical block run was stopped and the update moved to return.

Functions added: zero. The reuse search was
`rg -n 'subroutine (certify|sample_survey_pencil|smallest_qnm_eigenvalue|finish_evaluation|prepare_potential_survey_trial)|call certify' src tests`.
The exact slope at base `potential_qnm_mod.f90:1147–1157` moved into `smallest_qnm_eigenvalue` via optional
arguments. The survey uses its existing split callback and the seeded path its existing pencil callback with an
optional derivative. The reflection and preparation changes extend the bodies at base `potential_qnm_mod.f90:158,367`.

### G1. IL sphere, N1 and m = 2

| Comparison to the archived exact-slope Newton roots | Count | Max Re gap | Max Im gap | Bar on each |
|---|---:|---:|---:|---:|
| Final, below 10 | 9 | 2.8198e-14 | 4.9506e-15 | 1e-13 |
| Final, above 10 | 2 | 6.7498e-16 | 5.9927e-15 | 1e-12 |
| Scratch model-slope substitution, below 10 | 9 | 2.8198e-14 | 4.9506e-15 | 1e-13 |
| Scratch model-slope substitution, above 10 | 2 | 6.7498e-16 | 5.9928e-15 | 1e-12 |

All 11 node pairs match the uninstrumented base. Base → final: 27 → 27 LUs, 57.68 → 52.70 s wall,
56.96 → 52.48 s CPU. The one-run model-slope substitution also meets the bar at the three one-call roots.
It supplies a different correction, visible in the last printed digits, but does not discriminate these slopes at
the prescribed bar. Proposed ruling: accept the measured positive result and keep the exact callback.

Known answer: `scratch/tools/replay_study.zsh` reapplied the archived `instrument.py` overlay to `df6ec45`
for the `taylor_n1_sphere.log` replay. For 4.857381, 7.128529 and 10.526808,
`awk -f scratch/tools/g1.awk scratch/tools/g1_reference.tsv scratch/logs/base-n1-study-overlay.log`
gave Im gaps 5.0538e-12, 2.6037e-11 and 7.9379e-11. The uninstrumented archive gave 1.1811e-12,
3.5915e-12 and 7.9378e-11. Both returned 11 roots with 27 LUs.

### G2. Other callers

The displacement probe at axis 0.80 used the recorded survey driver and the tighter Muller reference
(status 0 in 8 iterations). The gap near 0.39175 fell from 3.74943e-11 to 1.77388e-12.
Displacement opted in for surveys and seeded solves. The synthetic seed and window gave exactly
`1.5 + 0i` with the proposed model step and with the evaluated return, so they retain the evaluated point.

| Row | Roots before → after | Class changes | Max relative move | Bar |
|---|---:|---:|---:|---:|
| Displacement, N1 axis 0.80 | 32 → 32 | 0 | 9.874864190e-11 | 1e-10 |
| Synthetic window, exact fixture | 1 → 1 | 0 | 0 | 1e-10 |

Displacement max Re gap 8.341916863e-11 and max absolute Im gap 1.950483223e-10.
Base → final: 67 → 67 LUs, 176.15 → 127.57 s wall, 172.88 → 127.49 s CPU.

## 2. Reflected spherical branch

For finite uniform backgrounds the exact test is `Omega_e == 0`
(`potential_qnm_mod.f90:180–182,194–210`). Uniform spherical spin initialization sets literal zero
(`spin_updates_mod.f90:107–117`). The rotation solver checks a missing spin away from unity and normalises
`Omega_e` (`rotation_solver_mod.f90:78,95,186`). The survey compares with zero directly, including for
slow spin. It retains the signed independent reflection check when requested.

| G3 row | Signed lists | Actual LUs before → after | Printed branch LUs before → after | Wall s before → after | CPU s before → after |
|---|---|---:|---:|---:|---:|
| N1 spherical properties block | Both byte-identical, 11 each | 54 → 27 | 27/27 → 27/27 | 103.77 → 53.46 | 103.31 → 53.24 |
| MPA1 axis 0.88 | Both byte-identical, 10 and 8 | 98 → 98 | 69/25 → 69/25 | 149.49 → 153.72 | 149.15 → 152.81 |
| N1 axis 0.999, forced copy | Direct bytes equal, all 11 reflected frequencies changed | 55 → 28 | 28/27 → 28/28 | 109.74 → 56.73 | 109.54 → 56.41 |

The rotating total includes 4 LUs in the independent check both times, with Gram gap 0 and pencil gap
8.19e-16. Sphere actual setups 1 → 1, printed 1/0 → 1/1. At axis 0.999 the equator spun at
70.936632134 Hz, and the first negative-sign frequency changed from 2254.484225 to 2062.703707 Hz.
Named rows were extracted with `scratch/tools/nonradial_rows.awk` and compared with `cmp`.

## 3. Nested trial preparation

The step-1 reference logs selected (6,1) **0 times in 5 selections** (one G1, two spherical G3,
two rotating G3). The axis-0.999 control also selected it zero times in two selections.
Selection precedes the first sample (`qnm_mode_mod.f90:1718–1728,1812`). The (6,1) preparation
uses columns 1:7 and 10:16 of a valid (8,1) preparation, keeps the large Gram for the repeated
reflected selection and leaves native preparation for an invalid large setup (`potential_qnm_mod.f90:403–444`).

| G4 row | Roots and classification | Pencil, first and second derivative, Gram gaps | Setups before → after | LUs before → after |
|---|---|---|---:|---:|
| N1 sphere, 201 × 8, five frequencies | Identity check | All zero | | |
| N1 axis 0.99, 201 × 8, five frequencies | Identity check | All zero | | |
| N1 sphere, 401 × 8, Gram cutoff 12, (6,1) | 11 → 11, all node pairs equal | Root relative gap 0, bar 1e-12 | 2 → 1 | 27 → 27 |

The existing `nested_check` driver compared the production preparation against the native (6,1)
preparation at Re(ω) = 1.2, 1.6615, 3.5, 7 and 10.5 with Im(ω) = 0.0001 Re(ω).
The forced cutoff uses existing survey settings in the scratch driver. Step 2 → final wall
54.55 → 49.54 s, CPU 54.25 → 49.24 s, RSS 1,047,101,440 → 796,622,848 B.

## G5. Tests by reach and sentinels

CTest used `-j 1` with the standard rows and a scratch working directory. The EOS fixture was
supplied by the checksum-matched table and excluded with `-FA '^NeutralEOS$'`.

| Rows | Result |
|---|---|
| `test_potential_qnm`, `_survey`, `_survey_rational`, `_rotating` | 4 passed |
| `test_qnm_sampled_roots`, `test_qnm_band_survey`, `test_displacement_survey_loewner`, `test_displacement_qnm`, `test_m0_rotating_qnm` | 5 passed |
| `test_dirac_qnm`, `_loose`, `_unstable`, `_spectrum` | 4 passed |
| `test_quasiradial_block`, `_rotating` and `test_nonradial_block`, `_rotating`, `_off` | 5 passed |
| `test_gr_uniform` properties, `test_m0_rotating` solver rows | 2 passed, both byte-identical to base |

Final CTest was 21/21 including `create_output_dirs`. Base sentinel CTest was 3/3 including the same fixture.
The neutral sentinel strips the printed CPU time at `tests/neutral/test_m0_rotating.f90:98–99`.
The comparisons use `cmp scratch/logs/{base,final}-gr_uniform.properties` and the corresponding
`{base,final}-m0_rotating.rows` files.

## Pins and resources

| Pin or parity row | Old ω | New ω | Gap / bar | Proposed ruling |
|---|---|---|---|---|
| G2 m = 0 displacement, N1 axis 0.80, root 1 | 0.391749830698135293 + 3.72219789450121416e-11i | 0.391749830724440029 + 8.85700403997240593e-12i | 9.874864190e-11 / 1e-10 | Retain the pin and bar. The row passes with 1.25% margin. |

The prior 9.39735e-11 margin candidate compares a different base in `qnm_cert_projection.md:96–108`.
All pin assertions passed in the selected CTest rows.
Builds used the suite lock, Release and `-j 2`. Runs were serial with one BLAS thread. The archive build
completed but the sandbox denied the first timer's RSS query. The worktree build peaked at 535,134,208 B
(40.74 s wall, 59.49 s CPU), with the final incremental build at 526,286,848 B (17.45 s, 17.76 s CPU).
First measured peaks (bytes): IL sphere 852,017,152, displacement 2,152,054,784, properties block
854,491,136, rotating IL 1,115,340,800, forced fallback 1,047,101,440, nested identities 543,293,440
and 543,309,824. The final displacement row peaked at 2,198,749,184 B. The cap is 10 GiB and the
wall budget is four hours. The timed survey processes reported zero swaps.
Base / final CTest wall 60.31 / 398.04 s, CPU 59.93 / 396.68 s, RSS 115,146,752 / 1,041,121,280 B.

The active scratch wrapper was edited during step 1, which restarted part of the sequence and truncated
two logs. The pre-copy spherical rows were recovered from the original stdout. The repeated spherical row
had linked the copy and was used as the after measurement. The MPA1 before row completed again and was
used in the byte comparison. No quiet-host timing repeats were made.

Scope left out: (8,2) fallback, truncation estimates, and the full suite at the dispatcher's check.
