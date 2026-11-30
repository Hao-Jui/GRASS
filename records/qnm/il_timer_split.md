# Target-model IL survey wall split

[M] One release shoot at `5e27a43` on the owner's unchanged 401 × 16 panel (SHA-256
`929b356f2813ca1502f659b899e2c1557b83fab8c2e8a503c31a943b21eee7b1`).
The starting model printed “Mode surveys skipped…” and the target selected trials (12,3)
for both signs, with 23 and 17 roots and zero incomplete windows. The target IL pair
took 170.370860 s (55.83% of shoot wall), with +2 at 104.573458 s and −2 at 65.764565 s
inside their signed scopes. The shared native setup was built once and charged to +2.

[M] `/usr/bin/time -l` reported 305.16 s real, 303.59 s user, 0.93 s sys and 3.880 GiB
peak RSS (4,166,189,056 bytes), above the 3.5 GiB estimate and below the 10 GiB cutoff.
Host swapouts grew by zero. The target mode table and both signed subtables differed in the
byte comparison with the uninstrumented reference (364.61 s, 3.25 GiB). Root counts agreed.

The scratch patch ports the IL scopes of Astra's `survey_astra/timer.patch` at `850da43`.
Build commands were `cmake --preset release` and `cmake --build build --target grass -j 2`.
The build and shoot used `locked.sh` and `/tmp/GRASS-suite.lock.d`. The shoot was run in
the evidence directory's `run/`, with `eos` linked to the main tree and the following thread settings.

```sh
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /usr/bin/time -l "$worktree/build/grass"
```

Evidence is under
`/private/tmp/claude-501/-Users-horay-ptmp-GRASS/a68909b8-7087-4509-85a8-ff66bbbc2839/scratchpad/iltimers/`.
It includes `timer.patch`, `build-final.log`, `owner_run.log`, `owner_time.log`,
`run/survey.trace`, `reduce.rb`, `reduction.txt` and `repeats.tsv`. The reference
is `../shoot_skip/owner_run1.log`. Timer helpers and the carrier and key census are
scratch-only. This record adds zero functions.

## Exclusive wall and calls

Each cell gives seconds / completed calls, with — for zero calls. Train includes nine physical knot calls per sign and exact training/refit jets
(32/+2, 26/−2). Cert counts checked physical samples. Exact includes held-out and other exact-only value callbacks. Taylor counts pole-distance scans
and the pencil predictions that ran. Setup and other survey work have sign totals. Solve and jet construction counts are batches, one per derivative
order for each physical solve. Admission counts native requests, including Taylor pole-distance scans.

| [M] Exclusive stage | +2 | −2 | +2 train | +2 cert | +2 exact | +2 Taylor | −2 train | −2 cert | −2 exact | −2 Taylor | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Grid and vacuum coefficients | 0.391 / 1 | — | — | — | — | — | — | — | — | — | 0.391 / 1 |
| Wet mask, response and cut support | 0.476 / 1 | — | — | — | — | — | — | — | — | — | 0.476 / 1 |
| Trials, Gram and density sources | 0.116 / 1 | — | — | — | — | — | — | — | — | — | 0.116 / 1 |
| Velocity response, poles and hull | 0.075 / 1 | — | — | — | — | — | — | — | — | — | 0.075 / 1 |
| Material residues, weak maps and stencils | 5.996 / 1 | — | — | — | — | — | — | — | — | — | 5.996 / 1 |
| Cowling compression | 12.761 / 1 | — | — | — | — | — | — | — | — | — | 12.761 / 1 |
| Admission and pole reciprocals | 0.282 / 2078 | 0.102 / 533 | 0.018 / 41 | 0.036 / 23 | 0.187 / 1758 | 0.040 / 256 | 0.018 / 35 | 0.027 / 17 | 0.044 / 411 | 0.012 / 70 | 0.384 / 2611 |
| Source jets B, B′, B″ | 1.257 / 32 | 1.019 / 26 | 0.360 / 9 | 0.897 / 23 | — | — | 0.354 / 9 | 0.665 / 17 | — | — | 2.276 / 58 |
| Row assembly and scaling | 6.163 / 32 | 4.885 / 26 | 1.334 / 9 | 4.828 / 23 | — | — | 1.301 / 9 | 3.584 / 17 | — | — | 11.048 / 58 |
| Differentiated row actions | 5.794 / 64 | 4.731 / 52 | 1.664 / 18 | 4.130 / 46 | — | — | 1.653 / 18 | 3.078 / 34 | — | — | 10.526 / 116 |
| Physical LU | 17.916 / 32 | 14.619 / 26 | 5.085 / 9 | 12.831 / 23 | — | — | 5.095 / 9 | 9.524 / 17 | — | — | 32.536 / 58 |
| Condition estimates | 6.736 / 23 | 5.243 / 17 | — | 6.736 / 23 | — | — | — | 5.243 / 17 | — | — | 11.979 / 40 |
| Physical solves and RHS packing | 12.392 / 96 | 10.045 / 78 | 3.544 / 27 | 8.848 / 69 | — | — | 3.492 / 27 | 6.554 / 51 | — | — | 22.437 / 174 |
| Nodal and surface jet construction | 8.100 / 96 | 6.558 / 78 | 2.312 / 27 | 5.788 / 69 | — | — | 2.278 / 27 | 4.280 / 51 | — | — | 14.658 / 174 |
| Wet jet interpolation | 8.413 / 32 | 6.818 / 26 | 2.392 / 9 | 6.022 / 23 | — | — | 2.363 / 9 | 4.455 / 17 | — | — | 15.231 / 58 |
| Weak projection S, S′, S″ | 5.413 / 32 | 4.383 / 26 | 1.538 / 9 | 3.876 / 23 | — | — | 1.518 / 9 | 2.865 / 17 | — | — | 9.796 / 58 |
| Exact Cowling D and jets | 0.701 / 1822 | 0.220 / 463 | 0.018 / 41 | 0.010 / 23 | 0.673 / 1758 | — | 0.054 / 35 | 0.007 / 17 | 0.158 / 411 | — | 0.921 / 2285 |
| Taylor pencil prediction | 0.012 / 8 | 0.003 / 2 | — | — | — | 0.012 / 8 | — | — | — | 0.003 / 2 | 0.015 / 10 |
| Signed branch edge | 0.000 / 1 | 0.000 / 1 | — | — | — | — | — | — | — | — | 0.000 / 2 |
| Model fitting and spectrum | 7.324 / 18 | 5.116 / 18 | — | — | — | — | — | — | — | — | 12.440 / 36 |
| Model shift LU | 0.402 / 4 | 0.259 / 4 | — | — | — | — | — | — | — | — | 0.660 / 8 |
| Model shift solves | 0.796 / 4 | 0.590 / 4 | — | — | — | — | — | — | — | — | 1.386 / 8 |
| Model queries and polishing | 0.102 / 2007 | 0.017 / 480 | — | — | — | — | — | — | — | — | 0.119 / 2487 |
| Small QZ and certificate vector | 2.165 / 1836 | 0.557 / 477 | — | — | — | — | — | — | — | — | 2.722 / 2313 |
| Root labels and truncation | 0.001 / 46 | 0.001 / 34 | — | — | — | — | — | — | — | — | 0.002 / 80 |
| Survey control and cache | 0.009 / 108 | 0.006 / 90 | — | — | — | — | — | — | — | — | 0.015 / 198 |
| Mode ordering and degree labels | 0.000 / 1 | 0.000 / 1 | — | — | — | — | — | — | — | — | 0.000 / 2 |
| Pair dispatch | — | — | — | — | — | — | — | — | — | — | 0.032 / 1 |

[M] Accounted 168.998473 s, residual 1.372387 s (0.8055% of 170.370860 s, below 2%).
The residual includes 0.752473/+2 and 0.592759/−2 s of native work, 0.000510 s of setup
overhead and 0.026645 s of topology tracing. The fused cut scope took 2.312628 s inclusive.
The timers counted source and pole work across that scope but missed its matrix-only split.
The cut-matrix contribution is at most 0.926485 s (0.511552/+2, 0.414933/−2)
and remains in the residual. The assembly row reports the timed regular scope. One
reflected near-hull full call places the local Cowling products in D and the shared
packing and BLAS in projection. The separate nodal-only Cowling call is fully timed.

Physical LU was 19.10% of IL wall, 19.48% with model shift LU. Within physical LU,
shell factorisation took 4.530 s, upper-block solves 9.350 s and Schur updates 17.815 s.
The 174 physical inverse batches carried 9,048 RHS columns. Condition estimation
used 378 inverse probes across 40 calls.

## Source locations and five largest stages

Line numbers are at `5e27a43`. I = `src/qnm/potential/potential_qnm_mod.f90`, C = `src/qnm/potential/potential_closure_mod.f90`, G =
`src/perturbation/perturbation_grid_mod.f90`, T = `src/qnm/qnm_tensor_grid_mod.f90`, S = `src/qnm/qnm_mode_mod.f90`.
Keys use the [survey DAG](../../docs/qnm_survey_dag.md) notation. The donor is d, native helicity m=+2, trial space t, and native complex frequency z.
i, j, q and y index shells, rays, volume and cut sites. k and ℓ below are LU pivot and column shells.

1. [M] **Physical LU, 32.536 s** (G:934–980). Factors shell pivots, normalises upper blocks and applies Schur updates. Key (d,m,z,k,i,ℓ).
2. [M] **Physical solves and RHS packing, 22.437 s** (G:830–837,855–861,1014–1044 and I:1897–1900,1930–1931,1950–1951). Packs scaled RHSs and applies
   the factor inverse to B, B′−A′U and B″−2A′U′−A″U. Key (d,m,t,z,column,jet order).
3. [M] **Wet jet interpolation, 15.231 s** (I:2026–2039). Applies stored radial stencils to 30 field jets per wet point and trial. Key
   (d,m,t,z,q,j,column,jet order).
4. [M] **Nodal and surface jet construction, 14.658 s** (T:776–814 and I:1907–1925,1935–1942,1954–1959). Reconstructs solved fields, radial and
   angular derivatives and required higher surface derivatives. Key (d,m,t,z,i,j,column,jet order).
5. [M] **Cowling compression, 12.761 s** (I:1637–1722). Projects affine, corotation and inertial coefficients and accumulates paired-disk moments. Key
   (d,m,t).

Wet response and support use I:699–745,793–841 and G:253–336. Trial preparation uses I:716–841. The velocity response, poles, hull and signed edges
use C:35–142 and I:334–369,1406–1424,1451–1463,1542–1548. Residues and weak maps use I:1392,1464–1507,1548–1589. Admission and pole reciprocals use
I:593–619,923–953, 1860–1877,1996–2015,2133–2139. Sources use I:1841–1895,2174–2186. Rows use I:2085–2099,2175–2187. Projection and D use
I:1962–2073,1725–1781. The Taylor pencil and eigenvalue use S:1216–1222.

## Same-key evaluations

[M] Counts below are extra evaluations after the first for each DAG key. Cache hits (8 per sign) are excluded. Counts with a shared key across signs are totals.

- Admission (d,m,z) repeated 170 passes (94/+2, 76/−2). D (d,m,t,z,jet order) repeated 283 orders (158/+2, 125/−2) on compressed or nodal-only routes.
- λ-free closure kinematics (d,site) repeated 50,946 site evaluations, three checks across 16,982 grid/cut/volume sites. Angular maps (μ,power,parity)
  repeated 149,633 calls. Radial partitions (N,p,powers) repeated 5,916 builds. Fixed centre and outer stencils repeated 57 passes with the original
  grid and powers.
- Grid-site cut pole vectors (d,m,z,i,j) repeated 9,512 evaluations (5,248/+2, 4,264/−2). One volume pole pass repeated. Static Doppler slope (d,site)
  repeated 115 grid passes, 115 volume passes and 57 cut passes.
- In the sampled grid/volume/cut carrier loops, χ (d,s,z) repeated 900,392 calls and φ (d,s) repeated 2,014,569. Counts use the traced physical calls
  and site inventory (I:1880–1888,2040–2048,2119–2122,2154–2155 and T:163–174).
- A′ coefficient inputs (d,m,z) repeated 58 times across distinct RHS actions. Right-only QZ (d,m,t,z,job) repeated 46 requests. Taylor pole distance (d,m,z,active mask) repeated five scans.

[M] Zero repeated complete native setups, pre-factor dynamic row passes, physical factors, physical solve orders, source orders, wet interpolation orders or weak projection orders. `repeats.tsv` gives census totals and same-sign counts.
