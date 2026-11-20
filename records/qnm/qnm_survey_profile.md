# 401×8 m=0 survey profile

2026-11-20. Input tree `874548b556817e29edcc8244af9f626b2e39e19a`. N=1, K=100, e_c=2.0e15 g/cm³, [0.3,11.6], 21 background angular points, no rays. Landed Jacobi basis and Rule F defaults. The spherical archive root check failed. The timing comparison therefore uses the as-landed spherical baseline on the stated tree.

---

Evidence and reproducible scratch drivers under `/private/tmp/claude-501/-Users-horay-ptmp-GRASS/7b9f980c-6b04-4847-963a-de3beb916ebc/scratchpad/profile`. The original F1 and B6a drivers supply the backgrounds, fixtures and comparisons. `archived-b6a.log` is the preserved B6a log named in `m0_orthogonal_basis.md`. The sole scratch source visibility change in the baseline exposes the setup for B6a's overlap callback. The F1 driver compares the six complex pins and reports the Jacobi survey call counts. EOS MD5 `672a8a1fbbd060f0ac746c7d63fa1c2d` (`md5 -q baseline/eos/neutral_N1_K100.dat`).

```sh
/bin/zsh ./build.zsh baseline
/bin/zsh ./run.zsh baseline sphere
/bin/zsh ./run.zsh baseline rotating
python3 verify.py baseline
python3 add_timers.py --raw-holdout
/bin/zsh ./build.zsh timed
/bin/zsh ./run.zsh timed sphere
python3 add_timers.py
/bin/zsh ./build.zsh timed
/bin/zsh ./run.zsh timed rotating
python3 verify.py timed
python3 collect.py
```

Build/run scripts specify Release GNU Fortran, Accelerate, FFTW, 2 build jobs, one BLAS thread and `/usr/bin/time -l`. The gate checked `pgrep -fl 'qnm_|ninja|gfortran|test_'`, excluded shell command wrappers and held `/tmp/GRASS-suite.lock.d` per run. The first spherical solve reached output but the disposable driver had dropped a ledger-argument line with the old count assertion. The rerun preserved the ledger and reported the archive mismatch before exiting with status 6.

## ⏱️ Measured wall split

All measured rows below [M] use `python3 collect.py` on the named logs. Timer locations refer to the input tree. `system_clock` wraps the driver background, trial preparation and the survey. Inside the true closure the reported counters cover both floor and search evaluations. The survey row subtracts inclusive preparation, closure and node callback time from its independently timed entry. “Other closure” is the true closure span minus its timed sections. The residual outside the instrumented scopes includes driver/report overhead. The wall ratios include instrumentation and timing variation. The preflight was clear for both profiles. Ninja processes were observed during each profile [M] (`pgrep -fl 'qnm_|ninja|gfortran|test_'`), including a separate Celephais build during the spherical profile (`lsof -a -p 44953 -d cwd -Fn`). Timer-only overhead remains unmeasured.

- Background `check_f1.f90:35–47` and `survey_displacement_basis.f90:32–45`. Trial setup `src/qnm/qnm_mode_mod.f90:814,836` wraps `src/qnm/quasiradial/displacement_qnm_mod.f90:785–799` and its grid, quadrature and Gram work at `:120–190`.
- Coefficients `displacement_qnm_mod.f90:194–195,210–213`, with separate counts for the three fit assemblies and the held-out guard `src/qnm/qnm_tensor_grid_mod.f90:467–508`. Block values and row maxima `displacement_qnm_mod.f90:365–370`.
- RHS `displacement_qnm_mod.f90:347–364`. Linear preparation, factor, condition, solves and residual `src/perturbation/perturbation_grid_mod.f90:299–333,334,338–355,356–358,359–372`. The estimator inverse calls at `:346` are counted inside the condition estimator. RHS construction and solved columns grow with nt (`displacement_qnm_mod.f90:347–363`, `perturbation_grid_mod.f90:358`). Projection has nt metric interpolations per quadrature point and nt-by-nt accumulation (`displacement_qnm_mod.f90:400–421`). Factorisation uses only radial block sizes and has no nt loop (`perturbation_grid_mod.f90:386–421`).
- Projection `displacement_qnm_mod.f90:382–423` includes unpacking metric columns. Eigensolve `:424–425` covers the true pencil. The model QZ, model polish and certification eigensolve belong to survey logic (`qnm_mode_mod.f90:365–392,607–685,715–742`).
- Node count callback `qnm_mode_mod.f90:890` wraps `displacement_qnm_mod.f90:818–836`. B6a additionally computes reference overlaps there. The Lorenz/TT classifier is on the seeded route (`displacement_qnm_mod.f90:734`), and the survey passes only `pencil` in `:814`.

**Spherical** [M] `WALL sphere baseline 254.78 (CPU 254.18, 3589341184 B RSS), profile 265.55 (CPU 263.18, 2606956544 B RSS), wall ratio 1.042272`.
`CLOSURE 265.365359 vs 265.55 s (0.0695%); other eval 0.02692`. `PHASES floor 40 / 49.549196 s; search 152 / 197.809343 s`.
`ASSEMBLY fit 9 / 12.647461 s; guard 3 / 4.221622 s; coefficient algebra and checks 0.682880 s`. `CLASSIFY nodes 0.00024000 s / 6; overlap and logging 0.00002300 s`.
[M] `F1_LEDGER status, trial, floor calls, survey calls, roots, leaves, Gram      0     8     0    40   152     6     0   1.78821413568625E+03`. `F1_GAPS    1.92924130563616E-06   1.00671502887807E-06   5.74690870076137E-06   4.56647371900841E-05   9.62671018929043E-04   1.53118190285555E-03`.
Rule F selected (8,0) at median 2.01641e-14 against 2.06925e-14 for (5,0) (`qnm_mode_mod.f90:819–832`). All six old (5,0) pins miss 1e-9 relative. At fixed (5,0), the prior matched F-root gap was 3.678e-14 (`m0_orthogonal_basis.md:123–126`). The full six-root comparison at fixed (5,0) remains unverified.

**Axis 0.80** [M] `WALL rotating baseline 427.56 (CPU 426.40, 3683467264 B RSS), profile 436.30 (CPU 435.18, 3249913856 B RSS), wall ratio 1.020442`.
`CLOSURE 436.169072 vs 436.30 s (0.0300%); other eval 0.06107`. `PHASES floor 60 / 97.034093 s; search 201 / 308.058705 s`.
`ASSEMBLY fit 12 / 16.692346 s; guard 4 / 5.515493 s; coefficient algebra and checks 1.105919 s`. `CLASSIFY nodes 0.00064300 s / 32; overlap and logging 0.06219100 s`.
[M] Rotating Rule F selected (5,2). B6a reproduction has 32 certified roots, 5 overlapping modes, and 0 incomplete windows. The largest H3 overlap was 0.6425860503 against the 0.70 bar (`baseline-rotating.log`).

[M] `python3 verify.py timed` checked archive pins and baseline/profile parity.
`Spherical archive check FAIL (1.00671503e-06 to 0.0015311819 relative)`<br>`Rotating baseline vs B6a 32 max relative complex gap 0`<br>`Spherical baseline`<br>`F1_LEDGER status, trial, floor calls, survey calls, roots, leaves, Gram      0     8     0    40   152     6     0   1.78821413568625E+03`<br>`F1_GAPS    1.92924130563616E-06   1.00671502887807E-06   5.74690870076137E-06   4.56647371900841E-05   9.62671018929043E-04   1.53118190285555E-03`<br>`sphere profile vs baseline 6 max relative complex gap 0`<br>`rotating profile vs baseline 32 max relative complex gap 0`

[M] Each cell gives seconds / wall share / batches / seconds per batch.

| Phase | Spherical | Axis 0.80 |
|---|---:|---:|
| Block LU | 109.3664 / 41.185% / 192 / 0.5696168 | 144.3876 / 33.094% / 261 / 0.5532091 |
| Condition estimate | 70.5339 / 26.561% / 192 / 0.3673638 | 90.3506 / 20.708% / 261 / 0.3461707 |
| Projection to S | 20.3780 / 7.674% / 192 / 0.1061354 | 85.4601 / 19.587% / 261 / 0.3274332 |
| Coefficient form, including guard | 17.5520 / 6.610% / 3 / 5.8506543 | 23.3138 / 5.344% / 4 / 5.8284395 |
| Linear preparation (validate, scale, norm, copy) | 12.8925 / 4.855% / 192 / 0.0671485 | 17.5393 / 4.020% / 261 / 0.0672003 |
| Block solves | 11.1052 / 4.182% / 192 / 0.0578395 | 28.1016 / 6.441% / 261 / 0.1076689 |
| Solve residual | 9.0485 / 3.407% / 192 / 0.0471278 | 17.1946 / 3.941% / 261 / 0.0658798 |
| Block row maxima | 7.2635 / 2.735% / 192 / 0.0378307 | 9.6523 / 2.212% / 261 / 0.0369820 |
| Block values | 4.9950 / 1.881% / 192 / 0.0260157 | 4.5290 / 1.038% / 261 / 0.0173524 |
| RHS construction | 1.7409 / 0.656% / 192 / 0.0090672 | 7.7012 / 1.765% / 261 / 0.0295064 |
| Background and trial preparation excluding coefficients | 0.3231 / 0.122% / 4 / 0.0807742 | 0.4232 / 0.097% / 5 / 0.0846438 |
| Survey logic | 0.1315 / 0.050% / 1 / 0.1314970 | 7.2765 / 1.668% / 1 / 7.2764630 |
| Other closure work | 0.0269 / 0.010% / 192 / 0.0001402 | 0.0611 / 0.014% / 261 / 0.0002340 |
| Small eigensolve | 0.0077 / 0.003% / 192 / 0.0000400 | 0.1156 / 0.026% / 261 / 0.0004429 |
| Node counts and classification | 0.0003 / 0.000% / 6 / 0.0000438 | 0.0628 / 0.014% / 32 / 0.0019636 |

[M] `sphere` trial scaling. Seconds per evaluation, with time per trial column in parentheses.

| Phase | Trials | Evaluations | RHS | Solve | Projection | LU |
|---|---:|---:|---:|---:|---:|---:|
| floor | 6 | 20 | 0.00640 (0.00107) | 0.04970 (0.00828) | 0.08112 (0.01352) | 0.56012 |
| floor | 9 | 20 | 0.00893 (0.00099) | 0.05704 (0.00634) | 0.10535 (0.01171) | 0.54295 |
| search | 9 | 152 | 0.00944 (0.00105) | 0.05902 (0.00656) | 0.10953 (0.01217) | 0.57438 |

[M] `rotating` trial scaling. Seconds per evaluation, with time per trial column in parentheses.

| Phase | Trials | Evaluations | RHS | Solve | Projection | LU |
|---|---:|---:|---:|---:|---:|---:|
| floor | 32 | 20 | 0.02753 (0.00086) | 0.10154 (0.00317) | 0.30543 (0.00954) | 0.53981 |
| search | 32 | 201 | 0.02794 (0.00087) | 0.10302 (0.00322) | 0.31088 (0.00972) | 0.55110 |
| floor | 42 | 20 | 0.03756 (0.00089) | 0.13313 (0.00317) | 0.40761 (0.00971) | 0.56422 |
| floor | 45 | 20 | 0.03913 (0.00087) | 0.13505 (0.00300) | 0.43557 (0.00968) | 0.57675 |

## 🔢 Evaluation census

[M] `python3 collect.py`. Slots / new true evaluations per degree; the degree-12 stage adds six slots and carries the seven degree-6 slots forward. Candidate counts are after the ellipse filter / after polishing. The degree-6 Frobenius error is the production holdout on the added nodes (`qnm_mode_mod.f90:496–515`). The degree-12 error uses existing certification pencils away from the fit nodes, scaled by the larger of the maximum sampled pencil norm and the check pencil norm. The table gives the maximum of the normalised errors. Its check count includes reused cache entries if they were queried again. An em dash marks a window without a check. The spherical diagnostic compared unscaled certification pencils (`qnm_mode_mod.f90:715–721`) with the scaled fit (`:459–474`) and retained only aggregate errors. Its check counts are usable. The rotating diagnostic applies the same Gram scaling to both pencils. Solver output is independent of these diagnostic comparisons. Parent roots are discarded on splitting (`:877–894`), and true calls by window match the landed counter (`:441–442,857,874`). Projected savings use the landed 0.02 bound (`qnm_mode_mod.f90:32`) and assume an independently justified degree-6 stop. The production held-out test itself requires the degree-12 samples.

**Spherical**

[M] `CENSUS levels and cert [73, 72, 7]; passing E6 12/12, in those windows 152, eligible fine-only additions 72; splits 0, empty leaves 6, incomplete 0; off-fit degree-12 checks 7`. [P] A separately validated degree-6 stop could skip up to 72 fine-stage calls.
[M] `FLOOR_REUSE 0/40 can use an existing same-basis search pencil, 20 unique floor frequencies`. [P] Reusing survey samples at the landed cache tolerance and trial order leaves the stencil cost at 49.55 s.

| # | d | [lo, hi] | 6 slots/new | +12 slots/new | E6 | E12 (checks) | Raw/polished 6 → 12 | Cert tries/new | Roots | outcome |
|---:|---:|---|---:|---:|---:|---:|---|---:|---:|---|
| 1 | 0 | [0.300000, 1.241667] | 7/7 | 6/6 | 4.14e-10 | unavailable (1) | 1/1 → 1/1 | 1/1 | 1 | leaf |
| 2 | 0 | [1.241667, 2.183333] | 7/6 | 6/6 | 1.77e-09 | — | 0/0 → 0/0 | 0/0 | 0 | leaf |
| 3 | 0 | [2.183333, 3.125000] | 7/6 | 6/6 | 1.29e-08 | — | 0/0 → 0/0 | 0/0 | 0 | leaf |
| 4 | 0 | [3.125000, 4.066667] | 7/6 | 6/6 | 4.36e-07 | unavailable (1) | 1/1 → 1/1 | 1/1 | 1 | leaf |
| 5 | 0 | [4.066667, 5.008333] | 7/6 | 6/6 | 1.83e-04 | — | 0/0 → 0/0 | 0/0 | 0 | leaf |
| 6 | 0 | [5.008333, 5.950000] | 7/6 | 6/6 | 2.49e-03 | unavailable (2) | 1/1 → 1/1 | 2/2 | 1 | leaf |
| 7 | 0 | [5.950000, 6.891667] | 7/6 | 6/6 | 4.37e-06 | — | 0/0 → 0/0 | 0/0 | 0 | leaf |
| 8 | 0 | [6.891667, 7.833333] | 7/6 | 6/6 | 7.72e-08 | unavailable (1) | 1/1 → 1/1 | 1/1 | 1 | leaf |
| 9 | 0 | [7.833333, 8.775000] | 7/6 | 6/6 | 1.05e-07 | — | 0/0 → 0/0 | 0/0 | 0 | leaf |
| 10 | 0 | [8.775000, 9.716667] | 7/6 | 6/6 | 8.88e-08 | unavailable (1) | 1/1 → 1/1 | 1/1 | 1 | leaf |
| 11 | 0 | [9.716667, 10.658333] | 7/6 | 6/6 | 6.92e-08 | unavailable (1) | 1/1 → 1/1 | 1/1 | 1 | leaf |
| 12 | 0 | [10.658333, 11.600000] | 7/6 | 6/6 | 4.97e-08 | — | 0/0 → 0/0 | 0/0 | 0 | leaf |

**Axis 0.80**

[M] `CENSUS levels and cert [81, 84, 36]; passing E6 13/14, in those windows 187, eligible fine-only additions 78; splits 1, empty leaves 1, incomplete 0; off-fit degree-12 checks 36`. [P] A separately validated degree-6 stop could skip up to 78 fine-stage calls.
[M] `FLOOR_REUSE 0/60 can use an existing same-basis search pencil, 20 unique floor frequencies`. [P] Reusing survey samples at the landed cache tolerance and trial order leaves the stencil cost at 97.03 s.

| # | d | [lo, hi] | 6 slots/new | +12 slots/new | E6 | E12 (checks) | Raw/polished 6 → 12 | Cert tries/new | Roots | outcome |
|---:|---:|---|---:|---:|---:|---:|---|---:|---:|---|
| 1 | 0 | [0.300000, 1.241667] | 7/7 | 6/6 | 1.59e-09 | 1.19e-11 (11) | 11/11 → 11/11 | 11/11 | 11 | leaf |
| 2 | 0 | [1.241667, 2.183333] | 7/6 | 6/6 | 9.38e-09 | 6.17e-12 (3) | 3/3 → 3/3 | 3/3 | 3 | leaf |
| 3 | 0 | [2.183333, 3.125000] | 7/6 | 6/6 | 1.75e-07 | 1.27e-11 (2) | 2/2 → 2/2 | 2/2 | 2 | leaf |
| 4 | 0 | [3.125000, 4.066667] | 7/6 | 6/6 | 8.08e-06 | 3.17e-10 (2) | 2/2 → 2/2 | 2/2 | 2 | leaf |
| 5 | 0 | [4.066667, 5.008333] | 7/6 | 6/6 | 2.20e-02 | 4.04e-05 (2) | 1/1 → 1/1 | 2/2 | 1 | split |
| 6 | 1 | [4.066667, 4.537500] | 7/4 | 6/6 | 2.12e-05 | — | 0/0 → 0/0 | 0/0 | 0 | leaf |
| 7 | 1 | [4.537500, 5.008333] | 7/4 | 6/6 | 2.45e-03 | 7.01e-07 (2) | 1/1 → 1/1 | 2/2 | 1 | leaf |
| 8 | 0 | [5.008333, 5.950000] | 7/6 | 6/6 | 1.48e-03 | 2.24e-06 (4) | 3/3 → 3/3 | 4/4 | 3 | leaf |
| 9 | 0 | [5.950000, 6.891667] | 7/6 | 6/6 | 6.77e-07 | 2.12e-11 (1) | 1/1 → 1/1 | 1/1 | 1 | leaf |
| 10 | 0 | [6.891667, 7.833333] | 7/6 | 6/6 | 6.25e-07 | 8.56e-12 (2) | 2/2 → 2/2 | 2/2 | 2 | leaf |
| 11 | 0 | [7.833333, 8.775000] | 7/6 | 6/6 | 4.23e-07 | 8.15e-12 (3) | 3/3 → 3/3 | 3/3 | 3 | leaf |
| 12 | 0 | [8.775000, 9.716667] | 7/6 | 6/6 | 1.07e-07 | 3.15e-12 (2) | 2/2 → 2/2 | 2/2 | 2 | leaf |
| 13 | 0 | [9.716667, 10.658333] | 7/6 | 6/6 | 9.73e-08 | 2.57e-12 (1) | 1/1 → 1/1 | 1/1 | 1 | leaf |
| 14 | 0 | [10.658333, 11.600000] | 7/6 | 6/6 | 3.62e-08 | 2.53e-12 (1) | 1/1 → 1/1 | 1/1 | 1 | leaf |

## 🧱 Exterior blocks and reuse

[P] At 401 nodes, `qnm_tensor_grid_mod.f90:222–238` gives block 1 = 1–7, blocks 2–130 = 8–394 in groups of three, and block 131 = 395–401. A block row is vacuum-only when all its radial nodes are above the largest final fluid index across angular rays. The fluid mask and support of the matter source come from `displacement_qnm_mod.f90:122–137,246–268`. Matter contributes at the fluid node through the metric value (`displacement_qnm_mod.f90:232–240,259–267`, `qnm_tensor_grid_mod.f90:340–360`), so its contribution is within the diagonal block. Off-diagonal blocks carry metric stencil couplings, including the fluid/vacuum interface. The outer boundary rows are constant sixth differences (`qnm_tensor_grid_mod.f90:327–338`).

[P] All stored entries use fixed A0, A1, A2 in Horner form for a specified background (`qnm_tensor_grid_mod.f90:446–525`). Exterior metric rows still depend on lambda via the phase slope and four-derivatives (`qnm_tensor_grid_mod.f90:135–151,182–204`, `qnm_metric_rows_mod.f90:111–124`). The algebraic elimination can start at the outer block, but the shipped sweep starts at the centre and updates each successive block with its predecessor (`perturbation_grid_mod.f90:405–421`). Outside-in exterior Schur complements would still change with lambda and reversing the order needs parity checks. Across distinct lambda one can reuse the block partition, stencil, allocations and polynomial coefficients. Evaluated blocks, factors and partial Schur complements can be shared among trial sets at an identical lambda on one background. The matter assembly uses zero trial displacement (`displacement_qnm_mod.f90:240,264–265`), and all trial sets pass the same surface weight (`:785–786`). RHS and projection retain separate bases.

[P] All true closure work can be scheduled independently at preselected frequencies with fixed setup and private work buffers (`displacement_qnm_mod.f90:282–304,334–425`). Floor selection, cache mutations, degree matching, bisection and successive Newton certification steps impose ordering (`qnm_mode_mod.f90:360–392,434–454,715–742,813–844,877–884`). Use separate process workspaces or validate thread safety before shared-memory concurrency.

[M] spherical last fluid indices at the eight angular nodes are [201, 201, 201, 201, 201, 201, 201, 201], equatorial r ≤ r_e index 201. [P] Blocks 67–131 (65) are vacuum row blocks by the collocation mask. Blocks 67–131 lie wholly beyond the equatorial radius.

[M] axis 0.80 last fluid indices at the eight angular nodes are [200, 198, 194, 190, 186, 182, 180, 179], equatorial r ≤ r_e index 201. [P] Blocks 67–131 (65) are vacuum row blocks by the collocation mask. Blocks 67–131 lie wholly beyond the equatorial radius.

```mermaid
flowchart LR
    accTitle: Survey evaluation batches
    accDescr: Floor points and each sample stage can be evaluated in batches. Degree matching, certification and bisection consume those results in order.
    floor_points[Floor stencil points] --> trial_selection[Choose trial set]
    trial_selection --> coarse_samples[Degree 6 samples]
    coarse_samples --> fine_samples[Added degree 12 samples]
    fine_samples --> certify[Certify candidates]
    certify --> leaf_result[Keep leaf or bisect]
    leaf_result -->|Child window| coarse_samples
```

## 📈 Ranked savings

Ranked by projected savings among options that preserve digits. The degree-6 change can alter matching and certification.

1. Four workers for same-stage samples and floors, [P] 163.4 s (61.5%) before overlap with later items. Digits risk **none** with private workspaces and ordered cache replay. Compare one four-frequency batch for pencil/status identity, wall and RSS. `qnm_mode_mod.f90:365,434–454,491–507,916–923`.
2. Share coefficients across trial preparations and share same-lambda factors/condition at floor points, [P] 31.2 s (11.8%) standalone. Digits risk **none** with identical coefficients, factors and separate trial RHS batches. Compare two trial sets at one stencil point, including the estimator and both pencils. `displacement_qnm_mod.f90:194–213,234–272`, `qnm_mode_mod.f90:813–836,916–923`.
3. Skip the unused solve residual on the pencil-only path, [M] 9.0 s (3.4%) spent in residual arithmetic, [P] potential standalone saving at that scale with unchanged solve/status. Digits risk **none** if finite checks and the refusal bar stay. Compare one valid pencil and one singular-diagonal refusal (`perturbation_grid_mod.f90:334–337,414–417`). `perturbation_grid_mod.f90:330–373`, `displacement_qnm_mod.f90:377–380,814`.
4. Degree-6 early stop would remove up to [P] 93.7 s (35.3%) of fine-stage work where the coarse error passes. Digits risk **changes the result** because matching and certification also depend on the fit. When revisited, compare both fits and certified roots in the largest-error candidate-bearing window. `qnm_mode_mod.f90:365–392,489–518`.

[P] `python3 collect.py sphere` replays each logged stage in groups of up to four with serial certification. It uses mean measured per-call time, leaves survey logic and single setup serial, discounts the shared stencil and residual savings for parallel overlap, and assumes equal-cost groups and zero memory-bandwidth or worker overhead. Four workers at the 3.8 GB historical peak are [P] 15.2 GB. No concurrency was timed.
[P] After items 1–3 the nonrotating wall is 82.5 s, 22.5 s above 60 s. Even perfectly distributing all true work across four workers gives 61.2 s before overhead. Hitting 60 s would require cheaper LU/condition work, fewer true calls with validated parity, or greater effective concurrency.

Scratch reuse search `rg -n "system_clock|subroutine (solve_block_system|quadratic_block_terms|segment_samples|survey_node_counts)" src tests`. Nearest timing bodies are the existing survey and solve call sites above. Scratch `profile_add` wraps a clock read plus sums and `profile_report` writes the grouped ledger. Spherical degree-12 errors, rotating degree-12 errors without off-fit checks, concurrent speed, proposed parity and H3 identity remain unverified.
