# IL Cowling compression · PASS

Rotating IL 201 × 8, (12,3), m = ±2, uses `test_nonradial_block_rotating` at `8a6630a`. MPA1_SR χ = 0.50, 801 × 8, (12,3), m = +2, uses the E4 weighted replay at `16162dd` with its archived patch. Each exact/compressed pair uses one executable and the same native-frequency admission.

### Expansion and rank

Keep the affine and corotation matrices exact. For the inertial hull centred at $c$ with half width $h$, use $z=(\omega-c)/h$ and the root $q=(z+\sqrt{z^2-1})^{-1}$ with $|q|<1$. For $p=c+h\Re\nu$ with $|\nu|=1$, the kernel is $g[(1-\nu q)^{-1}+(1-\bar\nu q)^{-1}-1]$ with $g=2q/[h(1-q^2)]$.
Write $(1-\nu q)^{-1}=(1+\nu q)/(1-\nu^2q^2)$. With $U(x)=(x-a)/(1-ax)$, the latter fraction's denominator inverts to $(1-a^2)/[(1-aq^2)(1-a\nu^2)(1-U(q^2)U(\nu^2))]$. Truncating its geometric series at $K$ terms gives the exact relative omitted multiplier $[U(q^2)U(\nu^2)]^K$. One coefficient set has $L=2K+1$, including the exact $-g$ term.
For $e=1+\delta/h$, both exteriors satisfy $|q|\le q_{\max}=\exp[-\operatorname{acosh}(e)]$. With $t=|q|^2$ and $\theta=\arg q$, $\cos 2\theta\ge 8e^2t/(1+t)^2-1$. Inserting this lower bound in $|U(q^2)|^2$ reduces the bound to a quartic inequality on $0\le t\le q_{\max}^2$. Since $|U(\nu^2)|=1$, the paired relative scalar error is at most $B_L=2\rho^{(L-1)/2}/(1-q_{\max})$, where $\rho$ bounds $|U(q^2)|$.
For target $\tau$, take $L=1+2\lceil\log[\tau(1-q_{\max})/2]/\log(\rho)\rceil$. The matrix truncation bound is $B_L\sum_p\|R_p\|_F/|\omega-p|$.

| Row | Hull width | Clearance δ | Map a | Factor ρ | Predicted L for 1e-14 |
|---|---:|---:|---:|---:|---:|
| Rotating | 0.59369147 | 0.01544906 | 0.264 | 0.305 | 59 |
| MPA1 | 2.08881886 | 0.01482645 | 0.402 | 0.439 | 87 |

### Band and solver-query gaps

858 frequencies on the two clearance-defined exteriors through `|Re ω| = 15`, with 13 imaginary slices over [−0.05, 0.05] and extra real points near both edges. Matrix gap is `||compressed−quadrature||_F / ||quadrature||_F`. The table gives the scalar analytical bound, then measured matrix gaps (D/D'/D''). The scalar bound precedes residue weighting and floating-point summation.

| L | Rotating B / D / D′ / D″ | MPA1 B / D / D′ / D″ |
|---:|---|---|
| 9 | 6.30e-02 / 1.68e-02 / 5.06e-01 / 4.57e+00 | 4.80e-01 / 1.17e-02 / 1.38e+00 / 4.99e+01 |
| 17 | 5.45e-04 / 1.04e-04 / 5.87e-03 / 9.37e-02 | 1.78e-02 / 2.24e-04 / 4.36e-02 / 2.37e+00 |
| 25 | 4.72e-06 / 7.64e-07 / 6.30e-05 / 1.45e-03 | 6.62e-04 / 1.61e-05 / 4.78e-03 / 3.84e-01 |
| 33 | 4.08e-08 / 6.37e-09 / 6.95e-07 / 2.09e-05 | 2.46e-05 / 1.20e-07 / 4.68e-05 / 4.85e-03 |
| 41 | 3.53e-10 / 5.32e-11 / 7.19e-09 / 2.68e-07 | 9.13e-07 / 1.77e-08 / 8.39e-06 / 1.05e-03 |
| 49 | 3.06e-12 / 4.48e-13 / 7.22e-11 / 3.19e-09 | 3.39e-08 / 3.20e-10 / 1.83e-07 / 2.76e-05 |
| 59 | 8.07e-15 / 3.61e-15 / 2.14e-13 / 1.13e-11 | 5.53e-10 / 7.40e-12 / 5.05e-09 / 8.97e-07 |
| 71 | 6.50e-18 / 3.61e-15 / 8.39e-15 / 3.18e-14 | 3.96e-12 / 3.15e-14 / 2.45e-11 / 5.21e-09 |
| 79 | 5.62e-20 / 3.61e-15 / 8.41e-15 / 3.02e-14 | 1.47e-13 / 1.38e-14 / 9.97e-13 / 2.33e-10 |
| 87 | 4.86e-22 / 3.61e-15 / 8.41e-15 / 3.02e-14 | 5.46e-15 / 1.38e-14 / 2.61e-14 / 6.37e-12 |
| 99 | 3.92e-25 / 3.61e-15 / 8.41e-15 / 3.02e-14 | 3.91e-17 / 1.38e-14 / 1.41e-14 / 2.27e-13 |

The measured D gap contracted by factors 0.296 / 0.429 per added pair over L=9–49 / 9–59, against scalar factors 0.305 / 0.439.

Rotating at L=59 across 4140 distinct solver queries from both variants. Maximum |Im ω| 1.823. D / D′ / D″ gaps 3.05e-15 / 2.13e-13 / 1.13e-11, with 0 / 0 bar breaches and 0 refused queries.
MPA1 at L=87 across 3804 distinct solver queries from both variants. Maximum |Im ω| 0.05784. D / D′ / D″ gaps 1.73e-14 / 1.62e-14 / 1.67e-14, with 0 / 0 bar breaches and 0 refused queries.

Both real clearance edges were admitted. Corotation, NaN and infinity were refused. D ≤ 1e-13 and D′ ≤ 1e-11 determine matrix acceptance. D″ is report-only.

### End to end

| Row | Matched roots | Max absolute ΔRe / ΔIm | Max fraction of allowance | Exact → compressed wall | Saving |
|---|---:|---:|---:|---:|---:|
| Rotating | 20/19 | 1.30e-13 / 1.16e-14 | 0.0340 | 109.56 → 87.79 s | 19.88% |
| MPA1 | 20 | 1.05e-12 / 6.37e-13 | 0.4009 | 232.65 → 150.13 s | 35.47% |

Unmatched roots / node mismatches / components outside `max(certificate,1e-12) |ω|` were 0/0/0 and 0/0/0. Incomplete windows were 0/0 → 0/0 and 0 → 0. Both rotating outputs passed the golden comparator. Selected-rank setup took 0.210 / 0.935 s. Timed peak RSS 2.38 GiB with zero swapouts and zero overlapping GRASS jobs in host samples.

### Production implication and evidence

Place the cache and common evaluator in `evaluate_potential_form` after the existing admission in `evaluate_potential_qnm`. Use it for both the standalone Cowling split and the Cowling term of the full pencil, including its jets. Apply the width/clearance rank rule at setup. The measured scope is the two IL rows and their surveyed exteriors and queries.
Body search in `log/body-search.log` covers `polynomial_matrix_value`, `aaa_fit`, and the earlier E4 patches. `prepare_cowling_compression` and `accumulate_batch` extend E4's same-named bodies in `patches/e4-head.patch`, retaining the weak projection in `potential_qnm_mod.f90:1794–1854`. `evaluate_cowling_compression` replaces E4's inline partial fractions. `polynomial_matrix_value` at `qnm_mode_mod.f90:2172` lacks the disk map and jets. `aaa_fit` at `qnm_mode_mod.f90:2443` requires sampled pencils.
Scratch `validate_cowling_compression` extends E4's validator in `patches/verify4-head.patch`. Its `reference` calls the existing `evaluate_potential_qnm` quadrature in place of `reference_pencil` and its `compare` extends E4's `check_gap` with the mapped jets.
The [TSV](cowling_compression.tsv) retains rank, worst-point, query, root and resource data. The [evidence](cowling_compression_evidence.tar.zst) contains the scratch patches, replay commands and logs, with an [MD5](cowling_compression_evidence.tar.zst.md5). The rate quartics passed exact rational enclosure. The independent Wolfram check is bundled for dispatch at `wolfram/cowling_compression/run_all.sh`.
