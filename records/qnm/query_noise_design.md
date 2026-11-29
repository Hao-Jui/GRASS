# Rounding-fragile model queries of the QNM survey: mechanism, noise level and a treatment (design only)

_GRASS `9f85a61` (worktree `query_noise`), M4 Max, Accelerate, one thread, gfortran Release. No production or test change: the prototypes are scratch patches in the evidence, switched by environment variables that the production design does not have. Rows as in [plane_lu_landing](plane_lu_landing.md): disp-ci, il-ci (two surveys), disp-mpa, il-mpa. Rounding probe: row scales of the block solve × 1, × 3, × 7 (an exact-arithmetic invariant). n_t = number of trial functions (67 displacement, 52 IL). Line numbers are those of `src/qnm/qnm_mode_mod.f90` at `9f85a61`. [D] derived, [M] measured, [P] predicted before the run, [C] claim._

## 1. Mechanism

- **Model** [D, `wolfram/query_noise/scalar_pair.wl` §1]: the Hermite fit is R = N/d with d(t) = Σ_jk w_kj (t−x_j)^−k (scalar, k ≤ 3) and N the same sum with the sample jets. For every weight vector N − S d = −Σ_jk w_kj Λ_kj(t), where Λ are the confluent divided differences (the Loewner columns). So R interpolates S, S′, S″ at the support whatever the weights are, and its error is the Loewner residual divided by d.
- **A redundant pole-zero pair is a scalar factor** [D + M]: one weight vector serves all n_t² entries. Weights that the data do not determine appear as a factor (t−z₀)/(t−z_p) of the whole matrix: N vanishes entirely at z₀ and d vanishes at z_p. det N then has an n_t-fold zero at z₀.
  - [M] At the zeros of d near the real axis, N(z_p) = λ N′(z_p) with all n_t eigenvalues of N′⁻¹N equal to 3–4 digits (il-ci), |λ| = 5e-13 … 2e-10. After a least-squares Newton step to z₀, ‖N(z₀)‖_F / K_N(z₀) = 1e-16 … 3e-11 (K_N = termwise absolute sum of N); the same iteration started at genuine candidates ends at ≥ 1e-6.
  - [M] Every enumeration held 41 + 67 k or 20 + 52 k candidates (k = 0 … 9), apart from one group of about 51 on il-ci (§5).
  - [D §3] With the exact quadratic part P of the displacement route the pencil is N + dP, and the n_t zeros are distinct: τ_i = −λ/(1+θ_i), θ_i the eigenvalues of d′ N′⁻¹ P. They stay within |λ| max|1+θ_i|⁻¹ of the pole.
- **Why the filter admits them** [D + M]: a cluster member x has |d(x)|/Σ|w/(x−x_j)^k| = |d′(z_p)| |x−z_p| / Σ|…|, here 6e-12 … 1e-6. The bar 128 ε at `:2428` only removes exact zeros of d (the n_t − 1 zeros at a rank-one pole, §2). The members sit up to 3e-7 from the pole, 1e3 times the pair separation: the eigen-solver scatters an n_t-fold eigenvalue.
- **Why each costs about 8 queries** [M]: the Muller stencil (1e-6 half-widths, `:1118`) is far wider than the pair. The iteration sees the pair-free model and walks to its nearest root, and the locality test (`:1125`) refuses it after 4–6 steps. In the 6 base runs of the two 801 rows the rejected polish starts (1 555) are whole clusters, 4, 9, 4 times 67 and 2, 3, 3 times 52; with the pair rule none is left.
- **Why the count follows rounding** [M]: the pass-2 fits of the split part never reach the tolerance 1e-13 (`:1571`). They run to the cap (support n − 1 or 16) and return the support with the smallest gap on a flat tail: disp-mpa, 16 nodes, gap 4.2e-11, 6.1e-11, 2.0e-11, 4.0e-11 at support 12 … 15, retained 14 (× 1) and 14 or 15 in other builds. The IL full-pencil fits stop on the tolerance, at support 11 (× 1) against 12 (× 3). The tail is rounding, so the surplus weights, and with them the number and place of the pairs, are rounding: 4 / 9 / 4 clusters (disp-mpa), 2 / 3 / 3 (il-mpa) for × 1 / × 3 / × 7.
- **Onset** [M]: on the disp-mpa pass-2 data no cluster up to support 10 (gap 4.4e-10), 2 at support 11–12, 3–4 at 14. The scatter of that data is 1.9e-11 (S), 1.7e-10 (S′), 1.4e-9 (S″). The pairs appear when the fit reaches the scatter of the derivative data, while the stop test looks at the value gap only, which is still 14 times above the value scatter.

## 2. Predictions registered before the runs (`predictions.md` in the evidence)

| | Prediction | Outcome |
|---|---|---|
| P1 | every pass ≥ 2 fit ends at the cap; the retained support is the minimum over a flat tail | held for the split-part fits; the IL full-pencil fits stop on the tolerance at support 11–13 |
| P2 | exactly n_t zeros per noise pole, one cluster per pole in the region | held |
| P2 | the residue is a generic full-rank noise matrix and the zeros spread over the condition of the regular part | wrong: the residue is proportional to the regular part (scalar factor) and the zeros coincide; the spread is the eigen-solver's |
| P3 | the cancellation is proportional to the distance from the pole, and to the noise | first part held; the scaling with the noise was not isolated |
| P4 | a polish from a member leaves for a root of the pair-free model and is refused by locality | held |
| P5 | the number of pairs is set by the surplus support, not by the size of the noise; no pair if the fit stops at the noise | first part held (model problem: about 20 pairs per fit for noise 1e-14 … 1e-10). Second part wrong as stated: the pairs start 14 times above the value scatter. Stopping at ε of §3 (which follows the derivative data) does remove them on the rows |
| P6 | the plateau of the value gap is set by the derivative data | wrong: the plateau is the value scatter (2.0e-11 against 1.9e-11); it is the onset of the pairs that follows the derivative data |

A rank-one (genuine) pole behaves differently [D §2]: det(τG + a u vᵀ) = τ^(n−1) det G (τ + a vᵀG⁻¹u), so n_t − 1 zeros stay exactly on the pole and one zero is a root.

## 3. Noise level from the existing computation

| Row (pass-2 data, 9 fixed nodes, × 1 against × 3) | S | S′ | S″ | ε = machine epsilon / smallest certificate rcond | ε / S″ scatter |
|---|---:|---:|---:|---:|---:|
| disp-mpa (split part) | 1.9e-11 | 1.7e-10 | 1.4e-9 | 2.3e-9 | 1.7 |
| il-ci (split part) | 3.4e-12 | 1.2e-11 | 7.4e-11 | 2.3e-10, 2.5e-10 | 3.1, 3.4 |
| il-mpa (split part) | 2.6e-11 | 6.3e-10 | 2.8e-9 | 2.8e-9 | 1.0 |

Scatter = largest relative Frobenius difference of the order over the nodes. It varies up to 80-fold across the band and about 100-fold between S and S″, so no single measured number describes it.

- **Estimator** [M]: ε = epsilon / min rcond over the certificates cached so far (the standard forward bound of the block solves; `certificate%rcond`, DLACN2, already computed for every certified root). It is 1.0 to 3.4 times the largest measured scatter (S″). On il-mpa it equals the scatter, so it is an estimate, not a bound with margin. It exists from pass 2 on. Before the first certificate the level is the existing 128 ε; the pass-1 fits (9 nodes, support ≤ 8) produced no cluster in any run.
- **Not usable** [M]: the fit's own plateau equals the value scatter, but the greedy rule moves the noisiest nodes into the support first, so the residual per equation keeps falling (il-ci: through support 16) and no stagnation test exists without a threshold; it also misses the derivative data. The two smallest Loewner singular values are a factor 5–10 apart at the onset: no gap to read. S is not symmetric (4e-6). The measured scatter relative to the full pencil is 1e-14 … 7e-13; the fitted split part is 30–55 times smaller than the full pencil.

## 4. Treatment: one level ε, used twice

1. **Pair rule** (in `confluent_spectrum`, before the present filter). For every zero z_p of d: least-squares Newton on N(z) = 0 gives z₀. With F = N + dP the pencil of the model:
   - *pair test*: ‖N(z₀)‖_F ≤ ε K_N(z₀) — the data cannot tell N(z₀) from zero;
   - *radius*: ρ = ‖F′(z₀)⁻¹‖_F (‖F(z₀)‖_F + ε K_N(z₀));
   - *count*: the n_t eigenvalues nearest z₀ are dropped when the next one is outside ρ and every one of the n_t outside ρ has 1/‖F(x)⁻¹‖_F > ε K_N(x).
2. **Fit stop**: the greedy fit stops when its gap is ≤ ε (in place of 1e-13 at `:1571`).
3. **Polish stop**: no change. A polish tolerance of 1e-9 against 1e-13 saved 17–19 of about 1 070 queries on disp-mpa and at most 2 elsewhere [M].

**What the pair rule guarantees** [D, to first order in ρ]:
- Zeros of F(z₀) + δ + (t−z₀)F′(z₀) with ‖δ‖ ≤ ε K_N lie within ρ of z₀ (Rouché). There are n_t of them, plus one for each root of the pair-free pencil inside. A genuine root inside ρ makes the count n_t + 1 and nothing is dropped: the present polish of all members then runs as today.
- An eigenvalue outside ρ with 1/‖F(x)⁻¹‖_F > ε K_N(x) has a pencil that no admissible change of the data makes singular.
- A genuine (rank-deficient) pole fails the pair test unless its whole residue is below the noise [D §4: a numerator of rank r < n_t cannot be matched by λ N′, ‖N′⁻¹N − λ‖_F ≥ √(n_t−r) |λ|]. A root next to such a pole is therefore untouched.
- Multiple roots of multiplicity below n_t, weakly damped roots and roots near poles of S are not treated specially: only the count decides. No root is moved: the rule removes candidates and never changes one.
- Limits [C]: (i) first order: ρ must be small against the distance to the nearest support node; the production form should carry the second-order remainder of F (not prototyped). (ii) The test of the members outside ρ assumes that ε is not below the eigen-solver's own error: a genuine eigenvalue computed with an error above its noise radius would pass it. It can be among the n_t nearest only if a cluster member is scattered beyond it (measured: members within 3e-7, nearest other eigenvalue ≥ 1.1e-3) or if a centre is visited twice. Production therefore declines when no eigenvalue lies inside ρ, and uses the outside test only with an ε from certificates, not at the 128 ε floor. Of 276 dropped pairs in all runs, 272 had every member inside ρ, 2 had one outside and 2 had 13 outside; none had all outside. (iii) A frequency where the whole n_t × n_t pencil vanishes next to a full-rank pole would be dropped; for n_t = 1 the rule is off. (iv) Too large an ε widens ρ until the count fails, and too small an ε fails the pair test: both cost queries only, subject to (ii).

## 5. Validation

- **Model problem** [M] (`model.f90`, the production `aaa_fit` and `barycentric_spectrum`; n = 4, 6, 12; planted simple roots with Im = −1e-6, a semisimple double root, a root 1e-4 from a rank-one pole of S, off-axis poles, a non-rational factor; noise δ, 10 δ, 100 δ on S, S′, S″; one root swept across 200 positions, also through the double root and through the pole-adjacent root): 3 805 fits, **0 roots lost** with the rule on, each planted root matched by its own candidate within 1e-6. Candidates per fit 133 → 11.0 for δ = 1e-14 … 1e-10 (6 roots + the 5 zeros on the rank-one pole, which leak past the 128 ε filter in this problem), 131 → 13.4 at δ = 1e-8.
  - An earlier form of the rule, which dropped the n_t nearest eigenvalues without the radius, lost 27 roots in 10 fits. The radius is what makes the rule safe.
- **Rows** [M] (base = the same binary with the switches off; allowance per root max(certificate, 1e-12) |ω|; two runs at a time except × 7, another lane on the machine):

| Row | Variant | Roots, worst gap / allowance (same probe) | Model queries × 1 / × 3 / × 7 | Spread | True evaluations of the model stage | Wall × 7 alone, s |
|---|---|---|---|---:|---|---:|
| disp-mpa | base | 41 | 3 302 / 6 126 / 3 339 | 2 824 | 50 / 50 / 55 | 104.1 |
| | pair rule | 41/41, 0 (bitwise equal) | 1 056 / 1 054 / 1 064 | 10 | 50 / 50 / 55 | 96.6 |
| | pair rule + fit stop | 41/41, 0.25 | 1 068 / 1 070 / 1 065 | 5 | 57 / 57 / 57 | 90.9 |
| il-mpa | base | 20 | 1 301 / 1 718 / 1 613 | 417 | 29 | 101.9 |
| | pair rule | 20/20, 0 (bitwise equal) | 573 / 574 / 573 | 1 | 29 | 99.7 |
| | pair rule + fit stop | 20/20, 0.24 | 577 / 576 / 578 | 2 | 29 | 97.6 |
| il-ci | base | 39 | 2 493 / 2 530 / 2 112 | 418 | 57 | 55.7 |
| | pair rule | 39/39, 0 (bitwise equal) | 1 817 / 1 802 / 1 748 | 69 | 57 | 55.3 |
| | pair rule + fit stop | 39/39, 0.012 | 1 132 / 1 133 / 1 133 | 1 | 57 | 44.4 |
| disp-ci | base; pair rule + fit stop | 35/35, 0 (bitwise equal) | 757 / 762 (× 1, × 3), both | 5 | – | 29.1–30.7 (pairs) |

  - The pair rule removes every rejected polish on the two 801 rows (0 left of 268–603 and 104–156) and changes no root in any bit. Its walls are single runs: −7.5 s (disp-mpa), −2.2 s (il-mpa), none on il-ci.
  - The strict form (all n_t members inside ρ, no outside test; fourth form in the evidence) gave the same roots and 1 592 / 1 054 / 1 064 queries on disp-mpa: one cluster was declined because one member lay at 1.27e-9 against ρ = 1.08e-9.
  - The fit stop retains support 7–12 on the 801 rows (base 11–16). On il-ci it also removes a second group of about 51 rejected starts near the lower band edge and shrinks the linearisation: −11 s. (Two zeros of d there satisfy N = λ N′ within 4e-11 K_N with |λ| ≈ 5e-4; the candidates are spread over 2e-2 and the pair rule declines them. Their cause is not established.) On disp-mpa it costs 2 to 7 more true samples and still gains 5.7 s; on il-mpa the wall is within the scatter of the runs (−2.1 s alone, +2.5 to +4.4 s in pairs).
  - The fit stop alone, without the pair rule, gives the same query counts as both together (1 068 / 1 070, 577 / 576, 1 132 / 1 133 for × 1 / × 3): on these rows a fit stopped at ε leaves no pair near the axis. The pair rule is then the guard for the fits that still produce one (the model problem at a fixed tolerance, other rows).
  - Between probes the base itself moves one disp-mpa root by 4.4 allowances (× 7 against × 1; the rounding floor of that root, see plane_lu_landing). Every variant reproduces the base of its own probe.
  - disp-ci uses the rational route (fit tolerances 1e-7, 1e-9, above the noise): no pair, no change. Peak RSS ≤ 2.32 GiB, no swapouts.
- **Tests** [M]: the 24 QNM tests of the suite (`ctest -j 2 -R "qnm|potential|quasiradial|nonradial|displacement|dirac|survey"`) pass with the switches off and with both on; total 156.9 s against 131.8 s (one run each).
- **Symbolic** [D]: `scalar_pair.wl`, 7 checks, all pass (error identity, interpolation, rank-one pole, zeros with the exact part, pair-test bounds).

## 6. Production design (not implemented)

- **Reused**: the linearisation and eigen-solve of `confluent_spectrum` (`:2322–2411`) give the zeros of d when called with n = 1, unit values and zero jets. This is one body for both spectra; it needs the assembly and solve (`:2340–2411`) as an internal procedure called twice. The noise level is `certificate%rcond` of the cache (`:157`, filled by `certify`).
- **Changed**:
  - `confluent_spectrum`: the pair rule before the filter loop (`:2412`), about 60 lines; the 128 ε filter (`:2428`) stays, it removes a different object (exact zeros of d on rank-deficient poles).
  - `barycentric_spectrum` (`:2267`): one new optional argument, the noise level. Without it the rule is off, so the direct calls of `tests/qnm/test_qnm_band_survey.f90:270, :335` are unchanged.
  - `solve_hermite_models` (`:1478`) computes ε from the cache and hands it to `fit_hermite` (`:1562`, tolerance at `:1571`) and through `enumerate_hermite_model` (`:1580`) and `model_roots` (`:1011`, `:1014`) to the spectrum.
- **New names** (each needs approval): `pencil_parts` (N, N′, d, d′, K_N at a point; nearest body `hermite_matrix_value` `:2237`, which returns N/d only, has no derivative and returns the sample at a support node, so it cannot serve at a zero of d); the optional argument above. No parameter, no setting, no module.
- **Deleted**: the constant 1e-13 of `:1571`. Nothing else: this is a replacement of the stop and an addition to the filter, not a second route.
- **Callers of the shared model**: `survey_qnm_band` → `sampled_qnm_roots` → `hermite_band` serves the displacement survey (`displacement_qnm_mod.f90:172`) and the IL survey (`potential_qnm_mod.f90:169, :236`) when the surrogate is the Loewner model. `dirac_qnm_mod` uses only the settings and the trial selection. The rational route (`rational_band`) and rules 1–3 do not reach the confluent spectrum.
- **Expected** [M → P]: model queries −68 to −83 % / −56 to −67 % / −17 to −29 % (disp-mpa / il-mpa / il-ci) and a spread of ≤ 10 across probes with the pair rule alone; wall −7 %, −2 %, 0 %. With the fit stop −13 %, −4 %, −20 % against the base (single runs).
- **Order**: the pair rule first (no root changes in any bit). The fit stop second and on its own evidence: it changes the model, and its gain at 801 nodes needs timings on a quiet machine.
- **What a reviewer should attack**: the first-order Rouché count for the largest accepted radius (3.2e-3 on il-mpa, with the next eigenvalue at 5.9e-2 and its members within 1.2e-8); ε on il-mpa (equal to the measured scatter); a root of the pair-free pencil that the eigen-solver would return farther from z₀ than a cluster member; the fit stop on rows with more roots per window than tested.

## 7. Alternatives excluded

- **Raise the bar of the present filter to ε**: the members have a cancellation up to 1e-6 against ε ≤ 3e-9; they would still pass.
- **One polish per cluster, or duplicate starts merged at a radius**: needs a radius that is not derived and merges close genuine roots.
- **Drop the n_t eigenvalues nearest a pair without the radius**: lost roots in the model problem.
- **Classify a pole by the size of its residue against the noise**: the residue term of a pair is 3e-10 … 1e-8 of S at the nearest node, far above the fit gap, because its zero cancels it; the pair, not the pole, is the object.
- **Winding number of det R around the pole**: zero for a redundant pair and for a genuine pole with a root beside it alike.
- **Stop the fit on its own stagnation**: see §3.
- **A second evaluation with changed row scales as a direct noise measurement**: exact, but one true evaluation (about 2 s at 801 nodes) per survey and a new callback argument; not needed for the rule.
- No pole of S is deflated and no black-box fit is added: the rule acts on common zeros of the model's own numerator and denominator.

## 8. Not checked

- Any BLAS other than Accelerate; n_μ other than 8; spherical rows; rows with a refused corotation band; Dirac.
- The second-order remainder in ρ; the `zggev` fallback of the spectrum (whether it was ever taken was not logged).
- The fit stop on a quiet machine, and its extra true samples on other rows; a quad-precision reference for the roots.
- The other 51 tests of the release suite with the prototype; the scaling of the cloud radius with the noise; the cause of the group of about 51 on il-ci.
- Timings are single runs with another lane active.

[TSV](query_noise_design.tsv) · [evidence](query_noise_design_evidence.tar.zst) · [MD5](query_noise_design_evidence.tar.zst.md5)
