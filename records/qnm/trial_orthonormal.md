# One shared orthonormalisation of the trial bases

_2026-11-27 · base 486af4f · commits 6390cae, f872a07, 2db7eab, 4e7887b · brief `brief_trial_orthonormal_opus_20261127.md`_

## Design

`orthonormal_trial_basis` (`src/perturbation/trial_functions_mod.f90:199`) is the rotating neutral's former `whiten`, moved to the trial-function owner. From weighted samples A = sqrt(w) S it computes A = U Σ Vᵀ (`dgesvd`) and returns the transform C = V Σ⁻¹ (A C orthonormal), the condition (σmax/σmin)² of the trial Gram without forming it, and the realised Gram (AC)ᵀ(AC).

Each solver multiplies every trial sample array by C (`dgemm`, one work buffer) before any pencil is assembled. Coefficients on the new basis are c̃; trial coefficients are C c̃. No direction is dropped and σmin = 0 refuses, except in the rotating m = 0 neutral, which keeps its `RANK_TOL` quotient and its post-assembly change of basis (byte-identical). Selection is unchanged: the first set with condition ≤ 1e15.

The survey's diagonal Gram scaling (`qnm_mode_mod.f90` `info%scale`, `scaled_gram`) is removed, since every path into it now passes an orthonormal Gram (production) or the identity (test probes). Node counts divide the profile by the largest trial coefficient of C c̃ (`trial_anchor`), today's phase convention. The IL family degree reads the original Gram blocks through `inverse` = C⁻¹.

## Callers

| Solver | Call site | Arrays moved to the new basis | Weight |
|---|---|---|---|
| Displacement (also Dirac, m = 0 survey) | `displacement_qnm_mod.f90:292` | `xi`, `quad_xi`, `point_xi`, `point_density`, `ray_basis` | `weight` h uᵗ g_rr, g_θθ |
| IL | `potential_qnm_mod.f90:738` | `trial_jets`, `quad_trials`, `point_trials`, `density_rhs`, `point_density` | volume |
| Neutral m ≥ 2 | `stationary_f_mode_mod.f90:451` | U, U_r, U_θ, v, h^uu, tr h, surface rows; returns C c̃ | (e+p) dV |
| Rotating neutral m = 0 | `axisymmetric_neutral_mod.f90:302`, `:569` | `rank_tolerance=RANK_TOL` | (unchanged) |

## Nesting

For (8,1), IL passes its (6,1) columns (`nested_columns`) as the leading block. That block is factored by SVD; the others are projected twice against its new columns and then factored by SVD. So C(others, leading) = 0 exactly and C(leading, leading) is invertible, and the new leading columns span exactly the original (6,1) span. The (6,1) sub-pencil is today's under a change of basis by C(leading, leading), so its eigenvalue, slope and truncation shift are unchanged.

The extracted nested slot keeps C and R on its columns, with admission condition cond(R(cols,cols))². No other code takes a column subset of a prepared set.

Test (`test_neutral_trial_functions`, Gram condition 2.43e14): nested span error 1.9e-14 against 1.8e-2 for a whole-matrix SVD; Gram defect 4.1e-10, inverse 2.3e-9, reconstruction 9.8e-16; refusal paths covered.

## Measurements

[M] MPA1_SR and N1 K100, GREEN_CELL, 801 × 41, QNM 801 × 8, one thread.
- **O1 references** (strict stop, Im × 1e9, base → new): sphere F (8,3) −1.94024 → −1.94027 (Re 1.0e-13 relative); χ 0.10 F (8,3) +171.20825 → +171.20828 (Re 3.5e-14); sphere H1 (10,0) −12.83192 → −12.83177 (Re 3.2e-14).
- **O1 suite rows:** Re relative ≤ 2.3e-10 (print precision), Im ≤ 5.2e-12. Survey H2 (N1 K100, (8,0), Gram 615) moved 1.90e-10 in Im, inside base's own root estimate × |ω| = 2.85e-10; re-solved at 1e-13, base and new agree to 2.0e-14. Neutral point (`fixed_mass` axis) 2.9e-13 relative; σ moved 3.0e-12 at σ = 8.9e-4.
- **O6:** 75/75 on every commit; node counts identical in every test; rotating m = 0 neutral byte-identical.
- **O2 conditioning** (trial Gram → realised Gram; pencil condition at 1.01 Re ω):
  - displacement (5,2), (8,0): 1.35e2–1.09e7 → 1 + 1e-12; pencil 1.9e4–1.2e8 → 3.4e3–2.4e4;
  - displacement (8,3): 9.7e8–1.9e10 → 1 + 1e-10; pencil 2.5e10–3.3e11 → 7.7e3–1.0e5;
  - Dirac: 1.35e2–9.2e8 → 1 + 9e-12;
  - IL (8,1): 11–8.9e3 → 1 + 3e-14; pencil 3.4e4–1.3e5 → 5.4e3–2.1e4.
- **O2 stars** (sphere, χ 0.10, χ 0.50, N1 axis 0.80): poles moved ≤ 5.9e-13 relative in Re and ≤ 2.3e-13 in Im on admissible sets. N1 (8,3), Gram condition 1.9e10 (no bar), moved 9.8e-11 / 3.4e-11. The rotating Dirac low cluster (ω < 0.5, high node counts) moved |Δω²| ≤ 4.2e-10.
- **O4:** no set exceeds 1e15 (c10, c50, N1 up to (12,4)); the largest is N1 (12,4) at 9.52e14 (base formed Gram 9.45e14). No selection changes.
- **O5 cost** (after 4e7887b; median of 3, base → new; base and new alternated; one other lane's single-thread test was running):
  - displacement setup: (8,0) sphere 0.559 → 0.556 s (−0.5 %); (8,3) sphere 0.604 → 0.624 s (+3.3 %); (8,3) χ 0.10 0.653 → 0.670 s (+2.6 %); (5,2) χ 0.10 0.611 → 0.634 s (+3.9 %);
  - Dirac setup (8,2) χ 0.10: 0.629 → 0.645 s (+2.4 %); setup-only (12,4) peak RSS 229 → 501 MB (sample and work buffers);
  - neutral `physical_f_mode_relativistic` process: 8.63 → 8.62 s (−0.1 %; +4.2 % before the `dgemm` step);
  - Poles (earlier paired runs, shared machine): displacement −3.1 % to +1.8 %, IL −1.1 % to +6.7 %. Setup is ≤ 3 % of a pole.

## IL verdict: NEUTRAL

[M] MPA1 χ 0.50, m = ±2, (8,1): the survey's 20 roots match one for one, with identical node counts and no incomplete windows; gaps ≤ 5.5e-14 relative in Re and ≤ 8.4e-13 in Im; truncation shifts agree to ≤ 6e-13. Single poles on four stars: Re ≤ 3.7e-14, Im ≤ 7e-15. Gram 4.8e3 → 1.00000000000003; pencil condition 1.3e5 → 2.1e4; survey process 128.4 → 125.0 s (paired, shared machine).

[C] The IL Gram was already well conditioned (≤ 9e3): accuracy gains nothing measurable, and cost and roots are unchanged.

## Functions added

- `orthonormal_trial_basis` with internal `right_singular_vectors` (`trial_functions_mod.f90:199`): from `whiten` (`axisymmetric_neutral_mod.f90:518-538`, deleted), `dgesvd` call as `qnm_gram_condition` (`qnm_mode_mod.f90:224`).
- `trial_anchor` (`displacement_qnm_mod.f90:1734`): normalisation of `qnm_mode_mod.f90:320`. `inverse_matrix` (`tests/unit/test_utils.f90`): LAPACK `dgesv`.

Stored: setup `transform` (displacement and IL), IL `inverse` and `gram_condition`. Evidence: `trial_orthonormal_evidence.tar.zst` (drivers, namelists, run logs, suite junit, diff tools).
