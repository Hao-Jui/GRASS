# EOS loader split: the loader reads the table and builds PCHIP, the table constructor does the rest (design)

2026-12-01, dev `32fd7ba`. Design only: no source edits, builds or GRASS runs. Owner ruling (2026-12-01): "for the EOS
loader, just simply read the table and find the PCHIP fit. others should be delegated to table constructor".
**Recommendation: the table header becomes `num_tab gamma_surface n_transitions`. One public constructor body in
`eos_mod`, called by every builder and by one converter program, takes over the skip rule, PT detection, the choice
of the surface Gamma and the checks. The loader keeps reading, units, PCHIP, the polytrope through row 1 with the
header Gamma, and one finiteness refusal. Step 1 migrates every table with byte-identical loaded state.**

## 1. What `loadEos` and the evaluators do beyond reading rows and PCHIP (19 items, `src/core/eos_mod.f90`)

| # | Duty | Lines | Destination (recommended) |
|---|---|---|---|
| L1 | refuse `num_tab < 3` | 72 | loader keeps (format) |
| L2 | refuse h(1) <= 1, tested on the raw row 1 before the skip | 77 | constructor; loader finiteness check (L11) catches h1 < 1 (NaN) and h1 = 1 (−Inf) |
| L3 | PT detection (`GAMMA_PT` 0.06, `DLE_MIN` 0.01), re-index after skip, `n_PT`/`p_at_PT`, refuse PT in rows 1-3, `phase_transition`, print | 52-53, 82-88, 103-105, 119-125, 147, 178-183 | constructor; the header carries the count |
| L4 | leading-row skip (`TAIL_GAMMA_MIN` 1.1: drop rows until the secant d ln p/d ln n > 1.1), refusal, print | 54-56, 91-106 | constructor |
| L5 | stiffness diagnostic `stiffness_jump` (max adjacent change of ln dp/de), print | 29-30, 108-117 | its only consumer (option S2) |
| L6 | units: ln(e c² KSCALE), ln(p KSCALE), ln ln h, ln n; `e_tab`/`p_tab` = exp(log) | 127-133 | loader keeps (part of reading) |
| L7 | surface Gamma = PCHIP endpoint slope of ln p vs ln n; refuse Gamma <= 1, non-finite, > 2 | 148-153 | constructor writes it; the cell Green rule keeps its own (1, 2] refusal |
| L8 | polytrope through row 1: `tail_a` (refuse a <= 0), `tail_k`, `tail_surface_h` (atanh anchor), `enthalpy_min`, `tail_join_e` | 154-163 | loader keeps (option A) |
| L9 | row-1 slopes of all 7 PCHIP directions set to the tail tangent (C¹ join) | 165-171 | loader keeps (prescribed endpoint derivative of the PCHIP fit) |
| L10 | prints: tail Gamma/a/K/energy mismatch, EOS name, "Low-density EOS: tail", h_min | 172-177, 184 | owner (collides with the uncommitted edit at 172) |
| L11 | refuse NaN in log_e, log_p, log_h | 186-187 | loader keeps, widened to `ieee_is_finite` of the logs and the L8 constants |
| E1 | `eos_tail_state`: p = K n^Gamma, e = a n + p/(Gamma−1), first-law h below row 1; vacuum at h <= h_s; one-sided Gamma = 2 responses; NaN propagation | 462-551 | stays (evaluation) |
| E2 | its `'n'` branch above row 1 (table inverse) and optional `parameters` | 473-491 | stays; callers are tests (`test_eos.f90:224,283-331`) and its own recursion (548) |
| E3 | tail dispatch in `e_at_p`, `p_at_e`, `p_at_e_dual`, `n0_at_e`, `n0_at_h`, `h_at_p`, `pe_at_h` | 558, 572, 589, 609, 629, 657, 671 | stays |
| E4 | printed-energy gap/overlap at the join (flat join interval, table not edited) | 576-580, 589-596, 614-618; `eos_product_quadrature_mod.f90:166-181` | stays in step 1; step 2 option R |
| E5 | inverse lookups clamped to row 1 | 389-395, 405, 419-420 | stays |
| E6 | `pressure_derivative_n` below row 1 from `p_at_e` samples | 744-754 | stays |
| E7 | `eos_pressure_surface = eos_energy_surface = 0` | 27 | stays |
| E8 | `number_density_scale`; `trace_at_e` km⁻² export unit | 32, 648-652 | stays |

There is no other normalisation in the loader. The ln ln h variable forces h > 1 on every row. The qtail builder
rescaled the baryon normalisation by s = 1.000337 for this reason alone (`qtail_build.awk`, "loadEos needs h > 1").

## 2. Consumers (`rg -n -w` over `src/` and `tests/`)

**Need the surface law.** The surface is p = 0, which log-space PCHIP cannot reach, and fields carry fractional
powers of (h − h_s) there.
- Exponent q = 1/(Gamma−1) (tests: `test_qnm_surface_moments.f90:542,548`, `test_eos.f90:238,258-260,285,297`):
  - `eos_product_quadrature_mod.f90:124,135`: the cell Green product rule has weight (h−h_s)^q. It returns status 1
    for Gamma ∉ (1, 2], which becomes `spin_integration_mod.f90:246-248` "EOS without a usable tail" on every
    equilibrium solve.
  - `perturbation_grid_mod.f90:100`: fitted panels for (e+p)/c_s² ∝ (h−h_s)^(q−1).
  - `displacement_qnm_mod.f90:849`: lapse and trace carry (s*−s)^(q+1).
- h_s (`enthalpy_min`), the level of the first integral that is the surface:
  - Equilibrium and Green: `spin_updates_mod.f90:95,351,356,383,389`, `cell_green_mod.f90:429-449`,
    `green_matter_mod.f90:83-89`, `green_evaluation_mod.f90:308`, `set_disk.f90:39-60`, `sphere_mod.f90:64,228`.
  - Perturbation, quadrature and QNM: `perturbation_grid_mod.f90:115-157,485`,
    `eos_product_quadrature_mod.f90:130,169,271-634`, `potential_qnm_mod.f90:734`, `displacement_qnm_mod.f90:270`.
  - Neutral: `radial_neutral_mod.f90:245,278-279`, `axisymmetric_neutral_mod.f90:176-192,416-430`,
    `axisymmetric_fluid_rows_mod.f90:207-211`, `stationary_f_mode_mod.f90:113-117,144,594`. The 113-117 check requires
    e(h_s)/e_c <= tol, a vacuum surface.
- Values between h_s and row 1: every E3 call near the surface, the TOV seed integrating down to p = 0
  (`sphere_mod.f90:153`), and E6.

**Rows only.**
- The n_PT gates refuse a PT table because the solvers have no interface terms: `displacement_qnm_mod.f90:136`,
  `potential_qnm_mod.f90:295,715`, `radial_neutral_mod.f90:273`, `axisymmetric_neutral_mod.f90:128` and
  `stationary_f_mode_mod.f90:112,555`. Tests set n_PT by hand (`test_displacement_qnm.f90:428`,
  `test_potential_qnm.f90:763`, `test_m0_radial.f90:296`, `test_m0_rotating.f90:357`).
- `stiffness_jump` is read only by `neutral_result_mod.f90:25-28`, which prints a warning at
  `neutral_constraint_mod.f90:151-153`.
- `p_at_PT` has no production reader. Its chain is `toolkit_mod.f90:159-167` → `pt_interp_action` :170-200 →
  `interp_pt` :433 (no caller) and `interp_pt_dual` :452 (caller `tests/unit/test_interp.f90:76` only, with n_PT = 0).
- `phase_transition` is set at :182 and read nowhere. `main.f90:81` prints `eos_energy_surface` (always 0).

## 3. Tables and builders

The census is a disposable awk replica of `loadEos` :70-173, run read-only over `~/ptmp/GRASS/eos/*.dat` (92 files,
untracked; `eos/MPA1.dat` is the only tracked table). The replica is not committed. It agrees with Fortran to about
1e-12, not to the byte: for `neutral_N1_K100` awk gives Gamma = 2 + 2e-12, while Fortran prints Gamma − 2 = 0 exactly
(`build/Testing/Temporary/LastTest.log:3565`).
- **Unreadable (3):** BFS and eosG are empty; gam43 has glued fields ("E-151.05…").
- **Refused today (14):**
  - h(1) <= 1: Gam2_K1, togashi, DD2_PT_v0 (h = 1 exactly), and Delta_8_S1 and Hadronic_5_S1 (zero first row).
  - Gamma > 2: Delta_7_S1, Hadronic_1_S1, Hadronic_3_S1, hybrid_1_S1 and hybrid_3_S1 (2.198), isaac (79.6),
    muses (8.24), neutral_N075_K100 (7/3), test_poly (2 + 2.2e-9).
  - Gam2_Dani (awk 2 + 1e-12) sits on the rounding edge, undecided. Exact Gamma = 2 tables pass or fail by rounding.
- **Loadable (74).** Selected tail spans (ln h1 − ln h_s):
  - Row 1 at 10³ g/cm³ (41: the PWP family incl. SLy, MPA1, MPA1_SR22, MPA1_crust): about 1e-6. Exceptions are the
    polytrope fixtures N1 (3.2e-13), G18 (3.3e-10) and G43 (4.7e-3).
  - Row 1 at 10 g/cm³ (9): 7e-8. MPA1_qtail (8.97 g/cm³): 3.8e-9. MPA1_SRq/SLy_SRq: 1e-9.
  - ABHT, BFH, KBH, NSXM, GPPVA, DNS, GMSR (10⁵-10⁸ g/cm³): 1.4e-5 to 9.5e-4.
  - **MPA1_SR (8.2e13 g/cm³): 5.96e-3. SLy_SR (7.8e13): 6.12e-3.** The whole crust is tail.
  - **DD2_hot_equal**: after skipping 204 rows its row 1 is at 2.4e11 g/cm³ with Gamma_s 1.091, span 4.33e-2 and h_s < 1.
- **Skips today:** BSk21_analytic_4000 (561 rows), SLy_analytic_4000 (534), DD2_hot_equal (204); togashi (103, refused).
  **PT in loadable tables:** ABHT (row 200), DD2_PT (1001), DNS (891), hybrid_1_T0 (2, first 891), hybrid_3_T0 (888).
- **Printed-energy mismatch at row 1:** about 6.6e-12 in the PWP family and <= 4e-16 in SR, qtail and polytropes.
  It is about 1 % in 13 imported tables (ABHT, APR, BBB, BFH, BSk21, DD2_hot_equal_pinned, DD2_PT, DNS, GMSR, GPPVA,
  KBH, NSXM, SLy_analytic_4000). GAM loads but is 4.4e7 off: its e column is not in g/cm³.
- **Builders that exist:**
  - `eos/Polytrope/make_gamma_tab.f90` writes the CMake fixtures N1, G18, G43 (`tests/CMakeLists.txt:45-50,95-104`).
    Gamma is analytic.
  - `eos/SR_Lindblom` writes MPA1_SR/SLy_SR (legacy), `*_SRq` and MPA1_SR22. It already duplicates loader checks in
    `validate_table` (`spectral_eos_mod.F90:503-520`: finite, strictly increasing columns 1-4, h1 > 1, first-row
    Gamma ∈ (1.1, 2]) and writes with `write_table` :522-546. It links the unmodified GRASS `eos_mod` (makefile).
  - The PWP family (`PWP_Read/piecewisepoly.F90`, `PWP_Boyle/gpp.F90`, `pwp_prd106-035805-2022/main.f90`).
  - The qtail awk builder (`records/core/qtail_kepler_mpa1_evidence.tar.zst`; its surface Gamma gs = 1.7813650775,
    against the loader's 1.781364426719).
  - The MPA1_crust splice (`crust_splice_mpa1_evidence.tar.zst`, not inspected). Imported tables (ABHT, DD2_*,
    hybrid_*, togashi, …) have no builder in the repository.
- **If the loader stopped attaching a tail, behaviour would change for all 74 tables.** The cell Green rule would
  refuse every table (no Gamma), and p would jump from p1 to 0 at the surface. The size of the effect follows the span
  above: MPA1_SR, SLy_SR and DD2_hot_equal are dominant, and the 10³ g/cm³ tables are at the 1e-6 level. So the tail
  stays as an evaluator. What moves is the *choice* of its Gamma and the cleaning of the rows.

## 4. Design

**Format (owner).** Line 1 is `num_tab gamma_surface n_transitions`. The rows stay as today: cgs e, p, h, n, with
extra columns ignored. Row 1 is the join, so the constructor has already dropped soft leading rows. Existing readers
take line 1 as a one-number header: Fortran `read(unit,*) m` (`spectral_eos_mod.F90:573`), `eos/check_eos.m`
(importdata, one header line) and awk `FNR == 1 {next}`. The OscillationTub converter was not checked.
- **A (recommended): the header gives Gamma_s.** K, a and h_s follow exactly from row 1 and Gamma_s (L8). There is
  no redundancy, so the header cannot disagree with the rows.
- B: the header gives Gamma_s, K, a and ln h_s, and the loader computes nothing. K and a are determined by row 1, so
  a hand edit can desynchronise them, and the loader cannot check that without redoing L8.
- C (rejected): rows down to the surface, or a surface row: ln 0 does not exist for p and n, ln ln h is undefined at
  DD2_hot_equal's h_s < 1, and three production consumers need the exponent itself.
- D: Gamma_s stays the loader's PCHIP endpoint slope (L7 kept) and the header carries only n_transitions. This is the
  smallest diff, but the loader keeps choosing a physical parameter, 7.6e-8 (MPA1_SR) and 3.7e-7 (qtail) away from
  what the builders know analytically.

**Loader after the split.**
- It reads the 3-token header line through a string; a legacy one-number header is refused with "rebuild the table
  with the EOS table constructor". It reads the rows (L1, malformed rows), then does L6, the PCHIP step (:135-145),
  L8, L9, and L11 widened. It sets `n_PT` from the header and allocates `p_at_PT(0)` until the owner rules on removal.
- Removed: :52-57, 77, 82-88, 91-117, 119-125, 147-153, 158 and 178-183 (`loadEos` about 145 → 85 lines).
- It no longer refuses PT tables, Gamma ranges or a <= 0; the constructor enforces those. The cell Green rule still
  refuses Gamma ∉ (1, 2] before any equilibrium result; only the TOV seed runs earlier. Gamma < 1 gives finite
  nonsense constants that only that refusal catches; Gamma = 1 or a <= 0 gives a non-finite h_s, caught by L11.

**Constructor body: one public subroutine in `eos_mod` (name owner; e.g. `write_eos_table(source, target,
gamma_surface, status)`).**
- Home: `eos_mod` rather than a new module, because the body must evaluate the endpoint slope with the same
  `pchip_slopes` on the same unit-converted logs as today, which makes step 1 byte-identical. One module then owns
  reading and writing the format, the pattern `restart_format_mod` follows.
- Its body moves verbatim from today's loader: L4 skip, L3 detection with the rows 1-3 refusal, L7 slope (used unless
  the caller passes `gamma_surface`), and the checks from L1, L2, L7 and L8. From SR it takes the strictly-increasing
  and finite checks of `validate_table` :503-516, and `write_table` :522-546 (ES25.17 round-trips doubles exactly).
- It prints the stiffness line once at build time, and returns `status` rather than stopping, so one test process can
  assert every refusal. The row loop of `loadEos` (:74-81) becomes one private reader shared with the body; each
  caller parses its own header line.
- Callers:
  - SR's `spectral_eos` calls it in place of `validate_table` and `write_table`. Both SR copies are deleted and only
    the SR-specific c_s² > 0 check stays. This is independent of which SR form wins.
  - `make_gamma_tab` calls it, with one CMake line linking `grass_ci_lib`.
  - The PWP builders, the qtail awk output, the crust splice and the imported tables go through a converter program,
    a few lines of main that call the body on a path (name and location are the owner's; e.g. a CMake target next to
    `neutral_polytrope_table`). The PWP builders are not edited.

**Remaining options (owner).**
- **S2 (recommended):** `smooth_eos_table` computes the stiffness from para_mod `log_e`/`log_p` (the 8 moved lines)
  and the public `stiffness_jump` is removed. S1 puts it in the header. S3 drops the run-time warning.
- **P:** remove the dead `p_at_PT`, `phase_transition`, `interp_pt`, `interp_pt_dual`, `nearest_transition_point` and
  `pt_interp_action`. This needs an edit to the owner's panel (`src/para_panel.f90:95-98`) and the CI panel
  (`para_panel.f90:92-95`).
- **R (step 2):** the constructor writes row 1 energy-consistent (e1 := n1 MB h1 − p1/c²) and E4 is deleted at four
  sites. This changes 13 imported tables by about 1 % at row 1, and the PWP tables by 6.6e-12.
- **G (step 2):** builders pass the analytic Gamma (N1 2, SR legacy Gamma(x_start), SRq 4/3, qtail gs), which also
  removes the Gamma = 2 rounding edge.

**Migration.** Step 1 is byte-identical. The converter uses the PCHIP default Gamma. It regenerates the 74 loadable
local tables and the tracked `eos/MPA1.dat` (433 kB, recommitted); the CMake fixtures regenerate on every run. The 17
unreadable or refused tables (plus Gam2_Dani if Fortran refuses it) are refused by the converter as they are by the
loader now. Steps G and R are separate landings with numbers.

## 5. Validation plan

1. Run first and once, decisive for step 1. A disposable driver, built in each tree, loads every one of the 74 tables
   and writes `num_tab`, `n_PT`, `tail_gamma`, `tail_a`, `tail_k`, `enthalpy_min` and binary dumps of `log_e/p/h/n0`.
   Bar: byte equality per table; the private slopes are a deterministic function of these, since :135-145 and :165-171
   are unchanged. Discriminator: MPA1_SR converted with `gamma_surface=1.8` must differ. Cost: seconds. This does not
   use the line-172 print, whose ES26.17 the owner's uncommitted edit turns into ES12.4.
2. `test_eos`: `refusal_case` (`test_eos.f90:337-360`) has never had a CTest row (`git log -G'refuse-gamma' --
   tests/CMakeLists.txt` is empty). It becomes in-process asserts on the body's `status` for Gamma 0.5 and 3, a PT in
   the first rows, and a <= 0, plus one loader refusal of a legacy header. No new suite row; under 1 s.
3. The suite once at landing: `ctest --preset release` (74 rows, about 480 s, 2.7 GiB peak, `HANDOFF.md:235,298`).
   All pins are expected unchanged, given item 1.
4. Only for steps G and R: Mb = 2 sphere M, R and k2 on MPA1_SR (Gamma −7.6e-8 relative) and MPA1_qtail (+3.7e-7),
   and one QNM row, the F pole on MPA1_SR (the widest tail). Report the relative shifts. Bar: |ΔM/M|, |ΔR/R| <= 1e-6.
   A Mb = 2 chain at 801 × 41 cost 61 s, 0.11 GB (`HANDOFF.md:867`). No SLy/MPA1 spheres: their Gamma is unchanged
   and their mismatch is 6.6e-12, so no decision depends on them; reopen if item 1 fails for them.

## 6. Owner decisions

1. Format A, B or D (A recommended), and the header token order.
2. The constructor body's name and its home (`eos_mod` recommended; a new module is the alternative).
3. A new converter program: its name, its location, and whether CMake builds it.
4. Stiffness: S2, S1 or S3.
5. Removing the dead PT machinery (P), which includes the owner's panel edit.
6. Regenerating the 74 local tables and recommitting `eos/MPA1.dat`; whether to delete the 17 unreadable/refused ones.
7. Steps G and R: approve or reopen later.
8. Which L10 prints survive. The owner's uncommitted edits touch `eos_mod.f90:117` (moved) and `:172` (kept under A).
9. The loader refusal set: finiteness only (recommended), or keep Gamma > 1 as one line.

Unverified: the census is an awk replica (about 1e-12 from Fortran; Gam2_Dani undecided); the OscillationTub reader;
the Fortran read of DD2_PT_v0's blank line 1002 (refused by h = 1 anyway); the MPA1_crust splice builder. Other dead
code: `E_SURFACE`/`P_SURFACE` (`tests/CI/para_panel.f90:195-196`) have no reader.
