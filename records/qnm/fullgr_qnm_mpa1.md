# Full-GR QNM — m = +-2 f-mode sequence on MPA1_SR at fixed baryon mass 2.0 Msun — 2026-11-19

Start: detached `e67a2caa24f03f673d788f443647c14390efc72e` (dev, stage 5 merged), worktree
`/Users/horay/ptmp/GRASS.wt/qnm_lane5`. End: commits `a722f92`, `ea61166`, `efdff0f`, `3edb584` (harness
edits, below) plus this record and the evidence. Brief: `~/.celephais/briefs/brief_fullgr_qnm_mpa1_sonnet_20261119.md`
(first turn accepted with rulings 1-5). Solver `src/qnm/potential/potential_qnm_mod.f90` unchanged; no `src/` change.
Deliverable: [mpa1_sr_mb2_fmode.tsv](fullgr_qnm_mpa1_evidence/mpa1_sr_mb2_fmode.tsv) (26 rows, 29 columns,
provenance header of 11 `#` lines). Resource table: `fullgr_qnm_mpa1_2.md`.

## Result in one paragraph

Nonrotating Mb = 2.0 star (e_c 8.662e14 g/cm^3, M 1.7631 Msun, R 12.018 km): f-mode 1872.91 Hz, Im omega 4.301 1/s
(damping 0.2325 s) at 401 x 8. The m = +2 (retrograde) branch has 16 admitted roots, axis ratio 0.99 -> 0.54
(Omega_e/Omega_K 0.114 -> 0.913), Re omega falling through zero between axis 0.76 and 0.72; the 17th converged root
(axis 0.53) has its real projection refused. The m = -2 (prograde) branch has 6 admitted roots (0.99 -> 0.88,
Omega_e/Omega_K 0.413); the 7th (axis 0.84) converged and is refused. Angular resolution passes at all three models
checked. The radial resolution does NOT: 201 x 8 against 401 x 8 differs by 5.97 times the bar, and the nonrotating
201 -> 401 -> 801 sequence is first-order (below), so the 401 x 8 values carry an estimated 1 % error in Re omega
and about 25 % in Im omega. There is no independent reference for the star (K0 is dispatcher-side).

## Plan (executed in this order)

1. Harness edits (`tests/qnm/test_potential_qnm.f90` only, all gated: `baryon_mass_goal` 0 = unchanged path), new
   `tests/qnm/potential_qnm_mpa1.nml`; incremental build in the existing `build/` (Release, CI panel).
2. K1 on the polytrope after the first edit and again after the last. 3. Nonrotating MPA1 root (`root`, Kelvin start),
   K8, K7 (`mirror`). 4. Fixed-Mb equilibrium scan to shedding. 5. m = +2 and m = -2 ladders with the quadratic
   predictor (`single`, one process per model). 6. K4, K5, K6, extra checks. 7. TSV, record, commit.

## Harness edits and functions added

Reuse search: `rg -n "shoot_single|evaluate_solution_1d|sign_changes|radial_nodes" src tests`, and
`rg -n "Omega_e\*C/sqrt|Omega_e\*\(C/sqrt" src tests`.

| Added (internal to the test program) | Nearest existing body | Why not that body |
|---|---|---|
| `fix_baryon_mass` (:426) | `shoot_single`, `src/utilities/shoot_mod.f90:73` (called, not copied) | wrapper only: sets SHOOT_FIX1_HC, FIX1 'Mb_goal', Mb_goal, calls it, restores SHOOT_2D/neutral, re-solves at 1e-12, repeats up to three times if the re-solved Mb misses the bar, error stop otherwise |
| `report_model` (:445) | `print_iter_status`, `shoot_mod.f90:362-397` | prints e_c, Mb, M, R_cir, T/W as a multi-line block and omits Omega_e/Omega_K and Omega_e for GR (:391-392); a machine-readable one-line row was needed. DEVIATION to rule on: the arithmetic duplicates expressions at `shoot_mod.f90:188,203,380-389` and `analysis_mod.f90:173` |
| `ray_node_count` (:638) | `sign_changes`, `radial_qnm_mod.f90:402` (called) | only builds V = sum c_k trial_k on the fluid nodes of one ray and phase-rotates it before the call |

Other edits: `equilibrium` walks the axis ratio from the current value in steps of at most 0.04, each at the
baryon-mass goal (a direct jump from the sphere failed with `brent_core: failed to bracket root`, logs
`scanD_failed_direct`, `scanD_failed_0p58`); `compare` and `allowance` are report-only when `reference_omega` = 0 /
reference mass and radius = 0; header Mb solve before the Kelvin estimate and `prepare`; prints `PQNM_MB`,
`PQNM_MODEL`, `PQNM_UNITS`, `PQNM_COWLING` (all 31 moduli), `PQNM_NODES`. K1 gates the edit (below).

Fixed Mb (ruling A): `shoot_single` exits at ACCURACY 1e-5 (`para_panel.f90:179`) on a state whose rotation_solver
tolerance is 1e-7; the re-solve at `neutral_equilibrium_tol` 1e-12 then moved Mb by up to ~1e-5 at axis 0.72
(error 1.0244e-5 > bar on the first build, `scanB_firstbuild`), hence the repeat; second pass 2.7e-8. Walk and repeat
are driver logic around the production body, not a second Newton body.

## K1 — polytrope unchanged

Stage-4 axis 0.96 m = +2 (1.1433556259 + 1.1175878e-4 i), `single 401 8 8`, `potential_qnm_rapid.nml`:

| Run | omega | Complex relative gap to the stage-4 value (bar 1e-9) | Wall s | Peak RSS B |
|---|---|---:|---:|---:|
| after the first edit (a722f92 binary) | 1.1433556259353 + 1.1175877701545e-4 i | 3.1e-11 | 87 | 2918907904 |
| final binary (3edb584) | 1.1433556259353 + 1.1175877701545e-4 i | 3.1e-11 | 99 | 2918875136 |

The 13 digits equal lane 5's G1 value. PASS. Evidence: [k1.log](fullgr_qnm_mpa1_evidence/k1.log).

## EOS load and tail

`eos/MPA1_SR.dat` (symlink to the main checkout, md5 3f4045ae10275f3d3e6e3c17954d6672, 5931 rows, first row
e = 8.185e13 g/cm^3) through `loadEos` (`eos_mod.f90:62-76`; column 5 dropped; no leading rows skipped; n_PT = 0).
Loader line from the first run: `Tail Gamma, a, K, printed energy mismatch: 1.79999986365469788 1.01411861028689709
2.02267582662716792E-02 1.69549592623275553E-16`. Gamma 1.8 <= 2 passes `eos_mod.f90:147-149`; the junction
energy mismatch is 1.7e-16. For Gamma = 1.8 the surface density response (e+p)/cs2 ~ p^0.111 goes to zero
continuously; all earlier QNM runs had Gamma = 2 (finite jump).

## Nonrotating star, identification of the l = 2 f-mode (B4 criterion, no 1-D reference)

Star (`PQNM_MODEL`, nonrotating): e_c 8.662029e14 g/cm^3, Mb 2.0000091 Msun (error 4.55e-6), M 1.763100 Msun,
R 12.0176 km, Kelvin sqrt(0.8 M/R^3) = 1.2712 (code). `root` mode, unseeded, 401 x 8:

- Cowling trace (31 points, 0.5-2.0 Kelvin, `PQNM_COWLING`): |mu| falls monotonically from 39.0 to 0.281 at
  1.40 Kelvin (first dip, 19 points before it without a dip), rises to 7.04 at 1.70, falls to a second dip at
  1.95 Kelvin (0.658). Ratio of the dips 1.39; sqrt(l=4 / l=2) f-mode scaling would give about 1.4-1.8, so the second
  dip is read as the l = 4 f-mode (a root seeded at 2.1 and at 3.0 converged to 2.3254 + 1.0e-6 i, V without nodes,
  `nodes_*` logs, 201 x 8). UNVERIFIED reading: no l = 4 reference.
- Cowling root 1.76493 (3 Muller iterations); full-problem scan minimum at 1.4119 (|mu| 0.574, interior); Muller
  root 1.4404598259775 + 5.2651997e-4 i (4 iterations, 204.5 s cpu, isolation 6.0e10, reduced residual 3.5e-14,
  admission margin 0.399, rcond 6.3e-7).
- V = delta p/H has 0 sign changes on the equatorial and the polar ray. Discriminator not vacuous: a root
  seeded at 3.6 converged to 5.0788 + 5.97e-3 i with 1 sign change on both rays (`nodes_seed3p6_sdiv201`).
- Im/Re = 3.7e-4 (a w-mode would be of order 0.1 or more). No lower-frequency root: the Cowling trace has no dip
  below 1.40 Kelvin; the full-problem scan has its minimum inside the window.
- NOT matched by anything independent. Sanity from memory, UNVERIFIED: the Andersson-Kokkotas universal relation
  f = 0.78 + 1.635 sqrt(M/R^3) kHz (M in 1.4 Msun, R in 10 km) gives 2.173 kHz for this star, the root is 13.8 %
  below it (14.8 % below with the extrapolated value, below); for the N=1 polytrope the same formula gives
  2.12 kHz against the recorded 2160 Hz (+1.7 %). K0 (OscillationTub, dispatcher) decides.

K7 (`mirror`, 1e-12, stagnation stop): m = +2 1.4404598260069 + 5.2651997329e-4 i, m = -2 1.4404598260041 +
5.2651997332e-4 i; |difference|/|omega| = 1.9e-12 (bar 1e-9) PASS. Splitting (Re omega(+2) - Re omega(-2))/Omega_e
(code) at the two slowest models: -2.65911 (axis 0.99), -2.65849 (0.98); polytrope -2.7034 (report only, 1.6 %
apart). Mean shift Re (E - omega_0): -0.0333, -0.0469.

K8 (j_max 10 against 8, nonrotating m = +2, 401 x 8): 1.4404609888 + 5.26508e-4 i against 1.4404598260; change in
Re omega 1.16e-6 = 8.1e-4 of the bar (1.44046e-3) PASS; Im changes by 2.3e-5 relative.
