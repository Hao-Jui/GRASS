# The "Slow rot. I" and Love2 diagnostic: cause, checks, proposed fix

_2026-11-22, detached worktree `GRASS.wt/slow_rot_inertia`. Diagnosed on 873e639; `analysis_mod.f90`, the CI panel and the
static-tide test are unchanged up to 85cdcb0. **Nothing is applied: no production change, no re-pin.**
Proposed diff: [slow_rot_inertia.patch](slow_rot_inertia.patch). Numbers: [slow_rot_inertia.tsv](slow_rot_inertia.tsv).
Identities: `wolfram/egal_slow_rot_inertia.wl`. Line numbers below are those of the unpatched source._

## Causes

| # | file:line | Defect | Effect |
|---|---|---|---|
| 1 | `tests/CI/para_panel.f90:191` (also the untracked `src/para_panel.f90:193`), used at `analysis_mod.f90:498,581` | `PRS_UNI = rho_uni/(C*1e5)**2` is 1e-10 of `rho_uni/C**2`, so pressure drops out | GR I: the part independent of resolution (-4.97 % at N1 2e15 with every other GR seed fixed) |
| 2 | `analysis_mod.f90:500` | Centre seed takes isotropic r as areal R; R = r exp(alpha_c) | GR I: first order in h (-3.32 % at 101, -0.28 % at 1601 with only cause 1 fixed) |
| 3 | `analysis_mod.f90:357,359` | `L_UNI` is 2.5628e-4 above G Msun/c^2 | I/M^3 -0.077 %; Lambda through C^-5 |
| 4 | `analysis_mod.f90:584,590` | Squares dp/dR where the tide equation has nu' | k2: 11-13 % on N1 2e15, partly cancelled by cause 1 |
| 5 | `analysis_mod.f90:571,591` | Interpolated sound speed in (e+p)/c_s^2 rings at the surface (0.5-2.6 of dp/de in the outer 5 % of MPA1); the 1e-6 cutoff also drops the finite response | MPA1 k2: up to 8.4 % with the other causes fixed, erratic in resolution. Replacing this term alone fixes it; replacing e or g_RR alone does not |
| 6 | `analysis_mod.f90:502` | Centre mass seed is O(r^2), should be (4 pi/3) e R^3 | I < 1e-6; y < 1e-4 |
| 7 | `analysis_mod.f90:497-501,580-581` | Scalar-tensor: e and p are Jordan frame and need A^4, as in `spin_integration_mod.f90` | DEF I up to 2x |
| 8 | `analysis_mod.f90:510,544` | Scalar-tensor: integration ends at the matter surface, but phi'^2 carries I on to infinity | DEF I up to 1 % |

Causes 1 and 2 entered with the routine in 93d5a91 (2025-12-14).

Candidates tested and rejected as causes of the I error: centre mass seed (6), the nu' term (4), the cutoff, the
Riccati equation itself (Wolfram S2) and the integrator (with 1-3 fixed the result converges at second order).

## Discrimination: N1 K100, e_c 2e15, error against independent TOV + Hartle + Hinderer RK4

| Fixed | I at 101 | I at 1601 | k2 at 1601 |
|---|---|---|---|
| none (production) | -8.0567 % | -5.1637 % | +3.6989 % |
| pressure only | -3.3176 % | -0.2764 % | +12.6998 % |
| centre radius only | -5.0382 % | -4.9745 % | +3.8205 % |
| pressure + radius | -0.1386 % | -0.0771 % | +12.8497 % |
| pressure + radius + mass + nu' | -0.1388 % | -0.0771 % | -0.0308 % |
| all GR causes | -0.0619 % | -0.00023 % | -0.00003 % |

With all switches off the probe reproduces `moment_inertia` bit for bit at 101-1601. The task's 8.7-5.4 % is the same
defect quoted as J/Omega over I.

## Checks of the fix

- [M] N1 e_c 5e14 / 1.2e15 / 2.8e15 / 8.916e14, 801 nodes: I <= 2.1e-5, k2 <= 6e-6 from the reference. 5e13 and
  5e15 at 401: I 9.4e-5 and 5e-6.
- [M] MPA1 0.8e15 / 1.4e15, k2 against OscillationTub (scratch copy, GRASS's EOS exported with its tail; mass agrees to
  6e-8 and compactness to 2e-7 at 3201): production -0.09 to +14.7 %; fixed 2.0e-4 / 4.6e-3 at 401, 6e-5 / 1.1e-4 at
  1601, 1.1e-4 / 1.4e-4 at 3201. The reference itself spreads 1.5e-4 / 2.4e-4 over three steps: agreement is at that floor.
- [M] Massless DEF, N1 2e15, B 12, against an independent shooting integration (known answer B = 0 reproduced to 7 digits;
  wrong variant without A^4 off by 34 %): production +29.8 to +31.0 %; A^4 alone -0.92 %; A^4 + exterior
  -5.0e-4 / -1.2e-4 / -3.1e-5 / -7e-6 at 201 / 401 / 801 / 1601.
- [M] Other DEF (MPA1 0.8e15; B, m = 12, 0; 12, 0.01; 30, 0.2; 500, 0.2; 401 and 801): production +0.5 to +95 % from
  J/Omega, fixed <= 4.6e-4. That reference is GRASS's own equilibrium, extrapolated linearly in delta.
- [M] Wolfram, independent audit written by Codex sol xhigh, run by the dispatcher: S1-S5 PASS, every control fails as
  required, unknown section exits 2; 2 s each, 94 MB. Inputs not derived: the DEF field equations and Hinderer's equation.
- [M] Patch in a scratch export, `-O3`, 1 thread, 18 rows reaching `solution_properties` / `moment_inertia` plus
  sentinels, against the unpatched export: 15 pass, 3 fail only on `Slow rot. I` (below). In every kept properties file
  (12) that is the only differing line; the other logs differ in timers and the static-tide report only.
- [M] The two new static-tide assertions (I, y; tolerance 3e-4) pass with the patch and both fail without it
  (I 3.7e-2 / 2.1e-2, y 7.7e-3 / 2.4e-2).
- [M] Edge cases: 51 nodes, even 400 / 402, axis 0.7, unscalarised DEF, B 2.5e4: exit 0 in Release and `-fcheck=all`.
  Debug and Release differ <= 4e-6 in I and <= 1.5e-5 in Love2; the unpatched routine shows the same class of difference.
  Threads 1 / 2 / 4 identical.
- [M] Refusal: a collapsed profile (flag 6, interior) and a stiff exterior scalar (flag 4, exterior) both exit 1 with
  the diagnostics. NaN input is NOT refused, patched or not: see "Found, not fixed" 1.

## Pins the fix moves (none changed)

| Reference | Old | New | Change | Enforced |
|---|---|---|---|---|
| `test_gr_uniform.ref:12` | 12.211214603 | 12.700181244 | +4.004 % | yes, fails |
| `test_gr_constj.ref:12` | 8.811292154 | 9.279914596 | +5.318 % | yes, fails |
| `test_gr_uryu.ref:12` | 9.373078859 | 9.850397439 | +5.092 % | yes, fails |
| `test_restart.ref:10` | 14.511766630 | not comparable | | no: no test reads the file, and it holds another model (e_c 7.4e14; the test now prints 12.129457 -> 12.695893 at 8e14) |

`test_st_spherical.ref` and `test_st_uniform.ref` omit the line; their outputs move 15636.03 -> 8021.99 and
17.1797 -> 16.9084.

## Paper numbers

- **HeaveScalar, supplemental Fig. `fig:IQ` (top two panels, `plots/tmpIQ.pdf`) and the text resting on it**
  ("deviations up to 100%", "minimal" for H4, supplemental :221; main :426). `crazy/matlab/ILoveQ.m` plots column 10
  of `Data4Projects/crazy/Seq/<EOS>/mphi10.0_B2.5E+04_spin.dat`, which is `I_inertia` (writer at 03e63eb, same defects).
  - [M] Provenance: a stored GR row (MPA1, e_c 7.908e14, chi 0.146) is reproduced by production at 401 nodes to
    +0.001 % in I; the fixed integral is +4.43 % higher and J/Omega +3.00 %.
  - [M] In the five DEF files the stored I differs from the stored J/Omega by -4.0 to +15.1 %. With stored J/Omega the
    largest deviation from the fit would be IU-FSU 152 -> 132 %, APR4 63 -> 44 %, SLy 30 -> 19 %, MPA1 6.6 -> 9.4 %,
    H4 11.7 -> 11.4 %. These are indications, NOT corrected values: the stored J is at chi 0.15-0.19 and predates the
    November scalar-equation fixes.
  - Not recomputed: at 401 and 801 nodes today's start did not reach that scalarised branch (bracket failure, or the
    unscalarised root). Reopen with the authors' restart files or a continuation that reaches it.
  - The supplemental's equations (A^4, asymptotic I) are correct; the code did not implement them.
- **GRASS paper, `tab:love`:** does not move. It uses the static-tide solver and an external reference.
- **AnalyticRNS:** states a validation of moments of inertia with GRASS, shows no such number or figure yet. Use fixed values.
- **NRfmode Lambda = 389.4:** provenance not traced; affected only if it came from GRASS `Love2`.
- MR-sequence exports: columns `I_inertia` and `Love2` of every file written by `MRcurve` / `shoot` `output_seq`.

## Owner decisions

1. Apply the patch and re-pin the three enforced lines (recommended). The untracked local panel keeps an unused
   `PRS_UNI`; delete it by hand.
2. Meaning on rotating models, unchanged by the patch: the line is the slow-rotation integral over the equatorial slice,
   neither the nonrotating I nor J/Omega. At axis 0.7 (MPA1 0.8e15) it is 12.700, against J/(Omega M^3) 10.111 and
   10.792 for the nonrotating star. An I-Q figure should not take it from a spinning model.
3. `Love2` has no meaning for a rotating model (y < 0 at axis 0.7) or with a scalar field (GR equation). Printing it as
   unavailable there changes an output contract, so it is not in the patch.

## Found, not fixed

1. `src/tool/nag_compat_mod.f90:212`: `max` drops a NaN, so the guard at :215 never fires and the integrator accepts
   NaN steps ([M] at -O0 and -O3).
2. `MRcurve_mod.f90:68`, `shoot_mod.f90:182`: traceT mixes pressure in Msun^-2 with energy in km^-2 (pressure 2.1806x too large).
3. `L_UNI` is also used for the scalar-mass unit and the exporters; only the diagnostic's use is patched, so the patch
   moves no solution. QUALIFIED 2026-11-22: 2.6e-4 does matter there. A coherent `L_UNI` raises mphi_r by 5.1262e-4 at fixed
   mphi_goal. [M] MPA1 0.8e15, 401 x 41, 1 thread, emulated exactly through mphi_goal (response linear to a factor 10):

   | B, m, axis | M | J | phi_max |
   |---|---|---|---|
   | 30, 0.2, 1 | +2.47e-4 | n/a | -7.95e-4 |
   | 30, 0.2, 0.7 (`test_st_uniform`) | +2.48e-4 | +3.66e-4 | -5.86e-4 |
   | 500, 0.2, 1 (`test_st_spherical`) | +8.68e-5, marginal against its 1e-4 pin | n/a | -1.90e-5 |
   | 12, 0.01, 1 | +8.8e-6 | n/a | -3.1e-5 |
   | 12, 0, 1 | 0 | n/a | 0 |

   GR does not read it. Changing it needs an owner decision and a re-pin of `test_st_uniform` at least. Heavier scalars
   (m = 10) and the exported initial-data headers were not measured.
4. `tests/reference/test_restart.ref` is stale and unread.

## Not verified

MDIV above 41; realistic tables other than MPA1; phase transitions and finite surface density (no jump term in y,
before or after); massive DEF against an external solver; the full ctest label set; a whole MR sequence with the patch;
the corrected HeaveScalar figure.

## Reuse

No production function is added. The second tide right-hand side in `analysis_mod` is deleted and `sphere_mod`'s
`dy_dr_is` called (search: `rg 'dy_dr_is|dpdr|k2_from_surface_y|moment_inertia' src`). The pressure conversion reuses the
energy one, so `PRS_UNI` is deleted.

## Reproduction and resources

- Scratch (untracked): `GRASS.wt/slow_rot_inertia/scratch`; scripts, references and per-row logs in
  `scratch/slow_rot_inertia_logs.tar.zst`, md5 486015d4516a3c5a9194c7c1a22a0f71, round trip identical. All export paths
  were redirected in the scratch copies.
- Trial rows: `scratch/run_trials.sh`. Identities: `wolfram_run.sh -m 4 wolfram/egal_slow_rot_inertia.wl S1` ... `S5`.
- [M] Peak RSS: builds 577 MB at `-j 2`; rows 1.04 GB; probes 101 MB; Wolfram 94 MB.
- Outside the suite lock: the awk references, OscillationTub, Wolfram, and single-file compiles. No timing is claimed.

Apply: `git apply records/core/slow_rot_inertia.patch`. Undo: `git apply -R records/core/slow_rot_inertia.patch`.
