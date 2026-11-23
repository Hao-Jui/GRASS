# traceT = 3p - e in the sequence exports: mixed units

_2026-11-22, detached worktree `GRASS.wt/tracet_units`, base dev 2ba29dd. **Nothing is applied: the export is unchanged
and no data file or paper was touched.** Proposed diff: [tracet_units.patch](tracet_units.patch). Census of the stored
files: [tracet_units.tsv](tracet_units.tsv)._

## Cause

`src/utilities/MRcurve_mod.f90:68` and `src/utilities/shoot_mod.f90:182`:

    traceT = 3*pp*1.80171810e-39/KSCALE - ee*rho_uni/(C*C*KSCALE)

| Candidate | Observation | Verdict |
|---|---|---|
| The literal is Msun^-2 while `RHO_UNI` is km^-2 | 1.80171810e-39 equals 1.61930347e-18/c^2 to 1.9e-9; `RHO_UNI` = G/c^2 in km^-2; ratio 2.1806112 | **cause** |
| `pp` is not in code units, or KSCALE is wrong | written energy term and `pp/KSCALE` both agree with the EOS table once one unit pair is used | refuted |
| A consistent column that a later change broke | `RHO_UNI` was 1.61930347e-18 (Msun^-2) up to 2026-03, but the expression first appears in 03e63eb with the km^-2 value already, and every stored file that holds it, from 2026-03-07, is mixed | refuted |

The literal is the table generator's (`eos/Polytrope/make_gamma_tab.f90:22`), which works in Msun^-2.

## Observation on one model family

Both real writers, run in a scratch export with their paths redirected (their calls are switched off in the source:
`MRcurve_mod.f90:55` is commented, `shoot_mod.f90` has `iteration_cap = 1`). MPA1, GR, 201 x 41, against p(e) read
directly from the printed table, both terms converted with G/c^4 and G/c^2:

| [M] | written today | with the patch |
|---|---|---|
| MR sequence, 346 models: largest error / e | 2.08 | 2.2e-4 (interpolation of the reference: <= 9.6e-7 on the 38 rows at table nodes) |
| rows with the wrong sign | 139 | 0 |
| traceT turns positive at e_c [g/cm^3] | 7.638e14 | 1.1535e15 |
| shooting writer, 2 models: largest error / e | 0.48 | 1.2e-6 |

Every other exported column and file is identical between the two.

## Stored data

- [M] 71 files under `~/Data4Projects` (copies included), 2026-03-07 to 2026-05-22, 29,847 rows: all mixed, each with
  rows of the wrong sign, 8,499 rows (28.5 %) in total; error up to 6.3 e.
- Column 19 in the March format (19 columns), column 4 in the later one (22 columns, and the 19-column shoot format).
- A stored row is exactly repairable without a rerun:
  `correct[km^-2] = (stored + e r)/2.1806112 - e r`, r = 7.4259154861063358e-19, e = column 1. No file was changed.
- Not classifiable: files under 6 rows (one of a writer's width, `HT/Seq_APR4_M1.48.dat`, 2 rows).

## Readers: no figure or number moves

- No script reads the column. The only mention is commented: `crazy/matlab/seq.m:247` (`%traceT = A(:,19);`).
- Every script indexing column 19 (`Fig3`, `donut`, `Fig5_revised`, `Fig6`, `FigA1`, `FigA2`, `seq`, `converter`,
  `curve_check`, `check_eos`) loads 22-column files, where 19 is varphi_max and traceT is 4.
- Every script indexing column 4 (`Fig4_L`, `ILoveQ`, `seq_sly`) loads formats where 4 is c_s^2 or the mass.
- No manuscript under `~/ptmp/Manuscript` quotes or plots the quantity (search of the .tex, and of the HeaveScalar plot labels).
- Scope: `.m`, `.py`, `.jl`, `.wl`, `.nb`, gnuplot and shell scripts under `~/Data4Projects` and `~/ptmp/Manuscript`.
  Use by collaborators who received the files (`ALan/`, `Jaki/`) is unknown.

## Proposed fix

`trace_at_e(ee)` in `eos_mod`, called by both writers: one factor for p and e, in km^-2 as `RHO_UNI` and the printed
central density. The energy term is unchanged. One test in `test_eos` (against G/c^4 and G/c^2, and the sign at 1e15).

- Function added: `trace_at_e`. Search: `rg -i 'traceT|1\.80171810|3.*pressure|function .*trace' src`. Nearest body:
  `analysis_mod.f90:315`, an array in code units for the scalar operator, which cannot serve the km^-2 scalar export.
  The two duplicated expressions are deleted.
- [M] `test_eos` 89 pass (87 before), `test_shoot_fix2_rp` and `test_spline` pass, `test_gr_uryu` properties
  byte-identical.

## Owner decisions

1. Apply the patch (recommended, in km^-2). Msun^-2 would instead multiply the corrected column by 2.1806112.
2. Old files: leave them and repair on read, or rewrite them. New rows appended to an old file would mix conventions,
   and both writers open with `access='append'`: start new files after the fix.
3. Tell whoever received `ALan/` and `Jaki/` that the column is wrong.

## Not verified

The scalar-tensor writers end to end (the conversion does not depend on the theory), readers outside the two searched
trees, the full ctest label set.

## Evidence and resources

- Scripts and logs: `GRASS.wt/tracet_units/scratch/tracet_units_logs.tar.zst`, untracked, md5
  a30a362d46c95bd520e75372b9c36f45, round trip identical.
- [M] Peak RSS: build 572 MB at `-j 2`, test rows 21 MB. The owner's data were only read.

Apply: `git apply records/core/tracet_units.patch`. Undo: `git apply -R records/core/tracet_units.patch`.
