# F-mode completion after restart — 2026-11-16

Continuation of [root certificates](fullgr_reference1d_2.md).
Restart HEAD `05b7fe68a8f8955eae9b9442a460cae91d05a566`, branch dev;
two-hour continuation budget starts 18:41 UTC. Only the authorised reference
deliverables change; no build, GRASS run, agents, branch, push or HANDOFF edit.

## Plan before continuation edits

1. Apply the owner's f-mode-only scope; delete the untracked partial
   `fullgr_reference1d_evidence/wmode.log` (11409 bytes). The last uncertified
   iterate omega M ~ 0.494 + 0.267i is not a result; w-modes were dropped by
   owner ruling. Remove the dedicated w-mode invocation and R4 loop entry;
   retain shared polar, root and exterior machinery.
2. R3 once: reuse realMatch, solveRoot and interior; solve from a shifted
   initial guess, outward in real radius to 1000M and match the unfactored
   wave directly to the outgoing series. Check relative component differences
   against 1e-6 (real) and 1e-3 (imaginary). The shift prevents accepting the
   saved reference without an independent root search. Split R3 and R4 into
   separate 1200 s sections to preserve completed evidence.
3. R4 once: evaluate the incoming mismatch at the certified f root and at its
   conjugate; display the conjugate-root displacement and require rejection
   of the outgoing root. Both use the same common match/interior route.
4. R5 report: inspect all stored Res/ and Cont/ candidates read-only, retain
   the analytic M,R, and state the tailed-table EOS difference. No new star
   or R0 solve is needed for this decision.
5. Reconcile stale status notes with completed checks, retain one roots TSV,
   and commit each completed group by explicit paths.

R2 needs no repeated run: the inherited final guarded confirmation is already
in `fullgr_reference1d_2.md:85–96` and `exterior.log` (PID51830, R2=PASS).
It evaluates strict interior contour points with coverage asserted; the
parent's :165–166 pending note is stale. The three held-source SHA256 hashes
were rechecked and equal `fullgr_reference1d_2.md:110–114`; no exterior or
interior equation changes are planned. A changed source hash or absence of
the guarded PASS would falsify reuse; both checked.

Resource preflight: swap used1258.25 MiB; latest Jetsam remains
2026-11-16 01:11:47 -0600 (no fresh event); no Wolfram process returned by
`pgrep -fl 'WolframKernel|wolframscript|wolfram_run'`.
R3/R4 estimate <1.5 GiB: 4x2 interior state, 2 exterior state, interpolation
history; prior fine/root peak285 MiB. One owned kernel at a time, 4 GiB
watchdog, every run under `/usr/bin/time -l`, section1200 s, history0.

Functions added in this continuation: none. Reuse/call-site search:
`rg -n 'realMatch|solveRoot|match\[|wmode|w1' wolfram/egal_fullgr_reference1d.wl`.
Existing realMatch (:209–220 at restart) serves R3 unchanged; nearest exterior
(:70–83) evolves a factored amplitude inward along a complex ray and cannot
serve the independent unfactored outward-real route unchanged. R4 calls the
existing match sign parameter. Full lane function inventory is in
`fullgr_reference1d_2.md:132–168`.

## Second restart: preserved checkpoint

Continuation 3 starts 18:49 UTC, HEAD
`05b7fe68a8f8955eae9b9442a460cae91d05a566`; two-hour wall budget.
`git diff -- wolfram/egal_fullgr_reference1d.wl records/qnm/fullgr_reference1d.md records/qnm/fullgr_reference1d_2.md`
confirms only the planned w-mode invocation removal, R3 shifted guess and
R3/R4 split, and stale-status corrections. Retained and committed before
any new run, with this plan and the interrupted crosscheck log.
The unrelated `records/neutral/m0_rotating_realistic_diagnosis.md` is read-only.

The partial R3 log (PID2860) contains no root or completion: no R3 verdict.
Candidates for precw: (a) harmless loss of guard digits relative to WP55/45,
(b) low-precision input contaminating the requested goal30/19 calculation.
Before accepting R3, print precisions of the actual TOV boundary data,
frequency, regular-centre vector and matching radius in the common owners;
compare their minimum nonzero precision against the requested goals.
This discriminator changes no equation or numerical setting. The root must
still satisfy the independently computed component differences.
R2's guarded PID51830 PASS is present in exterior.log:253–264, including
coverage and horizon-gap assertions; do not repeat a completed check.

Preflight before R3: `sysctl vm.swapusage` used0 MiB; latest Jetsam remains
01:11 local. `pgrep -fl 'WolframKernel|wolframscript|wolfram_run'` returns
only foreign PID2582 (-wstp), untouched. Source SHA256 values still equal
the three recorded hashes. R3 estimated <1.5 GiB as above; use the4 GiB
watchdog and time(1). No functions added; diagnostics only in the existing
starBackground/interior owners, called by match and realMatch (rg checked).

## R5 completed: analytic star and stored-background scope

Analytic star (star.log PID57079, roots.tsv fine_b):
M_code=0.065359763715080035118, areal R_code=0.32603379805373119497;
M=1.6242255960661139630 solar units, R=11.96430903174660557 km.
No new TOV solve: these are the already checked Automatic-interpolation
background used by the certified root. Code time122.4064480636431 microseconds.

Stored inspection includes ignored files (`rg --files -uu Res Cont`), not
just tracked paths. background.log:2–4:160 files,134 legacy model headers,
zero candidates with central energy within1e-4 relative of2e15 g/cm^3.
The remaining text files are profiles, diagnostics or named realistic EOS
models; the neutral_N1_K100 files all describe rotating perturbations.
Two restart headers are reproduced in background.log, layout verified at
`src/core/restart_format_mod.f90:38–52`; e_center0.8/0.747656, r_ratio0.7/
0.747219 and nonzero angular velocities reject both. The archived restart
has e_center1.89557034636, r_ratio0.5747801791 and nonzero angular velocities,
also rejected. No matching stored GRASS star; its M and areal R unavailable.
Falsifier checked: any stored nonrotating N1K100 energy_code2 background.
No GRASS build or run. This is an inventory conclusion, not GRASS agreement.

Current GRASS uses the tailed table EOS (4b2c462). Its first-row fits
`src/core/eos_mod.f90:113–124` set Gamma,K,a; eos_tail_state (:409 onward)
continues p=K n^Gamma, e=a n+p/(Gamma-1). Below the first table row this
differs from the exact analytic p=100 rho0^2, e=rho0+p used here; no equality
or size of the resulting QNM shift is claimed. No functions added for R5.
Inventory reads only first lines/74-byte binary headers, estimated <30 MiB;
no numerical job and no Wolfram kernel launched for this check.

Verbatim inventory commands (output background.log):
```sh
ruby - <<'RUBY' > records/qnm/fullgr_reference1d_evidence/background.log 2>&1
paths = Dir.glob('{Res,Cont}/**/*').select { |p| File.file?(p) }
puts "FILES_INSPECTED=#{paths.size}; headers only; no GRASS run"
legacy = []
other = []
paths.sort.each do |p|
  next if p.end_with?('.zip', '.rst', '.DS_Store')
  line = File.open(p, 'rb') { |f| f.gets }
  fields = line.to_s.split
  if fields.size == 8 && fields.first(3).all? { |v| v.match?(/\A\d+\z/) }
    v = fields.drop(3).map { |s| Float(s) }
    legacy << [p, *v]
  else
    other << [p, line.to_s.strip]
  end
end
puts "LEGACY_HEADERS=#{legacy.size}"
near = legacy.select { |v| (v[2]/2.0e15-1).abs < 1e-4 }
puts "LEGACY_ENERGY2E15_CANDIDATES=#{near.inspect}"
puts "POLYTROPE_HEADERS="
legacy.select { |v| v[0].include?('Gam') }.each { |v| puts v.inspect }
puts "OTHER_HEADERS="
other.each { |v| puts v.inspect }
RUBY
ruby - <<'RUBY' >> records/qnm/fullgr_reference1d_evidence/background.log 2>&1
['Res/res.rst','Res/uniform.rst'].each do |p|
  s=File.binread(p,74)
  puts ['RESTART',p,s[0,10],s[10,24].unpack('l<6'),s[34,40].unpack('E5')].inspect
end
IO.popen(['unzip','-p','Res/res.rst.zip']) do |f|
  s=f.read(74)
  puts ['ARCHIVE_HEADER',s[0,10],s[10,24].unpack('l<6'),s[34,40].unpack('E5')].inspect
end
RUBY
```

## R2 final confirmation: inherited rerun verified, no duplicate job

The requested post-guard rerun already exists: exterior.log:230–264,
PID51830, `R2=PASS`, exit0. `git diff 81a031f --
wolfram/egal_fullgr_reference1d.wl` confirms the exterior, horizon, Leaver and
R2 check bodies are unchanged since that completed check. The three source
hashes remain those in `fullgr_reference1d_2.md:110–114` (command
`shasum -a 256 wolfram/egal_m0_general_omega.wl /Users/horay/ptmp/Celephais/wolfram/egal_otpsi_chandrasekhar_20261027.wls /Users/horay/ptmp/Celephais/wolfram/egal_bh_leaver.wl`).
Falsifiers checked: missing post-guard PASS or changed mathematical body.
The earlier pending parent note has been corrected, not treated as evidence.
No extra kernel launched; no new function. Measured results: six residuals
at the three strict interior radii, maximum3.83103568445e-29 at goal26;
Wronskians -0.6i,+0.6i; contour/horizon gap modulus2.2662e-20 (<1e-18).
BH root Momega=0.3736716844180418357934920+
0.08896231568893569828046093i, depth256/512 relative difference1.84472e-22.
The separate printed literature anchor remains UNVERIFIED-FROM-MEMORY;
about16 significant digits of agreement, not an offline literature check.
Run cost/peak remain56.70 s,404 MiB tree,0 swaps (record_2:85–90).

## R3 section limit and continuation plan

PID10253 timed out, not a completed R3: crosscheck.log `SECTION_TIMEOUT`,
exit3,1201.28 s wall,1202.75 s user,13.85 s sys, tree286 MiB,
launcher297074688 B,0 swaps. Owned process tree absent after completion;
foreign PID2582 untouched. Eight realMatch evaluations completed, each
with interior/exterior coverage assertions. No NDSolve convergence warning.
Candidates: failed integration/precision versus full root solve exceeding
the section allowance. Discriminator: every completed solve passed coverage
and precision guards, then the explicit1200 s TimeConstrained fallback
at `wolfram/egal_fullgr_reference1d.wl:377–378` returned exit3. The limiting
step is repeated~140 s interior evaluation, not an established precision
or convergence floor. No R3 pass is inferred from this timeout.

Minimum completed mismatch occurred at crosscheck.log:86:
wM=0.10859176571913221771566351434901804508+
0.00005344946577726946244713499513030905i;
residual=0.0001127177890262783+0.0001487579081709636i.
Use that evaluated point as the next initial guess, not as a reference root.
This is the cheapest remaining observation that can change the R3 decision:
continue the incomplete root solve from its best measured point. Same
realMatch, solveRoot, WP45/goal19, far1000M, order40 and section1200 s;
no R0 setting or equation changes. No new function. Second initial point
continues to use solveRoot's existing1e-4 relative displacement.

Warning discriminator resolved for the displayed precw messages:
TOV boundary minimum54.5228787453 digits versus WP55, goal30
(starBackground boundary arithmetic, script:119–127); interior boundary
minimum44.69 digits versus WP45, goal19 (centreExpression/initial, :143–159).
No machine-precision boundary input. All per-evaluation guard assertions
passed. Thus these warnings indicate loss of fractions of guard digits,
not demonstrated loss of the requested integration accuracy. R3 agreement
still must pass before the route is trusted; no warning suppression added.

R5 supplementary metadata command, appended to background.log:
`rg -n '^# (EOS|hc,)' Cont/neutral*.dat >> records/qnm/fullgr_reference1d_evidence/background.log`.
All five neutral_N1_K100 headers have nonzero Omega and r_ratio<1.

PID33015 also reached the1200 s section limit (crosscheck.log:122 onward):
exit3,1202.23 s wall, tree287 MiB, launcher94044160 B,0 swaps. No owned
kernel remains. Both candidates for this repeat are unchanged: an integration
failure versus section cost. All completed interior/exterior solves passed;
explicit timeout fired during the next evaluation. No integration failure
or precision/convergence floor established. Same fallback, now script:381–382.
The first seed continuation improved the smallest mismatch from1.87e-4
to4.32e-13; keep the equations/settings, revise only the continuation seed.
At crosscheck.log:201 the new smallest completed mismatch has
wM=0.10859176861001218794937227127025238155+
0.00005355197551441096376220745432950099i,
residual=2.557921714527456e-13+3.483529854496898e-13i.
This is still an uncertified iterate: the common1e-14 residual criterion has
not passed. Continue from it, with no tolerance relaxation or R0 change.
This second seed continuation is the next observation needed to complete R3;
repeating the earlier shifted search would add~40 min without changing it.
Command remains the time(1)/watchdog crosscheck invocation above, appended
to the same log. Estimate<1.5 GiB, previous peaks286/287 MiB; one owned kernel.
The launcher's user/sys fields are retained verbatim in the log, not assumed
to include every WSTP kernel's CPU time. No CPU or fan-out tuning performed.

R5 archive contents verified by `unzip -l Res/res.rst.zip`: one10525290-byte
res.rst and163-byte macOS metadata; no additional stored model in the archive.
Completion continues in [final checks](fullgr_reference1d_4.md).
