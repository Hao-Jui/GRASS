#!/usr/bin/env python3
"""Disposable compact checks of completeness, timing, and numerical scale."""
from collections import Counter, defaultdict
import math

from reduce import (fixtures, levels, grid, get_log, survey_seeds, channel_metrics, surface_rows, job_rows,
                    fixture_report, summaries)

for eos in fixtures:
    fixture_report(eos)
    anchors = survey_seeds(get_log(eos, 401, "survey"))
    obs = levels(eos, anchors)
    both_wins = Counter()
    signed_errors = defaultdict(list)
    correction_ratios = []
    im_crossings = []
    max_401_gap = [0., 0.]
    max_residual = 0.
    signed_adjacent_changes = Counter()
    marginal = []
    print(eos)
    for m, i, z, _ in anchors:
        samples = [obs.get((m,i,n), ("absent", None)) for n in grid]
        x = [v[0] if label == "matched" else None for label,v in samples]
        if x[2] is not None:
            dz = x[2]-z
            max_401_gap[0] = max(max_401_gap[0], abs(dz.real))
            max_401_gap[1] = max(max_401_gap[1], abs(dz.imag))
        comparison = []
        for channel in ("Re", "Im"):
            err, diffs, ratios, _, _, rich, _, verdict = channel_metrics(x, channel)
            if verdict == "clean" and any(q <= 3.08 or q >= 4.68 for q in ratios[1:]):
                marginal.append((m,i,channel, ratios))
            signed_errors[channel].append((i,err))
            for q in ratios[1:]:
                signed_adjacent_changes[channel] += q is not None and q < 0
            flags = [None if r is None or err[2] is None else abs(r)<abs(err[2]) for r in rich]
            comparison.append(flags)
            for n, d in enumerate(diffs):
                left, right = samples[n][1], samples[n+1][1]
                if d is None or d == 0 or left is None or right is None:
                    continue
                step = max(abs(left[0])*left[5], abs(right[0])*right[5])
                if step > 0 and math.isfinite(step):
                    correction_ratios.append((abs(d)/step,m,i,channel,grid[n]))
        for pair, (a,b) in enumerate(zip(*comparison)):
            if a is not None and b is not None:
                both_wins[pair,"comparable"] += 1
                if a and b:
                    both_wins[pair,"both"] += 1
                    print("  both Richardson components smaller", (m,i,pair))
        for label, attr in samples:
            if attr is not None and label == "matched":
                max_residual = max(max_residual, attr[3])
        im = [a.imag for a in x if a is not None]
        if min(im)<0<max(im):
            im_crossings.append((m,i))
    print("  matches by level", [sum(obs.get((m,i,n),("absent",))[0]=="matched" for m,i,*_ in anchors) for n in grid])
    print("  both wins", dict(both_wins), "max 401 survey-to-polish gap", max_401_gap)
    print("  max matched reduced residual",max_residual,"smallest |D|/last-step scale",min(correction_ratios,default=None))
    print("  Im sign changes over grid", im_crossings, "negative fine ratios", dict(signed_adjacent_changes))
    print("  marginal passes",marginal)
    for n in grid:
        surfaces = [s for s in surface_rows if s[:2]==(eos,n)]
        if not surfaces:
            continue
        first = next(s for s in surfaces if s[2] == 1)
        print("  ray 1 surface", n, first[3:])
    print("  perturbation time and peak")
    for job in job_rows:
        if job[0].startswith(eos+"-"):
            print("   ",job[0], f"{job[3]:.6f} s, {job[7]:.6f} GiB, wall {job[4]:.6f} s")

print("Summary")
for result in summaries:
    print(result)
