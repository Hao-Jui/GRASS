#!/usr/bin/env python3
"""Disposable log reduction for the fixed-background IL ladder."""
import csv
from collections import Counter
from itertools import pairwise
import math
from pathlib import Path
import re
import sys

from dispatch import fixtures, rows, survey_seeds, stopped_at_801

grid = (101, 201, 401, 801, 1601)
background = {"n1": "N1 sphere", "mpa1": "MPA1_SR axis 0.88", "sly": "SLy_SRq sphere"}
lane = Path.cwd() / "build/il-pert-ladder"
out = Path(sys.argv[1])
evidence = "il_pert_ladder_evidence"
surface_rows = []
job_rows = []
report_tables = []
raw = []
summaries = []
cross_checks = []
survey_pairs = []
control_rows = []

def finite(z):
    return math.isfinite(z.real) and math.isfinite(z.imag)

def get_log(eos, n, mode):
    return lane / f"{eos}-{n}-{mode}.log"

def root_match(anchor, observed, anchors):
    m, i, frequency, expected = anchor
    if observed is None:
        return "unmeasured"
    omega, nodes, status, residual, *_ = observed
    if status != 0 or not finite(omega) or not math.isfinite(residual) or residual > 1e-8:
        return "polish failed"
    nearest = min((a for a in anchors if a[0] == m), key=lambda a: abs(omega-a[2]))
    if nearest[1] != i or abs(omega-frequency) > 0.01*abs(frequency):
        return "wrong root or >1% gap"
    if min(nodes) < 0:
        return "unknown node counts"
    return "matched" if nodes == expected else "node change"

def levels(eos, seeds):
    status = {}
    stopped = stopped_at_801(seeds, get_log(eos, 801, "ladder_polish"))
    for n in grid:
        by_id = {}
        log = get_log(eos, n, "ladder_polish")
        if not log.exists():
            assert n == 1601 and len(stopped) == len(seeds)
            status.update({(m, i, n): ("801 class stop", None) for m, i in stopped})
            continue
        for m, i, p, e, code, evals, re_part, im_part, resid, step, spread, dp, lz, tt in rows(log, "LADDER_ROOT"):
            key = (int(m), int(i))
            assert key not in by_id, (log, key)
            by_id[key] = (
                complex(float(re_part), float(im_part)), (int(p), int(e)), int(code), float(resid),
                int(evals), float(step), float(spread), float(dp), float(lz), float(tt)
            )
        expected = {a[:2] for a in seeds} - (stopped if n == 1601 else set())
        assert set(by_id) == expected, (eos, n, set(by_id) ^ expected)
        for anchor in seeds:
            m, i = anchor[:2]
            observed = by_id.get((m, i))
            match = "801 class stop" if n == 1601 and (m, i) in stopped else root_match(anchor, observed, seeds)
            status[m, i, n] = (match, observed)
        surface = list(rows(log, "LADDER_SURFACE"))
        assert [int(s[0]) for s in surface] == list(range(1, 9)), (log, surface)
        for ray, below, wet, first, last, one_sided, mu, cutoff, fraction in surface:
            ray, below, wet, first, last, one_sided = map(int, (ray, below, wet, first, last, one_sided))
            # In these interior cells the upper support limit is exactly find_cell(s,cutoff)+6.
            assert last < n-1, (log, ray)
            cell = last-6
            assert 0 <= cell-below <= 1, (log, ray)
            cut_fraction = float(fraction)+below-cell
            tail_cells = cell-(first+7) if first > 2 else None
            surface_rows.append((eos, n, ray, cell, wet, first, last, one_sided, float(mu), float(cutoff),
                                 cut_fraction, tail_cells, below))
    return status

def signs_stable(values):
    available = [v for v in values if v is not None]
    return all(v > 0 for v in available) or all(v < 0 for v in available)

def divide(a, b):
    if a is None or b is None or b == 0:
        return None
    return a/b

def difference(a, b):
    return None if a is None or b is None else a-b

def richardson_error(a, b, factor):
    return None if a is None or b is None else (factor*b-a)/(factor-1)

def channel_metrics(value, channel):
    x = [None if z is None else (z.real if channel == "Re" else z.imag) for z in value]
    ref = x[-1]
    norm = None if ref is None else (ref if channel == "Re" else abs(ref))
    errors = [divide(difference(v, ref), norm) for v in x[:-1]]
    deltas = [difference(a, b) for a, b in pairwise(x)]
    ratios = [divide(a, b) for a, b in pairwise(deltas)]
    rel_ratios = [divide(a, b) for a, b in pairwise(errors)]
    reference_orders = [None if q is None or q == 0 else math.log2(abs(q)) for q in rel_ratios]
    adjacent_orders = [None if q is None or q == 0 else math.log2(abs(q)) for q in ratios]
    corrections = [richardson_error(errors[a], errors[b], 4) for a, b in ((0, 1), (1, 2))]
    wrong = [richardson_error(errors[a], errors[b], 2) for a, b in ((0, 1), (1, 2))]
    if any(d is None for d in deltas[1:]):
        verdict = "insufficient"
    elif signs_stable(deltas) and all(q is not None and 2.8 <= q <= 5.2 for q in ratios[1:]):
        verdict = "clean"
    else:
        verdict = "irregular"
    return errors, deltas, ratios, adjacent_orders, reference_orders, corrections, wrong, verdict

def fmt(v, spec=".3g"):
    return "—" if v is None else format(v, spec)

def triplet(values, spec):
    return " / ".join(fmt(v, spec) for v in values)

def tsv(path, header, data):
    with path.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(data)

def report_job(path):
    content = path.read_text()
    matches = list(re.finditer(
        r"real_s=(\S+) user_s=(\S+) sys_s=(\S+)\n"
        r"maxrss_bytes=(\d+) tree_peak_sample_bytes=(\d+) swaps_process=(\d+)\n"
        r"swapouts_after=(\d+) exit=(-?\d+)", content
    ))
    assert len(matches) == 1, path
    wall, user, system = map(float, matches[0].groups()[:3])
    rss, tree, swaps, after, exit_code = map(int, matches[0].groups()[3:])
    before = int(re.search(r"^swapouts_before=(\d+)", content, re.M)[1])
    estimate = float(re.search(r"estimated_peak_GiB=(\S+)", content)[1])
    assert after == before and swaps == 0 and max(tree, rss) <= 10 * 1024**3, path
    return wall, user+system, max(tree, rss)/1024**3, rss, tree, estimate, after-before, exit_code

def read_bands(path):
    output = {}
    for m, lo, hi, status, roots, incomplete, refusals, _ in rows(
        path, "PQNM_SURVEY_BAND m, edges, status, roots, incomplete, refusals, margin"
    ):
        output[int(m)] = (int(status), int(roots), int(incomplete), int(refusals), float(lo), float(hi))
    return output

def survey_completeness(eos, anchors, observations):
    base = get_log(eos, 401, "survey")
    coarse = get_log(eos, 201, "survey")
    at_401, at_201 = read_bands(base), read_bands(coarse)
    coarse_roots = survey_seeds(coarse)
    result = []
    for m, (status, n_base, base_incomplete, _, _, _) in at_401.items():
        status201, n_coarse, incomplete, _, _, _ = at_201[m]
        candidates = []
        for coarse_root in (r for r in coarse_roots if r[0] == m):
            for anchor in (r for r in anchors if r[0] == m):
                gap = abs(coarse_root[2]-anchor[2])/abs(anchor[2])
                if gap <= 0.01:
                    candidates.append((gap, anchor, coarse_root))
        paired401, paired201, exact_class, max_polish_gap = set(), set(), 0, 0.
        for _, anchor, coarse_root in sorted(candidates, key=lambda t: t[0]):
            _, i, _, nc = anchor
            _, j, z, coarse_class = coarse_root
            if i in paired401 or j in paired201:
                continue
            paired401.add(i)
            paired201.add(j)
            match, measurement = observations[m, i, 201]
            same = nc == coarse_class
            exact_class += same
            if measurement and measurement[2] == 0 and finite(measurement[0]):
                delta = z-measurement[0]
                max_polish_gap = max(max_polish_gap, abs(delta))
            else:
                delta = None
            survey_pairs.append((eos, m, i, j, *nc, *coarse_class, z.real, z.imag,
                                 None if delta is None else delta.real, None if delta is None else delta.imag, match))
        result.append((m, n_base, n_coarse, exact_class, len(paired401), base_incomplete, incomplete,
                       max_polish_gap, status, status201))
    return result

def cost_measurements(eos):
    lookup = {}
    for n, mode in ((401,"survey"), (201,"survey"), *((n,"ladder_polish") for n in grid)):
        path = get_log(eos, n, mode)
        if not path.exists():
            continue
        wall, cpu, peak, rss, tree, est, swaps, code = report_job(path)
        assert code == 0
        if mode == "survey":
            setup = sum(sum(map(float, entry)) for entry in rows(path, "PQNM_SURVEY_SETUP wall s"))
            measured = sum(float(entry[0]) for entry in rows(path, "PQNM_SURVEY_WALL s"))
            inner = measured-setup
        else:
            setup, inner, measured = map(float, next(rows(path, "LADDER_WALL setup, polish, total")))
        lookup[n, mode] = measured
        job_rows.append((path.stem, setup, inner, measured, wall, cpu, est, peak, rss, tree, swaps, code))
    return lookup

def fixture_report(eos):
    seeds = survey_seeds(get_log(eos, 401, "survey"))
    observations = levels(eos, seeds)
    costs = cost_measurements(eos)
    tally = Counter()
    exclusions = []
    r2_wins = Counter()
    table = []
    both = 0
    for seed in seeds:
        m, i, initial, nodes = seed
        track = []
        per_component = []
        reasons = []
        for n in grid:
            match, measured = observations.get((m, i, n), ("unmeasured", None))
            valid = match == "matched"
            track.append(measured[0] if valid else None)
            if not valid:
                reasons.append(f"{n} {match}" + (f" {measured[1]}" if measured else ""))
        if reasons:
            exclusions.append(f"{m:+d}/{i} " + ", ".join(reasons))
        for channel in ("Re", "Im"):
            errors, deltas, ratios, adj_orders, ref_orders, r2, wrong, verdict = channel_metrics(track, channel)
            tally[channel, verdict] += 1
            per_component.append(verdict)
            for index, r in enumerate(r2):
                if r is not None and errors[2] is not None:
                    r2_wins[channel, index, "eligible"] += 1
                    r2_wins[channel, index, "wins"] += abs(r) < abs(errors[2])
            if eos == "n1" and (m,i) == (2,1):
                control_rows.append((channel, r2, wrong, errors[2]))
            table.append(
                f"| {m:+d}/{i:02d} ({nodes[0]},{nodes[1]}) | {channel} | {triplet(errors, '+.2e')} | "
                f"{triplet(ratios, '+.3g')} | {triplet(adj_orders, '.2f')} | {triplet(ref_orders, '.2f')} | "
                f"{triplet(r2, '+.2e')} | {verdict} |"
            )
            for index, n in enumerate(grid):
                match, measured = observations.get((m, i, n), ("unmeasured", None))
                omega, counts, code, residual, ev, step, spread, dp, lz, tt = measured if measured is not None else (
                    complex(math.nan, math.nan), ("", ""), "", "", "", "", "", "", "", ""
                )
                component = omega.real if channel == "Re" else omega.imag
                raw.append((
                    eos, m, i, *nodes, n, match, *counts, code, component, residual, ev, step, spread, dp, lz, tt,
                    errors[index] if index < 4 else (0.0 if match == "matched" else None),
                    deltas[index] if index < 4 else None, ratios[index] if index < 3 else None,
                    adj_orders[index] if index < 3 else None, ref_orders[index] if index < 3 else None,
                    r2[index] if index < 2 else None, wrong[index] if index < 2 else None, channel, verdict
                ))
        both += per_component == ["clean", "clean"]
    report_tables.append((eos, table))
    completeness = survey_completeness(eos, seeds, observations)
    polish = [costs[n, "ladder_polish"] for n in (101, 201, 401)]
    survey = [costs[n, "survey"] for n in (201,401)]
    ratio = ((polish[0]+polish[1])/polish[2], (polish[1]+polish[2])/polish[2],
             (survey[0]+polish[0]+polish[1])/survey[1], (survey[0]+polish[0])/survey[1])
    summaries.append((eos, len(seeds), both, tally, completeness, exclusions, r2_wins, ratio))

def outputs():
    tsv(out / "il_pert_ladder.tsv",
        ["background", "m", "root", "nodes_polar_401", "nodes_equator_401", "n_p", "match",
         "polish_nodes_polar", "polish_nodes_equator", "status", "omega_component", "reduced_residual",
         "evaluations", "last_step", "spread", "lagrangian_ratio", "lorenz_ratio", "tt_ratio",
         "signed_error", "adjacent_difference_code", "adjacent_ratio", "adjacent_order", "reference_order",
         "factor4_signed_error", "factor2_signed_error", "channel", "verdict"], raw)
    headers = ["job", "setup_s", "polish_or_survey_s", "perturbation_s", "wall_s", "cpu_s", "estimate_GiB",
               "peak_GiB", "wait4_maxrss_bytes", "tree_sample_peak_bytes", "swapouts", "exit"]
    tsv(out / evidence / "jobs.tsv", headers, job_rows)
    tsv(out / evidence / "surfaces.tsv",
        ["background", "n_p", "ray", "cut_cell_left", "last_wet", "support_first", "support_last",
         "one_sided_count", "mu", "surface_s", "cut_fraction", "tail_join_left_to_cut_cells", "nodes_strictly_below"],
        surface_rows)
    tsv(out / evidence / "survey_matches.tsv",
        ["background", "m", "root401", "root201", "nodes_401_polar", "nodes_401_equator", "nodes_201_polar",
         "nodes_201_equator", "survey_201_re", "survey_201_im", "survey_minus_polish_201_re",
         "survey_minus_polish_201_im", "polish_match"], survey_pairs)
    with (lane/"summary.txt").open("w") as stream:
        for eos, n, both, counts, completeness, missing, wins, ratios in summaries:
            print(eos, n, "both clean", both, "channels", dict(counts), file=stream)
            print("  survey", completeness, "\n  exclusions", missing, file=stream)
            print("  wins", dict(wins), "\n  wall ratios", ratios, file=stream)
        print("N1 f factor-4 vs factor-2 control", control_rows, file=stream)
    with (lane / "tables.md").open("w") as stream:
        for eos, table in report_tables:
            print(f"### {background[eos]}\n", file=stream)
            print("| m/root (nodes) | Part | Signed errors 101 / 201 / 401 / 801 | Adjacent ratios | Adjacent orders | Reference orders | Richardson errors | Verdict |",
                  "|---|---|---|---|---|---|---|---|", *table, sep="\n", file=stream)
            print(file=stream)

if __name__ == "__main__":
    for eos in fixtures:
        fixture_report(eos)
    if (lane / "configure-watch-failure.log").exists():
        job_rows.append(("configure-watch-failure", None, None, None, None, None, 0.3, None, None, None, None, 1))
    for name in ("configure", "build", "own-201-missing-eos", "own-201", "link-driver"):
        if name == "own-201-missing-eos" and not (lane / f"{name}.log").exists():
            continue
        wall, cpu, peak, rss, tree, estimate, swaps, code = report_job(lane / f"{name}.log")
        job_rows.append((name, None, None, None, wall, cpu, estimate, peak, rss, tree, swaps, code))
    _, correct, wrong, _ = next(row for row in control_rows if row[0] == "Im")
    assert all(abs(w) > abs(r) for r, w in zip(correct, wrong)), control_rows
    outputs()
