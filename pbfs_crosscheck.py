#!/usr/bin/env python3
"""Independent PBFS cross-check for the JAMC maximum-closure study.

The script maps the seeded single-envelope instances to source--sink-monotone
parametric cut networks, compiles the official PBFS reference implementation
at a pinned commit, and compares it with the contraction-based dichotomic
scheme (DS[IBFS]) supplied in the same upstream repository.

The main replication script remains Python-standard-library only.  This
optional cross-check additionally requires git and a C++23 compiler.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import platform
import shutil
import statistics
import subprocess
import tempfile
import time
from pathlib import Path

from optimal_closure_experiment import (
    ancestor_masks,
    event_driven_path,
    maximum_closure_extremes,
    random_prerequisites,
    weight_vector,
)


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "pbfs_crosscheck_results.json"
UPSTREAM_URL = "https://github.com/jonas-sauer/MonotoneParametricMinCut.git"
UPSTREAM_COMMIT = "38645f4051a5c6967a139f34247eac7e7f47e1eb"
# A finite prerequisite capacity avoids the upstream sentinel value in the
# parametric residual updates.  It exceeds every possible finite cut in the
# generated instances by more than an order of magnitude.
INFINITY_CAPACITY = 10_000_000
PRESSURE_MAX = 10.0


def run(command: list[str], *, cwd: Path | None = None, capture: bool = True) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        command,
        cwd=cwd,
        check=True,
        text=True,
        stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.STDOUT if capture else None,
    )


def ensure_upstream(repo: Path) -> dict:
    if not (repo / ".git").exists():
        repo.parent.mkdir(parents=True, exist_ok=True)
        run(["git", "clone", UPSTREAM_URL, str(repo)])
    run(["git", "fetch", "--depth", "1", "origin", UPSTREAM_COMMIT], cwd=repo)
    run(["git", "checkout", "--detach", UPSTREAM_COMMIT], cwd=repo)
    actual = run(["git", "rev-parse", "HEAD"], cwd=repo).stdout.strip()
    if actual != UPSTREAM_COMMIT:
        raise RuntimeError(f"unexpected upstream commit: {actual}")

    compiler = shutil.which("g++")
    if compiler is None:
        raise RuntimeError("g++ is required for the PBFS cross-check")
    flags = ["-std=c++23", "-O3", "-DNDEBUG", "-ffast-math", "-pipe", "-march=native", f"-I{repo}"]
    targets = {"PBFSRunner": ROOT / "pbfs_runner.cpp"}
    for executable, source in targets.items():
        destination = repo / executable
        if not destination.exists() or destination.stat().st_mtime < source.stat().st_mtime:
            run([compiler, *flags, str(source), "-o", str(destination)])
    return {
        "repository": UPSTREAM_URL,
        "commit": actual,
        "license": "MIT",
        "compiler": run([compiler, "--version"]).stdout.splitlines()[0],
        "flags": " ".join(flags[:-1]),
    }


def stable_least_state(
    alpha: list[float],
    eta: list[float],
    cplus: list[float],
    cminus: list[float],
    parents: list[set[int]],
    raw_state: int,
    pressure: float,
) -> int:
    weights = weight_vector(alpha, eta, cplus, cminus, raw_state, pressure)
    least, _, _ = maximum_closure_extremes(weights, parents)
    return sum(1 << k for k in least)


def write_pmax(
    path: Path,
    intercept: list[float],
    eta: list[float],
    parents: list[set[int]],
    direction: str,
) -> dict:
    """Write a source--sink-monotone network for one pressure leg.

    For a decreasing-pressure leg, lambda=10-s and the source component is the
    selected ideal.  For an increasing-pressure leg, lambda=s and the source
    component is the excluded upper set, so prerequisite arcs are reversed.
    A common nonnegative offset M represents each signed node weight using a
    source capacity M+v_k(lambda) and a constant sink capacity M.
    """
    n = len(intercept)
    if direction == "decreasing":
        base = [intercept[k] - PRESSURE_MAX * eta[k] for k in range(n)]
        transformed_parents = [(k, p) for k, ps in enumerate(parents) for p in ps]
        state_semantics = "selected ideal"
        lambda_to_pressure = "s=10-lambda"
    elif direction == "increasing":
        base = [-intercept[k] for k in range(n)]
        transformed_parents = [(p, k) for k, ps in enumerate(parents) for p in ps]
        state_semantics = "excluded upper set"
        lambda_to_pressure = "s=lambda"
    else:
        raise ValueError(direction)

    offset = max(1.0, 1.0 - min(base))
    source = 1
    sink = n + 2
    arcs: list[tuple[int, int, float, float]] = []
    for k in range(n):
        vertex = k + 2
        arcs.append((source, vertex, eta[k], offset + base[k]))
        arcs.append((vertex, sink, 0.0, offset))
    for u, v in transformed_parents:
        arcs.append((u + 2, v + 2, 0.0, float(INFINITY_CAPACITY)))

    lines = [
        f"c generated maximum-closure {direction} leg",
        f"p pmax {n + 2} {len(arcs)}",
        f"n {source} s",
        f"n {sink} t",
    ]
    lines.extend(f"a {u} {v} {a:.17g} {b:.17g}" for u, v, a, b in arcs)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {
        "offset": offset,
        "state_semantics": state_semantics,
        "lambda_to_pressure": lambda_to_pressure,
        "arcs": len(arcs),
    }


def expected_component_breakpoints(start: int, events: list[dict], n: int, direction: str) -> list[float | None]:
    if direction == "decreasing":
        initial_source = start
    else:
        initial_source = ((1 << n) - 1) ^ start
    expected: list[float | None] = [0.0 if (initial_source >> k) & 1 else None for k in range(n)]
    for event in events:
        changed = event["from"] ^ event["to"]
        lam = PRESSURE_MAX - event["s"] if direction == "decreasing" else event["s"]
        for k in range(n):
            if (changed >> k) & 1:
                if expected[k] is not None:
                    raise AssertionError("component entered the PBFS source set twice")
                expected[k] = lam
    return expected


def parse_pbfs_solution(path: Path, n: int) -> tuple[list[float], list[float]]:
    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    pbfs = {int(row["vertex"]): float(row["pbfs_breakpoint"]) for row in rows}
    ds = {int(row["vertex"]): float(row["ds_breakpoint"]) for row in rows}
    return [pbfs[k + 1] for k in range(n)], [ds[k + 1] for k in range(n)]


def compare_breakpoints(expected: list[float | None], observed: list[float], tolerance: float = 2e-5) -> dict:
    mismatches = 0
    compared = 0
    max_error = 0.0
    for exp, obs in zip(expected, observed):
        if exp is None:
            if obs <= PRESSURE_MAX + tolerance:
                mismatches += 1
        else:
            compared += 1
            error = abs(exp - obs)
            max_error = max(max_error, error)
            if error > tolerance:
                mismatches += 1
    expected_events = sorted({round(x, 10) for x in expected if x is not None and x > tolerance and x <= PRESSURE_MAX + tolerance})
    observed_events = sorted({round(x, 5) for x in observed if x > tolerance and x <= PRESSURE_MAX + tolerance})
    return {
        "components_compared": compared,
        "component_mismatches": mismatches,
        "max_abs_breakpoint_error": max_error,
        "expected_event_count": len(expected_events),
        "pbfs_event_count": len(observed_events),
    }


def run_algorithms(repo: Path, pmax: Path, summary: Path, solution: Path, repetitions: int, n: int) -> dict:
    run([
        str(repo / "PBFSRunner"),
        "-i",
        str(pmax),
        "-o",
        str(summary),
        "-s",
        str(solution),
        "-r",
        str(repetitions),
        "-max",
        str(PRESSURE_MAX),
    ])
    rows = list(csv.DictReader(summary.open(encoding="utf-8")))
    timings = {"PBFS": [], "DS[IBFS]": []}
    counts = {"PBFS": [], "DS[IBFS]": []}
    for row in rows:
        timings[row["algorithm"]].append(float(row["runtime_us"]))
        counts[row["algorithm"]].append(int(row["breakpoints"]))
    pbfs, ds = parse_pbfs_solution(solution, n)
    pbfs_ds_mismatches = 0
    pbfs_ds_max_error = 0.0
    for left, right in zip(pbfs, ds):
        left_in = left <= PRESSURE_MAX + 2e-5
        right_in = right <= PRESSURE_MAX + 2e-5
        if left_in != right_in:
            pbfs_ds_mismatches += 1
        elif left_in:
            error = abs(left - right)
            pbfs_ds_max_error = max(pbfs_ds_max_error, error)
            if error > 2e-5:
                pbfs_ds_mismatches += 1
    return {
        "pbfs": pbfs,
        "ds": ds,
        "pbfs_median_runtime_us": statistics.median(timings["PBFS"]),
        "ds_median_runtime_us": statistics.median(timings["DS[IBFS]"]),
        "pbfs_breakpoints_reported": statistics.median(counts["PBFS"]),
        "ds_breakpoints_reported": statistics.median(counts["DS[IBFS]"]),
        "pbfs_ds_mismatches": pbfs_ds_mismatches,
        "pbfs_ds_max_abs_breakpoint_error": pbfs_ds_max_error,
    }


def machine_info() -> dict:
    cpu = platform.processor()
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.lower().startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    return {
        "platform": platform.platform(),
        "python": platform.python_version(),
        "cpu": cpu,
        "logical_cpus": os.cpu_count(),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pbfs-repo", type=Path, default=ROOT / "pbfs_upstream")
    parser.add_argument("--repetitions", type=int, default=5)
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args()
    provenance = ensure_upstream(args.pbfs_repo.resolve())

    validation_sizes = [50, 100, 250]
    performance_sizes = [1000, 2500, 5000, 10000]
    sizes = validation_sizes + performance_sizes
    rows: list[dict] = []
    component_mismatches = 0
    event_count_mismatches = 0
    max_breakpoint_error = 0.0
    pbfs_ds_mismatches = 0
    pbfs_ds_breakpoint_count_mismatches = 0
    pbfs_ds_max_error = 0.0
    with tempfile.TemporaryDirectory(prefix="jamc_pbfs_") as tmp_name:
        tmp = Path(tmp_name)
        for n in sizes:
            for replicate in range(3):
                validation = n in validation_sizes
                rng_seed = (
                    1_810_000 + 1000 * n + replicate
                    if validation
                    else 2_410_000 + 1000 * n + replicate
                )
                import random

                rng = random.Random(rng_seed)
                parents = random_prerequisites(n, rng)
                alpha = [rng.uniform(1.0, 10.0) for _ in range(n)]
                eta = [rng.uniform(0.25, 1.25) for _ in range(n)]
                cplus = [rng.uniform(0.1, 2.2) for _ in range(n)]
                cminus = [rng.uniform(0.1, 2.2) for _ in range(n)]
                starts = {
                    "increasing": stable_least_state(
                        alpha, eta, cplus, cminus, parents, (1 << n) - 1, 0.0
                    ),
                    "decreasing": stable_least_state(
                        alpha, eta, cplus, cminus, parents, 0, PRESSURE_MAX
                    ),
                }
                for direction in ("increasing", "decreasing"):
                    start_pressure, end_pressure = (
                        (0.0, PRESSURE_MAX) if direction == "increasing" else (PRESSURE_MAX, 0.0)
                    )
                    start = starts[direction]
                    path = None
                    if validation:
                        path = event_driven_path(
                            alpha,
                            eta,
                            cplus,
                            cminus,
                            parents,
                            start,
                            start_pressure,
                            end_pressure,
                            "least",
                        )
                    intercept = [
                        alpha[k] - cplus[k]
                        + (cplus[k] + cminus[k]) * ((start >> k) & 1)
                        for k in range(n)
                    ]
                    stem = f"n{n}_r{replicate}_{direction}"
                    pmax = tmp / f"{stem}.pmax"
                    mapping = write_pmax(pmax, intercept, eta, parents, direction)
                    solution = tmp / f"{stem}_solution.csv"
                    algorithm_summary = run_algorithms(
                        args.pbfs_repo,
                        pmax,
                        tmp / f"{stem}_summary.csv",
                        solution,
                        args.repetitions,
                        n,
                    )
                    observed = algorithm_summary.pop("pbfs")
                    algorithm_summary.pop("ds")
                    pbfs_ds_mismatches += algorithm_summary["pbfs_ds_mismatches"]
                    pbfs_ds_max_error = max(
                        pbfs_ds_max_error,
                        algorithm_summary["pbfs_ds_max_abs_breakpoint_error"],
                    )
                    pbfs_ds_breakpoint_count_mismatches += int(
                        algorithm_summary["pbfs_breakpoints_reported"]
                        != algorithm_summary["ds_breakpoints_reported"]
                    )

                    if validation:
                        expected = expected_component_breakpoints(
                            start, path["events"], n, direction
                        )
                        comparison = compare_breakpoints(expected, observed)
                        component_mismatches += comparison["component_mismatches"]
                        event_count_mismatches += int(
                            comparison["expected_event_count"]
                            != comparison["pbfs_event_count"]
                        )
                        max_breakpoint_error = max(
                            max_breakpoint_error,
                            comparison["max_abs_breakpoint_error"],
                        )
                        event_count = len(path["events"])
                        event_source = "recursive single-envelope"
                    else:
                        pbfs_events = {
                            round(point, 10)
                            for point in observed
                            if 2e-5 < point <= PRESSURE_MAX + 2e-5
                        }
                        comparison = {
                            "components_compared": 0,
                            "component_mismatches": 0,
                            "max_abs_breakpoint_error": 0.0,
                            "expected_event_count": None,
                            "pbfs_event_count": len(pbfs_events),
                        }
                        event_count = len(pbfs_events)
                        event_source = "PBFS complete analysis"

                    pbfs_median = algorithm_summary["pbfs_median_runtime_us"]
                    ds_median = algorithm_summary["ds_median_runtime_us"]
                    row = {
                        "n": n,
                        "replicate": replicate,
                        "seed": rng_seed,
                        "direction": direction,
                        "dependency_arcs": sum(len(ps) for ps in parents),
                        "network_arcs": mapping["arcs"],
                        "event_count": event_count,
                        "event_count_source": event_source,
                        **comparison,
                        **algorithm_summary,
                        "ds_over_pbfs_speedup": ds_median / max(pbfs_median, 1e-12),
                        "mapping": mapping,
                    }
                    rows.append(row)
                print(f"completed n={n}, replicate={replicate}", flush=True)

    summaries = []
    for n in sizes:
        group = [row for row in rows if row["n"] == n]
        summaries.append({
            "n": n,
            "legs": len(group),
            "mean_events": statistics.mean(row["event_count"] for row in group),
            "pbfs_median_runtime_ms": statistics.median(row["pbfs_median_runtime_us"] for row in group) / 1000.0,
            "ds_median_runtime_ms": statistics.median(row["ds_median_runtime_us"] for row in group) / 1000.0,
            "median_ds_over_pbfs_speedup": statistics.median(row["ds_over_pbfs_speedup"] for row in group),
            "component_mismatches": sum(row["component_mismatches"] for row in group),
            "validation_component_mismatches": sum(row["component_mismatches"] for row in group),
            "validation_event_count_mismatches": sum(
                row["expected_event_count"] is not None
                and row["expected_event_count"] != row["pbfs_event_count"]
                for row in group
            ),
            "pbfs_ds_component_mismatches": sum(row["pbfs_ds_mismatches"] for row in group),
            "pbfs_ds_breakpoint_count_mismatches": sum(
                row["pbfs_breakpoints_reported"] != row["ds_breakpoints_reported"]
                for row in group
            ),
            "max_abs_breakpoint_error": max(row["max_abs_breakpoint_error"] for row in group),
        })

    result = {
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "upstream": provenance,
        "machine": machine_info(),
        "design": {
            "validation_sizes": validation_sizes,
            "performance_sizes": performance_sizes,
            "replicates_per_size": 3,
            "legs_per_replicate": 2,
            "timed_repetitions_after_warmup": args.repetitions,
            "algorithms": ["PBFS", "DS[IBFS]"],
            "timing_unit": "microseconds",
            "pressure_interval": [0.0, PRESSURE_MAX],
        },
        "totals": {
            "legs": len(rows),
            "component_breakpoints_compared": sum(row["components_compared"] for row in rows),
            "component_mismatches": component_mismatches,
            "event_count_mismatches": event_count_mismatches,
            "max_abs_breakpoint_error": max_breakpoint_error,
            "pbfs_ds_component_mismatches": pbfs_ds_mismatches,
            "pbfs_ds_breakpoint_count_mismatches": pbfs_ds_breakpoint_count_mismatches,
            "pbfs_ds_max_abs_breakpoint_error": pbfs_ds_max_error,
        },
        "summary_by_size": summaries,
        "rows": rows,
    }
    args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps({"totals": result["totals"], "summary_by_size": summaries}, indent=2))


if __name__ == "__main__":
    main()
